//! # wave — command-line interface
//!
//! Subcommands:
//! - `index` : build a `.wavx` reference index (windowed HDC + LSH-ANN).
//! - `align` : map reads to a reference, emit SAM or BAM.
//! - `count` : map reads and tally per-contig or per-feature (GFF3/BED) counts.
//! - `gpu`   : self-test / benchmark the batch-Hamming backend (CPU, or CUDA
//!             when built with `--features cuda`).

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use clap::{Args, Parser, Subcommand, ValueEnum};

use wave_core::align::{align_read, AlignParams, ReadAlignment};
use wave_core::ann::AnnParams;
use wave_core::exec::{Executor, RayonExecutor};
use wave_core::index::{IndexParams, WaveIndex};
use wave_core::seed::SeedParams;
use wave_core::wfa::Penalties;
use wave_io::bam::BamWriter;
use wave_io::counts::{self, ContigCounts, FeatureCounts};
use wave_io::fastx::FastxReader;
use wave_io::sam::{self, RefSeq};

/// Reads processed per parallel batch (bounds peak memory on huge inputs).
const BATCH: usize = 8192;

#[derive(Parser)]
#[command(
    name = "wave",
    version,
    about = "Wave — HDC-anchored wavefront aligner (pure Rust)",
    long_about = None,
    propagate_version = true
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Build a reference index (.wavx).
    Index(IndexArgs),
    /// Align reads and write SAM/BAM.
    Align(AlignArgs),
    /// Align reads and write a feature/contig count table.
    Count(CountArgs),
    /// Benchmark / self-test the batch-Hamming backend.
    Gpu(GpuArgs),
}

// ---------------------------------------------------------------------------
// index
// ---------------------------------------------------------------------------

#[derive(Args)]
struct IndexArgs {
    /// Reference FASTA (optionally gzipped).
    #[arg(short = 'r', long)]
    reference: String,
    /// Output index path (.wavx).
    #[arg(short = 'o', long)]
    out: String,
    /// k-mer (seed) length.
    #[arg(short = 'k', long, default_value_t = 15)]
    k: usize,
    /// s-mer length for syncmer selection (s < k).
    #[arg(short = 's', long, default_value_t = 10)]
    s: usize,
    /// Reference window length (bp).
    #[arg(short = 'w', long, default_value_t = 256)]
    window: usize,
    /// Window step (bp); < window gives overlapping windows.
    #[arg(long, default_value_t = 128)]
    step: usize,
    /// HDC hypervector dimensionality (bits).
    #[arg(long, default_value_t = 1024)]
    dim: usize,
    /// Number of LSH tables.
    #[arg(long, default_value_t = 32)]
    tables: usize,
    /// Sampled bits per LSH table (<= 64).
    #[arg(long, default_value_t = 12)]
    bits: usize,
    /// LSH multi-probe radius (0 or 1).
    #[arg(long, default_value_t = 1)]
    probe: usize,
    /// Minimum dinucleotide Shannon entropy for a seed (base-2, [0,4]).
    #[arg(long, default_value_t = 1.0)]
    entropy: f32,
    /// Random seed for HDC projection and LSH bit selection.
    #[arg(long, default_value_t = 0x5eed_1234_u64)]
    seed: u64,
}

fn read_fasta_records(path: &str) -> Result<Vec<(String, Vec<u8>)>> {
    let reader =
        FastxReader::from_path(path).with_context(|| format!("opening reference {path}"))?;
    let mut out = Vec::new();
    for rec in reader {
        let rec = rec?;
        out.push((rec.name().to_string(), rec.seq));
    }
    if out.is_empty() {
        bail!("no sequences found in {path}");
    }
    Ok(out)
}

fn cmd_index(a: IndexArgs) -> Result<()> {
    if a.s >= a.k {
        bail!("s ({}) must be < k ({})", a.s, a.k);
    }
    if a.bits > 64 {
        bail!("bits ({}) must be <= 64", a.bits);
    }
    let records = read_fasta_records(&a.reference)?;
    let n_contigs = records.len();
    let total_bp: usize = records.iter().map(|(_, s)| s.len()).sum();

    let params = IndexParams {
        window: a.window,
        step: a.step,
        seed: SeedParams { k: a.k, s: a.s, entropy_min: a.entropy },
        ann: AnnParams {
            dim: a.dim,
            tables: a.tables,
            bits: a.bits,
            probe_radius: a.probe,
            seed: a.seed,
        },
        embed_seed: a.seed,
    };

    let t = Instant::now();
    let index = WaveIndex::build(records, params);
    let n_win = index.n_windows();
    index.save(&a.out).with_context(|| format!("writing {}", a.out))?;
    let dt = t.elapsed();

    eprintln!(
        "indexed {n_contigs} contig(s), {total_bp} bp -> {n_win} windows in {:.2}s\nwrote {}",
        dt.as_secs_f64(),
        a.out
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// shared alignment options
// ---------------------------------------------------------------------------

#[derive(Copy, Clone, PartialEq, Eq, ValueEnum, Debug)]
enum Preset {
    /// Short, low-divergence reads (Illumina-like).
    Short,
    /// Long, higher-divergence reads (ONT/PacBio-like).
    Long,
}

#[derive(Args)]
struct RefSource {
    /// Prebuilt index (.wavx). Mutually exclusive with --reference.
    #[arg(short = 'x', long)]
    index: Option<String>,
    /// Reference FASTA to index in memory (slower startup). Used if --index absent.
    #[arg(short = 'r', long)]
    reference: Option<String>,
}

#[derive(Args)]
struct Tuning {
    /// Parameter preset.
    #[arg(long, value_enum, default_value_t = Preset::Short)]
    preset: Preset,
    /// Worker threads (0 = all logical cores).
    #[arg(short = 't', long, default_value_t = 0)]
    threads: usize,
    /// Match reward (positive).
    #[arg(short = 'A', long, default_value_t = 2)]
    match_reward: i32,
    /// Mismatch penalty (positive cost).
    #[arg(short = 'B', long, default_value_t = 4)]
    mismatch: i32,
    /// Gap-open penalty (positive cost).
    #[arg(short = 'O', long, default_value_t = 6)]
    gap_open: i32,
    /// Gap-extend penalty (positive cost).
    #[arg(short = 'E', long, default_value_t = 2)]
    gap_extend: i32,
    /// Candidate loci taken into wavefront alignment (overrides preset).
    #[arg(long)]
    top_k: Option<usize>,
    /// Max ANN hits per read tile (overrides preset).
    #[arg(long)]
    max_hits: Option<usize>,
    /// Diagonal chaining bandwidth in bp (overrides preset).
    #[arg(long)]
    band: Option<usize>,
    /// Minimum informative seeds in a tile before it is queried.
    #[arg(long, default_value_t = 1)]
    min_seeds: usize,
    /// Max alignment cost as a fraction of read_len*mismatch (overrides preset).
    #[arg(long)]
    max_div: Option<f32>,
    /// Report secondary alignments.
    #[arg(long, default_value_t = false)]
    secondary: bool,
    /// Emit =/X CIGAR ops instead of collapsing to M.
    #[arg(long, default_value_t = false)]
    eqx: bool,
}

impl Tuning {
    fn align_params(&self) -> AlignParams {
        // Preset baselines, then per-flag overrides.
        let (top_k, max_hits, band, max_div) = match self.preset {
            Preset::Short => (5usize, 8usize, 256usize, 0.10f32),
            Preset::Long => (8usize, 32usize, 2000usize, 0.25f32),
        };
        AlignParams {
            pen: Penalties {
                mismatch: self.mismatch,
                gap_open: self.gap_open,
                gap_extend: self.gap_extend,
            },
            match_reward: self.match_reward,
            top_k: self.top_k.unwrap_or(top_k),
            max_hits: self.max_hits.unwrap_or(max_hits),
            band: self.band.unwrap_or(band),
            min_tile_seeds: self.min_seeds,
            report_secondary: self.secondary,
            max_div: self.max_div.unwrap_or(max_div),
        }
    }
}

fn configure_threads(threads: usize) {
    if threads > 0 {
        // Best-effort; ignore error if a global pool is already installed.
        let _ = rayon::ThreadPoolBuilder::new().num_threads(threads).build_global();
    }
}

fn load_or_build_index(src: &RefSource) -> Result<WaveIndex> {
    match (&src.index, &src.reference) {
        (Some(x), _) => WaveIndex::load(x).with_context(|| format!("loading index {x}")),
        (None, Some(r)) => {
            let records = read_fasta_records(r)?;
            eprintln!("building in-memory index from {r} (use `wave index` to cache)…");
            Ok(WaveIndex::build(records, IndexParams::default()))
        }
        (None, None) => bail!("provide either --index/-x or --reference/-r"),
    }
}

fn ref_seqs(index: &WaveIndex) -> Vec<RefSeq> {
    index
        .contigs
        .iter()
        .map(|c| RefSeq { name: c.name.clone(), len: c.len })
        .collect()
}

/// Output sink: SAM text or binary BAM, over an owned boxed writer.
enum Sink {
    Sam { w: Box<dyn Write>, eqx: bool },
    Bam(Box<BamWriter<Box<dyn Write>>>),
}

impl Sink {
    fn write_read(
        &mut self,
        qname: &str,
        aln: &ReadAlignment,
        seq: &[u8],
        qual: Option<&Vec<u8>>,
        refs: &[RefSeq],
    ) -> io::Result<()> {
        match self {
            Sink::Sam { w, eqx } => sam::write_read(w, qname, aln, seq, qual, refs, *eqx),
            Sink::Bam(b) => b.write_read(qname, aln, seq, qual, refs),
        }
    }
    fn finish(self) -> io::Result<()> {
        match self {
            Sink::Sam { mut w, .. } => w.flush(),
            Sink::Bam(b) => {
                b.finish()?;
                Ok(())
            }
        }
    }
}

fn open_writer(out: Option<&str>) -> Result<Box<dyn Write>> {
    match out {
        None | Some("-") => Ok(Box::new(BufWriter::new(io::stdout()))),
        Some(p) => Ok(Box::new(BufWriter::new(
            File::create(p).with_context(|| format!("creating {p}"))?,
        ))),
    }
}

fn build_sink(out: Option<&str>, bam: bool, eqx: bool, refs: &[RefSeq], cl: &str) -> Result<Sink> {
    let w = open_writer(out)?;
    if bam {
        // Header text mirrors the SAM header.
        let mut htext = Vec::new();
        sam::write_header(&mut htext, refs, cl)?;
        let header = String::from_utf8(htext).expect("header is ascii");
        let bw = BamWriter::new(w, refs, &header, eqx)?;
        Ok(Sink::Bam(Box::new(bw)))
    } else {
        let mut w = w;
        sam::write_header(&mut w, refs, cl)?;
        Ok(Sink::Sam { w, eqx })
    }
}

/// Align one batch of sequences in parallel (order-preserving).
fn align_batch(
    exec: &RayonExecutor,
    index: &WaveIndex,
    ap: &AlignParams,
    seqs: &[Vec<u8>],
) -> Vec<ReadAlignment> {
    let idx: Vec<usize> = (0..seqs.len()).collect();
    exec.map(idx, |i| align_read(index, &seqs[i], ap))
}

/// Drive the per-read alignment loop over all `reads` files in bounded batches.
/// `on_read` receives each (qname, alignment, seq, qual) in input order.
fn run_alignment<F>(
    index: &WaveIndex,
    reads: &[String],
    ap: &AlignParams,
    mut on_read: F,
) -> Result<(u64, u64)>
where
    F: FnMut(&str, &ReadAlignment, &[u8], Option<&Vec<u8>>) -> Result<()>,
{
    let exec = RayonExecutor;
    let mut total = 0u64;
    let mut mapped = 0u64;

    for path in reads {
        let reader =
            FastxReader::from_path(path).with_context(|| format!("opening reads {path}"))?;
        let mut names: Vec<String> = Vec::with_capacity(BATCH);
        let mut seqs: Vec<Vec<u8>> = Vec::with_capacity(BATCH);
        let mut quals: Vec<Option<Vec<u8>>> = Vec::with_capacity(BATCH);

        for rec in reader {
            let rec = rec?;
            names.push(rec.name().to_string());
            seqs.push(rec.seq);
            quals.push(rec.qual);
            if seqs.len() >= BATCH {
                let results = align_batch(&exec, index, ap, &seqs);
                for i in 0..seqs.len() {
                    total += 1;
                    if results[i].mapped {
                        mapped += 1;
                    }
                    on_read(&names[i], &results[i], &seqs[i], quals[i].as_ref())?;
                }
                names.clear();
                seqs.clear();
                quals.clear();
            }
        }
        if !seqs.is_empty() {
            let results = align_batch(&exec, index, ap, &seqs);
            for i in 0..seqs.len() {
                total += 1;
                if results[i].mapped {
                    mapped += 1;
                }
                on_read(&names[i], &results[i], &seqs[i], quals[i].as_ref())?;
            }
        }
    }
    Ok((total, mapped))
}

// ---------------------------------------------------------------------------
// align
// ---------------------------------------------------------------------------

#[derive(Args)]
struct AlignArgs {
    #[command(flatten)]
    src: RefSource,
    /// One or more read files (FASTA/FASTQ, optionally gzipped).
    #[arg(required = true)]
    reads: Vec<String>,
    /// Output path (default stdout). With --bam a path is recommended.
    #[arg(short = 'o', long)]
    out: Option<String>,
    /// Write BAM instead of SAM.
    #[arg(long, default_value_t = false)]
    bam: bool,
    #[command(flatten)]
    tuning: Tuning,
}

fn cmd_align(a: AlignArgs) -> Result<()> {
    configure_threads(a.tuning.threads);
    let index = load_or_build_index(&a.src)?;
    let refs = ref_seqs(&index);
    let ap = a.tuning.align_params();
    let cl = format!("wave align (preset {})", preset_name(a.tuning.preset));

    let mut sink = build_sink(a.out.as_deref(), a.bam, a.tuning.eqx, &refs, &cl)?;
    let t = Instant::now();
    let (total, mapped) = run_alignment(&index, &a.reads, &ap, |q, aln, seq, qual| {
        sink.write_read(q, aln, seq, qual, &refs)?;
        Ok(())
    })?;
    sink.finish()?;
    let dt = t.elapsed();
    eprintln!(
        "aligned {total} reads ({mapped} mapped, {:.1}%) in {:.2}s",
        if total > 0 { 100.0 * mapped as f64 / total as f64 } else { 0.0 },
        dt.as_secs_f64()
    );
    Ok(())
}

fn preset_name(p: Preset) -> &'static str {
    match p {
        Preset::Short => "short",
        Preset::Long => "long",
    }
}

// ---------------------------------------------------------------------------
// count
// ---------------------------------------------------------------------------

#[derive(Args)]
struct CountArgs {
    #[command(flatten)]
    src: RefSource,
    /// One or more read files.
    #[arg(required = true)]
    reads: Vec<String>,
    /// Output TSV (default stdout).
    #[arg(short = 'o', long)]
    out: Option<String>,
    /// GFF3 annotation for feature-level counting.
    #[arg(long)]
    gff: Option<String>,
    /// BED annotation for feature-level counting.
    #[arg(long)]
    bed: Option<String>,
    #[command(flatten)]
    tuning: Tuning,
}

fn cmd_count(a: CountArgs) -> Result<()> {
    configure_threads(a.tuning.threads);
    let index = load_or_build_index(&a.src)?;
    let refs = ref_seqs(&index);
    let ap = a.tuning.align_params();

    if a.gff.is_some() && a.bed.is_some() {
        bail!("provide only one of --gff or --bed");
    }
    let features = if let Some(g) = &a.gff {
        Some(counts::parse_gff3(g).with_context(|| format!("parsing GFF3 {g}"))?)
    } else if let Some(b) = &a.bed {
        Some(counts::parse_bed(b).with_context(|| format!("parsing BED {b}"))?)
    } else {
        None
    };

    let mut contig = ContigCounts::new();
    let mut feat = features.map(FeatureCounts::new);

    let t = Instant::now();
    let (total, mapped) = run_alignment(&index, &a.reads, &ap, |_q, aln, _seq, _qual| {
        contig.add(aln);
        if let Some(fc) = feat.as_mut() {
            fc.add(aln, &refs);
        }
        Ok(())
    })?;

    let mut w = open_writer(a.out.as_deref())?;
    match feat.as_ref() {
        Some(fc) => fc.write_tsv(&mut w)?,
        None => contig.write_tsv(&mut w, &refs)?,
    }
    w.flush()?;
    let dt = t.elapsed();
    eprintln!("counted {total} reads ({mapped} mapped) in {:.2}s", dt.as_secs_f64());
    Ok(())
}

// ---------------------------------------------------------------------------
// gpu (batch-Hamming self-test / benchmark)
// ---------------------------------------------------------------------------

#[derive(Args)]
struct GpuArgs {
    /// Number of reference hypervectors.
    #[arg(short = 'n', long, default_value_t = 100_000)]
    n: usize,
    /// Hypervector dimensionality (bits).
    #[arg(long, default_value_t = 1024)]
    dim: usize,
}

/// splitmix64 — tiny deterministic PRNG so the bench needs no `rand` dependency.
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn cmd_gpu(a: GpuArgs) -> Result<()> {
    let words = a.dim.div_ceil(64);
    let mut st = 0xC0FF_EE12_3456_789Du64;
    let query: Vec<u64> = (0..words).map(|_| splitmix64(&mut st)).collect();
    let refs: Vec<u64> = (0..a.n * words).map(|_| splitmix64(&mut st)).collect();

    eprintln!(
        "batch-Hamming self-test: n={}, dim={} ({} u64 words/row), backend={}",
        a.n,
        a.dim,
        words,
        wave_gpu::backend()
    );

    let t = Instant::now();
    let cpu = wave_gpu::batch_hamming_cpu(&query, &refs, words);
    let cpu_dt = t.elapsed();
    let checksum: u64 = cpu.iter().map(|&x| x as u64).sum();
    eprintln!(
        "CPU : {:.3}s  ({:.1} M rows/s)  checksum={}",
        cpu_dt.as_secs_f64(),
        a.n as f64 / cpu_dt.as_secs_f64() / 1e6,
        checksum
    );

    #[cfg(feature = "cuda")]
    {
        match wave_gpu::GpuHammer::new() {
            Ok(g) => {
                let t = Instant::now();
                match g.batch(&query, &refs, words) {
                    Ok(gpu) => {
                        let gpu_dt = t.elapsed();
                        let agree = gpu == cpu;
                        eprintln!(
                            "GPU : {:.3}s  ({:.1} M rows/s)  matches CPU: {}",
                            gpu_dt.as_secs_f64(),
                            a.n as f64 / gpu_dt.as_secs_f64() / 1e6,
                            agree
                        );
                        if !agree {
                            bail!("GPU/CPU mismatch");
                        }
                    }
                    Err(e) => eprintln!("GPU launch failed ({e}); CPU result stands"),
                }
            }
            Err(e) => eprintln!("no CUDA device ({e}); CPU result stands"),
        }
    }
    #[cfg(not(feature = "cuda"))]
    {
        eprintln!("(built without --features cuda; CPU only)");
    }
    Ok(())
}

// ---------------------------------------------------------------------------

fn banner() {
    eprintln!(
        r#"
 ██╗    ██╗ █████╗ ██╗   ██╗███████╗
 ██║    ██║██╔══██╗██║   ██║██╔════╝
 ██║ █╗ ██║███████║██║   ██║█████╗
 ██║███╗██║██╔══██║╚██╗ ██╔╝██╔══╝
 ╚███╔███╔╝██║  ██║ ╚████╔╝ ███████╗
  ╚══╝╚══╝ ╚═╝  ╚═╝  ╚═══╝  ╚══════╝   🌊
  HDC-anchored wavefront aligner · pure Rust · RAW Lab
"#
    );
}

fn main() {
    banner();
    let cli = Cli::parse();
    let r = match cli.cmd {
        Cmd::Index(a) => cmd_index(a),
        Cmd::Align(a) => cmd_align(a),
        Cmd::Count(a) => cmd_count(a),
        Cmd::Gpu(a) => cmd_gpu(a),
    };
    if let Err(e) = r {
        eprintln!("error: {e:#}");
        std::process::exit(1);
    }
}
