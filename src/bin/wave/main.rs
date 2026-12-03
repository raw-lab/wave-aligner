//! `wave` — command-line interface for the Wave v2 read mapper.
//!
//! Subcommands:
//! - `index` : build a compact `.wav2` minimizer index (one index serves every preset).
//! - `align` : map reads (FASTA/FASTQ, gz) → SAM/BAM with primary/supplementary/SA.
//! - `count` : per-contig or per-feature (GFF3/BED) read counts from primary hits.
//! - `gpu`   : batch-Hamming self-test of the retained HDC kernel (CPU).
//!
//! Parallelism: rayon threads within a node (`-t`). Across nodes, read batches
//! are distributed with HydraMPP (`--hydra`, `--hydra-host`, `--hydra-client
//! HOST`, `--hydra-slurm NODELIST`; see `hydra.rs`).

#![forbid(unsafe_code)]

use std::cell::RefCell;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::sync::{mpsc, OnceLock};
use std::time::Instant;

use anyhow::{bail, Context, Result};
use clap::{Args, Parser, Subcommand};
use rayon::prelude::*;

use wave::align::{AlnHit, ReadAlignment};
use wave::dp::GapFill;
use wave::mapper::{Kind, MapOpts, Mapper, ReadMap, Scratch};
use wave::splice::JuncDb;
use wave::mmidx::{BuildOpts, MmIndex};
use wave::io::bam::BamWriter;
use wave::io::counts::{self, ContigCounts, FeatureCounts};
use wave::io::fastx::FastxReader;
use wave::io::rec::{self, FmtOpts};
use wave::io::sam::RefSeq;

#[cfg(feature = "hydra")]
mod hydra;

#[derive(Parser)]
#[command(
    name = "wave",
    version,
    about = "Wave — minimizer-chained wavefront/DP read mapper (pure Rust) · RAW Lab",
    long_about = None
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Build a .wav2 index from a reference FASTA.
    Index(IndexArgs),
    /// Map reads to SAM/BAM.
    Align(AlignArgs),
    /// Count primary alignments per contig or per GFF3/BED feature.
    Count(CountArgs),
    /// Batch-Hamming self-test and micro-benchmark (retained HDC kernel, CPU).
    Gpu(GpuArgs),
}

// ---------------------------------------------------------------------------
// shared state: one index + one mapper per process (needed by HydraMPP tasks,
// which are plain functions dispatched by name on every node)
// ---------------------------------------------------------------------------

pub(crate) static INDEX: OnceLock<MmIndex> = OnceLock::new();
pub(crate) static MAPPER: OnceLock<Mapper<'static>> = OnceLock::new();

thread_local! {
    static SCRATCH: RefCell<Scratch> = RefCell::new(Scratch::default());
}

// ---------------------------------------------------------------------------
// index
// ---------------------------------------------------------------------------

#[derive(Args)]
struct IndexArgs {
    /// Reference FASTA (optionally gzipped).
    #[arg(short = 'r', long)]
    reference: String,
    /// Output index path (.wav2).
    #[arg(short = 'o', long)]
    out: String,
    /// k-mer length (≤ 15).
    #[arg(short = 'k', default_value_t = 15)]
    k: usize,
    /// Minimizer window (k-mers). Larger = smaller index, fewer seeds.
    #[arg(short = 'w', default_value_t = 10)]
    w: usize,
    /// Threads (0 = all cores).
    #[arg(short = 't', long, default_value_t = 0)]
    threads: usize,
    /// Max (hash,position) pairs sorted per build pass, in Mi (8 bytes each). The
    /// reference is sketched once; passes only replay a 1-byte-per-minimizer log,
    /// so more passes cost little time. A pass holds at least one of 16 hash bins.
    #[arg(long, default_value_t = DEFAULT_BUILD_MPAIRS)]
    build_mpairs: usize,
}

fn configure_threads(threads: usize) {
    if threads > 0 {
        let _ = rayon::ThreadPoolBuilder::new().num_threads(threads).build_global();
    }
}

/// Default `--build-mpairs`: one hash bin per pass for human-sized references.
const DEFAULT_BUILD_MPAIRS: usize = 32;

fn fasta_iter(path: &str) -> Result<impl Iterator<Item = (String, Vec<u8>)>> {
    let reader = FastxReader::from_path(path).with_context(|| format!("opening reference {path}"))?;
    Ok(reader.filter_map(|r| match r {
        Ok(rec) => Some((rec.name().to_string(), rec.seq)),
        Err(e) => {
            eprintln!("error reading reference: {e}");
            std::process::exit(1);
        }
    }))
}

fn build_index(path: &str, k: usize, w: usize, mpairs: usize) -> Result<MmIndex> {
    if k > wave::mmidx::MAX_K || k < 5 {
        bail!("k must be in 5..={}", wave::mmidx::MAX_K);
    }
    if w == 0 || w > 255 {
        bail!("w must be in 1..=255");
    }
    let opts = BuildOpts { k, w, max_pairs_per_pass: mpairs.max(1) << 20 };
    // FASTA streams straight into the packed reference; anything else (FASTQ
    // as a reference) goes through the generic record reader.
    let raw = wave::io::fastx::open_maybe_gz(std::path::Path::new(path)).with_context(|| format!("opening reference {path}"))?;
    let gz = {
        let mut m = [0u8; 2];
        let n = std::fs::File::open(path).and_then(|mut f| std::io::Read::read(&mut f, &mut m)).unwrap_or(0);
        n == 2 && m == [0x1f, 0x8b]
    };
    let hint = if gz { 0 } else { std::fs::metadata(path).map(|m| m.len()).unwrap_or(0) };
    let mut rd = std::io::BufReader::with_capacity(1 << 20, raw);
    let first = {
        use std::io::BufRead;
        loop {
            let buf = rd.fill_buf()?;
            if buf.is_empty() {
                break None;
            }
            match buf.iter().position(|c| !c.is_ascii_whitespace()) {
                Some(i) => break Some(buf[i]),
                None => {
                    let n = buf.len();
                    rd.consume(n);
                }
            }
        }
    };
    let idx = if first == Some(b'>') {
        MmIndex::build_fasta(rd, hint, opts).with_context(|| format!("reading reference {path}"))?
    } else {
        MmIndex::build(fasta_iter(path)?, opts)
    };
    if idx.contigs.is_empty() {
        bail!("no sequences found in {path}");
    }
    Ok(idx)
}

fn cmd_index(a: IndexArgs) -> Result<()> {
    configure_threads(a.threads);
    let t = Instant::now();
    let idx = build_index(&a.reference, a.k, a.w, a.build_mpairs)?;
    idx.save(&a.out).with_context(|| format!("writing {}", a.out))?;
    let total: u64 = idx.contigs.iter().map(|c| c.len).sum();
    eprintln!(
        "[wave] indexed {} contig(s), {} bp: {} minimizers ({} distinct), {:.1} MB resident, {:.2}s -> {}",
        idx.contigs.len(),
        total,
        idx.n_pos(),
        idx.n_keys(),
        idx.heap_bytes() as f64 / 1e6,
        t.elapsed().as_secs_f64(),
        a.out
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// shared mapping options
// ---------------------------------------------------------------------------

#[derive(Args, Clone)]
struct RefSource {
    /// Prebuilt index (.wav2).
    #[arg(short = 'x', long)]
    index: Option<String>,
    /// Reference FASTA (index built in memory).
    #[arg(short = 'r', long)]
    reference: Option<String>,
}

#[derive(Args, Clone)]
pub(crate) struct MapArgs {
    /// Preset: ont (raw nanopore), ont-hq (Q20+/polished nanopore), hifi (PacBio HiFi), sr (Illumina);
    /// splice:sr, splice (nanopore cDNA/direct RNA), splice:hq = the same with --splice.
    #[arg(short = 'p', long, default_value = "ont")]
    pub preset: String,
    /// Splice-aware mapping (RNA-seq, cDNA): introns in chaining, junctions placed
    /// on GT-AG/GC-AG/AT-AC motifs, N in the CIGAR, XS:A strand tag.
    #[arg(long, default_value_t = false)]
    pub splice: bool,
    /// Longest intron (splice mode).
    #[arg(long)]
    pub max_intron: Option<u32>,
    /// Splice mode in one pass: no junction-database rescue of read ends that
    /// overhang a junction by too little to seed (output keeps input order).
    #[arg(long, default_value_t = false)]
    pub single_pass: bool,
    /// Directory for the splice-mode spill file (default: system temp dir).
    #[arg(long)]
    pub tmp_dir: Option<String>,
    /// Threads (0 = all cores).
    #[arg(short = 't', long, default_value_t = 0)]
    threads: usize,
    /// Secondary alignments to report per read.
    #[arg(short = 'N', long, default_value_t = 0)]
    pub best_n: usize,
    /// Repetitive-minimizer fraction to ignore (overrides preset).
    #[arg(short = 'f', long)]
    pub occ_frac: Option<f64>,
    /// Minimum chaining score (overrides preset).
    #[arg(short = 'm', long)]
    pub min_chain_score: Option<i32>,
    /// Z-drop (overrides preset).
    #[arg(short = 'z', long)]
    pub zdrop: Option<i32>,
    /// Max predecessors examined per anchor in chaining (overrides preset).
    #[arg(long)]
    pub max_iter: Option<usize>,
    /// Kernel for between-anchor gaps: dp (banded gap-affine DP) or wfa
    /// (gap-affine wavefront alignment over the same band, DP fallback).
    #[arg(long, default_value = "dp", value_parser = ["dp", "wfa"])]
    pub gap_fill: String,
    /// WFA work budget per gap, percent of the DP's cell count (--gap-fill wfa).
    #[arg(long, default_value_t = wave::dp::WFA_BUDGET_PCT)]
    pub wfa_budget: u32,
    /// WFA work allowance per read, percent of the DP cells it replaces
    /// (--gap-fill wfa).
    #[arg(long, default_value_t = wave::dp::WFA_READ_PCT)]
    pub wfa_read: u32,
    /// Megabases per batch sent to a HydraMPP node (and per `count` batch).
    #[arg(long, default_value_t = 8)]
    batch_mb: usize,
    /// Megabases of reads in flight per mapping thread, from reading to writing
    /// (local `align`; bounds memory) [default: 1; 0.25 in splice mode, whose
    /// spill and rescue passes need the room more than the window does].
    #[arg(long)]
    inflight_mb: Option<f64>,
    /// k for an in-memory index built from -r.
    #[arg(short = 'k', default_value_t = 15)]
    k: usize,
    /// w for an in-memory index built from -r.
    #[arg(short = 'w', default_value_t = 10)]
    w: usize,
}

impl MapArgs {
    pub(crate) fn opts(&self) -> Result<MapOpts> {
        let mut o = MapOpts::preset_tuned(&self.preset)
            .with_context(|| format!("unknown preset '{}' (ont, ont-hq, hifi, sr, splice:sr, splice, splice:hq)", self.preset))?;
        if self.splice && !o.splice {
            o = o.spliced();
        }
        if let Some(v) = self.max_intron {
            o.sp.max_intron = v.max(o.sp.min_intron);
        }
        o.best_n = self.best_n;
        if let Some(f) = self.occ_frac {
            o.occ_frac = f;
        }
        if let Some(m) = self.min_chain_score {
            o.min_chain_score = m;
        }
        if let Some(z) = self.zdrop {
            o.zdrop = z;
        }
        if let Some(x) = self.max_iter {
            o.max_iter = x;
        }
        o.gap_fill = self.gap_fill();
        Ok(o)
    }

    pub(crate) fn gap_fill(&self) -> GapFill {
        if self.gap_fill == "wfa" {
            GapFill::Wfa { budget_pct: self.wfa_budget, read_pct: self.wfa_read }
        } else {
            GapFill::Dp
        }
    }
}

pub(crate) fn load_index(src: &RefSource, k: usize, w: usize) -> Result<()> {
    if INDEX.get().is_some() {
        return Ok(());
    }
    let t = Instant::now();
    let idx = match (&src.index, &src.reference) {
        (Some(x), _) => MmIndex::load(x).with_context(|| format!("loading index {x} (build it with `wave index`)"))?,
        (None, Some(r)) => build_index(r, k, w, DEFAULT_BUILD_MPAIRS)?,
        (None, None) => bail!("provide --index/-x or --reference/-r"),
    };
    eprintln!(
        "[wave] index ready: {} contig(s), {} minimizers, {:.1} MB, {:.2}s",
        idx.contigs.len(),
        idx.n_pos(),
        idx.heap_bytes() as f64 / 1e6,
        t.elapsed().as_secs_f64()
    );
    let _ = INDEX.set(idx);
    Ok(())
}

pub(crate) fn init_mapper(opts: MapOpts) -> &'static Mapper<'static> {
    MAPPER.get_or_init(|| Mapper::new(INDEX.get().expect("index loaded"), opts))
}

/// One batch of reads.
#[derive(Default)]
pub(crate) struct Batch {
    pub names: Vec<String>,
    pub seqs: Vec<Vec<u8>>,
    pub quals: Vec<Vec<u8>>, // empty = no qualities (FASTA)
}

impl Batch {
    fn len(&self) -> usize {
        self.seqs.len()
    }
}

/// Map a batch with rayon and render records; returns (bytes, mapped reads).
pub(crate) fn map_batch(m: &Mapper<'_>, b: &Batch, fmt: &FmtOpts, bam: bool) -> (Vec<u8>, u64) {
    const CH: usize = 16;
    let contigs = &m.idx.contigs;
    let parts: Vec<(Vec<u8>, u64)> = (0..b.len().div_ceil(CH))
        .into_par_iter()
        .map(|c| {
            let mut out = Vec::new();
            let mut mapped = 0u64;
            SCRATCH.with(|s| {
                let mut s = s.borrow_mut();
                for i in c * CH..((c + 1) * CH).min(b.len()) {
                    let rm = m.map(&b.seqs[i], &mut s);
                    if !rm.alns.is_empty() {
                        mapped += 1;
                    }
                    let q = if b.quals[i].is_empty() { None } else { Some(&b.quals[i][..]) };
                    if bam {
                        rec::bam_read(&mut out, b.names[i].as_bytes(), &b.seqs[i], q, &rm, contigs, fmt);
                    } else {
                        rec::sam_read(&mut out, b.names[i].as_bytes(), &b.seqs[i], q, &rm, contigs, fmt);
                    }
                }
            });
            (out, mapped)
        })
        .collect();
    let total: usize = parts.iter().map(|p| p.0.len()).sum();
    let mut out = Vec::with_capacity(total);
    let mut mapped = 0;
    for (p, n) in parts {
        out.extend_from_slice(&p);
        mapped += n;
    }
    (out, mapped)
}

/// Map a small chunk on the current thread and render its records.
fn map_chunk(m: &Mapper<'_>, b: &Batch, fmt: &FmtOpts, bam: bool) -> (Vec<u8>, u64) {
    let contigs = &m.idx.contigs;
    let mut out = Vec::new();
    let mut mapped = 0u64;
    SCRATCH.with(|s| {
        let mut s = s.borrow_mut();
        for i in 0..b.len() {
            let rm = m.map(&b.seqs[i], &mut s);
            if !rm.alns.is_empty() {
                mapped += 1;
            }
            let q = if b.quals[i].is_empty() { None } else { Some(&b.quals[i][..]) };
            if bam {
                rec::bam_read(&mut out, b.names[i].as_bytes(), &b.seqs[i], q, &rm, contigs, fmt);
            } else {
                rec::sam_read(&mut out, b.names[i].as_bytes(), &b.seqs[i], q, &rm, contigs, fmt);
            }
        }
    });
    (out, mapped)
}

/// One mapped chunk on its way to the writer: sequence number, rendered
/// records, reads, mapped reads, bases.
type Done = (u64, Vec<u8>, u64, u64, usize);

/// Map reads through a windowed pipeline. A reader thread cuts the input into
/// chunks of ≤ 64 kb (≤ 512 reads); each chunk is mapped on the rayon pool as soon
/// as it arrives; a writer thread puts rendered chunks back in input order. At
/// most `budget` bases (plus one chunk) are in flight between reading and
/// writing, so memory does not grow with the input or the batch, and no worker
/// waits for the slowest read of a batch. Returns (reads, mapped reads).
fn map_windowed(m: &'static Mapper<'static>, reads: Vec<String>, budget: usize, fmt: FmtOpts, bam: bool, sink: Sink) -> Result<(u64, u64)> {
    let (rx, reader) = spawn_reader(reads, 64 << 10, 512, 4);
    let (dtx, drx) = mpsc::channel::<Done>();
    let (ftx, frx) = mpsc::channel::<usize>();
    let writer = std::thread::spawn(move || -> io::Result<(u64, u64)> {
        let mut sink = sink;
        let mut waiting: std::collections::BTreeMap<u64, Done> = std::collections::BTreeMap::new();
        let (mut next, mut total, mut mapped) = (0u64, 0u64, 0u64);
        for d in drx {
            waiting.insert(d.0, d);
            while let Some((_, bytes, n, nm, bases)) = waiting.remove(&next) {
                sink.write(&bytes)?;
                total += n;
                mapped += nm;
                next += 1;
                // The dispatcher may already have stopped; nothing to tell it then.
                let _ = ftx.send(bases);
            }
        }
        sink.finish()?;
        Ok((total, mapped))
    });
    let fmt = std::sync::Arc::new(fmt);
    let (mut inflight, mut seq) = (0usize, 0u64);
    'dispatch: for b in rx {
        let bases = b.seqs.iter().map(|s| s.len()).sum::<usize>().max(1);
        while let Ok(f) = frx.try_recv() {
            inflight -= f;
        }
        while inflight > 0 && inflight + bases > budget {
            match frx.recv() {
                Ok(f) => inflight -= f,
                // The writer stopped (a write failed): its error is reported below.
                Err(_) => break 'dispatch,
            }
        }
        inflight += bases;
        let (dtx, fmt) = (dtx.clone(), fmt.clone());
        let id = seq;
        rayon::spawn(move || {
            let (bytes, nm) = map_chunk(m, &b, &fmt, bam);
            let _ = dtx.send((id, bytes, b.len() as u64, nm, bases));
        });
        seq += 1;
    }
    drop(dtx);
    let res = writer.join().map_err(|_| anyhow::anyhow!("writer thread panicked"))?;
    reader.join().map_err(|_| anyhow::anyhow!("reader thread panicked"))??;
    Ok(res?)
}

/// Splice-mode chunk: rendered records of the reads written now, spill
/// records of the reads that wait for the junction database, and the
/// junctions this chunk observed.
struct SpliceDone {
    id: u64,
    bytes: Vec<u8>,
    spill: Vec<u8>,
    juncs: Vec<u64>,
    n: u64,
    mapped: u64,
    spilled: u64,
    bases: usize,
}

/// Splice sites seen so far in the first pass (donor / acceptor position →
/// first chunk that observed it), filled by the writer in input order.
#[derive(Default)]
struct SeenSites {
    donors: std::sync::RwLock<wave::fxhash::FxHashMap<u32, u64>>,
    acceptors: std::sync::RwLock<wave::fxhash::FxHashMap<u32, u64>>,
    /// Chunks whose junctions are in the maps.
    done: std::sync::atomic::AtomicU64,
}

/// Chunks between a chunk and the newest junctions it may consult. Chunk `i`
/// sees exactly the junctions of chunks `< i − SEEN_LAG`, whatever the thread
/// timing, so the output stays independent of the thread count.
const SEEN_LAG: u64 = 64;
/// A read whose end lies at most this many bases past a known donor (or
/// before a known acceptor) is re-examined even when it aligns cleanly: its
/// last bases may match the intron by chance (exons often start with G, the
/// first base of GT).
const TIE_BACK: u64 = 3;

impl SeenSites {
    fn add(&self, juncs: &[u64], chunk: u64) {
        if juncs.is_empty() {
            return;
        }
        let mut d = self.donors.write().unwrap_or_else(|e| e.into_inner());
        for &j in juncs {
            d.entry((j >> 32) as u32).or_insert(chunk);
        }
        drop(d);
        let mut a = self.acceptors.write().unwrap_or_else(|e| e.into_inner());
        for &j in juncs {
            a.entry(j as u32).or_insert(chunk);
        }
    }
    /// Does an alignment end of `rm` sit just past a donor (or just before an
    /// acceptor) seen before chunk `v`?
    fn near(&self, m: &Mapper<'_>, rm: &ReadMap, v: u64) -> bool {
        let d = self.donors.read().unwrap_or_else(|e| e.into_inner());
        let a = self.acceptors.read().unwrap_or_else(|e| e.into_inner());
        rm.alns.iter().filter(|x| x.kind != Kind::Secondary).any(|x| {
            let rs = m.idx.contigs[x.contig].off + x.pos;
            let re = rs + x.rlen;
            (1..=TIE_BACK).any(|t| {
                re >= t && d.get(&((re - t) as u32)).is_some_and(|&c| c < v) || a.get(&((rs + t) as u32)).is_some_and(|&c| c < v)
            })
        })
    }
}

/// Map a chunk in splice mode (first pass).
#[allow(clippy::too_many_arguments)]
fn map_chunk_splice(m: &Mapper<'_>, b: &Batch, fmt: &FmtOpts, bam: bool, two_pass: bool, id: u64, bases: usize, seen: &SeenSites) -> SpliceDone {
    let contigs = &m.idx.contigs;
    let mut d = SpliceDone { id, bytes: Vec::new(), spill: Vec::new(), juncs: Vec::new(), n: b.len() as u64, mapped: 0, spilled: 0, bases };
    SCRATCH.with(|s| {
        let mut s = s.borrow_mut();
        for i in 0..b.len() {
            let rm = m.map(&b.seqs[i], &mut s);
            if !rm.alns.is_empty() {
                d.mapped += 1;
            }
            if two_pass {
                m.observe(&rm, &mut d.juncs);
                if m.rescue_candidate(&rm) || (id >= SEEN_LAG && seen.near(m, &rm, id - SEEN_LAG)) {
                    spill_put(&mut d.spill, b.names[i].as_bytes(), &b.seqs[i], &b.quals[i], &rm);
                    d.spilled += 1;
                    continue;
                }
            }
            let q = if b.quals[i].is_empty() { None } else { Some(&b.quals[i][..]) };
            if bam {
                rec::bam_read(&mut d.bytes, b.names[i].as_bytes(), &b.seqs[i], q, &rm, contigs, fmt);
            } else {
                rec::sam_read(&mut d.bytes, b.names[i].as_bytes(), &b.seqs[i], q, &rm, contigs, fmt);
            }
        }
    });
    d
}

fn put_bytes(out: &mut Vec<u8>, b: &[u8]) {
    out.extend_from_slice(&(b.len() as u32).to_le_bytes());
    out.extend_from_slice(b);
}

/// Spill record: total length, name, sequence, qualities, first-pass mapping.
fn spill_put(out: &mut Vec<u8>, name: &[u8], seq: &[u8], qual: &[u8], rm: &ReadMap) {
    let at = out.len();
    out.extend_from_slice(&[0u8; 4]);
    put_bytes(out, name);
    put_bytes(out, seq);
    put_bytes(out, qual);
    rm.encode(out);
    let len = (out.len() - at - 4) as u32;
    out[at..at + 4].copy_from_slice(&len.to_le_bytes());
}

/// One spill record: name, sequence, qualities, first-pass mapping.
type SpillRec<'a> = (&'a [u8], &'a [u8], &'a [u8], ReadMap);

/// Parse one spill record body.
fn spill_get(b: &[u8]) -> Option<SpillRec<'_>> {
    let mut p = 0usize;
    let take = |p: &mut usize| -> Option<&[u8]> {
        let n = u32::from_le_bytes(b.get(*p..*p + 4)?.try_into().ok()?) as usize;
        let v = b.get(*p + 4..*p + 4 + n)?;
        *p += 4 + n;
        Some(v)
    };
    let name = take(&mut p)?;
    let seq = take(&mut p)?;
    let qual = take(&mut p)?;
    let (rm, _) = ReadMap::decode(&b[p..])?;
    Some((name, seq, qual, rm))
}

/// Temp file removed when dropped (also on error paths).
struct TempFile(std::path::PathBuf);
impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// What the splice-mode writer hands back: reads, mapped, spilled, the sink,
/// the spill file and the junction tally.
type WriterOut = (u64, u64, u64, Sink, Option<BufWriter<File>>, wave::fxhash::FxHashMap<u64, u32>);

/// Splice-mode run summary.
#[derive(Default)]
pub(crate) struct SpliceStats {
    pub junctions: usize,
    pub rechecked: u64,
    pub rescued: u64,
}

/// Splice mode: two passes over one read stream. Pass 1 is the windowed
/// pipeline of [`map_windowed`]; a read whose alignment ends look like a
/// junction overhang too short to seed (`Mapper::rescue_candidate`) is spilled
/// to a temp file instead of written, and every confidently spliced primary
/// adds its junctions to a tally. Pass 2 builds the junction database from the
/// complete tally and re-examines the spilled reads against it
/// (`Mapper::rescue`), writing them after the others, in input order. The
/// result does not depend on the thread count. With `two_pass = false` this
/// is [`map_windowed`] in splice mode.
#[allow(clippy::too_many_arguments)]
fn map_windowed_splice(
    m: &'static Mapper<'static>,
    reads: Vec<String>,
    budget: usize,
    fmt: FmtOpts,
    bam: bool,
    sink: Sink,
    two_pass: bool,
    tmp_dir: Option<String>,
) -> Result<(u64, u64, SpliceStats)> {
    let tmp = if two_pass {
        let dir = tmp_dir.map(std::path::PathBuf::from).unwrap_or_else(std::env::temp_dir);
        let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0);
        Some(TempFile(dir.join(format!("wave-splice-{}-{}.spill", std::process::id(), nanos))))
    } else {
        None
    };
    let spill_file = match &tmp {
        Some(t) => Some(BufWriter::with_capacity(256 << 10, File::create(&t.0).with_context(|| format!("creating spill file {}", t.0.display()))?)),
        None => None,
    };
    let (rx, reader) = spawn_reader(reads, 64 << 10, 512, 4);
    let (dtx, drx) = mpsc::channel::<SpliceDone>();
    let (ftx, frx) = mpsc::channel::<usize>();
    let seen = std::sync::Arc::new(SeenSites::default());
    let seen_w = seen.clone();
    let writer = std::thread::spawn(move || -> io::Result<WriterOut> {
        let (mut sink, mut spill) = (sink, spill_file);
        let mut tally: wave::fxhash::FxHashMap<u64, u32> = Default::default();
        let mut waiting: std::collections::BTreeMap<u64, SpliceDone> = std::collections::BTreeMap::new();
        let (mut next, mut total, mut mapped, mut spilled) = (0u64, 0u64, 0u64, 0u64);
        for d in drx {
            waiting.insert(d.id, d);
            while let Some(d) = waiting.remove(&next) {
                sink.write(&d.bytes)?;
                if let Some(f) = spill.as_mut() {
                    f.write_all(&d.spill)?;
                }
                for &j in &d.juncs {
                    *tally.entry(j).or_insert(0) += 1;
                }
                seen_w.add(&d.juncs, d.id);
                seen_w.done.store(d.id + 1, std::sync::atomic::Ordering::Release);
                total += d.n;
                mapped += d.mapped;
                spilled += d.spilled;
                next += 1;
                let _ = ftx.send(d.bases);
            }
        }
        if let Some(f) = spill.as_mut() {
            f.flush()?;
        }
        Ok((total, mapped, spilled, sink, spill, tally))
    });
    let fmt = std::sync::Arc::new(fmt);
    let (mut inflight, mut seq) = (0usize, 0u64);
    'dispatch: for b in rx {
        let bases = b.seqs.iter().map(|s| s.len()).sum::<usize>().max(1);
        while let Ok(f) = frx.try_recv() {
            inflight -= f;
        }
        while inflight > 0 && inflight + bases > budget {
            match frx.recv() {
                Ok(f) => inflight -= f,
                Err(_) => break 'dispatch,
            }
        }
        // chunk `seq` may consult the junctions of chunks < seq − SEEN_LAG only
        // once all of them are in
        while two_pass && seq >= SEEN_LAG && seen.done.load(std::sync::atomic::Ordering::Acquire) < seq - SEEN_LAG {
            match frx.recv() {
                Ok(f) => inflight -= f,
                Err(_) => break 'dispatch,
            }
        }
        inflight += bases;
        let (dtx, fmt, seen) = (dtx.clone(), fmt.clone(), seen.clone());
        let id = seq;
        rayon::spawn(move || {
            let _ = dtx.send(map_chunk_splice(m, &b, &fmt, bam, two_pass, id, bases, &seen));
        });
        seq += 1;
    }
    drop(dtx);
    let (total, mapped, spilled, mut sink, spill, tally) = writer.join().map_err(|_| anyhow::anyhow!("writer thread panicked"))??;
    reader.join().map_err(|_| anyhow::anyhow!("reader thread panicked"))??;
    let mut st = SpliceStats::default();
    if let (Some(t), Some(f)) = (&tmp, spill) {
        drop(f);
        // ---- pass 2: junction database, then the spilled reads
        let db = JuncDb::build(m.idx, tally, &m.opts.sp);
        st.junctions = db.len();
        st.rechecked = spilled;
        let mut rd = File::open(&t.0).with_context(|| format!("reading spill file {}", t.0.display()))?;
        let contigs = &m.idx.contigs;
        // Records are read a block at a time into one reused buffer (no
        // per-record allocations), rescued and rendered in parallel, and
        // written in order; memory stays at a few hundred kB.
        const BLOCK: usize = 512 << 10;
        let mut buf: Vec<u8> = Vec::with_capacity(2 * BLOCK);
        let mut recs: Vec<(usize, usize)> = Vec::new();
        let mut eof = false;
        loop {
            // top up the buffer, then cut it into whole records
            if !eof && buf.len() < BLOCK {
                let at = buf.len();
                buf.resize(at + BLOCK, 0);
                let mut got = 0usize;
                while got < BLOCK {
                    let n = std::io::Read::read(&mut rd, &mut buf[at + got..])?;
                    if n == 0 {
                        eof = true;
                        break;
                    }
                    got += n;
                }
                buf.truncate(at + got);
            }
            recs.clear();
            let mut p = 0usize;
            while p + 4 <= buf.len() {
                let n = u32::from_le_bytes(buf[p..p + 4].try_into().unwrap()) as usize;
                if p + 4 + n > buf.len() {
                    break;
                }
                recs.push((p + 4, p + 4 + n));
                p += 4 + n;
            }
            if recs.is_empty() {
                if eof {
                    if p < buf.len() {
                        bail!("truncated spill file {}", t.0.display());
                    }
                    break;
                }
                // a record longer than the block: read more
                let need = 4 + u32::from_le_bytes(buf[..4].try_into().unwrap()) as usize;
                let at = buf.len();
                buf.resize(need, 0);
                std::io::Read::read_exact(&mut rd, &mut buf[at..])?;
                continue;
            }
            const CH: usize = 16;
            let parts: Vec<Result<(Vec<u8>, u64)>> = recs
                .par_chunks(CH)
                .map(|ch| {
                    let mut out = Vec::new();
                    let mut rescued = 0u64;
                    SCRATCH.with(|s| -> Result<()> {
                        let mut s = s.borrow_mut();
                        for &(a, b) in ch {
                            let (name, seq, qual, mut rm) = spill_get(&buf[a..b]).context("corrupt spill record")?;
                            if m.rescue(seq, &mut rm, &db, &mut s) {
                                rescued += 1;
                            }
                            let q = if qual.is_empty() { None } else { Some(qual) };
                            if bam {
                                rec::bam_read(&mut out, name, seq, q, &rm, contigs, &fmt);
                            } else {
                                rec::sam_read(&mut out, name, seq, q, &rm, contigs, &fmt);
                            }
                        }
                        Ok(())
                    })?;
                    Ok((out, rescued))
                })
                .collect();
            for part in parts {
                let (out, n) = part?;
                sink.write(&out)?;
                st.rescued += n;
            }
            buf.drain(..p);
        }
    }
    sink.finish()?;
    Ok((total, mapped, st))
}

/// Spawn a reader thread producing batches of ≈`batch_bases` bases (at most
/// `max_reads` reads); `depth` finished batches may wait in the channel.
pub(crate) fn spawn_reader(
    reads: Vec<String>,
    batch_bases: usize,
    max_reads: usize,
    depth: usize,
) -> (mpsc::Receiver<Batch>, std::thread::JoinHandle<Result<()>>) {
    let (tx, rx) = mpsc::sync_channel::<Batch>(depth);
    let h = std::thread::spawn(move || -> Result<()> {
        let mut b = Batch::default();
        let mut bases = 0usize;
        for path in &reads {
            let rd = FastxReader::from_path(path).with_context(|| format!("opening reads {path}"))?;
            for rec in rd {
                let rec = rec.with_context(|| format!("reading {path}"))?;
                let mut seq = rec.seq;
                seq.make_ascii_uppercase();
                bases += seq.len();
                b.names.push(rec.id.split_whitespace().next().unwrap_or("").to_string());
                b.seqs.push(seq);
                b.quals.push(rec.qual.unwrap_or_default());
                if bases >= batch_bases || b.len() >= max_reads {
                    if tx.send(std::mem::take(&mut b)).is_err() {
                        return Ok(());
                    }
                    bases = 0;
                }
            }
        }
        if b.len() > 0 {
            let _ = tx.send(b);
        }
        Ok(())
    });
    (rx, h)
}

// ---------------------------------------------------------------------------
// align
// ---------------------------------------------------------------------------

#[derive(Args, Clone)]
pub(crate) struct AlignArgs {
    #[command(flatten)]
    src: RefSource,
    /// Read files (FASTA/FASTQ, optionally gzipped).
    reads: Vec<String>,
    /// Output path (default stdout).
    #[arg(short = 'o', long)]
    out: Option<String>,
    /// Write BAM instead of SAM.
    #[arg(long, default_value_t = false)]
    pub bam: bool,
    /// Emit =/X CIGAR operators instead of M.
    #[arg(long, default_value_t = false)]
    pub eqx: bool,
    /// Read-group header line (e.g. '@RG\tID:run1\tSM:s1'); its ID is attached to every record.
    #[arg(short = 'R', long)]
    pub rg: Option<String>,
    /// Run batches through HydraMPP on this machine (multi-node with --hydra-host /
    /// --hydra-client HOST / --hydra-slurm NODELIST, which imply HydraMPP mode).
    #[arg(long, default_value_t = false)]
    hydra: bool,
    #[command(flatten)]
    pub map: MapArgs,
}

pub(crate) fn fmt_opts(a: &AlignArgs) -> Result<(FmtOpts, Option<String>)> {
    let (rg_id, rg_line) = match &a.rg {
        None => (None, None),
        Some(line) => {
            let line = line.replace("\\t", "\t");
            if !line.starts_with("@RG") {
                bail!("--rg must start with @RG");
            }
            let id = line
                .split('\t')
                .find_map(|f| f.strip_prefix("ID:"))
                .context("--rg needs an ID: field")?
                .to_string();
            (Some(id), Some(line))
        }
    };
    Ok((FmtOpts { eqx: a.eqx, rg: rg_id }, rg_line))
}

/// Output sink fed by the writer thread.
pub(crate) enum Sink {
    Sam(Box<dyn Write + Send>),
    Bam(Box<BamWriter<Box<dyn Write + Send>>>),
}

impl Sink {
    pub(crate) fn open(out: Option<&str>, bam: bool, header: &str, contigs: &[wave::mmidx::Contig]) -> Result<Sink> {
        let w: Box<dyn Write + Send> = match out {
            None | Some("-") => Box::new(BufWriter::with_capacity(1 << 20, io::stdout())),
            Some(p) => Box::new(BufWriter::with_capacity(1 << 20, File::create(p).with_context(|| format!("creating {p}"))?)),
        };
        if bam {
            let refs: Vec<RefSeq> = contigs.iter().map(|c| RefSeq { name: c.name.clone(), len: c.len as usize }).collect();
            Ok(Sink::Bam(Box::new(BamWriter::new(w, &refs, header, false)?)))
        } else {
            let mut w = w;
            w.write_all(header.as_bytes())?;
            Ok(Sink::Sam(w))
        }
    }
    pub(crate) fn write(&mut self, bytes: &[u8]) -> io::Result<()> {
        match self {
            Sink::Sam(w) => w.write_all(bytes),
            Sink::Bam(b) => b.write_raw(bytes),
        }
    }
    pub(crate) fn finish(self) -> io::Result<()> {
        match self {
            Sink::Sam(mut w) => w.flush(),
            Sink::Bam(b) => {
                let mut w = b.finish()?;
                w.flush()
            }
        }
    }
}

fn command_line() -> String {
    std::env::args().collect::<Vec<_>>().join(" ")
}

fn cmd_align(a: AlignArgs) -> Result<()> {
    if a.reads.is_empty() {
        bail!("no read files given");
    }
    configure_threads(a.map.threads);
    let opts = a.map.opts()?;
    load_index(&a.src, a.map.k, a.map.w)?;
    let m = init_mapper(opts);
    let (fmt, rg_line) = fmt_opts(&a)?;
    let header = rec::sam_header(&m.idx.contigs, &command_line(), rg_line.as_deref());
    let sink = Sink::open(a.out.as_deref(), a.bam, &header, &m.idx.contigs)?;
    let t = Instant::now();
    let per_thread = match a.map.inflight_mb {
        Some(v) if v.is_finite() && v > 0.0 => v,
        Some(v) => bail!("--inflight-mb must be positive (got {v})"),
        None if m.opts.splice => 0.25,
        None => 1.0,
    };
    let budget = ((per_thread * (1u64 << 20) as f64) as usize).max(64 << 10) * rayon::current_num_threads().max(1);
    let (total, mapped) = if m.opts.splice {
        let (total, mapped, st) = map_windowed_splice(m, a.reads.clone(), budget, fmt, a.bam, sink, !a.map.single_pass, a.map.tmp_dir.clone())?;
        if !a.map.single_pass {
            eprintln!(
                "[wave] splice: {} junctions in the database; {} read(s) re-examined, {} rescued across a junction",
                st.junctions, st.rechecked, st.rescued
            );
        }
        (total, mapped)
    } else {
        map_windowed(m, a.reads.clone(), budget, fmt, a.bam, sink)?
    };
    if std::env::var_os("WAVE_PROF").is_some() {
        for (i, n) in wave::mapper::PROF_NAMES.iter().enumerate() {
            let v = wave::mapper::PROF[i].load(std::sync::atomic::Ordering::Relaxed);
            eprintln!("[prof] {:<12} {:8.3}s (thread-summed)", n, v as f64 / 1e9);
        }
        eprintln!(
            "[prof] anchors {}  chain-iterations {}",
            wave::mapper::NANCH.load(std::sync::atomic::Ordering::Relaxed),
            wave::mapper::NITER.load(std::sync::atomic::Ordering::Relaxed)
        );
        for (i, lab) in ["<32", "32-127", "128-511", "512-2047", ">=2048"].iter().enumerate() {
            let n = wave::mapper::GAPN[i].load(std::sync::atomic::Ordering::Relaxed);
            let c = wave::mapper::GAPH[i].load(std::sync::atomic::Ordering::Relaxed);
            eprintln!("[gap] {:>9}  dp-calls {:>9}  cells {:>12}", lab, n, c);
        }
        let w = |i: usize| wave::mapper::WFAC[i].load(std::sync::atomic::Ordering::Relaxed);
        eprintln!("[wfa] gaps aligned {}  declined to DP {}  work units {}", w(0), w(1), w(2));
    }
    eprintln!(
        "[wave] {} reads, {} mapped ({:.2}%), preset {}, repeat occ>{} masked, {:.2}s",
        total,
        mapped,
        100.0 * mapped as f64 / total.max(1) as f64,
        a.map.preset,
        m.max_occ(),
        t.elapsed().as_secs_f64()
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// count
// ---------------------------------------------------------------------------

#[derive(Args)]
struct CountArgs {
    #[command(flatten)]
    src: RefSource,
    /// Read files.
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
    map: MapArgs,
}

/// Adapt a v2 mapping to the legacy record the counters consume.
fn legacy(rm: &ReadMap) -> ReadAlignment {
    match rm.alns.iter().find(|a| a.kind == Kind::Primary) {
        None => ReadAlignment::default(),
        Some(p) => {
            let mut cig = Vec::new();
            if p.qs > 0 {
                cig.push(wave::cigar::CigarOp::new(b'S', p.qs as u32));
            }
            cig.extend_from_slice(&p.cigar);
            if p.qe < rm.qlen {
                cig.push(wave::cigar::CigarOp::new(b'S', (rm.qlen - p.qe) as u32));
            }
            ReadAlignment {
                mapped: true,
                primary: Some(AlnHit {
                    contig: p.contig,
                    pos: p.pos as usize,
                    strand_rc: p.rev,
                    mapq: p.mapq,
                    cigar: cig,
                    nm: p.nm,
                    score: p.score,
                    cost: 0,
                    secondary: false,
                }),
                secondaries: Vec::new(),
            }
        }
    }
}

fn cmd_count(a: CountArgs) -> Result<()> {
    configure_threads(a.map.threads);
    let opts = a.map.opts()?;
    load_index(&a.src, a.map.k, a.map.w)?;
    let m = init_mapper(opts);
    let refs: Vec<RefSeq> = m.idx.contigs.iter().map(|c| RefSeq { name: c.name.clone(), len: c.len as usize }).collect();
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
    let (rx, reader) = spawn_reader(a.reads.clone(), a.map.batch_mb.max(1) << 20, 200_000, 2);
    let mut total = 0u64;
    for b in rx {
        let res: Vec<ReadAlignment> = b
            .seqs
            .par_iter()
            .map(|s| SCRATCH.with(|sc| legacy(&m.map(s, &mut sc.borrow_mut()))))
            .collect();
        for r in &res {
            contig.add(r);
            if let Some(fc) = feat.as_mut() {
                fc.add(r, &refs);
            }
        }
        total += b.len() as u64;
    }
    reader.join().map_err(|_| anyhow::anyhow!("reader thread panicked"))??;
    let mut w: Box<dyn Write> = match a.out.as_deref() {
        None | Some("-") => Box::new(BufWriter::new(io::stdout())),
        Some(p) => Box::new(BufWriter::new(File::create(p)?)),
    };
    match feat.as_ref() {
        Some(fc) => fc.write_tsv(&mut w)?,
        None => contig.write_tsv(&mut w, &refs)?,
    }
    w.flush()?;
    eprintln!("[wave] counted {total} reads in {:.2}s", t.elapsed().as_secs_f64());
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
        wave::gpu::backend()
    );

    let t = Instant::now();
    let cpu = wave::gpu::batch_hamming_cpu(&query, &refs, words);
    let cpu_dt = t.elapsed();
    let checksum: u64 = cpu.iter().map(|&x| x as u64).sum();
    eprintln!(
        "CPU : {:.3}s  ({:.1} M rows/s)  checksum={}",
        cpu_dt.as_secs_f64(),
        a.n as f64 / cpu_dt.as_secs_f64() / 1e6,
        checksum
    );

    Ok(())
}


fn banner() {
    eprintln!(
        r#"
 ██╗    ██╗ █████╗ ██╗   ██╗███████╗
 ██║    ██║██╔══██╗██║   ██║██╔════╝
 ██║ █╗ ██║███████║██║   ██║█████╗
 ██║███╗██║██╔══██║╚██╗ ██╔╝██╔══╝
 ╚███╔███╔╝██║  ██║ ╚████╔╝ ███████╗
  ╚══╝╚══╝ ╚═╝  ╚═╝  ╚═══╝  ╚══════╝   🌊  v{}
  minimizer-chained read mapper · pure Rust · RAW Lab
"#,
        env!("CARGO_PKG_VERSION")
    );
}

fn main() {
    let raw: Vec<String> = std::env::args().collect();
    let quiet = raw.iter().any(|a| a == "--quiet" || a == "-q");
    let raw: Vec<String> = raw.into_iter().filter(|a| a != "--quiet" && a != "-q").collect();
    if !quiet {
        banner();
    }
    // HydraMPP flags are stripped before clap sees the command line.
    #[cfg(feature = "hydra")]
    let (hcfg, args) = hydra::split_args(raw);
    #[cfg(not(feature = "hydra"))]
    let args = raw;
    let cli = Cli::parse_from(args);
    let r = match cli.cmd {
        Cmd::Index(a) => cmd_index(a),
        Cmd::Align(a) => {
            #[cfg(feature = "hydra")]
            {
                if a.hydra || hcfg.is_some() {
                    hydra::cmd_align_hydra(a, hcfg)
                } else {
                    cmd_align(a)
                }
            }
            #[cfg(not(feature = "hydra"))]
            {
                if a.hydra {
                    Err(anyhow::anyhow!("this build has no HydraMPP support (rebuild with --features hydra)"))
                } else {
                    cmd_align(a)
                }
            }
        }
        Cmd::Count(a) => cmd_count(a),
        Cmd::Gpu(a) => cmd_gpu(a),
    };
    if let Err(e) = r {
        eprintln!("error: {e:#}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synth(len: usize, seed: u64) -> Vec<u8> {
        let mut z = seed;
        (0..len)
            .map(|_| {
                z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(z >> 33) as usize & 3]
            })
            .collect()
    }

    fn revcomp(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&c| match c {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    /// The windowed pipeline writes exactly what mapping every read in one pass
    /// writes, in input order, however small the window (here a few chunks).
    #[test]
    fn windowed_pipeline_matches_single_pass_in_order() {
        let g = synth(300_000, 7);
        let idx: &'static MmIndex = Box::leak(Box::new(MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default())));
        let m: &'static Mapper<'static> = Box::leak(Box::new(Mapper::new(idx, MapOpts::preset("ont").unwrap())));
        let dir = std::env::temp_dir().join(format!("wave_window_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fq = dir.join("r.fq");
        let mut b = Batch::default();
        let mut text = Vec::new();
        for i in 0..1200usize {
            // short, long, reverse-strand and unmappable reads, interleaved
            let len = [150, 4000, 900, 12_000][i % 4];
            let st = (i * 7919) % (g.len() - len);
            let mut r = g[st..st + len].to_vec();
            if i % 3 == 0 {
                r = revcomp(&r);
            }
            if i % 10 == 9 {
                r = synth(len, 1000 + i as u64);
            }
            let name = format!("r{i}");
            text.extend_from_slice(format!("@{name}\n").as_bytes());
            text.extend_from_slice(&r);
            text.extend_from_slice(b"\n+\n");
            text.extend(std::iter::repeat(b'I').take(r.len()));
            text.push(b'\n');
            b.names.push(name);
            b.quals.push(vec![b'I'; r.len()]);
            b.seqs.push(r);
        }
        std::fs::write(&fq, &text).unwrap();
        let fmt = FmtOpts::default();
        let header = rec::sam_header(&idx.contigs, "test", None);
        let (want, want_mapped) = map_chunk(m, &b, &fmt, false);
        for budget in [20_000usize, 1 << 20, 64 << 20] {
            let out = dir.join(format!("o{budget}.sam"));
            let sink = Sink::open(Some(out.to_str().unwrap()), false, &header, &idx.contigs).unwrap();
            let (n, mapped) = map_windowed(m, vec![fq.to_str().unwrap().to_string()], budget, fmt.clone(), false, sink).unwrap();
            let got = std::fs::read(&out).unwrap();
            assert_eq!((n, mapped), (1200, want_mapped), "budget {budget}");
            assert!(got[..header.len()] == *header.as_bytes(), "budget {budget}: header");
            assert!(got[header.len()..] == want[..], "budget {budget}: records differ from a single pass");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
