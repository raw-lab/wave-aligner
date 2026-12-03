<!-- markdownlint-disable MD033 MD041 -->
<pre>
 ██╗    ██╗ █████╗ ██╗   ██╗███████╗
 ██║    ██║██╔══██╗██║   ██║██╔════╝
 ██║ █╗ ██║███████║██║   ██║█████╗
 ██║███╗██║██╔══██║╚██╗ ██╔╝██╔══╝
 ╚███╔███╔╝██║  ██║ ╚████╔╝ ███████╗
  ╚══╝╚══╝ ╚═╝  ╚═╝  ╚═══╝  ╚══════╝   🌊  v2.3
</pre>

# Wave — a minimizer-chained read mapper in pure Rust

![version](https://img.shields.io/badge/version-2.3.0-informational)
![crates.io](https://img.shields.io/badge/crates.io-wave--aligner-orange)
![license](https://img.shields.io/badge/license-CC--BY--NC--4.0-blue)
![rust](https://img.shields.io/badge/rust-1.75%2B-orange)
![tests](https://img.shields.io/badge/tests-90%20passing-brightgreen)
![pure rust](https://img.shields.io/badge/100%25-Rust-000000)
![unsafe](https://img.shields.io/badge/unsafe-forbidden-success)
![HydraMPP](https://img.shields.io/badge/multi--node-HydraMPP-purple)
![reads](https://img.shields.io/badge/reads-ONT%20%7C%20HiFi%20%7C%20Illumina-success)
![RNA](https://img.shields.io/badge/RNA-splice--aware%20short%20%2B%20long-teal)

**Wave** maps Oxford Nanopore (raw and polished), PacBio HiFi and Illumina reads to
a reference and writes SAM/BAM with primary, supplementary (`SA`) and optional
secondary records. With `--splice` it aligns RNA-seq and cDNA reads, short or long,
across introns. One compact index serves every read type and both modes. Within a node
it parallelises with rayon; across nodes it distributes read batches with
**HydraMPP** (RAW Lab), from a laptop to a SLURM allocation, with the same binary.
It is one crate on crates.io, **`wave-aligner`**: the `wave` command and the `wave`
library.

## What changed in 2.0 — and why

Wave 1.x was built around short reads: every candidate locus got a whole-read
gap-affine wavefront alignment *before* any colinearity check, and repetitive
minimizers were never masked. On real nanopore data against a human reference this
collapsed: reads with no true locus spent minutes aligning repeat hits, and a
failed banded alignment retried unbanded with memory quadratic in read length.
Against GRCh38 chr21 alone, v1.2.0 is **OOM-killed (~6 GB)** on simulated ONT, on
HiFi and on the real DG3e6 reads; on GRCh38 chr1/21/22/MT it managed ~3 reads/s.

2.0 replaces the mapping core:

| | 1.x | 2.0 |
|---|---|---|
| seeds | all minimizer hits | repeat-masked (`-f` quantile) + per-read anchor budget |
| locus selection | diagonal clustering | colinear DP chaining (minimap2-style gap cost, skip heuristic, exact-continuation exit) |
| base alignment | whole read per candidate | only **between anchors** (ungapped / single-indel fast paths, banded Gotoh) and z-drop **end extension** |
| long anchor-free gaps | — | **local 11-mer re-anchoring**; unrelated stretches split instead of aligned |
| split reads | none (recovered downstream) | native supplementary records with `SA`, hard-clipped `SEQ` |
| MAPQ | score ratio | chain + DP: close paralogs are **base-aligned as competitors**, MAPQ from differential-site evidence |
| index | 64-bit hashes + `u32` offsets | **WAV2**: invertible 2k-bit hash, residual keys under a cache-line directory, 24-key count blocks, `u32` positions + packed strand, 2-bit reference |
| index build | one in-memory pass | reference sketched **once** (block sliding-minimum kernel); 16 hash bins replayed from a 1-byte-per-minimizer log; stable radix sort |
| scale-out | rayon | rayon + **HydraMPP** (local / host / client / SLURM) |

## What changed in 2.1

* **No `unsafe` code.** 2.0.0 had `unsafe` in the runtime-dispatched AVX2 sketch
  kernel, an `mmap`-backed build buffer and a raw-pointer radix scatter (all new in
  2.0), plus the AVX2 Hamming kernel and the CUDA kernel launch carried over from 1.x.
  All are gone: the sketch kernel is portable array code the compiler vectorises, the
  radix sort scatters through disjoint safe sub-slices, build buffers are plain `Vec`s,
  and the CUDA backend — never tested on hardware and not on the mapping path — was
  removed (`wave gpu` remains as a CPU self-test). Every crate root carries
  `#![forbid(unsafe_code)]`. Indexes are byte-identical to 2.0.0.
* **Integer overflow in the banded DP.** The first in-band column `i + dlo` was cast to
  `usize` before the band offset was added; where the band reaches left of column 0 the
  cast wrapped. Release builds wrapped back to the right index (identical records),
  debug builds panicked on every data set. The column is now formed in signed
  arithmetic. All tests and all benchmark data sets, the 3.12 Gb reference included,
  run under overflow checks with output identical to the release build
  (`cargo build --profile checked`: release speed with debug arithmetic checks).
* **MAPQ for long reads.** One differential site against the best paralog is still
  never a confident placement, but two now can be (the systematic-error allowance is ½
  site instead of 1), and on noisy reads (≥ 5 % divergence) each net differential site
  is worth at least 6 phred instead of nothing: an error has to reproduce the
  paralog's allele, which even a systematic nanopore error does at most ~1 time in 4.
  Placements and alignments are unchanged; only MAPQ (and the MAPQ inside `SA` tags)
  rises, on reads ≥ 2 sites ahead of their paralog. Still no wrong placement at
  MAPQ ≥ 20 on any simulated set.
* **Short reads in masked repeats take the exact copy.** When most of a read's
  minimizers are masked as repetitive, every copy of the repeat chains on the same
  few seeds (tied chain scores over 20–35 bp). Competing chains were base-aligned only
  when the best chain covered ≥ 30 % of the read, so a tie was settled by chain order
  — 21 of 100,000 simulated Illumina reads had a better-scoring alignment than their
  primary (e.g. 150M, NM 0 at the true copy vs 103M47S, NM 4). Short reads now always
  align their tied competitors (≤ 5, as before); long reads are unchanged (their
  output is byte-identical). Regression test:
  `short_read_in_masked_repeat_takes_exact_copy`.
* **Mapping memory no longer grows with batches.** Reads used to move through
  8-megabase batches, up to four of them in flight plus a concatenated copy of each
  batch's SAM. A windowed pipeline now maps 64 kb chunks as they arrive and writes them
  back in order, with at most `--inflight-mb` (default 1) megabases per thread between
  reading and writing. From a prebuilt chr21 index, peak memory fell from 146–184 MB to
  73–86 MB on the six read sets, output byte-identical, wall times within run-to-run
  noise. Test: `windowed_pipeline_matches_single_pass_in_order`.
* **The best alignment is always the primary.** With secondaries requested (`-N`), a
  read that fits more copies than are aligned as competitors (many isoforms of a gene)
  could have a secondary that outscored its primary (909 of 1,000,000 RNA-seq reads
  against the chr21 transcriptome). The best-scoring alignment now becomes the primary,
  at MAPQ 0. Test: `best_secondary_is_promoted_to_primary`. Without `-N` nothing changes.
* **Reads whose every seed is repetitive are seeded anyway.** When all of a read's
  minimizers exceed the repeat cap, Wave now seeds it with its least repetitive ones,
  within the per-read anchor budget, at MAPQ near 0 (the read still counts as repeat).
  This maps 0.09 % more transcriptome reads (Alu-rich lncRNA exons); on the DNA sets
  it adds 3 Illumina and 5 real ONT reads and changes no other score.
* **Cost of portability.** Without the runtime AVX2 path the reference sketch is
  ~25 % slower. On the 3.12 Gb set, building the index in memory and mapping 10,000
  reads went from 42.1 s (2.0.0) to 44.1 s (2.1) on 2 threads.

## What changed in 2.2

* **WFA gap filling, opt-in (`--gap-fill wfa`).** Between two anchors, a gap that the
  ungapped and single-indel fast paths cannot close used to go to the banded gap-affine
  DP. It can now go to a gap-affine **wavefront alignment** (WFA, Marco-Sola *et al.*
  2021) confined to the *same* diagonal band, so both kernels return the same optimum
  (`src/wfa_gap.rs`). Wave's match bonus is folded into WFA's penalties
  by the global transformation x = 2(a+b), o' = 2o, e' = 2e+a, score = (a·(n+m) − P)/2.
  Sequences are aligned reversed, so greedy match extension places every gap leftmost,
  as the DP traceback does. WFA work grows with the number of differences rather than
  with gap length × band, so each gap gets a budget (`--wfa-budget`, default 200 % of
  the DP's cell count) and each read an allowance (`--wfa-read`: WFA work may reach
  100 % of the DP cells that WFA has actually replaced in that read, plus 1,024 units;
  once a read spends more, its remaining gaps go straight to the DP). Gaps over budget,
  and gaps holding an ambiguous base, go to the DP. The allowance resets per read, so
  output does not depend on the thread count.
* **The DP stays the default.** With `--gap-fill dp` (the default) 2.2.0 reproduces
  2.1.0 byte for byte (SAM minus `@PG`) on all eight benchmark read sets, DNA and
  RNA-seq. With `--gap-fill wfa` no placement, flag or MAPQ changes on any set; CIGARs
  differ only where equal-scoring alignments tie (2–1,839 records per set), and AS
  differs in 3 of 70,714 real-read records (by 2–9), because AS uses the two-piece
  long-gap cost while both kernels optimise the single affine cost. See *Wave 2.2: WFA
  against the banded DP* below for when WFA pays.
* **Tests.** `matches_banded_dp_fuzz` (WFA = banded DP score and a valid CIGAR on
  about 4,500 random gaps, three presets, 1–30 % of bases edited), `gaps_left_aligned`,
  `declines_cleanly`, and the mapper-level `wfa_gap_fill_matches_dp` (same placements,
  scores and MAPQs as the DP for every alignment, all four presets). The overflow-checked
  build reproduces the release WFA output on every set.
* **HydraMPP nodes now honour `--max-iter`** (it was applied only to local mapping) and
  the gap kernel options.

## What changed in 2.3

* **One crate.** The `wave-core`, `wave-io`, `wave-gpu` and `wave-cli` workspace is now
  a single package, **`wave-aligner`** on crates.io (the name `wave` was taken there):
  the library is still called `wave` (`use wave::mapper::Mapper;` — the old crates are
  its modules `wave::io`, `wave::gpu`, …) and the binary is still `wave`.
  `cargo install wave-aligner --locked` installs it. Features: `cli` (clap + anyhow,
  the binary) and `hydra` (HydraMPP), both on by default; a library user can turn
  them off. Same code, same release profile (thin LTO, one codegen unit, abort on
  panic): on all eight benchmark read sets the 2.3 binary reproduces 2.2.0 byte for
  byte (SAM minus `@PG`, both gap kernels; BAM records; the `.wav2` file) at the same
  speed (`bench/val1c/`).
* **Splice-aware mode** (`--splice`, or presets `splice:sr`, `splice`, `splice:hq`) for
  RNA-seq and for nanopore/PacBio cDNA and direct-RNA reads: introns in chaining,
  junctions placed on splice motifs, short exons found between seeds, read ends rescued
  across junctions learnt during the run, `N` in the CIGAR and an `XS:A` strand tag.
  See *Wave 2.3: splice-aware mapping* below. Against HISAT2 on 1 M simulated RNA-seq
  reads it is 1.87× faster, uses 8 % less memory and is more accurate on every measure
  (96.07 % vs 95.26 % of spliced reads with every junction exact); on 50,000 noisy
  cDNA long reads, which HISAT2 cannot map, it finds 93.4 % of the introns exactly
  (minimap2: 92.4 %, 10.8× slower).
* **Smaller resident index.** Occurrence positions are bit-packed in memory at the
  width the reference needs — 27 bits for chr21 instead of 32 — so a chr21 index takes
  4.4 MB (7 %) less RAM. The `.wav2` file is unchanged (positions are packed while
  loading and unpacked when saving); output and speed are unchanged.
* **`--inflight-mb` takes fractions** (default 1; 0.25 in splice mode, whose spill and
  rescue passes use the memory instead).

## 🧬 Pipeline

```mermaid
flowchart LR
    R[Read] --> S["(w,k) minimizers<br/>block sliding-minimum sketch"]
    S --> L["batched index lookup<br/>repeat mask · anchor budget"]
    L --> C["colinear DP chaining<br/>leaf backtrack"]
    C --> P{"primary set<br/>vs secondaries<br/>(query overlap)"}
    P --> A["anchor-guided alignment<br/>fast paths · banded Gotoh or WFA<br/>11-mer re-anchoring · z-drop"]
    P -.close paralogs.-> X["competitor alignment"]
    X --> Q
    A --> Q["MAPQ<br/>chain + DP evidence"]
    Q --> O[("SAM / BAM<br/>SA · NM · AS · de")]
    subgraph IDX[".wav2 index"]
      F[FASTA] --> K["stream + 2-bit pack<br/>sketch once → bin log"]
      K --> T["per-bin replay · radix sort<br/>dir · residual keys · counts · positions"]
    end
    T -.-> L
    subgraph H["HydraMPP (optional)"]
      B1["host streams batches"] --> N1["node: rayon map"]
      B1 --> N2["node: rayon map"]
    end
```

## 🛠️ Build

```bash
cargo install wave-aligner --locked   # from crates.io: installs the `wave` binary
# or, from a checkout:
cargo build --release                 # binary: target/release/wave (HydraMPP on by default)
cargo build --release --no-default-features --features cli   # without HydraMPP
cargo test --release                  # 90 tests; they also pass in a debug build (overflow checks on)
```

As a library (`Cargo.toml`: `wave-aligner = { version = "2.3", default-features = false }`
skips clap and HydraMPP):

```rust
use wave::mapper::{MapOpts, Mapper, Scratch};
use wave::mmidx::MmIndex;

let idx = MmIndex::load("chr21.wav2")?;
let m = Mapper::new(&idx, MapOpts::preset("splice:sr").unwrap());
let mut s = Scratch::default();
for a in m.map(b"ACGT…", &mut s).alns {
    println!("{} {} {:?}", a.pos, a.mapq, a.cigar); // cigar: =/X/I/D/N ops
}
```

Pure Rust: no htslib, no system zlib (miniz_oxide), no C aligner libraries, and **no
`unsafe` code** in Wave — the library and binary roots both carry
`#![forbid(unsafe_code)]`, so the compiler rejects any (HydraMPP forbids it too). The
crates Wave builds on — rayon/crossbeam (thread pool), flate2 with crc32fast and
simd-adler32 (gzip/BGZF checksums), serde/bincode, gethostname/libc — use `unsafe`
internally, as the Rust standard library does. Builds with Rust ≥ 1.75 (the declared MSRV; checked with clippy's
`incompatible_msrv` lint, and every locked dependency declares ≤ 1.75). Dependencies
beyond 1.x: `hydra-mpp` (RAW Lab; engine-only build — serde, bincode, gethostname).
Release binaries target baseline x86-64; `RUSTFLAGS="-C target-cpu=native"` lets the
compiler use newer vector instructions on the machine you build on.

## 🚀 Usage

```bash
# one index for every read type
wave index -r ref.fa -o ref.wav2 -t 16          # k=15, w=10 by default

# map
wave align -x ref.wav2 ont.fq.gz     -p ont    -t 16 > ont.sam
wave align -x ref.wav2 polished.fq   -p ont-hq -t 16 -o pol.bam --bam
wave align -x ref.wav2 hifi.fq.gz    -p hifi   -t 16 > hifi.sam
wave align -x ref.wav2 R1.fq R2.fq   -p sr     -t 16 > ill.sam     # reads mapped independently
wave align -r ref.fa reads.fq -p ont                               # index built in memory

# read group on every record, =/X CIGARs, 3 secondaries
wave align -x ref.wav2 reads.fq -R '@RG\tID:run1\tSM:s1' --eqx -N 3

# between-anchor gaps by wavefront alignment instead of the banded DP (same optimum)
wave align -x ref.wav2 hifi.fq.gz -p hifi --gap-fill wfa > hifi.sam

# RNA: spliced alignment, same index (no annotation needed)
wave align -x ref.wav2 rnaseq.fq.gz  -p splice:sr -t 16 > rna.sam     # Illumina RNA-seq
wave align -x ref.wav2 cdna_ont.fq   -p splice    -t 16 > cdna.sam    # nanopore cDNA / direct RNA
wave align -x ref.wav2 isoseq.fq     -p splice:hq -t 16 > iso.sam     # PacBio Iso-Seq, Q20+ ONT
wave align -x ref.wav2 rnaseq.fq -p sr --splice --max-intron 200000   # --splice works on any preset

# counts per contig or per GFF3/BED feature (primary alignments)
wave count -x ref.wav2 reads.fq --gff genes.gff3 > counts.tsv
```

| preset | reads | scoring (a,b,o,e; long gap) | z-drop | notes |
|---|---|---|---|---|
| `ont` | raw nanopore (R9/R10) | 2,4,4,2; 24,1 | 400 | default |
| `ont-hq` | Q20+ / polished nanopore | 1,4,6,2; 26,1 | 200 | |
| `hifi` | PacBio HiFi / CCS | 1,4,6,2; 26,1 | 200 | |
| `sr` | Illumina | 2,8,12,2; 32,1 | 100 | end bonus, no site allowance |
| `splice:sr` | Illumina RNA-seq | as `sr` | 100 | `sr` + `--splice` |
| `splice` | nanopore cDNA / direct RNA | as `ont` | 400 | `ont` + `--splice`, query sketched at index density |
| `splice:hq` | PacBio Iso-Seq, Q20+ nanopore cDNA | as `ont-hq` | 200 | `ont-hq` + `--splice` |

Overrides: `-f` repeat fraction, `-m` min chain score, `-z` z-drop, `--max-iter`,
`-N` secondaries, `--inflight-mb` (megabases of reads in flight per thread, default 1;
0.25 in splice mode), `--splice`, `--max-intron` (default 500,000), `--single-pass`
(splice mode without the junction-database pass), `--tmp-dir` (splice-mode spill file),
`--batch-mb` (HydraMPP batch size), `--gap-fill dp|wfa` (between-anchor gap kernel,
default `dp`) with `--wfa-budget` / `--wfa-read` (WFA work per gap / per read, percent
of the DP cells replaced; defaults 200 / 100). `WAVE_PROF=1` prints a per-stage profile
and the WFA counters (gaps aligned, gaps handed to the DP, work units).

**Memory while mapping.** A reader thread cuts the input into chunks of ≤ 64 kb; each
chunk is mapped on the thread pool as soon as it arrives and a writer thread puts the
rendered chunks back in input order. At most `--inflight-mb` × threads megabases are
between reading and writing at any time, so peak memory is the index plus a few
megabases per thread, whatever the input size, and no thread waits for the slowest read
of a batch. Output is byte-identical to mapping every read in one pass (tested at window
sizes down to a few chunks).

### Multi-node with HydraMPP

Read batches (≈`--batch-mb` Mb each) are the unit of distribution; every node maps its
batch with rayon over its own cores and the host writes results **in input order**.
Output is byte-identical to a single-process run.

```bash
# coordinator: maps locally and on every client that joins in its accept window
wave align -x /shared/ref.wav2 reads.fq -p ont -t 16 --hydra-host -o out.bam --bam
# workers (each loads the index named on its own command line)
wave align -x /shared/ref.wav2 -p ont -t 32 --hydra-client HOST_IP
# SLURM: the head node srun's the same binary as clients on the allocation
wave align -x /shared/ref.wav2 reads.fq -p ont --hydra-slurm "$SLURM_JOB_NODELIST" \
           --hydra-cpus "$SLURM_CPUS_ON_NODE" -o out.bam --bam
# local HydraMPP runtime (same output as plain `wave align`)
wave align -x ref.wav2 reads.fq --hydra
```

## 📤 Output conventions

SAM 1.6, query-grouped. Primary: soft clips, full `SEQ`/`QUAL`. Supplementary
(`0x800`): hard clips with `SEQ`/`QUAL` restricted to the aligned bases, so CIGAR
query length always equals `SEQ` length. Secondary (`0x100`): `SEQ`/`QUAL` = `*`.
Tags: `NM`, `AS`, `de` (gap-compressed divergence), `tp`, `SA` on every record of a
split read (listing exactly the other alignments), `RG` with `-R`. BAM is written by
a built-in BGZF encoder; CIGARs over 65,535 ops use the `CG:B,I` convention.

Splice mode adds `N` CIGAR operations (introns; not counted in `NM` or `de`), `XS:A:+`/
`XS:A:-` on spliced alignments whose motifs give the transcript strand, and junction
penalties in `AS` (0 for GT‥AG/CT‥AC). Reads re-examined against the junction database
(the second pass) are written after the others, in input order; the output stays
query-grouped and does not depend on the thread count. `--single-pass` keeps input
order (at the cost of the rescue).

## 🗂️ Index format and memory model (`.wav2`)

* **hash** — Thomas Wang's integer mix restricted to 2k bits: a bijection, so for
  k = 15 a key is 30 bits and distinct k-mers never collide;
* **directory** — top bits of the hash; the width minimises directory + residual
  bytes while keeping the average bucket within 16 residual bytes (one cache line);
* **residual keys** — u8/u16/u32, whichever the directory leaves;
* **count blocks** — 24 keys per 32-byte aligned record (u64 base offset + 24 u8
  counts, 255 = overflow table): any key's offset costs one cache line;
* **positions** — global coordinates with the strand bit packed in for references
  < 2³¹ bases (a separate bitvector above that); `u32` in the file, bit-packed in memory
  at the width the reference needs (27 bits for a 47 Mb chromosome, 32 for a genome);
* **reference** — 2-bit packed, non-ACGT runs kept as exception intervals.

At k = 15, w = 10 that is ≈ 6.3 bytes per minimizer occurrence plus 0.25 byte per
reference base (3.66 GB resident for a 3.1 Gb genome).

**Build.** FASTA streams straight into the 2-bit array (no per-contig text copy). The
reference is then sketched **once**, in parallel 4 Mb chunks, by a block kernel:
canonical k-mer hashes for a tile of 4,096 k-mers in one branch-free pass, window
minima from van Herk/Gil-Werman prefix/suffix minima over blocks of `w`, where a key
is `hash << 32 | index << 1 | strand`, so a plain integer minimum is the leftmost
minimal k-mer; the loops are plain array code the compiler vectorises.
Each minimizer is logged as one byte — its hash bin (16 bins at the quantiles
of the minimizer-hash distribution, G(x) = 1 − (1−x)^w·(1 + (w−1)x/2)) and the
distance to the previous minimizer. The log is re-cut into one stream per bin; a pass
replays only its bins, re-reads each minimizer's k-mer from the 2-bit reference, sorts
the `(hash, position)` pairs with a stable radix sort whose scratch is the unwritten
tail of the position array, and appends them in hash order. The directory width comes
from a HyperLogLog estimate of the distinct minimizers. Each bin's log is its own
allocation, freed as soon as its pass is done. `--build-mpairs N` caps the pairs sorted
per pass (default 32 Mi: one bin per pass for a human genome); indexes are
byte-identical however many passes were used. Lookups are staged across 16
minimizers at a time so independent cache misses overlap.

## 📈 Benchmarks

These numbers were measured with 2.1.0. Wave 2.2.0 with the default `--gap-fill dp`
writes byte-identical output (all eight benchmark read sets, `bench/val/`), and so does
2.3.0 without `--splice` (`bench/val1c/`); for WFA gap filling see *Wave 2.2: WFA
against the banded DP*, for spliced RNA mapping *Wave 2.3: splice-aware mapping* below.

Measured on one 2-vCPU / 8 GB cloud VM, 2 threads per tool, one job at a time, glibc
malloc defaults, jobs capped at 5,976 MB (20 November). Wave's rows were measured again on 25 November
with the final 2.1 binary on the same VM type, where no cap was set; Wave's peaks are far below it. Every table below is generated from the same
CSV files as the interactive benchmark report (`bench/dash/`, `bench/tables_md.py`).

* **Speed and memory.** Wave 2.1 is the fastest of the three in 12 of 12 runs (6 read
  sets × index built on the fly or prebuilt) and uses the least memory in 12 of 12. On
  the 47,994 real DG3e6 reads (index built on the fly): **7.63 s / 135 MB**
  vs bonefish 12.36 s / 753 MB and minimap2-pure-rs
  62.90 s / 1,483 MB.
* **Genome scale (3.12 Gb, T2T-CHM13-sized).** Wave builds one whole-genome index in
  61.0 s at 3,808 MB peak (index file written; median of three standalone runs: 59.7, 61.0 and 63.3 s),
  and maps 10,000 real reads end to end (index built in the run) in
  **48.7 s / 3,808 MB**, or 6.8 s from the prebuilt index. With default settings
  bonefish and minimap2-pure-rs were killed at the memory limit while indexing; with
  split indexes (`-I 600M`) they took 49.7 s / 4,024 MB and 89.7 s / 5,726 MB.
  Run to run, wall times at this scale move by several seconds (bonefish's split run
  took 54.1 s in the 2.0.0 run).
* **Accuracy.** Wave makes no wrong placement at MAPQ ≥ 20 on any simulated set
  (bonefish 0, minimap2-pure-rs 2). Ranking placements by MAPQ, Wave places the most reads
  before its first wrong one on HiFi (97.40 % vs 96.80 / 96.80 %) and Illumina (91.75 % vs
  90.90 %; minimap2-pure-rs has a wrong placement even at MAPQ 60). On raw ONT
  minimap2-pure-rs places 0.27 points more before its first error, and on polished ONT
  bonefish and minimap2-pure-rs place 0.37–0.39 points more. "Correct among mapped" is
  within 0.21 points of the best mapper everywhere. Every read Wave misplaces where bonefish
  or minimap2-pure-rs is right (2,802 across the four sets) sits at MAPQ ≤ 3, and for
  2,787 of them Wave's own alignment to the true locus scores exactly what its pick scores —
  identical copies, where the pick is a coin flip for any mapper. (The other 15: 1 where
  Wave's pick scores higher, 14 Illumina reads in repeats with more copies than the 5
  alternatives Wave reports; none where the true locus scores higher — `bench/ties.sh`.)
* **Wave 1.2.0 → 2.1.** On the same subsets 1.2.0 was killed at the memory limit on
  raw ONT, HiFi and the real reads; on Illumina 2.1 is 7.2× faster at
  1/6 of the memory with 0 instead of 74 wrong placements at MAPQ ≥ 20.
* **Safety.** No `unsafe` code in Wave (`#![forbid(unsafe_code)]` in each of its crates;
  dependencies such as rayon use it internally). Every data set, the 3.12 Gb reference
  included, maps under debug-build overflow checks with output identical to the release
  build; all SAM files of all three mappers pass the record-by-record checks.

### Speed and memory, GRCh38 chr21, 2 threads

Bold = best. *On the fly* = the run starts from the FASTA (index built inside the run); *prebuilt* = index built beforehand.

| read set | metric | Wave 2.1 | bonefish 0.5.0 | minimap2-pure-rs 0.5.3 |
|---|---|---:|---:|---:|
| ONT raw (simulated, 6,000 reads, 23.5 Mb) | wall, on the fly | **1.67 s** | 2.38 s | 8.44 s |
|  | wall, prebuilt | **1.21 s** | 1.71 s | 8.23 s |
| | peak RAM, on the fly | **135 MB** | 376 MB | 476 MB |
| | peak RAM, prebuilt | **81 MB** | 263 MB | 397 MB |
| ONT polished (simulated, 6,000 reads, 23.4 Mb) | wall, on the fly | **1.63 s** | 2.08 s | 9.24 s |
|  | wall, prebuilt | **0.86 s** | 1.46 s | 7.57 s |
| | peak RAM, on the fly | **135 MB** | 351 MB | 421 MB |
| | peak RAM, prebuilt | **80 MB** | 239 MB | 337 MB |
| PacBio HiFi (simulated, 2,000 reads, 31.0 Mb) | wall, on the fly | **1.86 s** | 2.38 s | 7.47 s |
|  | wall, prebuilt | **1.16 s** | 1.76 s | 6.48 s |
| | peak RAM, on the fly | **135 MB** | 382 MB | 373 MB |
| | peak RAM, prebuilt | **76 MB** | 269 MB | 331 MB |
| Illumina 2×150, as single-end (simulated, 100,000 reads, 15.0 Mb) | wall, on the fly | **1.36 s** | 2.07 s | 3.12 s |
|  | wall, prebuilt | **0.86 s** | 1.36 s | 2.41 s |
| | peak RAM, on the fly | **135 MB** | 538 MB | 393 MB |
| | peak RAM, prebuilt | **73 MB** | 435 MB | 319 MB |
| Real ONT DG3e6, 10k subset (real, 10,000 reads, 39.8 Mb) | wall, on the fly | **3.57 s** | 6.11 s | 28.60 s |
|  | wall, prebuilt | **3.01 s** | 5.17 s | 27.33 s |
| | peak RAM, on the fly | **135 MB** | 574 MB | 1,248 MB |
| | peak RAM, prebuilt | **86 MB** | 463 MB | 1,160 MB |
| Real ONT DG3e6, 200 MB subset (real, 47,994 reads, 95.4 Mb) | wall, on the fly | **7.63 s** | 12.36 s | 62.90 s |
|  | wall, prebuilt | **7.18 s** | 11.28 s | 61.83 s |
| | peak RAM, on the fly | **135 MB** | 753 MB | 1,483 MB |
| | peak RAM, prebuilt | **81 MB** | 656 MB | 1,407 MB |

### Accuracy on simulated reads (true origin known)

Correct = primary on the true contig and strand, overlapping the true interval by ≥ 10 % of the shorter span. *Placed before the first wrong placement* ranks a mapper's placements by MAPQ and counts the reads above the lowest cut-off that still has no wrong one.

| read set | metric | Wave 2.1 | bonefish 0.5.0 | minimap2-pure-rs 0.5.3 |
|---|---|---:|---:|---:|
| ONT raw | correct among mapped | 96.83 % | **97.04 %** | 96.78 % |
|  | placed at MAPQ ≥ 20 | 93.73 % | 93.58 % | **94.18 %** |
|  | wrong at MAPQ ≥ 20 | **0** | **0** | **0** |
|  | placed before the first wrong placement | 94.45 % | 94.30 % | **94.72 %** |
| | chimeras split correctly | 116/122 | 114/122 | **117/122** |
| ONT polished | correct among mapped | 97.17 % | **97.27 %** | 97.03 % |
|  | placed at MAPQ ≥ 20 | **94.92 %** | 94.82 % | 94.67 % |
|  | wrong at MAPQ ≥ 20 | **0** | **0** | **0** |
|  | placed before the first wrong placement | 94.98 % | 95.35 % | **95.37 %** |
| PacBio HiFi | correct among mapped | **98.15 %** | **98.15 %** | **98.15 %** |
|  | placed at MAPQ ≥ 20 | **96.70 %** | 96.00 % | 96.00 % |
|  | wrong at MAPQ ≥ 20 | **0** | **0** | **0** |
|  | placed before the first wrong placement | **97.40 %** | 96.80 % | 96.80 % |
| Illumina 2×150, as single-end | correct among mapped | 95.31 % | 95.31 % | **95.34 %** |
|  | placed at MAPQ ≥ 20 | 90.81 % | 90.76 % | **92.27 %** |
|  | wrong at MAPQ ≥ 20 | **0** | **0** | 2 |
|  | placed before the first wrong placement | **91.75 %** | 90.90 % | 0.00 % |

### Real ONT reads (DG3e6) against chr21 — placement profile

Most reads have no true locus on chr21 alone (~1.5 % of a human genome); this shows how each mapper treats reads whose origin is absent, not sensitivity.

| read set | metric | Wave 2.1 | bonefish 0.5.0 | minimap2-pure-rs 0.5.3 |
|---|---|---:|---:|---:|
| Real ONT DG3e6, 10k subset | placed at MAPQ ≥ 20 | 6.1 % | 6.2 % | 7.7 % |
|  | placed at MAPQ < 20 | 27.9 % | 24.8 % | 31.0 % |
|  | unplaced | 66.0 % | 69.0 % | 61.3 % |
|  | primary aligned < 200 bp | 3.8 % | 2.0 % | 2.6 % |
|  | split reads | 1,868 | 1,448 | 2,031 |
|  | median identity | 0.869 | 0.881 | 0.861 |
| Real ONT DG3e6, 200 MB subset | placed at MAPQ ≥ 20 | 5.9 % | 5.1 % | 6.4 % |
|  | placed at MAPQ < 20 | 22.9 % | 20.3 % | 26.4 % |
|  | unplaced | 71.2 % | 74.6 % | 67.2 % |
|  | primary aligned < 200 bp | 3.6 % | 1.9 % | 2.6 % |
|  | split reads | 4,657 | 2,640 | 4,151 |
|  | median identity | 0.868 | 0.880 | 0.863 |

### Index build, 2 threads

| reference | metric | Wave 2.1 | bonefish 0.5.0 | minimap2-pure-rs 0.5.3 |
|---|---|---:|---:|---:|
| GRCh38 chr21 (46.7 Mb) | build time | **0.66 s** | 1.91 s | 2.06 s |
|  | peak RAM | **135 MB** | 305 MB | 294 MB |
|  | index on disk | **59 MB** | 101 MB | 123 MB |
| 347 Mb scale set (chr21 + 300 Mb synthetic) (346.7 Mb) | build time | **5.64 s** | 5.93 s | 8.70 s |
|  | peak RAM | **796 MB** | 1,530 MB | 1,889 MB |
|  | index on disk | **452 MB** | 930 MB | 1,107 MB |
| T2T-CHM13-sized set (chr21 + synthetic) (3,117.3 Mb) | build time | **61.05 s** | killed after 4.7 s | killed after 22.8 s |
|  | peak RAM | **3,808 MB** | killed at 5,944 MB | killed at 5,939 MB |
|  | index on disk | **3,484 MB** | — | — |

Killed = stopped by the kernel at the job memory limit (5,976 MB) with default settings.

### Mapping 10,000 real reads against the larger references

| reference | mapper | index | setting | outcome | wall | peak RAM |
|---|---|---|---|---|---:|---:|
| 347 Mb | Wave 2.1 | built on the fly | default | completed | 6.74 s | 723 MB |
| 347 Mb | Wave 2.1 | prebuilt | default | completed | 2.51 s | 475 MB |
| 347 Mb | bonefish 0.5.0 | built on the fly | default | completed | 8.43 s | 1,700 MB |
| 347 Mb | bonefish 0.5.0 | prebuilt | default | completed | 6.12 s | 1,438 MB |
| 347 Mb | minimap2-pure-rs 0.5.3 | built on the fly | default | completed | 24.33 s | 2,452 MB |
| 347 Mb | minimap2-pure-rs 0.5.3 | prebuilt | default | completed | 19.10 s | 1,944 MB |
| 3.12 Gb | Wave 2.1 | built on the fly | default | completed | 48.71 s | 3,808 MB |
| 3.12 Gb | Wave 2.1 | prebuilt | default | completed | 6.79 s | 3,512 MB |
| 3.12 Gb | bonefish 0.5.0 | prebuilt | default | index build killed at memory limit | — | — |
| 3.12 Gb | bonefish 0.5.0 | built on the fly | -I 600M split index | completed | 49.66 s | 4,024 MB |
| 3.12 Gb | minimap2-pure-rs 0.5.3 | prebuilt | default | index build killed at memory limit | — | — |
| 3.12 Gb | minimap2-pure-rs 0.5.3 | built on the fly | -I 600M split index | completed | 89.65 s | 5,726 MB |

### Wave 1.2.0 → 2.1 on the same subsets (GRCh38 chr21, index built on the fly)

| reads | Wave | outcome | wall | peak RAM | reads/s | placed at MAPQ ≥ 20 | wrong at MAPQ ≥ 20 |
|---|---|---|---:|---:|---:|---:|---:|
| ONT raw, 1,000 reads | 1.2.0 | killed at memory limit | 28.45 s | 5,945 MB | — | — | — |
| ONT raw, 1,000 reads | 2.1.0 | completed | 1.01 s | 135 MB | 990 | 93.20 % | 0 |
| PacBio HiFi, 300 reads | 1.2.0 | killed at memory limit | 7.91 s | 5,944 MB | — | — | — |
| PacBio HiFi, 300 reads | 2.1.0 | completed | 0.98 s | 135 MB | 306 | 95.67 % | 0 |
| Illumina, 20,000 reads | 1.2.0 | completed | 6.88 s | 866 MB | 2,907 | 90.27 % | 74 |
| Illumina, 20,000 reads | 2.1.0 | completed | 0.96 s | 135 MB | 20,833 | 90.82 % | 0 |
| Real ONT DG3e6, 1,000 reads | 1.2.0 | killed at memory limit | 25.22 s | 5,942 MB | — | — | — |
| Real ONT DG3e6, 1,000 reads | 2.1.0 | completed | 0.96 s | 135 MB | 1,042 | 5.70 % | — |

### SAM validation (all chr21 outputs)

| mapper | SAM files | records checked | violations |
|---|---:|---:|---:|
| Wave 2.1 | 6 | 184,846 | 0 |
| bonefish 0.5.0 | 6 | 240,569 | 0 |
| minimap2-pure-rs 0.5.3 | 6 | 239,081 | 0 |

Checks per record: htslib-style decode, CIGAR query length = SEQ length, clips + aligned = read length, SEQ/QUAL = the read, exactly one primary per read, NM recount, SA present and listing exactly the other alignments.

### Overflow-checked build (`--profile checked`: release speed, debug-build integer checks)

| data set | exit | SAM records | same as release build |
|---|---:|---:|---|
| ONT raw (chr21) | 0 | 6,132 | yes |
| ONT polished (chr21) | 0 | 6,000 | yes |
| PacBio HiFi (chr21) | 0 | 2,000 | yes |
| Illumina (chr21) | 0 | 100,000 | yes |
| Real ONT 10k (chr21) | 0 | 14,115 | yes |
| Real ONT 200 MB (chr21) | 0 | 56,599 | yes |
| Real ONT 10k (3.12 Gb set) | 0 | 12,756 | yes |

### HydraMPP equivalence (raw ONT set, prebuilt chr21 index)

| run | wall | SHA-256 of SAM without `@PG` (first 16 hex) | same as plain |
|---|---:|---|---|
| wave align (rayon only) | 1.44 s | `f92b4dbf850f92ab` | yes |
| --hydra (local HydraMPP runtime) | 1.60 s | `f92b4dbf850f92ab` | yes |
| --hydra-host + 1 --hydra-client over localhost TCP (incl. 10 s accept window) | 12.01 s | `f92b4dbf850f92ab` | yes |

Reruns, all kept on file in `bench/`:

* The 347 Mb index builds of all three mappers were rerun together after the first pass,
  in which Wave's index write stalled on the disk (15.67 s, against 4.98 s in the rerun;
  bonefish 6.83 → 5.93 s, minimap2-pure-rs 9.95 → 8.70 s; `results_final2_firstpass.jsonl`).
* Wave's Illumina rows were rerun after the short-read selection fix (before: 1.36 s on
  the fly, 0.86 s prebuilt, 95.29 % correct among mapped; `results_final2_pre_srfix.jsonl`).
* All of Wave's rows were measured again on 25 November with the final 2.1 binary
  (windowed pipeline, best secondary promoted, masked-read seeding; the replaced records
  are in `*_pre_final.jsonl`). Its index writes stalled on the disk again (347 Mb:
  16.38 s, 3.12 Gb: 109.07 s), so those two rows give the median of three standalone
  builds (5.59–6.22 s and 59.69–63.30 s). The SAM check, the HydraMPP check and the
  overflow-checked runs were repeated with the final binary.

## 🧬 Wave 2.3: splice-aware mapping (`--splice`)

One option, short and long reads, the same index as DNA mapping, no annotation:

* **Introns in chaining.** A predecessor anchor up to `--max-intron` (500 kb) further
  back on the reference — but not on the read — chains as an intron, at
  `min(linear, log2 d)` cost instead of being refused.
* **Exon segments, each on its own window.** The chain is cut wherever the reference
  skips ≥ 20 bases more than the read; each segment is aligned exactly as in DNA mode
  (fast paths, banded Gotoh or WFA, 11-mer re-anchoring), against a reference window
  that never includes the intron.
* **Junctions placed on motifs.** Between two segments, the read stretch between their
  anchors — plus up to 8 (short) or 10 (long) bases of each anchor, so a junction is
  never pinned to a seed edge — is split into a part continuing the upstream exon and a
  part leading into the downstream one. The split and both intron ends maximise
  alignment score plus a motif score: GT‥AG and its reverse complement CT‥AC are free,
  GC‥AG and AT‥AC (and theirs) cost a little, anything else costs more than a
  mismatch, and a canonical site whose flank breaks the GTR‥YAG consensus loses a
  point. An O(n) ungapped scan places most junctions and is provably optimal when it
  scores within one gap-open of all-match; otherwise a banded gap-affine DP runs from
  both sides and keeps, for every split point, the best end per motif class (one pass
  each way, then 7 combinations per split). When a read's junctions disagree on the
  strand, it is realigned with each strand's motifs and the better kept.
* **Exons too short to seed.** A junction that scores badly may hide an exon shorter
  than a seed (k = 15). The read stretch is then looked up between the two segments
  with 11-mers (one pass over the reference between them, ≤ 200 kb) and two junctions
  are placed through what is found; the better reading wins.
* **Read ends across junctions, from a junction database.** A read that overhangs a
  junction by a few bases cannot be chained across it. In the first pass every primary
  alignment contributes its junctions (flanked by ≥ 12 aligned bases on both sides;
  long reads 20) to a tally, and a read whose end is clipped, ends in mismatches, or
  sits just past a site already seen is written to a temp file instead of the output.
  When the input is done the tally becomes the junction database and those reads are
  re-examined: an end may be pulled back over up to 12 aligned bases (long reads 24) or
  pushed into its clip to meet a known junction, and the rest of the read is extended
  from the junction's other side (repeated for reads that cross two or three junctions
  near the end). A clean overhang of one or two bases often matches the intron by
  chance — exons often start with G, like GT — so reads whose end lies within three
  bases of a junction seen earlier in the run are re-examined too; "earlier" means 64
  chunks earlier, fixed by input position, so the output never depends on thread
  timing. On an exact tie a junction seen at least twice wins.
* **Output** as in DNA mode plus `N` operations and `XS:A`; re-examined reads come
  after the others (see *Output conventions*).

```mermaid
flowchart LR
    R[reads] --> P1["pass 1: map with introns<br/>motif junctions · hidden exons"]
    P1 -->|clean| O[("SAM / BAM")]
    P1 -->|"end clipped, mismatched,<br/>or near a seen site"| T[(temp file)]
    P1 -->|"junctions of primaries"| D["junction tally<br/>→ database"]
    D --> P2["pass 2: carry ends<br/>across known junctions"]
    T --> P2
    P2 --> O
```

Benchmark: simulated reads from 2,052 expressed GENCODE chr21 transcripts
(TPM ~ lognormal), mapped to GRCh38 chr21 with no annotation; one 2-vCPU VM, 2 threads
per tool, prebuilt indexes, one job at a time. Times are medians of 3 runs writing to
`/dev/null` for jobs under 120 s, else the single scored run (which wrote its SAM);
peak RAM is the largest over all runs. *Spliced reads with exact junctions*: primary
on the true locus and strand carrying exactly the true introns. *Intron recall /
precision*: true introns found exactly in the read's primary / reported introns that
are true introns of that read. *Bases placed* (short reads): read bases aligned to
their true genomic position (primary and supplementary). *Exon-base recall /
precision* (long reads, whose indels move read coordinates): true exonic bases covered
by the read's alignment blocks / aligned bases that are true exonic bases.
(`bench/pb_splice_jobs.py`, `bench/rna/eval_rna.py`, `bench/rna/eval_rna_long.py`;
tables from `bench/pb_splice_tables.py`.)

### Short reads: 1,000,000 × 150 bp RNA-seq, GRCh38 chr21, 2 threads

| aligner | wall | peak RAM | spliced reads with exact junctions | intron recall | intron precision | bases placed | right locus | wrong at MAPQ ≥ 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| HISAT2 2.2.3 | 14.66 s | 74.9 MB | 95.26 % | 95.55 % | 96.25 % | 97.29 % | 97.36 % | 313 |
| **Wave 2.3 `--splice`** | 7.84 s | 68.6 MB | 96.07 % | 96.27 % | 96.60 % | 97.47 % | 97.48 % | 80 |
| Wave 2.3 `--splice --single-pass` | 7.23 s | 67.4 MB | 67.23 % | 71.49 % | 96.67 % | 96.72 % | 97.48 % | 80 |
| Wave 2.3 unspliced | 11.25 s | 70.8 MB | 0.00 % | 0.00 % | 0.00 % | 93.44 % | 97.46 % | 0 |
| minimap2 2.31 (C) (`splice:sr`) | 33.28 s | 1,026 MB | 71.81 % | 75.62 % | 96.74 % | 96.86 % | 97.50 % | 5 |

### Long reads: 50,000 nanopore-like cDNA reads (≈ 7 % errors, mean 1.5 kb), same genome, 2 threads

| aligner | wall | peak RAM | mapped | intron recall (exact) | within 5 bp | intron precision | spliced reads, all junctions exact | exon-base recall | exon-base precision | wrong at MAPQ ≥ 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| HISAT2 2.2.3 | 44.27 s | 243 MB | 0.10 % | 0.01 % | 0.01 % | 88.46 % | 0.04 % | 0.01 % | 93.47 % | 1 |
| HISAT2 2.2.3, `--score-min L,0,-1.0` | 1563 s | 2,594 MB | 99.98 % | 4.78 % | 5.51 % | 31.55 % | 2.40 % | 8.32 % | 88.24 % | 3,133 |
| **Wave 2.3 `--splice`** | 21.39 s | 75.1 MB | 99.41 % | 93.41 % | 95.08 % | 95.59 % | 79.69 % | 98.11 % | 97.76 % | 8 |
| Wave 2.3 unspliced | 8.33 s | 71.7 MB | 98.11 % | 0.00 % | 0.00 % | 0.00 % | 0.00 % | 86.16 % | 96.05 % | 7 |
| minimap2 2.31 (C) (`splice`) | 232 s | 1,679 MB | 99.82 % | 92.39 % | 93.50 % | 96.38 % | 72.37 % | 97.96 % | 98.35 % | 6 |

### Index build, chr21, 2 threads

| index | wall | peak RAM |
|---|---:|---:|
| Wave `.wav2` (all presets, spliced or not) | 0.81 s | 144 MB |
| HISAT2 | 19.30 s | 212 MB |
| minimap2 `splice:sr` | 2.62 s | 591 MB |
| minimap2 `splice` | 2.77 s | 591 MB |

* **Short reads.** Against HISAT2, Wave `--splice` is 1.87× faster, peaks 6.3 MB
  (8 %) lower, and is ahead on every accuracy column: 0.81 points more spliced reads
  with every junction exact, 0.72 more introns found, 0.35 higher intron precision,
  0.18 more bases placed, 0.12 more reads on the right locus, and 80 instead of 313
  wrong placements at MAPQ ≥ 20. The single-pass row shows what the junction database
  does: without it, reads that overhang a junction by fewer bases than a seed stay
  clipped (67.2 % exact). minimap2's `splice:sr` has no such step (71.8 %).
* **Long reads.** HISAT2 is a short-read aligner: by default it rejects 99.9 % of
  these reads; with a relaxed score floor it maps them, mostly as soft-clipped
  fragments, finding 4.8 % of the introns, in 26 min and 2.6 GB. minimap2's `splice`
  is the usual tool for this; Wave finds more introns exactly (93.4 % vs 92.4 %), more
  within 5 bp (95.1 % vs 93.5 %) and gets more reads entirely right (79.7 % vs
  72.4 %), 10.8× faster in 1/22 of the memory, while minimap2 reports fewer false
  introns (96.4 % vs 95.6 % precision) and maps a few more reads (99.82 % vs 99.41 %;
  right locus 96.63 % vs 96.27 %).
* **MAPQ.** Unspliced, Wave makes no wrong placement at MAPQ ≥ 20 on the short reads;
  spliced it makes 80, almost all in chr21's segmental duplications, where a spliced
  alignment to one copy can outscore the other copy's. HISAT2 makes 313, minimap2 5.

## 🌊 Wave 2.2: WFA against the banded DP

Measured on 25 November on the same VM as the comparison below (2 vCPUs, 2 threads,
glibc malloc defaults, no memory cap), with the 2.1.0 release binary as the DP baseline.
Scripts and raw results: `bench/pb_wfa_time.py`, `bench/results_pb_wfa.json`,
`bench/pb_kernel.log`, `bench/val/`.

* **Same alignments, by construction and by test.** On all eight read sets (four
  simulated DNA sets, two real ONT subsets, RNA-seq against the transcriptome and the
  genome) `--gap-fill wfa` keeps every placement, flag and MAPQ of 2.1; CIGARs differ only
  in tied alignments and AS in 3 of 70,714 real-read records. `--gap-fill dp` reproduces
  2.1 byte for byte, and the overflow-checked build reproduces both modes.
* **The kernel is much faster** than the banded DP: 2.0–16.8× on 40–100 bp gaps with
  3–15 % differences, 1.45–67× on 300 bp gaps.
* **End to end it hardly matters,** because most gaps never reach a kernel (the shortcuts
  close them): gap filling is 1–7 % of single-thread time on Illumina, polished ONT, HiFi
  and RNA-seq. On simulated raw ONT (26 % of the time) WFA cuts gap filling by 15 % and
  CPU time by 5 %. On real ONT reads (31–33 % of the time) the gaps are divergent, WFA
  declines ~22 % of the gaps it tries, and CPU time moves −0.8 % / +3.7 % — inside the
  ±4.5 % spread between 2.1 and 2.2 `dp`, which do identical work. **The DP stays the
  default;** `--gap-fill wfa` is worth trying on accurate long reads.

### In the mapper: Wave 2.1 vs 2.2 `dp` vs 2.2 `wfa`, prebuilt chr21 index, 2 threads

CPU time (user + system) and wall time = median of 5 rotating runs (blocking `wait4`, output discarded). 2.1 and 2.2 `dp` do identical work, so their difference is the run-to-run noise. *Gap filling* = thread time in between-anchor gap filling from one `WAVE_PROF=1` single-thread run per binary, and its share of all profiled stages.

| read set | CPU 2.1 | CPU 2.2 dp | CPU 2.2 wfa | wfa vs dp | dp vs 2.1 (noise) | wall 2.1 | wall 2.2 wfa | gap filling, share (dp) | gap filling dp → wfa | WFA gaps | handed to DP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Illumina 150 bp | 1.43 s | 1.46 s | 1.45 s | -0.5 % | +2.1 % | 0.78 s | 0.78 s | 3.2 % | 0.035 → 0.042 s | 3,621 | 457 |
| ONT raw | 2.35 s | 2.40 s | 2.28 s | -5.3 % | +2.5 % | 1.24 s | 1.18 s | 25.7 % | 0.583 → 0.495 s | 79,349 | 736 |
| ONT polished | 1.49 s | 1.54 s | 1.44 s | -6.5 % | +3.3 % | 0.78 s | 0.76 s | 7.4 % | 0.082 → 0.080 s | 4,245 | 9 |
| PacBio HiFi | 2.22 s | 2.12 s | 2.17 s | +2.5 % | -4.5 % | 1.15 s | 1.13 s | 6.4 % | 0.117 → 0.113 s | 7,060 | 15 |
| Real ONT, 10,000 reads | 5.69 s | 5.85 s | 5.80 s | -0.8 % | +2.7 % | 2.91 s | 2.96 s | 30.5 % | 1.660 → 1.866 s | 10,615 | 3,141 |
| Real ONT, 47,994 reads | 14.50 s | 13.94 s | 14.45 s | +3.7 % | -3.9 % | 7.34 s | 7.30 s | 32.9 % | 4.710 → 4.671 s | 40,808 | 11,711 |
| RNA-seq vs transcriptome (-N 100) | 34.91 s | 34.00 s | 34.85 s | +2.5 % | -2.6 % | 17.79 s | 17.73 s | 3.3 % | 1.001 → 1.050 s | 43,382 | 4,430 |
| RNA-seq vs genome | 19.45 s | 19.31 s | 19.57 s | +1.3 % | -0.7 % | 10.04 s | 10.08 s | 1.2 % | 0.182 → 0.207 s | 9,678 | 1,291 |

### The gap kernel alone: ns per gap (2,000 random gaps × 10, ONT scoring, band as in the mapper)

At 1 % differences the 40- and 100-bp gaps are closed by the ungapped / single-indel shortcuts before either kernel runs, so those rows time the shortcut, not the kernel.

| gap length | differences | banded DP | WFA | WFA speed-up |
|---:|---:|---:|---:|---:|
| 40 bp | 1 % | 79 ns | 86 ns | 0.92× |
| 40 bp | 3 % | 4,302 ns | 423 ns | 10.18× |
| 40 bp | 5 % | 4,481 ns | 425 ns | 10.55× |
| 40 bp | 10 % | 5,663 ns | 1,421 ns | 3.98× |
| 40 bp | 15 % | 5,896 ns | 2,947 ns | 2.00× |
| 100 bp | 1 % | 168 ns | 153 ns | 1.10× |
| 100 bp | 3 % | 16,409 ns | 976 ns | 16.80× |
| 100 bp | 5 % | 17,495 ns | 2,401 ns | 7.29× |
| 100 bp | 10 % | 21,137 ns | 7,916 ns | 2.67× |
| 100 bp | 15 % | 20,727 ns | 11,853 ns | 1.75× |
| 300 bp | 1 % | 81,399 ns | 1,207 ns | 67.42× |
| 300 bp | 3 % | 84,984 ns | 7,109 ns | 11.96× |
| 300 bp | 5 % | 88,696 ns | 23,676 ns | 3.75× |
| 300 bp | 10 % | 101,922 ns | 37,548 ns | 2.71× |
| 300 bp | 15 % | 91,482 ns | 63,199 ns | 1.45× |

The full application-note benchmark — Wave 2.1 and 2.2 + WFA against bonefish 0.5.0,
minimap2-pure-rs 0.5.3, minimap2 2.31, HISAT2 2.2.3, salmon 2.12.0 / 1.10.3 and kallisto
0.52.0 on the sets below — is in `bench/pb_tables.md` (CSV in `bench/pb/`). Its Wave 2.1
rows reproduce the comparison below within run-to-run noise.

## 🆚 Against bwa, bowtie2, HISAT2, minimap2, salmon and kallisto

Wave 2.1 against the established tools, and again against the two Rust mappers of the
previous round, run in one session on the same 2-vCPU VM (Intel Xeon 2.1 GHz, 7.7 GB
RAM, no memory cap in this session), 2 threads per tool, one job at a time, glibc malloc
defaults. Tools from Bioconda: bwa 0.7.19 (`mem`), bowtie2 2.5.5, HISAT2 2.2.3, minimap2
2.31 (C), salmon 2.12.0 (the current release, rewritten in Rust) and salmon 1.10.3 (the
C++ release most published work used), kallisto 0.52.0; bonefish 0.5.0 and
minimap2-pure-rs 0.5.3 as before. Every job that took under 120 s ran three more times
with output to `/dev/null`; tables show the median of those three. Longer jobs (bwa on
long reads) keep their single first run, which also wrote its SAM.

* **DNA:** the GRCh38 chr21 sets of the benchmark above. bowtie2 and HISAT2 (DNA mode,
  `--no-spliced-alignment`) map short reads only. bwa used `-x ont2d` for nanopore reads
  and its defaults for HiFi; minimap2 used `sr`, `map-ont`, `lr:hq` (polished nanopore)
  and `map-hifi`. All tools mapped the Illumina pairs as single-end reads.
* **RNA-seq:** 1,000,000 single-end 150 bp reads simulated from the GENCODE annotation
  of chr21 (3,142 transcripts, 892 genes; nf-core test data), with the transcript, the
  genomic blocks and the abundance of every read known: 70 % of transcripts expressed,
  TPM lognormal, fragments of 250 ± 25 bp, unstranded, 0.1–1 % substitution errors;
  32.7 % of reads cross an exon junction. No tool was given the annotation for genome
  mapping. Script: `bench/rna/sim_rna.py`; scoring: `bench/rna/eval_rna.py`.

* **Speed.** Wave was the fastest of the 7 mappers in **12 of 12** runs (6 read sets, index built in the run or prebuilt). Its margin over the next fastest ranged from 1.2× (bonefish, raw ONT, index built in the run) to 1.9× (bonefish, polished ONT, prebuilt index). From a prebuilt index, minimap2 (C) took 2.7–7.6× as long, bwa 8–270×; on Illumina HISAT2 took 1.7× and bowtie2 11.6×.
* **Memory.** Wave had the lowest peak memory in **11 of 12** runs; the exception: Illumina from a prebuilt index, where bowtie2 used 69 MB and HISAT2 used 70 MB against Wave's 73 MB.
* **Index.** Wave indexes chr21 in 0.71 s against 44.1 s for bwa, 37.9 s for bowtie2, 15.5 s for HISAT2; on disk it is 59.3 MB, level with bowtie2 and HISAT2 (59.4 and 59.6 MB) and below bwa (78.0 MB). bwa's indexer needs the least memory (74 MB against Wave's 135 MB), but takes 62× as long.
* **Accuracy.** Wave made **0** wrong placements at MAPQ ≥ 20 over the four simulated sets (bwa 1, bowtie2 0, HISAT2 9, minimap2 2, bonefish 0, minimap2-pure-rs 2). Ranked by MAPQ, it placed the most reads before its first wrong placement on Illumina and HiFi, and trailed the leader on raw ONT (minimap2 and minimap2-pure-rs, by 0.27 points) and polished ONT (minimap2-pure-rs, by 0.39 points). *Correct among mapped* is within 0.20 points of the best tool on every set (HISAT2 leads on Illumina, bonefish on raw ONT, minimap2 and bonefish on polished ONT, bwa on HiFi).
* **RNA-seq quantification** (1,000,000 simulated reads, GENCODE chr21 transcriptome). The pseudo-aligners are the fastest route to abundances: salmon 2.12.0 took 3.8 s, kallisto 7.6 s, salmon 1.10.3 8.5 s. Wave has no EM step of its own (counting each read's primary alignment gives Spearman 0.591); Wave feeding salmon's alignment mode took 21.4 s, the fastest of the five alignment-based pipelines (bowtie2 156 s, bwa 69 s, minimap2 42 s, minimap2-pure-rs 54 s), and used the least memory of all eight (77 MB; kallisto 93, salmon 2.12.0 105). Its estimates match salmon 2.12.0's own (Spearman 0.871 vs 0.871, MARD 0.176 vs 0.172); salmon 1.10.3 was the most accurate (Spearman 0.886, MARD 0.165) and kallisto had the highest MARD (0.220).
* **Reads against the transcriptome** (all alignments per read reported). Wave was the fastest aligner (17.6 s; bowtie2 150 s, bwa 65 s, minimap2 36 s, minimap2-pure-rs 49 s) with the least memory (24 MB). Its primary alignment named the right gene for 96.40 % of reads against 96.99 % for the best; for 99.9 % of the reads it put on another gene, the true gene scored exactly as high (sequence shared between genes, which the EM step of a quantifier resolves).
* **Reads against the genome.** Wave is not a spliced aligner, and this is where HISAT2 is the right tool: it placed 97.29 % of read bases at their true position and recovered the exact introns of 95.3 % of junction reads (minimap2 `splice:sr` 96.86 % and 71.8 %). Wave put 97.46 % of reads on the right locus (HISAT2 97.36 %) with no wrong placement at MAPQ ≥ 20 (HISAT2 313), but placed only 93.44 % of bases: across a junction it aligns the longer exon piece and clips the rest.

### DNA: speed and memory, GRCh38 chr21, 2 threads

*End to end* starts from the FASTA (bwa, bowtie2 and HISAT2: their index-build command plus the mapping command; the one-step mappers build the index inside the run). *Prebuilt*: mapping only. Bold = best in the row group.

| read set | mapper | end to end | peak RAM | prebuilt | peak RAM |
|---|---|---:|---:|---:|---:|
| Illumina 150 bp (simulated, single-end) | Wave 2.1 | **1.31 s** | **135 MB** | **0.81 s** | 73 MB |
|  | bwa 0.7.19 | 50.70 s | 173 MB | 6.64 s | 173 MB |
|  | bowtie2 2.5.5 | 47.32 s | 167 MB | 9.39 s | **69 MB** |
|  | HISAT2 2.2.3 | 16.84 s | 192 MB | 1.36 s | 70 MB |
|  | minimap2 2.31 (C) | 3.42 s | 325 MB | 2.21 s | 234 MB |
|  | bonefish 0.5.0 | 2.01 s | 538 MB | 1.41 s | 435 MB |
|  | minimap2-pure-rs 0.5.3 | 3.27 s | 394 MB | 2.36 s | 319 MB |
| ONT raw (simulated) | Wave 2.1 | **1.81 s** | **135 MB** | **1.26 s** | **82 MB** |
|  | bwa 0.7.19 | 90.02 s | 289 MB | 45.96 s | 289 MB |
|  | minimap2 2.31 (C) | 6.68 s | 455 MB | 5.67 s | 340 MB |
|  | bonefish 0.5.0 | 2.16 s | 376 MB | 1.61 s | 263 MB |
|  | minimap2-pure-rs 0.5.3 | 8.24 s | 470 MB | 7.38 s | 397 MB |
| ONT polished (simulated) | Wave 2.1 | **1.36 s** | **135 MB** | **0.81 s** | **80 MB** |
|  | bwa 0.7.19 | 72.17 s | 220 MB | 28.11 s | 220 MB |
|  | minimap2 2.31 (C) | 4.42 s | 288 MB | 3.62 s | 233 MB |
|  | bonefish 0.5.0 | 2.06 s | 351 MB | 1.51 s | 239 MB |
|  | minimap2-pure-rs 0.5.3 | 9.09 s | 421 MB | 8.18 s | 337 MB |
| PacBio HiFi (simulated) | Wave 2.1 | **1.81 s** | **135 MB** | **1.16 s** | **76 MB** |
|  | bwa 0.7.19 | 76.24 s | 206 MB | 32.18 s | 206 MB |
|  | minimap2 2.31 (C) | 5.93 s | 391 MB | 4.92 s | 334 MB |
|  | bonefish 0.5.0 | 2.37 s | 383 MB | 1.81 s | 274 MB |
|  | minimap2-pure-rs 0.5.3 | 6.98 s | 378 MB | 6.33 s | 332 MB |
| Real ONT, DG3e6 10k reads | Wave 2.1 | **3.72 s** | **135 MB** | **3.17 s** | **87 MB** |
|  | bwa 0.7.19 | 900.57 s | 400 MB | 856.51 s | 400 MB |
|  | minimap2 2.31 (C) | 24.66 s | 1,327 MB | 23.86 s | 1,238 MB |
|  | bonefish 0.5.0 | 5.92 s | 573 MB | 5.38 s | 457 MB |
|  | minimap2-pure-rs 0.5.3 | 27.87 s | 1,250 MB | 26.72 s | 1,164 MB |
| Real ONT, DG3e6 200 MB | Wave 2.1 | **7.78 s** | **135 MB** | **7.33 s** | **81 MB** |
|  | bwa 0.7.19 | 1467.99 s | 352 MB | 1423.93 s | 352 MB |
|  | minimap2 2.31 (C) | 56.50 s | 1,380 MB | 55.49 s | 1,324 MB |
|  | bonefish 0.5.0 | 13.06 s | 758 MB | 12.77 s | 655 MB |
|  | minimap2-pure-rs 0.5.3 | 65.20 s | 1,485 MB | 63.37 s | 1,407 MB |

### DNA: accuracy on simulated reads (true origin known)

Correct = primary on the true strand, overlapping the true interval by ≥ 10 % of the shorter span. MAPQ scales differ between tools (bowtie2 tops out at 42, HISAT2 uses 0/1/60), so the threshold-free column — reads placed before the first wrong placement when placements are ranked by MAPQ — is the fairer comparison of confidence.

| read set | mapper | mapped | correct among mapped | placed at MAPQ ≥ 20 | wrong at MAPQ ≥ 20 | placed before the first wrong placement |
|---|---|---:|---:|---:|---:|---:|
| Illumina 150 bp (simulated, single-end) | Wave 2.1 | 99.97 % | 95.31 % | 90.81 % | **0** | **91.75 %** |
|  | bwa 0.7.19 | **100.00 %** | 95.38 % | 91.36 % | **0** | 91.51 % |
|  | bowtie2 2.5.5 | 100.00 % | 95.28 % | 90.76 % | **0** | 91.48 % |
|  | HISAT2 2.2.3 | 99.95 % | **95.42 %** | **92.45 %** | 9 | 0.00 % |
|  | minimap2 2.31 (C) | **100.00 %** | 95.34 % | 92.27 % | 2 | 0.00 % |
|  | bonefish 0.5.0 | 99.81 % | 95.31 % | 90.76 % | **0** | 90.90 % |
|  | minimap2-pure-rs 0.5.3 | **100.00 %** | 95.34 % | 92.27 % | 2 | 0.00 % |
| ONT raw (simulated) | Wave 2.1 | 99.92 % | 96.83 % | 93.73 % | **0** | 94.45 % |
|  | bwa 0.7.19 | **100.00 %** | 96.78 % | 92.72 % | 1 | 92.02 % |
|  | minimap2 2.31 (C) | 99.97 % | 96.78 % | **94.18 %** | **0** | **94.72 %** |
|  | bonefish 0.5.0 | 99.50 % | **97.04 %** | 93.58 % | **0** | 94.30 % |
|  | minimap2-pure-rs 0.5.3 | 99.97 % | 96.78 % | **94.18 %** | **0** | **94.72 %** |
| ONT polished (simulated) | Wave 2.1 | **100.00 %** | 97.17 % | **94.92 %** | **0** | 94.98 % |
|  | bwa 0.7.19 | **100.00 %** | 96.92 % | 93.35 % | **0** | 95.05 % |
|  | minimap2 2.31 (C) | **100.00 %** | **97.27 %** | 94.82 % | **0** | 95.35 % |
|  | bonefish 0.5.0 | **100.00 %** | **97.27 %** | 94.82 % | **0** | 95.35 % |
|  | minimap2-pure-rs 0.5.3 | **100.00 %** | 97.03 % | 94.67 % | **0** | **95.37 %** |
| PacBio HiFi (simulated) | Wave 2.1 | **100.00 %** | 98.15 % | **96.70 %** | **0** | **97.40 %** |
|  | bwa 0.7.19 | **100.00 %** | **98.25 %** | 96.40 % | **0** | 96.90 % |
|  | minimap2 2.31 (C) | **100.00 %** | 98.15 % | 96.00 % | **0** | 96.80 % |
|  | bonefish 0.5.0 | **100.00 %** | 98.15 % | 96.00 % | **0** | 96.80 % |
|  | minimap2-pure-rs 0.5.3 | **100.00 %** | 98.15 % | 96.00 % | **0** | 96.80 % |

### DNA: real ONT reads (DG3e6) against chr21 — placement profile

Most of these reads come from elsewhere in the genome, so this shows how each mapper treats reads whose locus is absent; it is not a sensitivity measure.

| read set | mapper | placed at MAPQ ≥ 20 | placed at MAPQ < 20 | unplaced | median identity |
|---|---|---:|---:|---:|---:|
| Real ONT, DG3e6 10k reads | Wave 2.1 | 6.1 % | 27.9 % | 66.0 % | 0.868 |
|  | bwa 0.7.19 | 9.6 % | 63.5 % | 26.9 % | 0.777 |
|  | minimap2 2.31 (C) | 7.7 % | 31.0 % | 61.3 % | 0.861 |
|  | bonefish 0.5.0 | 6.2 % | 24.8 % | 69.0 % | 0.881 |
|  | minimap2-pure-rs 0.5.3 | 7.7 % | 31.0 % | 61.3 % | 0.861 |
| Real ONT, DG3e6 200 MB | Wave 2.1 | 5.9 % | 22.9 % | 71.2 % | 0.868 |
|  | bwa 0.7.19 | 7.5 % | 60.2 % | 32.4 % | 0.788 |
|  | minimap2 2.31 (C) | 6.4 % | 26.4 % | 67.2 % | 0.863 |
|  | bonefish 0.5.0 | 5.1 % | 20.3 % | 74.6 % | 0.880 |
|  | minimap2-pure-rs 0.5.3 | 6.4 % | 26.4 % | 67.2 % | 0.863 |

### DNA: index build, GRCh38 chr21, 2 threads

| mapper | index | build time | peak RAM | on disk |
|---|---|---:|---:|---:|
| Wave 2.1 | all presets | **0.71 s** | 135 MB | **59.3 MB** |
| bwa 0.7.19 | FM index | 44.06 s | **74 MB** | 78.0 MB |
| bowtie2 2.5.5 | FM index | 37.93 s | 167 MB | 59.4 MB |
| HISAT2 2.2.3 | graph FM index | 15.48 s | 192 MB | 59.6 MB |
| minimap2 2.31 (C) | sr | 1.56 s | 322 MB | 115.0 MB |
| minimap2 2.31 (C) | map-ont | 1.81 s | 344 MB | 123.0 MB |
| minimap2 2.31 (C) | lr:hq / map-hifi | 1.26 s | 221 MB | 77.7 MB |
| bonefish 0.5.0 | all presets | 1.16 s | 305 MB | 100.7 MB |
| minimap2-pure-rs 0.5.3 | sr | 1.46 s | 272 MB | 115.0 MB |
| minimap2-pure-rs 0.5.3 | map-ont | 1.66 s | 293 MB | 123.0 MB |
| minimap2-pure-rs 0.5.3 | map-hifi | 1.16 s | 170 MB | 77.7 MB |

### RNA-seq: transcript quantification, GENCODE chr21 transcriptome (3,142 transcripts), 1,000,000 reads

Truth = reads simulated per transcript. Spearman and MARD (mean of |est − true| / (est + true)) over all transcripts; *within 10 %* over expressed transcripts. Aligner rows feed their alignments (`-N/-k 100`, `-a`) to salmon 2.12.0's alignment-mode EM; *primary only* counts each read's primary alignment, without EM. Time and memory are for quantification from a prebuilt index (aligner rows: alignment + salmon).

| pipeline | Spearman (transcripts) | MARD (transcripts) | within 10 % (transcripts) | Spearman (genes) | MARD (genes) | wall | peak RAM |
|---|---:|---:|---:|---:|---:|---:|---:|
| salmon 2.12.0 | 0.8714 | 0.1717 | **49.46 %** | 0.9817 | 0.0286 | **3.82 s** | 105 MB |
| salmon 1.10.3 | **0.8861** | **0.1645** | 49.14 % | 0.9810 | **0.0272** | 8.54 s | 245 MB |
| kallisto 0.52.0 | 0.8767 | 0.2199 | 44.11 % | **0.9873** | 0.0340 | 7.59 s | 93 MB |
| Wave 2.1 + salmon | 0.8712 | 0.1762 | 47.54 % | 0.9869 | 0.0276 | 21.39 s | 77 MB |
| bowtie2 2.5.5 + salmon | 0.8750 | 0.1723 | 48.31 % | 0.9870 | 0.0275 | 156.16 s | 85 MB |
| bwa 0.7.19 + salmon | 0.8728 | 0.1766 | 47.90 % | 0.9869 | 0.0276 | 68.62 s | 351 MB |
| minimap2 2.31 (C) + salmon | 0.8688 | 0.1773 | 47.17 % | 0.9870 | 0.0275 | 41.57 s | 880 MB |
| minimap2-pure-rs 0.5.3 + salmon | 0.8688 | 0.1773 | 47.17 % | 0.9870 | 0.0275 | 54.32 s | 2,753 MB |
| Wave 2.1, primary only | 0.5909 | 0.4333 | 20.65 % | 0.9557 | 0.0765 | 17.61 s | **24 MB** |

### RNA-seq: transcriptome index build

| tool | build time | peak RAM | on disk |
|---|---:|---:|---:|
| salmon 2.12.0 | 0.71 s | 126 MB | 6.8 MB |
| salmon 1.10.3 | 2.82 s | 45 MB | 8.8 MB |
| kallisto 0.52.0 | 3.02 s | 62 MB | **3.0 MB** |
| Wave 2.1 | **0.15 s** | **34 MB** | 6.4 MB |
| bowtie2 2.5.5 | 20.82 s | 106 MB | 15.3 MB |
| bwa 0.7.19 | 1.66 s | 55 MB | 8.8 MB |
| minimap2 2.31 (C) | 0.25 s | 42 MB | 12.7 MB |
| minimap2-pure-rs 0.5.3 | 0.25 s | 51 MB | 12.7 MB |

### RNA-seq: reads aligned to the transcriptome — which transcript

A read usually fits several isoforms equally well, so *right transcript* for a primary alignment is partly a coin flip; *right gene* is the cleaner measure.

| aligner | mapped | right gene | right transcript | alignments per mapped read | wall | peak RAM |
|---|---:|---:|---:|---:|---:|---:|
| Wave 2.1 | 99.91 % | 96.40 % | **53.36 %** | 8.93 | **17.61 s** | **24 MB** |
| bowtie2 2.5.5 | **100.00 %** | 96.97 % | 46.36 % | 8.48 | 150.11 s | 40 MB |
| bwa 0.7.19 | **100.00 %** | **96.99 %** | 46.30 % | 8.36 | 65.10 s | 351 MB |
| minimap2 2.31 (C) | **100.00 %** | 96.98 % | 46.36 % | 9.10 | 36.44 s | 880 MB |
| minimap2-pure-rs 0.5.3 | **100.00 %** | 96.98 % | 46.36 % | 9.10 | 49.29 s | 2,753 MB |

### RNA-seq: reads aligned to the genome (chr21)

HISAT2 and minimap2 `splice:sr` are spliced aligners; Wave, bwa, bowtie2 and minimap2-pure-rs (`sr`) are not, so a read that crosses an exon junction can at best be split into pieces. *Bases placed* = share of all read bases aligned to their true genomic position (primary and supplementary alignments). No annotation was given to any tool.

| aligner | mapped | right locus | bases placed | spliced reads with exact junctions | wrong at MAPQ ≥ 20 | wall | peak RAM |
|---|---:|---:|---:|---:|---:|---:|---:|
| HISAT2 2.2.3 | 99.85 % | 97.36 % | **97.29 %** | **95.26 %** | 313 | 13.45 s | 75 MB |
| minimap2 2.31 (C) (`splice:sr`) | **100.00 %** | **97.50 %** | 96.86 % | 71.81 % | 5 | 31.79 s | 1,026 MB |
| Wave 2.1 | **100.00 %** | 97.46 % | 93.44 % | 0.00 % | **0** | **10.15 s** | 75 MB |
| bwa 0.7.19 | **100.00 %** | 97.46 % | 95.89 % | 0.00 % | 2 | 54.16 s | 286 MB |
| bowtie2 2.5.5 | 78.19 % | 76.37 % | 74.91 % | 0.00 % | 1 | 58.82 s | **71 MB** |
| minimap2-pure-rs 0.5.3 | **100.00 %** | 97.47 % | 94.86 % | 0.00 % | 10 | 14.52 s | 707 MB |

Notes on the wide comparison:

* bwa drops the `/1` and `/2` read-name suffixes, so both mates of an Illumina pair
  share a name in its SAM; the scorer tells them apart by output order (every `/1` read
  precedes its `/2`). Its first scoring, before that fix, is in `results_cmp_dna_firstpass.jsonl`.
* The RNA genome-mapping SAMs of HISAT2, minimap2 and bwa were scored from a second run
  of the same commands (the first scorer ran out of memory after their SAMs had been
  removed; `results_cmp_rna_genome_rescore.jsonl`). Times are from the timing repeats.
* salmon and kallisto were given the transcriptome only (no decoys), HISAT2 no splice
  sites; minimap2 and minimap2-pure-rs need `--secondary=yes` with `-x sr` to report
  alternatives for salmon. The RNA reads are single-end, unstranded, with uniform
  coverage and no indels or unannotated isoforms; real libraries are harder.
* minimap2-pure-rs is a port of minimap2 and gives the same alignments; it differs in
  speed and memory only.

## ⚠️ Status & honest caveats

* **Not yet run against T2T-CHM13.** The session that produced these numbers could
  not reach any host serving T2T or the PacBio/Illumina runs (S3, UCSC, NCBI, EBI and
  Galaxy are blocked there; GitHub-hosted test data and Bioconda were reachable). The benchmark uses real GRCh38 chr21 (from
  nf-core test data), the real DG3e6 ONT reads, and *simulated* HiFi, Illumina,
  raw-ONT and polished-ONT reads with known origin. Genome-scale cost is measured on a
  synthetic set of exactly T2T-CHM13v2.0's length (chr21 + random sequence: fewer
  repeats than a real genome, so it measures time and memory, not accuracy). The
  harness (`bench/`) takes any FASTA: rerun it on T2T.
* **Simulated truth is only as good as the simulator** (`bench/sim.py`: per-read
  error drawn to match the DG3e6 identity curve, homopolymer-biased indels, 2 %
  chimeras). MAPQ was calibrated on these same sets to give **zero** wrong placements
  at MAPQ ≥ 20, and it errs on the side of caution: Wave places 0.45 points fewer reads
  at MAPQ ≥ 20 than minimap2-pure-rs on raw ONT (very noisy reads in segmental
  duplications, where systematic errors can mimic paralog differences) and 1.46 points
  fewer on Illumina (where minimap2-pure-rs makes 2 wrong placements at MAPQ ≥ 20 and
  Wave none). On polished ONT and HiFi Wave places the most. The threshold-free
  ranking ("placed before the first wrong placement") is the fairer comparison; there
  Wave leads on HiFi and Illumina and trails by 0.27–0.39 points on raw and polished ONT.
* **RNA-seq: spliced since 2.3, still not a quantifier.** Before 2.3 Wave could not
  align across an intron; the RNA-seq genome rows of the 2.2 tables below describe that.
  `--splice` does (see *Wave 2.3: splice-aware mapping*). For transcript abundances Wave
  needs an EM step; with salmon's alignment mode it matches salmon's own estimates, but
  salmon and kallisto alone are 2.5–5.6× faster.
* **Splice mode: what was and was not tested.** All splice numbers come from simulated
  reads (`bench/rna/sim_rna.py`, `sim_rna_long.py`) of GENCODE chr21 transcripts: known
  junctions, uniform coverage, substitution-only short reads, uniform nanopore-like
  errors without homopolymer bias, no novel isoforms, no pre-mRNA, no adapters or
  poly(A) tails. Real libraries are harder for every tool. No annotation was given to
  any aligner, and Wave has no option to take one yet (HISAT2's
  `--known-splicesite-infile`, minimap2's `--junc-bed`). The junction database is
  learnt from the run itself, so a junction seen only in reads that overhang it by a
  few bases cannot be rescued, and on an exact tie between a known junction and an
  unspliced end Wave prefers the junction. Splice mode runs on one node (not with
  HydraMPP) and needs a writable temp directory (`--tmp-dir`) for the reads it
  re-examines (≈ 70 MB per million 150 bp reads, deleted at exit). Long-read
  `splice` mode was compared with minimap2 on one simulated error profile only.
* **Short-read memory.** Mapping Illumina reads from a prebuilt chr21 index, bowtie2
  (69 MB) and HISAT2 (70 MB) used slightly less memory than Wave 2.2 (73 MB), whose
  floor was its 62 MB index; Wave is 1.7× faster than HISAT2 and 11.6× faster than
  bowtie2 there. 2.3's bit-packed positions take 4.4 MB off that floor (not re-run for
  the DNA tables).
* **Ties between identical copies** are broken deterministically. Against the
  transcriptome Wave's primary lands on another gene for 3.5 % of reads (the others
  3.0 %), 99.9 % of them exact ties that an EM step resolves; for coverage in repeats a
  randomised choice, as bwa and bowtie2 make, would spread reads more evenly (not done).
* **Real reads vs chr21 alone**: most DG3e6 reads have no true locus on chr21 alone
  (~1.5 % of a human genome); "placed" rates describe repeat behaviour, not
  sensitivity.
* **bonefish has no short-read preset**; its Illumina numbers use its default `dna`
  preset and are outside its design. Illumina pairs are mapped as single-end by all
  three tools (Wave has no pairing/rescue yet).
* **Split indexes.** With default settings bonefish and minimap2-pure-rs could not
  index the 3.12 Gb set within the 5,976 MB job limit; their genome-scale numbers use
  `-I 600M --split-prefix` (map against each part, then merge). A split index can be
  made smaller still, trading time for memory; Wave always builds one whole-genome
  index (≈ 3.7 GB resident for 3.1 Gb).
* **Hardware**: one 2-vCPU (Xeon 2.1 GHz) / 8 GB VM, jobs capped at 5,976 MB, 2
  threads per tool, one job at a time, glibc malloc defaults (the sandbox's
  `MALLOC_MMAP_THRESHOLD_`/`MALLOC_TRIM_THRESHOLD_` tuning was removed for the final
  runs — it inflated every tool's peak RAM). HydraMPP host + client was tested over
  localhost TCP (byte-identical output); real multi-node and SLURM runs are untested.
* **References ≤ 2³² − 1 bases per index** (T2T is 3.1 Gb); larger genomes must be
  split, as with minimap2's default `-I 4G` batching.
* The 1.x HDC/LSH modules and the 1.x fitting-mode WFA (`wfa.rs`) are retained,
  compiled and unit-tested, but are not on the mapping path; the 2.2 gap-filling WFA is a
  separate global, banded kernel (`wfa_gap.rs`) used only with `--gap-fill wfa`.
  `wave gpu` is a CPU self-test of the 1.x batch-Hamming kernel (the CUDA backend was
  removed in 2.1 with the rest of the `unsafe` code).
  MSRV 1.75 is declared and checked with clippy; the build was tested with Rust 1.97
  (no 1.75 toolchain was reachable from this machine).

## 📚 Citation

```bibtex
@software{white_wave_2026,
  author  = {White III, Richard Allen},
  title   = {Wave: a minimizer-chained read mapper in pure Rust},
  version = {2.3.0},
  year    = {2026},
  url     = {https://github.com/raw-lab/wave},
  note    = {RAW Lab, UNC Charlotte. Multi-node execution via HydraMPP (Figueroa \& White)},
  license = {CC-BY-NC-4.0}
}
```

## ⚖️ License

Creative Commons **Attribution-NonCommercial 4.0** (CC-BY-NC-4.0).
© Richard Allen White III / RAW Lab. Commercial use requires a separate license.
