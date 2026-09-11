<!-- markdownlint-disable MD033 MD041 -->
<pre>
 ██╗    ██╗ █████╗ ██╗   ██╗███████╗
 ██║    ██║██╔══██╗██║   ██║██╔════╝
 ██║ █╗ ██║███████║██║   ██║█████╗
 ██║███╗██║██╔══██║╚██╗ ██╔╝██╔══╝
 ╚███╔███╔╝██║  ██║ ╚████╔╝ ███████╗
  ╚══╝╚══╝ ╚═╝  ╚═╝  ╚═══╝  ╚══════╝   🌊
</pre>

# Wave — HDC-anchored wavefront aligner

![license](https://img.shields.io/badge/license-CC--BY--NC--4.0-blue)
![rust](https://img.shields.io/badge/rust-1.75%2B-orange)
![build](https://img.shields.io/badge/build-passing-brightgreen)
![tests](https://img.shields.io/badge/tests-50%20passing-brightgreen)
![pure rust](https://img.shields.io/badge/100%25-Rust-000000)
![SIMD](https://img.shields.io/badge/SIMD-AVX2-success)
![GPU](https://img.shields.io/badge/GPU-CUDA%20(opt--in)-76b900)

**Wave** is a 100% Rust read aligner for genomic, metagenomic, metatranscriptomic,
and pangenomic data. Instead of an FM-index/suffix-array seed-and-extend core, Wave
embeds informative seeds into **binary hyperdimensional vectors (HDC)**, indexes them
with a **bit-sampling LSH** approximate-nearest-neighbour structure, gathers the
top candidate loci by **diagonal anchor chaining**, and finishes each placement with
a **gap-affine wavefront alignment (WFA)**. It handles short and long reads, emits
**SAM/BAM** plus **feature counts**, and is built to scale across cores (rayon),
nodes (HydraMPP), and GPUs (CUDA).

---

## 🧬 Pipeline

```mermaid
flowchart LR
    R[Read] --> S[Info-rich seeds<br/>closed syncmers +<br/>entropy gate]
    S --> H[HDC embedding<br/>bipolar bundle → bits]
    H --> A[ANN search<br/>bit-sampling LSH<br/>+ multi-probe]
    A --> C[Top-K loci<br/>diagonal anchor chaining]
    C --> W[Wavefront alignment<br/>gap-affine WFA]
    W --> O[(SAM / BAM /<br/>feature counts)]

    subgraph Index[".wavx reference index"]
        Rf[Reference] --> Win[Tile into windows<br/>W=256, step=128]
        Win --> He[HDC embed each window]
        He --> Li[LSH tables]
    end
    Li -.candidates.-> A
```

---

## ✨ Features

- **Novel HDC + LSH seeding** — informative seeds (closed syncmers gated by
  dinucleotide Shannon entropy) projected into binary hypervectors; neighbours
  found by Hamming-LSH with radius-1 multi-probe.
- **Gap-affine wavefront alignment** — fitting/semi-global WFA with a Gotoh-DP
  ground-truth oracle in the test suite (4000-trial randomized fuzz).
- **Short *and* long reads** — one unified tile→anchor→chain→WFA path; presets
  `short` (Illumina-like) and `long` (ONT/PacBio-like).
- **SIMD** — AVX2 Mula-popcount Hamming with scalar fallback and runtime dispatch.
- **GPU (opt-in)** — `cudarc` NVRTC batch-Hamming kernel behind `--features cuda`,
  with transparent CPU fallback. *(Compiles; see caveats.)*
- **Distributed (opt-in)** — `Executor` trait with a `rayon` default and a
  HydraMPP adapter behind `--features hydra`.
- **Real output** — SAM text, a **hand-rolled BGZF/BAM** binary writer (no htslib),
  and contig- or feature-level (GFF3/BED) counts with `__ambiguous`/`__no_feature`.
- **Pure Rust** — no system zlib (miniz_oxide), no C aligner libraries.

---

## 🛠️ Build

```bash
# Default (CPU, rayon)
cargo build --release
# binary: target/release/wave

# With the CUDA batch-Hamming backend (needs an NVIDIA driver at runtime)
cargo build --release --features cuda

# With the HydraMPP distributed executor (needs the raw-lab hydra-mpp crate; see below)
cargo build --release --features hydra
```

MSRV is **Rust 1.75** (the `cuda-12040` cudarc feature ships prebuilt bindings, so no
CUDA toolkit is needed at build time). Production targets Rust 1.85+.

---

## 🚀 Usage

### 1 — Index a reference

```bash
wave index -r genome.fa -o genome.wavx \
    -k 15 -s 10 -w 256 --step 128 \
    --dim 1024 --tables 32 --bits 12 --probe 1 --entropy 1.0
```

### 2 — Align reads → SAM/BAM

```bash
# SAM to stdout
wave align -x genome.wavx reads.fq.gz > out.sam

# BAM, long-read preset, 16 threads
wave align -x genome.wavx ont.fq.gz -o out.bam --bam --preset long -t 16

# Build the index on the fly from FASTA (no .wavx step)
wave align -r genome.fa reads_R1.fq reads_R2.fq -o out.sam
```

Scoring/search knobs (override the preset): `-A` match reward, `-B` mismatch,
`-O` gap-open, `-E` gap-extend, `--top-k`, `--max-hits`, `--band`, `--max-div`,
`--min-seeds`, `--secondary`, `--eqx` (emit `=`/`X` instead of `M`).

### 3 — Feature counts

```bash
# Per-contig
wave count -x genome.wavx reads.fq -o contig_counts.tsv

# Per-feature from a GFF3 (or --bed)
wave count -x genome.wavx reads.fq --gff genes.gff3 -o gene_counts.tsv
```

### 4 — Backend self-test / benchmark

```bash
wave gpu -n 1000000 --dim 1024     # CPU; also runs the GPU if built with --features cuda
```

---

## 📤 Output

- **SAM** — spec header (`@HD/@SQ/@PG`), reverse-strand records written
  reference-oriented (SEQ revcomp, QUAL reversed), `NM:i:`/`AS:i:` tags.
- **BAM** — hand-rolled BGZF (gzip members with the `BC` subfield + 28-byte EOF
  marker), 4-bit packed sequence, raw-Phred qualities, BAI-style `reg2bin`.
- **Counts** — TSV with trailing `__unmapped` (contig mode) or
  `__no_feature`/`__ambiguous` (feature mode).

---

## 🧩 Architecture

| Crate | Role |
|-------|------|
| `wave-core` | seeds, HDC, LSH-ANN, WFA, indexing, orchestration, executor trait |
| `wave-io`   | gzip-aware FASTA/FASTQ reader, SAM + BGZF/BAM writers, counts |
| `wave-gpu`  | CPU batch-Hamming + optional CUDA kernel (`--features cuda`) |
| `wave-cli`  | `wave` binary: `index` / `align` / `count` / `gpu` |

---

## 📈 Status & honest caveats

This is a working, tested aligner core. Things you should know before trusting it
on production data:

- **Validation.** 50 unit/integration tests pass (incl. a 4000-trial WFA-vs-Gotoh-DP
  fuzz). End-to-end on synthetic data (200 reads × 150 bp vs a 2-contig reference):
  **197/200 mapped, 100% of mapped reads correctly placed**, zero mis-mappings;
  exact, reverse-complement, and 2 bp indel reads all 100%; reads with 3 substitutions
  in 150 bp were 47/50 (seed knock-out — tunable via `-k`, `--max-hits`, `--max-div`).
  The BAM was verified **byte-for-byte by an independent parser** (no samtools in the
  build environment), 200/200 records identical to the SAM.
- **GPU.** The `cuda` path **compiles** against `cudarc` 0.11 and is exercised by the
  `wave gpu` self-test, but it is **untested on real hardware** here (no GPU available),
  and the batch-Hamming kernel is **not yet wired into the ANN refine hot loop** — it is
  exposed as a standalone, drop-in primitive (the ANN refine *is* batch-Hamming). Wiring
  it into `align_read` is the next integration step.
- **HydraMPP.** The distributed `Executor` adapter is written but compiled only under
  `--features hydra`, which requires the `raw-lab/hydra-mpp` crate to be declared in
  `wave-core/Cargo.toml` (a commented template is in `exec.rs`). It is **wired but
  untested**; the default `rayon` path is the tested one.
- **WFA memory.** The wavefront uses full-matrix storage (O(*s* · width) in alignment
  cost *s*); very long, very noisy reads can be memory-hungry. Wave bounds this with a
  `--max-div` cost cap (placements exceeding it are abandoned → unmapped). A banded /
  low-memory WFA is future work.
- **Benchmarks.** The build/test environment is **single-core** (`nproc=1`), so no
  parallel scaling is demonstrated here; the rayon path is correct and order-preserving
  but unbenchmarked at scale. The CPU batch-Hamming primitive ran at ~57 M rows/s
  single-core (1024-bit vectors).

---

## 📚 Citation

```bibtex
@software{white_wave_2026,
  author  = {White III, Richard Allen},
  title   = {Wave: an HDC-anchored wavefront aligner in pure Rust},
  year    = {2026},
  url      = {https://github.com/raw-lab/wave},
  note    = {RAW Lab, UNC Charlotte},
  license = {CC-BY-NC-4.0}
}
```

---

## ⚖️ License

Creative Commons **Attribution-NonCommercial 4.0** (CC-BY-NC-4.0).
© Richard Allen White III / RAW Lab. Commercial use requires a separate license.
