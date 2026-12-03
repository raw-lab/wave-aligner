//! Wave — pure-Rust read aligner (library half of the `wave-aligner` crate;
//! the `wave` binary is the other half).
//!
//! Mapping pipeline: [`mmidx`] minimizer index → [`mapper`] chaining,
//! anchor-guided alignment ([`dp`], optionally [`wfa_gap`] for between-anchor
//! gaps) and MAPQ; [`splice`] adds intron-aware chaining, motif-aware junction
//! placement and junction-database rescue for RNA (`--splice`). [`io`] holds the FASTA/FASTQ reader and the SAM/BAM/count
//! writers; [`gpu`] the CPU batch-Hamming backend of the retained 1.x HDC/LSH
//! search. The 1.x HDC/LSH/fitting-WFA modules are retained and tested but are
//! not on the mapping path. No unsafe code.
#![forbid(unsafe_code)]

pub mod align;
pub mod ann;
pub mod cigar;
pub mod exec;
pub mod fxhash;
pub mod hdc;
pub mod index;
pub mod minimizer;
pub mod seed;
pub mod seq;
pub mod simd;
pub mod wfa;
pub mod dp;
pub mod wfa_gap;
pub mod mapper;
pub mod mmidx;
pub mod splice;
pub mod io;
pub mod gpu;
