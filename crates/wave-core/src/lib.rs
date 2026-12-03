//! wave-core — pure-Rust alignment engine.
//!
//! Mapping pipeline (2.0): `mmidx` minimizer index → `mapper` chaining,
//! anchor-guided alignment (`dp`, optionally `wfa_gap` for between-anchor
//! gaps) and MAPQ. The 1.x HDC/LSH/fitting-WFA modules are retained and tested
//! but are not on the mapping path. No unsafe code.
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
