//! wave-core — pure-Rust alignment engine.
//!
//! Pipeline: read → info-rich seeds → HDC embedding → ANN (LSH) → top-K loci
//! → gap-affine wavefront alignment.
pub mod align;
pub mod ann;
pub mod cigar;
pub mod exec;
pub mod hdc;
pub mod index;
pub mod seed;
pub mod seq;
pub mod simd;
pub mod wfa;
