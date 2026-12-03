//! # wave-io
//!
//! Input/output for the Wave aligner:
//! - [`fastx`]: streaming, gzip-aware FASTA/FASTQ reader.
//! - [`sam`]: SAM text writer (header + records).
//! - [`bam`]: hand-rolled BGZF + BAM binary writer (no external htslib).
//! - [`counts`]: feature-count output (contig-level always; GFF3/BED optional).

#![forbid(unsafe_code)]

pub mod fastx;
pub mod sam;
pub mod bam;
pub mod counts;
pub mod rec;
