//! Input/output for the Wave aligner (the 2.2 `wave-io` crate):
//! - [`fastx`]: streaming, gzip-aware FASTA/FASTQ reader.
//! - [`sam`]: SAM text writer (header + records).
//! - [`bam`]: hand-rolled BGZF + BAM binary writer (no external htslib).
//! - [`counts`]: feature-count output (contig-level always; GFF3/BED optional).


pub mod fastx;
pub mod sam;
pub mod bam;
pub mod counts;
pub mod rec;
