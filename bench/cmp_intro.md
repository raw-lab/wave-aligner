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

