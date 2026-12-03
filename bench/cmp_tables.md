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

