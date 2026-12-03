### DNA: speed and memory, GRCh38 chr21, 2 threads

*End to end* starts from the FASTA (HISAT2: its index-build command plus the mapping command; the one-step mappers build the index inside the run). *Prebuilt*: mapping only. Bold = best in the row group.

| read set | mapper | end to end | peak RAM | prebuilt | peak RAM |
|---|---|---:|---:|---:|---:|
| Illumina 150 bp (simulated) | Wave 2.1 | **1.36 s** | **135 MB** | **0.86 s** | 73 MB |
|  | Wave 2.2 + WFA | **1.36 s** | 135 MB | **0.86 s** | 73 MB |
|  | bonefish 0.5.0 | 1.96 s | 538 MB | 1.31 s | 435 MB |
|  | minimap2-pure-rs 0.5.3 | 3.37 s | 393 MB | 2.36 s | 319 MB |
|  | minimap2 2.31 (C) | 3.37 s | 324 MB | 2.36 s | 234 MB |
|  | HISAT2 2.2.3 | 16.27 s | 192 MB | 1.00 s | **70 MB** |
| ONT raw (simulated) | Wave 2.1 | **1.71 s** | **135 MB** | 1.26 s | **82 MB** |
|  | Wave 2.2 + WFA | **1.71 s** | **135 MB** | **1.16 s** | 82 MB |
|  | bonefish 0.5.0 | 2.01 s | 376 MB | 1.62 s | 264 MB |
|  | minimap2-pure-rs 0.5.3 | 7.98 s | 476 MB | 7.07 s | 397 MB |
|  | minimap2 2.31 (C) | 6.73 s | 419 MB | 5.62 s | 340 MB |
| ONT polished (simulated) | Wave 2.1 | **1.31 s** | **135 MB** | **0.76 s** | **80 MB** |
|  | Wave 2.2 + WFA | **1.31 s** | 135 MB | 0.85 s | 82 MB |
|  | bonefish 0.5.0 | 1.91 s | 351 MB | 1.41 s | 240 MB |
|  | minimap2-pure-rs 0.5.3 | 8.48 s | 416 MB | 7.83 s | 337 MB |
|  | minimap2 2.31 (C) | 4.42 s | 288 MB | 3.77 s | 233 MB |
| PacBio HiFi (simulated) | Wave 2.1 | **1.66 s** | **135 MB** | **1.11 s** | **76 MB** |
|  | Wave 2.2 + WFA | 1.86 s | 135 MB | 1.21 s | 78 MB |
|  | bonefish 0.5.0 | 2.26 s | 387 MB | 1.71 s | 273 MB |
|  | minimap2-pure-rs 0.5.3 | 7.13 s | 375 MB | 6.37 s | 332 MB |
|  | minimap2 2.31 (C) | 5.67 s | 390 MB | 4.97 s | 334 MB |
| Real ONT, DG3e6, 10,000 reads | Wave 2.1 | **3.46 s** | **135 MB** | **3.06 s** | **87 MB** |
|  | Wave 2.2 + WFA | 3.67 s | 135 MB | 3.11 s | 90 MB |
|  | bonefish 0.5.0 | 5.43 s | 568 MB | 4.87 s | 456 MB |
|  | minimap2-pure-rs 0.5.3 | 26.79 s | 1,250 MB | 26.72 s | 1,164 MB |
|  | minimap2 2.31 (C) | 24.58 s | 1,335 MB | 23.13 s | 1,269 MB |
| Real ONT, DG3e6, 47,994 reads | Wave 2.1 | **7.83 s** | **135 MB** | **7.37 s** | **80 MB** |
|  | Wave 2.2 + WFA | 7.98 s | 135 MB | 8.03 s | 84 MB |
|  | bonefish 0.5.0 | 11.69 s | 758 MB | 11.39 s | 654 MB |
|  | minimap2-pure-rs 0.5.3 | 61.43 s | 1,480 MB | 63.56 s | 1,407 MB |
|  | minimap2 2.31 (C) | 52.55 s | 1,360 MB | 51.94 s | 1,325 MB |

### DNA: accuracy on simulated reads (true origin known)

Correct = primary on the true strand, overlapping the true interval by ≥ 10 % of the shorter span. MAPQ scales differ between tools (HISAT2 uses 0/1/60), so the threshold-free column — reads placed before the first wrong placement when placements are ranked by MAPQ — is the fairer comparison of confidence.

| read set | mapper | mapped | correct among mapped | placed at MAPQ ≥ 20 | wrong at MAPQ ≥ 20 | placed before the first wrong placement |
|---|---|---:|---:|---:|---:|---:|
| Illumina 150 bp (simulated) | Wave 2.1 | 99.97 % | 95.31 % | 90.81 % | **0** | **91.75 %** |
|  | Wave 2.2 + WFA | 99.97 % | 95.31 % | 90.81 % | **0** | **91.75 %** |
|  | bonefish 0.5.0 | 99.81 % | 95.31 % | 90.76 % | **0** | 90.90 % |
|  | minimap2-pure-rs 0.5.3 | **100.00 %** | 95.34 % | 92.27 % | 2 | 0.00 % |
|  | minimap2 2.31 (C) | **100.00 %** | 95.34 % | 92.27 % | 2 | 0.00 % |
|  | HISAT2 2.2.3 | 99.95 % | **95.42 %** | **92.45 %** | 9 | 0.00 % |
| ONT raw (simulated) | Wave 2.1 | 99.92 % | 96.83 % | 93.73 % | **0** | 94.45 % |
|  | Wave 2.2 + WFA | 99.92 % | 96.83 % | 93.73 % | **0** | 94.45 % |
|  | bonefish 0.5.0 | 99.50 % | **97.04 %** | 93.58 % | **0** | 94.30 % |
|  | minimap2-pure-rs 0.5.3 | **99.97 %** | 96.78 % | **94.18 %** | **0** | **94.72 %** |
|  | minimap2 2.31 (C) | **99.97 %** | 96.78 % | **94.18 %** | **0** | **94.72 %** |
| ONT polished (simulated) | Wave 2.1 | **100.00 %** | 97.17 % | **94.92 %** | **0** | 94.98 % |
|  | Wave 2.2 + WFA | **100.00 %** | 97.17 % | **94.92 %** | **0** | 94.98 % |
|  | bonefish 0.5.0 | **100.00 %** | **97.27 %** | 94.82 % | **0** | 95.35 % |
|  | minimap2-pure-rs 0.5.3 | **100.00 %** | 97.03 % | 94.67 % | **0** | **95.37 %** |
|  | minimap2 2.31 (C) | **100.00 %** | **97.27 %** | 94.82 % | **0** | 95.35 % |
| PacBio HiFi (simulated) | Wave 2.1 | **100.00 %** | **98.15 %** | **96.70 %** | **0** | **97.40 %** |
|  | Wave 2.2 + WFA | **100.00 %** | **98.15 %** | **96.70 %** | **0** | **97.40 %** |
|  | bonefish 0.5.0 | **100.00 %** | **98.15 %** | 96.00 % | **0** | 96.80 % |
|  | minimap2-pure-rs 0.5.3 | **100.00 %** | **98.15 %** | 96.00 % | **0** | 96.80 % |
|  | minimap2 2.31 (C) | **100.00 %** | **98.15 %** | 96.00 % | **0** | 96.80 % |

### DNA: real ONT reads (DG3e6) against chr21 — placement profile

Most of these reads come from elsewhere in the genome, so this shows how each mapper treats reads whose locus is absent; it is not a sensitivity measure.

| read set | mapper | placed at MAPQ ≥ 20 | placed at MAPQ < 20 | unplaced | median identity |
|---|---|---:|---:|---:|---:|
| Real ONT, DG3e6, 10,000 reads | Wave 2.1 | 6.1 % | 27.9 % | 66.0 % | 0.868 |
|  | Wave 2.2 + WFA | 6.1 % | 27.9 % | 66.0 % | 0.869 |
|  | bonefish 0.5.0 | 6.2 % | 24.8 % | 69.0 % | 0.881 |
|  | minimap2-pure-rs 0.5.3 | 7.7 % | 31.0 % | 61.3 % | 0.861 |
|  | minimap2 2.31 (C) | 7.7 % | 31.0 % | 61.3 % | 0.861 |
| Real ONT, DG3e6, 47,994 reads | Wave 2.1 | 5.9 % | 22.9 % | 71.2 % | 0.868 |
|  | Wave 2.2 + WFA | 5.9 % | 22.9 % | 71.2 % | 0.868 |
|  | bonefish 0.5.0 | 5.1 % | 20.3 % | 74.6 % | 0.880 |
|  | minimap2-pure-rs 0.5.3 | 6.4 % | 26.4 % | 67.2 % | 0.863 |
|  | minimap2 2.31 (C) | 6.4 % | 26.4 % | 67.2 % | 0.863 |

### DNA: index build, GRCh38 chr21, 2 threads

| mapper | index | build time | peak RAM | on disk |
|---|---|---:|---:|---:|
| Wave 2.1 | all presets | 0.71 s | **135 MB** | **59.3 MB** |
| Wave 2.2 + WFA | all presets | **0.66 s** | **135 MB** | **59.3 MB** |
| HISAT2 2.2.3 | graph FM index | 15.27 s | 192 MB | 59.6 MB |
| minimap2 2.31 (C) | sr | 1.46 s | 322 MB | 115.0 MB |
| minimap2 2.31 (C) | map-ont | 1.66 s | 344 MB | 123.0 MB |
| minimap2 2.31 (C) | lr:hq / map-hifi | 1.16 s | 221 MB | 77.7 MB |
| bonefish 0.5.0 | all presets | 1.00 s | 305 MB | 100.7 MB |
| minimap2-pure-rs 0.5.3 | sr | 1.26 s | 272 MB | 115.0 MB |
| minimap2-pure-rs 0.5.3 | map-ont | 1.36 s | 294 MB | 123.0 MB |
| minimap2-pure-rs 0.5.3 | map-hifi | 1.11 s | 170 MB | 77.7 MB |

### RNA-seq: transcript quantification, GENCODE chr21 transcriptome (3,142 transcripts), 1,000,000 reads

Truth = reads simulated per transcript. Spearman and MARD (mean of |est − true| / (est + true)) over all transcripts; *within 10 %* over expressed transcripts. Aligner rows feed their alignments (`-N/-k 100`, `-a`) to salmon 2.12.0's alignment-mode EM; *primary only* counts each read's primary alignment, without EM. Time and memory are for quantification from a prebuilt index (aligner rows: alignment + salmon).

| pipeline | Spearman (transcripts) | MARD (transcripts) | within 10 % (transcripts) | Spearman (genes) | MARD (genes) | wall | peak RAM |
|---|---:|---:|---:|---:|---:|---:|---:|
| salmon 2.12.0 | 0.8714 | 0.1717 | **49.46 %** | 0.9817 | 0.0286 | **3.51 s** | 101 MB |
| salmon 1.10.3 | **0.8861** | **0.1645** | 49.14 % | 0.9810 | **0.0272** | 8.13 s | 246 MB |
| kallisto 0.52.0 | 0.8767 | 0.2199 | 44.11 % | **0.9873** | 0.0340 | 6.83 s | 93 MB |
| Wave 2.1 + salmon | 0.8712 | 0.1762 | 47.54 % | 0.9869 | 0.0276 | 21.54 s | 80 MB |
| Wave 2.2 + WFA + salmon | 0.8712 | 0.1762 | 47.54 % | 0.9869 | 0.0276 | 21.44 s | 71 MB |
| bonefish 0.5.0 + salmon | — | — | — | — | — | — | — |
| bonefish 0.5.0 (10 × 100,000-read chunks) + salmon | 0.8754 | 0.1733 | 47.95 % | 0.9870 | 0.0273 | 53.46 s | 922 MB |
| minimap2 2.31 (C) + salmon | 0.8688 | 0.1773 | 47.17 % | 0.9870 | 0.0275 | 41.59 s | 880 MB |
| minimap2-pure-rs 0.5.3 + salmon | 0.8688 | 0.1773 | 47.17 % | 0.9870 | 0.0275 | 52.70 s | 2,752 MB |
| Wave 2.1, primary only | 0.5909 | 0.4333 | 20.65 % | 0.9557 | 0.0765 | 17.51 s | **24 MB** |

### RNA-seq: transcriptome index build

| tool | build time | peak RAM | on disk |
|---|---:|---:|---:|
| salmon 2.12.0 | 0.66 s | 128 MB | 6.8 MB |
| salmon 1.10.3 | 2.42 s | 43 MB | 8.8 MB |
| kallisto 0.52.0 | 2.92 s | 62 MB | **3.0 MB** |
| Wave 2.1 | **0.10 s** | **34 MB** | 6.4 MB |
| Wave 2.2 + WFA | 0.15 s | **34 MB** | 6.4 MB |
| bonefish 0.5.0 | 0.15 s | 54 MB | 15.2 MB |
| minimap2 2.31 (C) | 0.25 s | 42 MB | 12.7 MB |
| minimap2-pure-rs 0.5.3 | 0.20 s | 51 MB | 12.7 MB |

### RNA-seq: reads aligned to the transcriptome — which transcript

A read usually fits several isoforms equally well, so *right transcript* for a primary alignment is partly a coin flip; *right gene* is the cleaner measure.

| aligner | mapped | right gene | right transcript | alignments per mapped read | wall | peak RAM |
|---|---:|---:|---:|---:|---:|---:|
| Wave 2.1 | 99.91 % | 96.40 % | **53.36 %** | 8.93 | **17.51 s** | **24 MB** |
| Wave 2.2 + WFA | 99.91 % | 96.40 % | **53.36 %** | 8.93 | 17.76 s | 24 MB |
| bonefish 0.5.0 | — | — | — | — | — | — |
| bonefish 0.5.0 (10 × 100,000-read chunks) | **100.00 %** | **96.99 %** | 46.28 % | 8.27 | 49.19 s | 922 MB |
| minimap2 2.31 (C) | **100.00 %** | 96.98 % | 46.36 % | 9.10 | 37.12 s | 880 MB |
| minimap2-pure-rs 0.5.3 | **100.00 %** | 96.98 % | 46.36 % | 9.10 | 48.23 s | 2,752 MB |

### RNA-seq: reads aligned to the genome (chr21)

HISAT2, minimap2 and minimap2-pure-rs (`splice:sr`) and bonefish (`cdna`) are spliced aligners; Wave is not, so a read that crosses an exon junction can at best be split into pieces. *Bases placed* = share of all read bases aligned to their true genomic position (primary and supplementary alignments). No annotation was given to any tool.

| aligner | mapped | right locus | bases placed | spliced reads with exact junctions | wrong at MAPQ ≥ 20 | wall | peak RAM |
|---|---:|---:|---:|---:|---:|---:|---:|
| HISAT2 2.2.3 | 99.85 % | 97.36 % | **97.29 %** | **95.26 %** | 313 | 11.83 s | 75 MB |
| minimap2 2.31 (C) (`splice:sr`) | **100.00 %** | **97.50 %** | 96.86 % | 71.81 % | 5 | 33.39 s | 1,026 MB |
| minimap2-pure-rs 0.5.3 (`splice:sr`) | **100.00 %** | **97.50 %** | 96.86 % | 71.81 % | 5 | 38.75 s | 1,337 MB |
| bonefish 0.5.0 (`cdna`) | 99.99 % | 97.49 % | 96.91 % | 71.60 % | 8 | 33.53 s | 2,635 MB |
| Wave 2.1 | **100.00 %** | 97.46 % | 93.44 % | 0.00 % | **0** | 10.29 s | **75 MB** |
| Wave 2.2 + WFA | **100.00 %** | 97.46 % | 93.44 % | 0.00 % | **0** | **9.88 s** | 75 MB |

