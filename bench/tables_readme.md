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

