### Short reads: 1,000,000 × 150 bp RNA-seq, GRCh38 chr21, 2 threads

| aligner | wall | peak RAM | spliced reads with exact junctions | intron recall | intron precision | bases placed | right locus | wrong at MAPQ ≥ 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| HISAT2 2.2.3 | 14.66 s | 74.9 MB | 95.26 % | 95.55 % | 96.25 % | 97.29 % | 97.36 % | 313 |
| **Wave 2.3 `--splice`** | 7.84 s | 68.6 MB | 96.07 % | 96.27 % | 96.60 % | 97.47 % | 97.48 % | 80 |
| Wave 2.3 `--splice --single-pass` | 7.23 s | 67.4 MB | 67.23 % | 71.49 % | 96.67 % | 96.72 % | 97.48 % | 80 |
| Wave 2.3 unspliced | 11.25 s | 70.8 MB | 0.00 % | 0.00 % | 0.00 % | 93.44 % | 97.46 % | 0 |
| minimap2 2.31 (C) (`splice:sr`) | 33.28 s | 1,026 MB | 71.81 % | 75.62 % | 96.74 % | 96.86 % | 97.50 % | 5 |

### Long reads: 50,000 nanopore-like cDNA reads (≈ 7 % errors, mean 1.5 kb), same genome, 2 threads

| aligner | wall | peak RAM | mapped | intron recall (exact) | within 5 bp | intron precision | spliced reads, all junctions exact | exon-base recall | exon-base precision | wrong at MAPQ ≥ 20 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| HISAT2 2.2.3 | 44.27 s | 243 MB | 0.10 % | 0.01 % | 0.01 % | 88.46 % | 0.04 % | 0.01 % | 93.47 % | 1 |
| HISAT2 2.2.3, `--score-min L,0,-1.0` | 1563 s | 2,594 MB | 99.98 % | 4.78 % | 5.51 % | 31.55 % | 2.40 % | 8.32 % | 88.24 % | 3,133 |
| **Wave 2.3 `--splice`** | 21.39 s | 75.1 MB | 99.41 % | 93.41 % | 95.08 % | 95.59 % | 79.69 % | 98.11 % | 97.76 % | 8 |
| Wave 2.3 unspliced | 8.33 s | 71.7 MB | 98.11 % | 0.00 % | 0.00 % | 0.00 % | 0.00 % | 86.16 % | 96.05 % | 7 |
| minimap2 2.31 (C) (`splice`) | 232 s | 1,679 MB | 99.82 % | 92.39 % | 93.50 % | 96.38 % | 72.37 % | 97.96 % | 98.35 % | 6 |

### Index build, chr21, 2 threads

| index | wall | peak RAM |
|---|---:|---:|
| Wave `.wav2` (all presets, spliced or not) | 0.81 s | 144 MB |
| HISAT2 | 19.30 s | 212 MB |
| minimap2 `splice:sr` | 2.62 s | 591 MB |
| minimap2 `splice` | 2.77 s | 591 MB |
