### Wave 2.1 vs 2.2 (`--gap-fill dp`) vs 2.2 (`--gap-fill wfa`), prebuilt index, 2 threads

CPU time (user + system) and wall time = median of 5 rotating runs (blocking `wait4`, output discarded). 2.1 and 2.2 `dp` do identical work, so their difference is the run-to-run noise. *Gap filling* = thread time in between-anchor gap filling from one `WAVE_PROF=1` single-thread run per binary, and its share of all profiled stages.

| read set | CPU 2.1 | CPU 2.2 dp | CPU 2.2 wfa | wfa vs dp | dp vs 2.1 (noise) | wall 2.1 | wall 2.2 wfa | gap filling, share (dp) | gap filling dp → wfa | WFA gaps | handed to DP |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Illumina 150 bp | 1.43 s | 1.46 s | 1.45 s | -0.5 % | +2.1 % | 0.78 s | 0.78 s | 3.2 % | 0.035 → 0.042 s | 3,621 | 457 |
| ONT raw | 2.35 s | 2.40 s | 2.28 s | -5.3 % | +2.5 % | 1.24 s | 1.18 s | 25.7 % | 0.583 → 0.495 s | 79,349 | 736 |
| ONT polished | 1.49 s | 1.54 s | 1.44 s | -6.5 % | +3.3 % | 0.78 s | 0.76 s | 7.4 % | 0.082 → 0.080 s | 4,245 | 9 |
| PacBio HiFi | 2.22 s | 2.12 s | 2.17 s | +2.5 % | -4.5 % | 1.15 s | 1.13 s | 6.4 % | 0.117 → 0.113 s | 7,060 | 15 |
| Real ONT, 10,000 reads | 5.69 s | 5.85 s | 5.80 s | -0.8 % | +2.7 % | 2.91 s | 2.96 s | 30.5 % | 1.660 → 1.866 s | 10,615 | 3,141 |
| Real ONT, 47,994 reads | 14.50 s | 13.94 s | 14.45 s | +3.7 % | -3.9 % | 7.34 s | 7.30 s | 32.9 % | 4.710 → 4.671 s | 40,808 | 11,711 |
| RNA-seq vs transcriptome (-N 100) | 34.91 s | 34.00 s | 34.85 s | +2.5 % | -2.6 % | 17.79 s | 17.73 s | 3.3 % | 1.001 → 1.050 s | 43,382 | 4,430 |
| RNA-seq vs genome | 19.45 s | 19.31 s | 19.57 s | +1.3 % | -0.7 % | 10.04 s | 10.08 s | 1.2 % | 0.182 → 0.207 s | 9,678 | 1,291 |

### Gap kernel alone: ns per gap (2,000 random gaps × 10, ONT scoring, band as in the mapper)

| gap length | differences | banded DP | WFA | WFA speed-up |
|---:|---:|---:|---:|---:|
| 40 bp | 1 % | 79 ns | 86 ns | 0.92× |
| 40 bp | 3 % | 4,302 ns | 423 ns | 10.18× |
| 40 bp | 5 % | 4,481 ns | 425 ns | 10.55× |
| 40 bp | 10 % | 5,663 ns | 1,421 ns | 3.98× |
| 40 bp | 15 % | 5,896 ns | 2,947 ns | 2.00× |
| 100 bp | 1 % | 168 ns | 153 ns | 1.10× |
| 100 bp | 3 % | 16,409 ns | 976 ns | 16.80× |
| 100 bp | 5 % | 17,495 ns | 2,401 ns | 7.29× |
| 100 bp | 10 % | 21,137 ns | 7,916 ns | 2.67× |
| 100 bp | 15 % | 20,727 ns | 11,853 ns | 1.75× |
| 300 bp | 1 % | 81,399 ns | 1,207 ns | 67.42× |
| 300 bp | 3 % | 84,984 ns | 7,109 ns | 11.96× |
| 300 bp | 5 % | 88,696 ns | 23,676 ns | 3.75× |
| 300 bp | 10 % | 101,922 ns | 37,548 ns | 2.71× |
| 300 bp | 15 % | 91,482 ns | 63,199 ns | 1.45× |
