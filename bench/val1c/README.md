# Single-crate check (2.2.0 workspace → 2.3.0 `wave-aligner`)

`run.sh` maps the eight benchmark read sets with the 2.2.0 workspace binary and the
2.3.0 single-crate binary (no `--splice`), with both gap kernels, and compares the
SAM output minus `@PG` (md5 in `md5_220_vs_230.txt`: all identical), the BAM records
of one set, and the `.wav2` index written from chr21 (identical). `timing.py` runs
commands alternately and reports medians: `timing_final.txt` (3 runs each, 2 threads)
shows the same speed and 4 MB less peak memory (bit-packed occurrence positions).
