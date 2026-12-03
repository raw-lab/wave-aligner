#!/bin/bash
# Stage 2 of the application-note benchmark: timing repeats (median of 3),
# precise Wave DP-vs-WFA timing with stage profiles, then the kernel
# microbenchmark. Sequential, glibc malloc defaults.
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
./run_pb.sh repeat
python3 pb_wfa_time.py 5 > pb_wfa.log 2>&1
(cd /home/claude/wave && cargo test --release -p wave-core wfa_vs_dp_speed -- --ignored --nocapture) > pb_kernel.log 2>&1
echo STAGE2 DONE >> pb_kernel.log
