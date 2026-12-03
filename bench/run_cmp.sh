#!/bin/bash
# Wide comparison. `run_cmp.sh dna` or `run_cmp.sh rna`; run one at a time
# (sequential jobs, glibc malloc defaults).
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
python3 runjobs.py "jobs_cmp_$1.json" "results_cmp_$1.jsonl" > "cmp_$1.log" 2>&1
echo done >> "cmp_$1.log"
