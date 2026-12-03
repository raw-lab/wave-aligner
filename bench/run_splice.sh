#!/bin/bash
# Wave 2.3 splice benchmark: first pass (scored), then timing repeats
# (median of 3 for jobs < 120 s). Sequential jobs, glibc malloc defaults, 2 threads.
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
rm -f results_splice.jsonl results_splice_rep.jsonl
python3 runjobs.py jobs_splice.json results_splice.jsonl > splice.log 2>&1
python3 cmp_repeat.py results_splice.jsonl jobs_splice.json jobs_splice_rep.json 120 3
python3 runjobs.py jobs_splice_rep.json results_splice_rep.jsonl > splice_rep.log 2>&1
echo SPLICE DONE >> splice_rep.log
