#!/bin/bash
# Application-note benchmark. `run_pb.sh first` (DNA + RNA first pass, with
# scoring) or `run_pb.sh repeat` (timing repeats, median of 3 for jobs < 120 s).
# Sequential jobs, glibc malloc defaults, 2 threads per tool.
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
if [ "$1" = first ]; then
  python3 runjobs.py jobs_pb_dna.json results_pb_dna.jsonl > pb_dna.log 2>&1
  python3 runjobs.py jobs_pb_rna.json results_pb_rna.jsonl > pb_rna.log 2>&1
  echo FIRST DONE >> pb_rna.log
else
  python3 cmp_repeat.py results_pb_dna.jsonl jobs_pb_dna.json jobs_pb_dna_rep.json 120 3
  python3 cmp_repeat.py results_pb_rna.jsonl jobs_pb_rna.json jobs_pb_rna_rep.json 120 3
  python3 runjobs.py jobs_pb_dna_rep.json results_pb_dna_rep.jsonl > pb_dna_rep.log 2>&1
  python3 runjobs.py jobs_pb_rna_rep.json results_pb_rna_rep.jsonl > pb_rna_rep.log 2>&1
  echo REPEAT DONE >> pb_rna_rep.log
fi
