#!/bin/bash
# Stage 3 (after the per-read WFA allowance fix): validation, Wave 2.2 + WFA rows
# of the benchmark (first pass + 3 timing repeats), DP-vs-WFA timing with CPU time.
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
val/run_val.sh > val/val.log 2>&1 && grep '^{' val/val.log > val/val.jsonl
python3 runjobs.py jobs_pb_dna_wfa2.json results_pb_dna_wfa2.jsonl > pb_dna_wfa2.log 2>&1
python3 runjobs.py jobs_pb_rna_wfa2.json results_pb_rna_wfa2.jsonl > pb_rna_wfa2.log 2>&1
python3 cmp_repeat.py results_pb_dna_wfa2.jsonl jobs_pb_dna_wfa2.json jobs_pb_dna_wfa2_rep.json 120 3
python3 cmp_repeat.py results_pb_rna_wfa2.jsonl jobs_pb_rna_wfa2.json jobs_pb_rna_wfa2_rep.json 120 3
python3 runjobs.py jobs_pb_dna_wfa2_rep.json results_pb_dna_wfa2_rep.jsonl > pb_dna_wfa2_rep.log 2>&1
python3 runjobs.py jobs_pb_rna_wfa2_rep.json results_pb_rna_wfa2_rep.jsonl > pb_rna_wfa2_rep.log 2>&1
python3 pb_wfa_time.py 5 results_pb_wfa.json > pb_wfa.log 2>&1
echo STAGE3 DONE >> pb_wfa.log
