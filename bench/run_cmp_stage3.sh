#!/bin/bash
# Stage 3: RNA-seq comparison, then timing repeats of its quick jobs.
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
rm -f results_cmp_rna.jsonl results_cmp_rna_rep.jsonl
python3 runjobs.py jobs_cmp_rna.json results_cmp_rna.jsonl > cmp_rna.log 2>&1
python3 cmp_disk.py > /dev/null
python3 cmp_repeat.py results_cmp_rna.jsonl jobs_cmp_rna.json jobs_cmp_rna_rep.json 120 3
python3 runjobs.py jobs_cmp_rna_rep.json results_cmp_rna_rep.jsonl > cmp_rna_rep.log 2>&1
echo done >> cmp_rna_rep.log
