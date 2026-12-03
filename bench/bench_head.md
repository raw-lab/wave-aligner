Measured on one 2-vCPU / 8 GB cloud VM, 2 threads per tool, one job at a time, glibc
malloc defaults, jobs capped at 5,976 MB (20 November). Wave's rows were measured again on 25 November
with the final 2.1 binary on the same VM type, where no cap was set; Wave's peaks are far below it. Every table below is generated from the same
CSV files as the interactive benchmark report (`bench/dash/`, `bench/tables_md.py`).

* **Speed and memory.** Wave 2.1 is the fastest of the three in 12 of 12 runs (6 read
  sets × index built on the fly or prebuilt) and uses the least memory in 12 of 12. On
  the 47,994 real DG3e6 reads (index built on the fly): **7.63 s / 135 MB**
  vs bonefish 12.36 s / 753 MB and minimap2-pure-rs
  62.90 s / 1,483 MB.
* **Genome scale (3.12 Gb, T2T-CHM13-sized).** Wave builds one whole-genome index in
  61.0 s at 3,808 MB peak (index file written; median of three standalone runs: 59.7, 61.0 and 63.3 s),
  and maps 10,000 real reads end to end (index built in the run) in
  **48.7 s / 3,808 MB**, or 6.8 s from the prebuilt index. With default settings
  bonefish and minimap2-pure-rs were killed at the memory limit while indexing; with
  split indexes (`-I 600M`) they took 49.7 s / 4,024 MB and 89.7 s / 5,726 MB.
  Run to run, wall times at this scale move by several seconds (bonefish's split run
  took 54.1 s in the 2.0.0 run).
* **Accuracy.** Wave makes no wrong placement at MAPQ ≥ 20 on any simulated set
  (bonefish 0, minimap2-pure-rs 2). Ranking placements by MAPQ, Wave places the most reads
  before its first wrong one on HiFi (97.40 % vs 96.80 / 96.80 %) and Illumina (91.75 % vs
  90.90 %; minimap2-pure-rs has a wrong placement even at MAPQ 60). On raw ONT
  minimap2-pure-rs places 0.27 points more before its first error, and on polished ONT
  bonefish and minimap2-pure-rs place 0.37–0.39 points more. "Correct among mapped" is
  within 0.21 points of the best mapper everywhere. Every read Wave misplaces where bonefish
  or minimap2-pure-rs is right (2,802 across the four sets) sits at MAPQ ≤ 3, and for
  2,787 of them Wave's own alignment to the true locus scores exactly what its pick scores —
  identical copies, where the pick is a coin flip for any mapper. (The other 15: 1 where
  Wave's pick scores higher, 14 Illumina reads in repeats with more copies than the 5
  alternatives Wave reports; none where the true locus scores higher — `bench/ties.sh`.)
* **Wave 1.2.0 → 2.1.** On the same subsets 1.2.0 was killed at the memory limit on
  raw ONT, HiFi and the real reads; on Illumina 2.1 is 7.2× faster at
  1/6 of the memory with 0 instead of 74 wrong placements at MAPQ ≥ 20.
* **Safety.** No `unsafe` code in Wave (`#![forbid(unsafe_code)]` in each of its crates;
  dependencies such as rayon use it internally). Every data set, the 3.12 Gb reference
  included, maps under debug-build overflow checks with output identical to the release
  build; all SAM files of all three mappers pass the record-by-record checks.

