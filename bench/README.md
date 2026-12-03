# Wave benchmark harness (2.1 release run, 2.2 application-note run)

Everything behind the numbers in the top-level README and the benchmark report:
the scripts, the raw results of the release run (`results_*.jsonl`, `results_*.json`,
`validation.json`), the per-table CSV files (`dash/`) and the run logs (`logs/`).

## Layout expected

```
ref/grch38_chr21.fa      reference for the accuracy/speed matrix (REF=…)
ref/scale347.fa          347 Mb scale set (SCALE_REF=…)
ref/t2tsize.fa           3.12 Gb set (T2T_REF=…) — use the real T2T-CHM13v2.0 FASTA here
chr21/*.fq, *.truth      simulated reads + truth:  python3 sim.py REF.fa chr21 1 DG3e6.fq.gz
chr21/*_1k|_300|_20k.*   subsets for the 1.2.0 stage + their truth:  python3 subset_truth.py
real/real10k.fq          the DG3e6 subsets (as attached), decompressed
real/real200mb.fq
real/real1k.fq           first 1,000 reads of real10k (1.2.0 vs 2.x stage)
```

`make_t2tsize.py` builds the synthetic 3.12 Gb set (chr21 + random sequence) used
when no real T2T FASTA is available; it measures cost, not accuracy.

## Run

```bash
export WAVE=/path/to/wave BONEFISH=/path/to/bonefish MM2PURE=/path/to/minimap2-pure-rs
export WAVE_V1=/path/to/wave-1.2.0          # optional: 1.2.0 vs 2.x stage
export WAVE_CHECKED=/path/to/target/checked/wave   # optional: cargo build --profile checked
export T2T_REF=/data/chm13v2.0.fa           # optional; default ref/t2tsize.fa
./run_bench.sh                               # ~30 min on 2 vCPUs; ends by writing
                                             # dash/*.csv, tables_readme.md, bench_head.md
```

* `runjobs.py` runs one job at a time and records wall time and peak RSS with `wait4`
  (`ru_maxrss`, MB = 2^20 bytes); `evalsam.py` scores SAM files (`truth`, `real`,
  `check` modes — see its docstring).
* `checked_run.sh` maps every data set with the overflow-checked build and compares
  its SAM (minus `@PG`) with the release build's → `results_checked.json`.
* `ties.sh` / `ties.py`: for every read Wave misplaces where bonefish or
  minimap2-pure-rs is right, Wave's MAPQ and what its own `-N 5` run scores at the
  true locus (equal = a tie between copies) → `results_ties.json`.
* `dash_data.py` → `dash/*.csv`; `tables_md.py` and `head_md.py` turn those into the
  README tables and headline, so the README and the report cannot disagree.
  `head_md.py` carries two remarks specific to this release run (the 2.0.0 bonefish
  time and the index-build reruns); edit them for a new run.

The release run removed the sandbox's `MALLOC_MMAP_THRESHOLD_`/`MALLOC_TRIM_THRESHOLD_`
so every tool ran with glibc defaults, and the container capped each job at 5,976 MB.

## Reruns in the release results

Every replaced record is kept, with a `note` on the record that replaced it.

| file | what |
|---|---|
| `results_final2_firstpass.jsonl` | the matrix as first run; the 347 Mb index builds of all three tools were rerun together (`results_s347_rerun.jsonl`) after Wave's index write stalled on the disk (15.67 s vs 4.98 s) |
| `results_final2_pre_srfix.jsonl`, `results_v1v2_pre_srfix.jsonl` | Wave's Illumina runs before the 2.1 short-read selection fix; the fix changes only `-p sr` output, and the final binary's long-read SAMs are byte-identical to those in the results |
| `results_t2t_idx_rerun_nov20.jsonl` | two standalone reruns of Wave's 3.12 Gb index build on 20 November (43.12 s, 46.10 s) |
| `*_pre_final.jsonl`, `results_idx_rep.jsonl`, `results_t2t_idx_rerun.jsonl` | Wave's rows before the final 2.1 binary (windowed pipeline, best secondary promoted, masked-read seeding); its index builds in that rerun stalled on the disk, so the 347 Mb and 3.12 Gb rows are the median of three standalone builds |
| `results_cmp_dna_firstpass.jsonl` | the wide comparison's DNA pass before Wave was rerun with the final binary and before bwa's Illumina SAM was rescored (bwa drops `/1` and `/2`) |
| `results_cmp_rna_genome_rescore.jsonl` | second runs of HISAT2, minimap2 and bwa against the genome, scored after the first scorer ran out of memory |

## Wide comparison (bwa, bowtie2, HISAT2, minimap2, salmon, kallisto)

```bash
export CMP_BIN=/path/to/env/bin          # bwa bowtie2 hisat2 minimap2 salmon kallisto
export SALMON1=/path/to/salmon-1.10.3/bin/salmon
python3 rna/sim_rna.py rna/ref/chr21.fa rna/ref/chr21.gtf rna/data 1000000 21
python3 cmp_jobs.py dna jobs_cmp_dna.json && python3 cmp_jobs.py rna jobs_cmp_rna.json
./run_cmp.sh dna                         # first pass: times + scores (≈ 1 h; bwa on real ONT is most of it)
python3 cmp_disk.py                      # index sizes, while the files exist
python3 cmp_repeat.py results_cmp_dna.jsonl jobs_cmp_dna.json jobs_cmp_dna_rep.json 120 3
python3 runjobs.py jobs_cmp_dna_rep.json results_cmp_dna_rep.jsonl
./run_cmp_stage3.sh                      # RNA-seq pass + its repeats
python3 cmp_tables.py > cmp_tables.md    # tables + cmp/*.csv
```

* `rna/sim_rna.py` simulates 150 bp single-end RNA-seq from the GENCODE chr21 annotation
  (nf-core scnanoseq test data: `reference/chr21.gtf`, `reference/chr21.fa`) with the
  transcript, genomic blocks and abundance of every read known; `rna/eval_rna.py` scores
  quantification (`quant`), transcriptome placement (`txmap`) and genome placement
  including junctions (`genome`).
* `cmp_repeat.py` queues every job of the first pass that took < 120 s three more times
  with output to `/dev/null`; `cmp_tables.py` reports the median of those three runs, and
  the single first-pass time for longer jobs (which wrote their SAM to disk).
* Two-step tools (bwa, bowtie2, HISAT2, salmon, kallisto) build their index as a separate
  command: their end-to-end cost is index build + mapping (times added, peak = the larger).

## Application-note benchmark (2.2: Wave 2.1, Wave 2.2 + WFA, bonefish, minimap2-pure-rs, minimap2, HISAT2, salmon, kallisto)

The numbers in the Bioinformatics Advances application note and in the README's
*Wave 2.2* section. Same machine, data and protocol as the wide comparison, with the
2.1.0 binary as the DP baseline and 2.2.0 run with `--gap-fill wfa`.

```bash
export WAVE21=/path/to/wave-2.1.0 WAVE22=/path/to/wave-2.2.0
export BONEFISH=/path/to/bonefish MM2PURE=/path/to/minimap2-pure-rs
export CMP_BIN=/path/to/env/bin          # minimap2 hisat2 hisat2-build salmon kallisto
export SALMON1=/path/to/salmon-1.10.3/bin/salmon
python3 pb_jobs.py dna jobs_pb_dna.json && python3 pb_jobs.py rna jobs_pb_rna.json
mkdir -p rna/data/chunks && split -l 400000 -d -a 2 --additional-suffix=.fq rna/data/reads.fq rna/data/chunks/reads_
./run_pb.sh first                        # first pass with scoring (≈ 40 min on 2 vCPUs)
./run_pb2.sh                             # timing repeats, DP-vs-WFA timing, WFA kernel benchmark (≈ 65 min)
python3 pb_disk.py                       # index sizes, while the files exist
python3 pb_tables.py > pb_tables.md      # tables + pb/*.csv
python3 pb_wfa_tables.py > pb_wfa_tables.md
val/run_val.sh                           # 2.2 dp == 2.1 byte for byte; 2.2 wfa keeps every placement
```

* `jobs_pb_rna.json` as shipped also holds `rna/txmap/bonefish-chunked`: bonefish's
  `tx` preset keeps every read's alignments in memory (≈ 0.9 GB per 100,000 reads) and
  was killed at 6.1 GB on the 1,000,000-read set, so it was also run on ten
  100,000-read chunks in sequence (wall times added, peak = the largest chunk). `pb_jobs.py`
  writes the job list without it.
* `pb_wfa_time.py` times Wave 2.1, 2.2 `--gap-fill dp` and 2.2 `--gap-fill wfa` from the
  prebuilt index, five rounds in rotating order with a blocking `wait4` (the job runner
  polls every 50 ms, too coarse for sub-second runs), then profiles one single-thread
  run of each (`WAVE_PROF=1`) for the gap-filling time and the WFA counters →
  `results_pb_wfa.json`.
* `pb_kernel.log` is `cargo test --release -p wave-core wfa_vs_dp_speed -- --ignored
  --nocapture`: both gap kernels on 2,000 random gaps per length and divergence.
* `val/run_val.sh` maps all eight read sets with 2.1.0, 2.2.0 `dp`, 2.2.0 `wfa` and the
  overflow-checked 2.2.0 `wfa` build, and `val/cmp_sam.py` compares them →
  `val/val.jsonl`.

* `run_pb3.sh` is the rerun after one fix to WFA mode: the per-read allowance counted the
  DP cells of *declined* WFA attempts as replaced, so noisy reads kept attempting WFA. Only
  cells WFA actually replaced now earn allowance (and the free allowance fell from 4,096
  to 1,024 work units). The Wave 2.2 + WFA rows of `results_pb_*.jsonl` and
  `results_pb_wfa.json` are from that rerun (`results_pb_*_wfa2*.jsonl`); the replaced
  records are in `results_pb_*_wfa_preallowfix.jsonl`, `results_pb_wfa_preallowfix.json`
  and `val/val_preallowfix.jsonl`. `--gap-fill dp` output is the same in both binaries.

## Wave 2.3 splice benchmark

`pb_splice_jobs.py` writes `jobs_splice.json`; `run_splice.sh` runs it with
`runjobs.py` (scored first pass) and the timing repeats (`cmp_repeat.py`, median of 3
for jobs under 120 s); `pb_splice_tables.py` renders `splice_tables.md` from
`results_splice.jsonl` and `results_splice_rep.jsonl`. Data: `rna/sim_rna.py` (1 M
short reads, as in 2.2) and `rna/sim_rna_long.py` (50,000 nanopore-like cDNA reads from
the same transcripts and TPMs: `sim_rna_long.py rna/ref/chr21.fa rna/ref/chr21.gtf
rna/data rna/long 50000 31`). Scoring: `rna/eval_rna.py genome` and
`rna/eval_rna_long.py` (interval-based, so it also works for reads with indels).
`val1c/` holds the single-crate byte-identity check against 2.2.0.
