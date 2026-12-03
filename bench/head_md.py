#!/usr/bin/env python3
"""README benchmark headline, computed from the same dash/*.csv files as the tables."""
import csv, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
L = lambda n: list(csv.DictReader(open(f"dash/{n}.csv")))
runs = L("mapping_runs"); R = {r["run"]: r for r in runs}
S = {r["key"]: r for r in L("scale_mapping")}; I = {r["key"]: r for r in L("index_builds")}
A = L("accuracy_sim"); V = {r["key"]: r for r in L("wave_versions")}
sets = list(dict.fromkeys(r["read_set"] for r in runs))
fast = sum(all(float(R[f"{s}/wave/{m}"]["wall_s"]) <= float(R[f"{s}/{o}/{m}"]["wall_s"]) for o in ["bonefish", "mm2pure"]) for s in sets for m in ["build", "pre"])
lean = sum(all(float(R[f"{s}/wave/{m}"]["peak_ram_mb"]) <= float(R[f"{s}/{o}/{m}"]["peak_ram_mb"]) for o in ["bonefish", "mm2pure"]) for s in sets for m in ["build", "pre"])
w, b, m = (R[f"real200mb/{x}/build"] for x in ["wave", "bonefish", "mm2pure"])
f = lambda r, k, d=2: f"{float(r[k]):,.{d}f}"
acc = {(a["read_set"], a["mapper_id"]): a for a in A}
wrong = {x: sum(int(a["mapq20_wrong"]) for a in A if a["mapper_id"] == x) for x in ["wave", "bonefish", "mm2pure"]}
z = lambda s, x: float(acc[(s, x)]["zero_error_pct"])
tw = S["t2t/wave/built on the fly/default"]; tb = S["t2t/bonefish/built on the fly/-I 600M split index"]; tm = S["t2t/mm2pure/built on the fly/-I 600M split index"]
ill1, ill2 = V["ill_20k/1.2.0"], V["ill_20k/2.1.0"]
import json
TI = json.load(open("results_ties.json"))
n_mis = sum(t["wave_wrong_other_right"] for t in TI.values())
n_tie = sum(t["tie"] for t in TI.values())
max_mq = max(t["max_mapq"] for t in TI.values())
lower = sum(t["true_locus_scores_lower"] for t in TI.values())
higher = sum(t["true_locus_scores_higher"] for t in TI.values())
absent = sum(t["true_locus_not_among_alternatives"] for t in TI.values())
assert higher == 0, "a read whose true locus outscores Wave's pick: the claim below would be false"
assert all(t["true_locus_not_among_alternatives"] == 0 for k, t in TI.items() if k != "ill"), "text names Illumina"
RR = [json.loads(l) for l in open("results_t2t_idx_rerun.jsonl")] if os.path.exists("results_t2t_idx_rerun.jsonl") else []
ws = sorted("%.1f" % r["wall_s"] for r in RR)
walls = (", ".join(ws[:-1]) + " and " + ws[-1]) if len(ws) > 1 else "".join(ws)
rer = f"; median of {dict(enumerate(['no', 'one', 'two', 'three'])).get(len(RR), len(RR))} standalone runs: {walls} s" if RR else ""
gap = max(max(float(acc[(s_, x)]["correct_of_mapped_pct"]) for x in ["wave", "bonefish", "mm2pure"]) - float(acc[(s_, "wave")]["correct_of_mapped_pct"]) for s_ in dict.fromkeys(a_["read_set"] for a_ in A))
print(f"""Measured on one 2-vCPU / 8 GB cloud VM, 2 threads per tool, one job at a time, glibc
malloc defaults, jobs capped at 5,976 MB (20 November). Wave's rows were measured again on 25 November
with the final 2.1 binary on the same VM type, where no cap was set; Wave's peaks are far below it. Every table below is generated from the same
CSV files as the interactive benchmark report (`bench/dash/`, `bench/tables_md.py`).

* **Speed and memory.** Wave 2.1 is the fastest of the three in {fast} of {2 * len(sets)} runs (6 read
  sets × index built on the fly or prebuilt) and uses the least memory in {lean} of {2 * len(sets)}. On
  the 47,994 real DG3e6 reads (index built on the fly): **{f(w,'wall_s')} s / {f(w,'peak_ram_mb',0)} MB**
  vs bonefish {f(b,'wall_s')} s / {f(b,'peak_ram_mb',0)} MB and minimap2-pure-rs
  {f(m,'wall_s')} s / {f(m,'peak_ram_mb',0)} MB.
* **Genome scale (3.12 Gb, T2T-CHM13-sized).** Wave builds one whole-genome index in
  {f(I['t2t/wave'],'wall_s',1)} s at {f(I['t2t/wave'],'peak_ram_mb',0)} MB peak (index file written{rer}),
  and maps 10,000 real reads end to end (index built in the run) in
  **{f(tw,'wall_s',1)} s / {f(tw,'peak_ram_mb',0)} MB**, or {f(S['t2t/wave/prebuilt/default'],'wall_s',1)} s from the prebuilt index. With default settings
  bonefish and minimap2-pure-rs were killed at the memory limit while indexing; with
  split indexes (`-I 600M`) they took {f(tb,'wall_s',1)} s / {f(tb,'peak_ram_mb',0)} MB and {f(tm,'wall_s',1)} s / {f(tm,'peak_ram_mb',0)} MB.
  Run to run, wall times at this scale move by several seconds (bonefish's split run
  took 54.1 s in the 2.0.0 run).
* **Accuracy.** Wave makes no wrong placement at MAPQ ≥ 20 on any simulated set
  (bonefish {wrong['bonefish']}, minimap2-pure-rs {wrong['mm2pure']}). Ranking placements by MAPQ, Wave places the most reads
  before its first wrong one on HiFi ({z('hifi','wave'):.2f} % vs {z('hifi','bonefish'):.2f} / {z('hifi','mm2pure'):.2f} %) and Illumina ({z('ill','wave'):.2f} % vs
  {z('ill','bonefish'):.2f} %; minimap2-pure-rs has a wrong placement even at MAPQ 60). On raw ONT
  minimap2-pure-rs places {z('ont_raw','mm2pure') - z('ont_raw','wave'):.2f} points more before its first error, and on polished ONT
  bonefish and minimap2-pure-rs place {z('ont_pol','bonefish') - z('ont_pol','wave'):.2f}–{z('ont_pol','mm2pure') - z('ont_pol','wave'):.2f} points more. "Correct among mapped" is
  within {gap:.2f} points of the best mapper everywhere. Every read Wave misplaces where bonefish
  or minimap2-pure-rs is right ({n_mis:,} across the four sets) sits at MAPQ ≤ {max_mq}, and for
  {n_tie:,} of them Wave's own alignment to the true locus scores exactly what its pick scores —
  identical copies, where the pick is a coin flip for any mapper. (The other {lower + absent}: {lower} where
  Wave's pick scores higher, {absent} Illumina reads in repeats with more copies than the 5
  alternatives Wave reports; none where the true locus scores higher — `bench/ties.sh`.)
* **Wave 1.2.0 → 2.1.** On the same subsets 1.2.0 was killed at the memory limit on
  raw ONT, HiFi and the real reads; on Illumina 2.1 is {float(ill1['wall_s']) / float(ill2['wall_s']):.1f}× faster at
  1/{float(ill1['peak_ram_mb']) / float(ill2['peak_ram_mb']):.0f} of the memory with {ill2['mapq20_wrong']} instead of {ill1['mapq20_wrong']} wrong placements at MAPQ ≥ 20.
* **Safety.** No `unsafe` code in Wave (`#![forbid(unsafe_code)]` in each of its crates;
  dependencies such as rayon use it internally). Every data set, the 3.12 Gb reference
  included, maps under debug-build overflow checks with output identical to the release
  build; all SAM files of all three mappers pass the record-by-record checks.
""")
