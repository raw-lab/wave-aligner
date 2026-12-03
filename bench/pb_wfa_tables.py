#!/usr/bin/env python3
"""Tables for the DP-vs-WFA comparison: results_pb_wfa.json (pb_wfa_time.py) and
pb_kernel.log (cargo test wfa_vs_dp_speed). Markdown to stdout, CSV to pb/."""
import csv, json, os, re

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.makedirs("pb", exist_ok=True)
R = json.load(open("results_pb_wfa.json"))
LAB = {"ill": "Illumina 150 bp", "ont_raw": "ONT raw", "ont_pol": "ONT polished", "hifi": "PacBio HiFi",
       "real10k": "Real ONT, 10,000 reads", "real200mb": "Real ONT, 47,994 reads",
       "rna_tx": "RNA-seq vs transcriptome (-N 100)", "rna_genome": "RNA-seq vs genome"}
rows = []
print("### Wave 2.1 vs 2.2 (`--gap-fill dp`) vs 2.2 (`--gap-fill wfa`), prebuilt index, 2 threads\n")
print("CPU time (user + system) and wall time = median of 5 rotating runs (blocking `wait4`, output discarded). "
      "2.1 and 2.2 `dp` do identical work, so their difference is the run-to-run noise. *Gap filling* = thread time in "
      "between-anchor gap filling from one `WAVE_PROF=1` single-thread run per binary, and its share of all profiled stages.\n")
print("| read set | CPU 2.1 | CPU 2.2 dp | CPU 2.2 wfa | wfa vs dp | dp vs 2.1 (noise) | wall 2.1 | wall 2.2 wfa | gap filling, share (dp) | gap filling dp → wfa | WFA gaps | handed to DP |")
print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
for k, lab in LAB.items():
    if k not in R:
        continue
    r = R[k]; m = r["median_s"]; c = r.get("median_cpu_s", {}); p = r["prof"]
    g = lambda v: p[v]["stages_s"].get("align gaps", 0.0)
    tot = sum(v for n, v in p["wave22dp"]["stages_s"].items() if not n.startswith("#"))
    share = g("wave22dp") / tot if tot else 0
    dw = (c["wave22wfa"] / c["wave22dp"] - 1) * 100
    dn = (c["wave22dp"] / c["wave21"] - 1) * 100
    print(f"| {lab} | {c['wave21']:.2f} s | {c['wave22dp']:.2f} s | {c['wave22wfa']:.2f} s | {dw:+.1f} % | {dn:+.1f} % | "
          f"{m['wave21']:.2f} s | {m['wave22wfa']:.2f} s | {share * 100:.1f} % | {g('wave22dp'):.3f} → {g('wave22wfa'):.3f} s | "
          f"{p['wave22wfa']['wfa_aligned']:,} | {p['wave22wfa']['wfa_declined']:,} |")
    rows.append(dict(read_set=k, cpu_21_s=c["wave21"], cpu_22dp_s=c["wave22dp"], cpu_22wfa_s=c["wave22wfa"], wfa_vs_dp_pct=round(dw, 2),
                     dp_vs_21_pct=round(dn, 2), wall_21_s=m["wave21"], wall_22dp_s=m["wave22dp"], wall_22wfa_s=m["wave22wfa"],
                     gap_dp_s=g("wave22dp"), gap_wfa_s=g("wave22wfa"), gap_share_dp=round(share, 4),
                     wfa_aligned=p["wave22wfa"]["wfa_aligned"], wfa_declined=p["wave22wfa"]["wfa_declined"],
                     wfa_work=p["wave22wfa"]["wfa_work"], dp_cells_dp=p["wave22dp"]["gap_dp_cells"], dp_cells_wfa=p["wave22wfa"]["gap_dp_cells"],
                     rss_21_mb=r["median_rss_mb"]["wave21"], rss_wfa_mb=r["median_rss_mb"]["wave22wfa"]))
with open("pb/wfa_end_to_end.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

krows = []
pat = re.compile(r"len +(\d+) edits +(\d+)%: DP +(\d+) ns/gap .*WFA +(\d+) ns/gap .*speedup ([0-9.]+)x")
if os.path.exists("pb_kernel.log"):
    for l in open("pb_kernel.log"):
        mm = pat.search(l)
        if mm:
            krows.append(dict(gap_bp=int(mm.group(1)), edits_pct=int(mm.group(2)), dp_ns=int(mm.group(3)), wfa_ns=int(mm.group(4)),
                              speedup=float(mm.group(5))))
if krows:
    print("\n### Gap kernel alone: ns per gap (2,000 random gaps × 10, ONT scoring, band as in the mapper)\n")
    print("| gap length | differences | banded DP | WFA | WFA speed-up |")
    print("|---:|---:|---:|---:|---:|")
    for r in krows:
        print(f"| {r['gap_bp']} bp | {r['edits_pct']} % | {r['dp_ns']:,} ns | {r['wfa_ns']:,} ns | {r['speedup']:.2f}× |")
    with open("pb/wfa_kernel.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(krows[0])); w.writeheader(); w.writerows(krows)
