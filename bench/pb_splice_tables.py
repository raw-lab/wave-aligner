#!/usr/bin/env python3
"""Markdown tables for the Wave 2.3 splice benchmark (results_splice*.jsonl).

Wall time: median of the timing repeats (output to /dev/null) for jobs under
120 s, else the single scored run (which wrote its SAM to disk). Peak RAM: the
largest over all runs of the job."""
import json, statistics, sys, os

here = os.path.dirname(os.path.abspath(__file__))
first = {r["id"]: r for r in map(json.loads, open(os.path.join(here, "results_splice.jsonl")))}
reps = {}
rp = os.path.join(here, "results_splice_rep.jsonl")
if os.path.exists(rp):
    for r in map(json.loads, open(rp)):
        base = r["id"].split("#")[0]
        reps.setdefault(base, []).append(r)


def timing(jid):
    r = first[jid]
    rs = [x for x in reps.get(jid, []) if x["exit"] == 0 and not x["timed_out"]]
    wall = statistics.median([x["wall_s"] for x in rs]) if rs else r["wall_s"]
    rss = max([r["peak_rss_mb"]] + [x["peak_rss_mb"] for x in rs])
    return wall, rss, len(rs)


def fmt_t(s):
    return f"{s:.2f} s" if s < 100 else f"{s:.0f} s"


def fmt_m(m):
    return f"{m:,.0f} MB" if m >= 100 else f"{m:.1f} MB"


NAMES = {
    "hisat2": "HISAT2 2.2.3",
    "wave23-splice": "**Wave 2.3 `--splice`**",
    "wave23-splice-1pass": "Wave 2.3 `--splice --single-pass`",
    "wave23-unspliced": "Wave 2.3 unspliced",
    "minimap2": "minimap2 2.31 (C)",
    "hisat2-relaxed": "HISAT2 2.2.3, `--score-min L,0,-1.0`",
}

out = []
out.append("### Short reads: 1,000,000 × 150 bp RNA-seq, GRCh38 chr21, 2 threads\n")
out.append("| aligner | wall | peak RAM | spliced reads with exact junctions | intron recall | intron precision | bases placed | right locus | wrong at MAPQ ≥ 20 |")
out.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
for t in ["hisat2", "wave23-splice", "wave23-splice-1pass", "wave23-unspliced", "minimap2"]:
    jid = f"rna-sr/{t}"
    if jid not in first:
        continue
    r = first[jid]
    g, j = r["evals"]["genome"], r["evals"]["junctions"]
    w, m, n = timing(jid)
    name = NAMES[t] + (" (`splice:sr`)" if t == "minimap2" else "")
    out.append(f"| {name} | {fmt_t(w)} | {fmt_m(m)} | {g['spliced_exact_pct']:.2f} % | {j['intron_recall_pct']:.2f} % | "
               f"{j['intron_precision_pct']:.2f} % | {g['bases_placed_pct']:.2f} % | {g['locus_correct_pct']:.2f} % | {g['q20_wrong']:,} |")
out.append("")
out.append("### Long reads: 50,000 nanopore-like cDNA reads (≈ 7 % errors, mean 1.5 kb), same genome, 2 threads\n")
out.append("| aligner | wall | peak RAM | mapped | intron recall (exact) | within 5 bp | intron precision | spliced reads, all junctions exact | exon-base recall | exon-base precision | wrong at MAPQ ≥ 20 |")
out.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
for t in ["hisat2", "hisat2-relaxed", "wave23-splice", "wave23-unspliced", "minimap2"]:
    jid = f"rna-lr/{t}"
    if jid not in first:
        continue
    r = first[jid]
    if r.get("timed_out"):
        out.append(f"| {NAMES[t]} | > {r['wall_s']:.0f} s (stopped) | — | — | — | — | — | — | — | — | — |")
        continue
    j = r["evals"]["junctions"]
    w, m, n = timing(jid)
    name = NAMES[t] + (" (`splice`)" if t == "minimap2" else "")
    out.append(f"| {name} | {fmt_t(w)} | {fmt_m(m)} | {j['mapped_pct']:.2f} % | {j['intron_recall_pct']:.2f} % | {j['intron_recall_5bp_pct']:.2f} % | "
               f"{j['intron_precision_pct']:.2f} % | {j['spliced_exact_pct']:.2f} % | {j['exon_base_recall_pct']:.2f} % | {j['exon_base_precision_pct']:.2f} % | {j['q20_wrong']:,} |")
out.append("")
out.append("### Index build, chr21, 2 threads\n")
out.append("| index | wall | peak RAM |")
out.append("|---|---:|---:|")
for jid, name in [("idx/wave23/genome", "Wave `.wav2` (all presets, spliced or not)"), ("idx/hisat2/genome", "HISAT2"),
                  ("idx/minimap2-splicesr/genome", "minimap2 `splice:sr`"), ("idx/minimap2-splice/genome", "minimap2 `splice`")]:
    if jid in first:
        w, m, n = timing(jid)
        out.append(f"| {name} | {fmt_t(w)} | {fmt_m(m)} |")
print("\n".join(out))
