#!/usr/bin/env python3
"""Tables for the wide comparison (run_cmp.sh dna / rna), as Markdown for the README
and CSV files in cmp/ (one per table).

Reads results_cmp_dna.jsonl, results_cmp_rna.jsonl and results_cmp_disk.json
(cmp_disk.py, written while the index files still exist). End-to-end cost of a
two-step tool = its index-build command + its mapping command: wall times added,
peak memory the larger of the two."""
import csv, json, os, sys

os.chdir(os.path.dirname(os.path.abspath(__file__)))
os.makedirs("cmp", exist_ok=True)
jl = lambda p: {r["id"]: r for r in map(json.loads, open(p))} if os.path.exists(p) else {}
D, R = jl("results_cmp_dna.jsonl"), jl("results_cmp_rna.jsonl")
REP = {**jl("results_cmp_dna_rep.jsonl"), **jl("results_cmp_rna_rep.jsonl")}


def med(v):
    v = sorted(v)
    return v[len(v) // 2] if len(v) % 2 else (v[len(v) // 2 - 1] + v[len(v) // 2]) / 2


def timed(r):
    """A first-pass record with wall/peak replaced by the median of its timing repeats."""
    if not r:
        return r
    reps = [x for k, x in REP.items() if k.split("#r")[0] == r["id"] and x["exit"] == 0 and not x["timed_out"]]
    if not reps:
        return r
    return {**r, "wall_s": round(med([x["wall_s"] for x in reps]), 2), "peak_rss_mb": round(med([x["peak_rss_mb"] for x in reps]), 1),
            "runs": len(reps)}


D = {k: timed(v) for k, v in D.items()}
R = {k: timed(v) for k, v in R.items()}
DISK = json.load(open("results_cmp_disk.json")) if os.path.exists("results_cmp_disk.json") else {}
NAME = {"wave": "Wave 2.1", "bwa": "bwa 0.7.19", "bowtie2": "bowtie2 2.5.5", "hisat2": "HISAT2 2.2.3",
        "minimap2": "minimap2 2.31 (C)", "bonefish": "bonefish 0.5.0", "mm2pure": "minimap2-pure-rs 0.5.3",
        "salmon": "salmon 2.12.0", "salmon1": "salmon 1.10.3", "kallisto": "kallisto 0.52.0"}
ONE_STEP = {"wave", "minimap2", "bonefish", "mm2pure"}
out = []
P = out.append


def ok(r):
    return r and r["exit"] == 0 and not r["timed_out"]


def bold(vals, fmt, lower=True):
    real = [v for v in vals if v is not None]
    b = (min(real) if lower else max(real)) if real else None
    return [("—" if v is None else ("**" + fmt(v) + "**" if v == b else fmt(v))) for v in vals]


def write_csv(name, rows):
    if not rows:
        return
    with open(f"cmp/{name}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)


f2 = lambda x: f"{x:.2f}"
s2 = lambda x: f"{x:.2f} s"
mb = lambda x: f"{x:,.0f} MB"
pc = lambda x: f"{x:.2f} %"

# ============================ DNA ============================================
IDX = {"wave": "idx/wave/chr21", "bwa": "idx/bwa/chr21", "bowtie2": "idx/bowtie2/chr21", "hisat2": "idx/hisat2/chr21",
       "bonefish": "idx/bonefish/chr21"}
SETS = [("ill", "Illumina 150 bp (simulated, single-end)", ["wave", "bwa", "bowtie2", "hisat2", "minimap2", "bonefish", "mm2pure"]),
        ("ont_raw", "ONT raw (simulated)", ["wave", "bwa", "minimap2", "bonefish", "mm2pure"]),
        ("ont_pol", "ONT polished (simulated)", ["wave", "bwa", "minimap2", "bonefish", "mm2pure"]),
        ("hifi", "PacBio HiFi (simulated)", ["wave", "bwa", "minimap2", "bonefish", "mm2pure"]),
        ("real10k", "Real ONT, DG3e6 10k reads", ["wave", "bwa", "minimap2", "bonefish", "mm2pure"]),
        ("real200mb", "Real ONT, DG3e6 200 MB", ["wave", "bwa", "minimap2", "bonefish", "mm2pure"])]
MM2P = {"ill": "sr", "ont_raw": "map-ont", "ont_pol": "lr:hq", "hifi": "map-hifi", "real10k": "map-ont", "real200mb": "map-ont"}
MMPP = {"ill": "sr", "ont_raw": "map-ont", "ont_pol": "map-ont", "hifi": "map-hifi", "real10k": "map-ont", "real200mb": "map-ont"}


def dna_runs(sid, t):
    """(end-to-end (wall, rss), prebuilt (wall, rss), scored record)"""
    pre = D.get(f"pre/{t}/{sid}")
    if t in ONE_STEP:
        b = D.get(f"build/{t}/{sid}")
        e2e = (b["wall_s"], b["peak_rss_mb"]) if ok(b) else None
        return e2e, ((pre["wall_s"], pre["peak_rss_mb"]) if ok(pre) else None), b
    i = D.get(IDX[t])
    e2e = (i["wall_s"] + pre["wall_s"], max(i["peak_rss_mb"], pre["peak_rss_mb"])) if ok(i) and ok(pre) else None
    return e2e, ((pre["wall_s"], pre["peak_rss_mb"]) if ok(pre) else None), pre


if D:
    rows = []
    P("### DNA: speed and memory, GRCh38 chr21, 2 threads\n")
    P("*End to end* starts from the FASTA (bwa, bowtie2 and HISAT2: their index-build command plus the mapping "
      "command; the one-step mappers build the index inside the run). *Prebuilt*: mapping only. Bold = best in the row group.\n")
    P("| read set | mapper | end to end | peak RAM | prebuilt | peak RAM |")
    P("|---|---|---:|---:|---:|---:|")
    for sid, lab, tools in SETS:
        runs = {t: dna_runs(sid, t) for t in tools}
        cols = [[(runs[t][k][j] if runs[t][k] else None) for t in tools] for k in (0, 1) for j in (0, 1)]
        cells = [bold(cols[0], s2), bold(cols[1], mb), bold(cols[2], s2), bold(cols[3], mb)]
        for i, t in enumerate(tools):
            P(f"| {lab if i == 0 else ''} | {NAME[t]} | " + " | ".join(c[i] for c in cells) + " |")
            rows.append(dict(read_set=sid, mapper=NAME[t], e2e_wall_s=cols[0][i], e2e_peak_mb=cols[1][i],
                             prebuilt_wall_s=cols[2][i], prebuilt_peak_mb=cols[3][i]))
    P("")
    write_csv("dna_speed", rows)

    rows = []
    P("### DNA: accuracy on simulated reads (true origin known)\n")
    P("Correct = primary on the true strand, overlapping the true interval by ≥ 10 % of the shorter span. "
      "MAPQ scales differ between tools (bowtie2 tops out at 42, HISAT2 uses 0/1/60), so the threshold-free column — reads placed "
      "before the first wrong placement when placements are ranked by MAPQ — is the fairer comparison of confidence.\n")
    P("| read set | mapper | mapped | correct among mapped | placed at MAPQ ≥ 20 | wrong at MAPQ ≥ 20 | placed before the first wrong placement |")
    P("|---|---|---:|---:|---:|---:|---:|")
    for sid, lab, tools in SETS[:4]:
        ev = {t: dna_runs(sid, t)[2] for t in tools}
        get = lambda t, k: ev[t]["eval"][k] if ok(ev[t]) and "eval" in ev[t] else None
        ze = lambda t: ev[t]["evals"]["zero_error"]["zero_error_pct"] if ok(ev[t]) and "evals" in ev[t] else None
        cols = [[get(t, "mapped_pct") for t in tools], [get(t, "precision_pct") for t in tools], [get(t, "q20_pct") for t in tools],
                [get(t, "q20_wrong") for t in tools], [ze(t) for t in tools]]
        cells = [bold(cols[0], pc, False), bold(cols[1], pc, False), bold(cols[2], pc, False),
                 bold(cols[3], lambda x: f"{x:,}"), bold(cols[4], pc, False)]
        for i, t in enumerate(tools):
            P(f"| {lab if i == 0 else ''} | {NAME[t]} | " + " | ".join(c[i] for c in cells) + " |")
            rows.append(dict(read_set=sid, mapper=NAME[t], mapped_pct=cols[0][i], correct_of_mapped_pct=cols[1][i],
                             q20_pct=cols[2][i], q20_wrong=cols[3][i], zero_error_pct=cols[4][i]))
    P("")
    write_csv("dna_accuracy", rows)

    rows = []
    P("### DNA: real ONT reads (DG3e6) against chr21 — placement profile\n")
    P("Most of these reads come from elsewhere in the genome, so this shows how each mapper treats reads whose locus is absent; it is not a sensitivity measure.\n")
    P("| read set | mapper | placed at MAPQ ≥ 20 | placed at MAPQ < 20 | unplaced | median identity |")
    P("|---|---|---:|---:|---:|---:|")
    for sid, lab, tools in SETS[4:]:
        for i, t in enumerate(tools):
            r = dna_runs(sid, t)[2]
            e = r["eval"] if ok(r) and "eval" in r else None
            c = [f"{e['q20_pct']:.1f} %", f"{e['placed_lowq_pct']:.1f} %", f"{e['unplaced_pct']:.1f} %",
                 f"{e['median_identity']:.3f}" if e["median_identity"] is not None else "—"] if e else ["—"] * 4
            P(f"| {lab if i == 0 else ''} | {NAME[t]} | " + " | ".join(c) + " |")
            if e:
                rows.append(dict(read_set=sid, mapper=NAME[t], q20_pct=e["q20_pct"], placed_lowq_pct=e["placed_lowq_pct"],
                                 unplaced_pct=e["unplaced_pct"], median_identity=e["median_identity"]))
    P("")
    write_csv("dna_real", rows)

    rows = []
    P("### DNA: index build, GRCh38 chr21, 2 threads\n")
    P("| mapper | index | build time | peak RAM | on disk |")
    P("|---|---|---:|---:|---:|")
    order = [("wave", "idx/wave/chr21", "all presets"), ("bwa", "idx/bwa/chr21", "FM index"), ("bowtie2", "idx/bowtie2/chr21", "FM index"),
             ("hisat2", "idx/hisat2/chr21", "graph FM index"), ("minimap2", "idx/minimap2-sr/chr21", "sr"),
             ("minimap2", "idx/minimap2-map-ont/chr21", "map-ont"), ("minimap2", "idx/minimap2-lr:hq/chr21", "lr:hq / map-hifi"),
             ("bonefish", "idx/bonefish/chr21", "all presets"), ("mm2pure", "idx/mm2pure-sr/chr21", "sr"),
             ("mm2pure", "idx/mm2pure-map-ont/chr21", "map-ont"), ("mm2pure", "idx/mm2pure-map-hifi/chr21", "map-hifi")]
    vals = [(D.get(k), DISK.get(k)) for _, k, _ in order]
    cw = bold([r["wall_s"] if ok(r) else None for r, _ in vals], s2)
    cr = bold([r["peak_rss_mb"] if ok(r) else None for r, _ in vals], mb)
    cd = bold([d for _, d in vals], lambda x: f"{x:,.1f} MB")
    for i, (t, k, lab) in enumerate(order):
        P(f"| {NAME[t]} | {lab} | {cw[i]} | {cr[i]} | {cd[i]} |")
        rows.append(dict(mapper=NAME[t], index=lab, wall_s=vals[i][0]["wall_s"] if ok(vals[i][0]) else None,
                         peak_mb=vals[i][0]["peak_rss_mb"] if ok(vals[i][0]) else None, disk_mb=vals[i][1]))
    P("")
    write_csv("dna_index", rows)

# ============================ RNA ============================================
if R:
    rows = []
    P("### RNA-seq: transcript quantification, GENCODE chr21 transcriptome (3,142 transcripts), 1,000,000 reads\n")
    P("Truth = reads simulated per transcript. Spearman and MARD (mean of |est − true| / (est + true)) over all "
      "transcripts; *within 10 %* over expressed transcripts. Aligner rows feed their alignments (`-N/-k 100`, `-a`) to "
      "salmon 2.12.0's alignment-mode EM; *primary only* counts each read's primary alignment, without EM. Time and memory "
      "are for quantification from a prebuilt index (aligner rows: alignment + salmon).\n")
    P("| pipeline | Spearman (transcripts) | MARD (transcripts) | within 10 % (transcripts) | Spearman (genes) | MARD (genes) | wall | peak RAM |")
    P("|---|---:|---:|---:|---:|---:|---:|---:|")
    pipes = [("salmon 2.12.0", ["rna/quant/salmon"], None), ("salmon 1.10.3", ["rna/quant/salmon1"], None),
             ("kallisto 0.52.0", ["rna/quant/kallisto"], None)]
    for t in ["wave", "bowtie2", "bwa", "minimap2", "mm2pure"]:
        pipes.append((f"{NAME[t]} + salmon", [f"rna/txmap/{t}", f"rna/txquant/{t}+salmon"], None))
    for t in ["wave"]:
        pipes.append((f"{NAME[t]}, primary only", [f"rna/txmap/{t}"], "primary_counts"))
    vals = []
    for lab, ids, alt in pipes:
        rs = [R.get(i) for i in ids]
        if not all(ok(r) for r in rs):
            vals.append(None); continue
        q = rs[0]["evals"][alt] if alt else rs[-1]["eval"]
        vals.append(dict(label=lab, tx=q["transcript"], gene=q["gene"], wall=sum(r["wall_s"] for r in rs),
                         rss=max(r["peak_rss_mb"] for r in rs)))
    g = lambda f: [f(v) if v else None for v in vals]
    cols = [bold(g(lambda v: v["tx"]["spearman"]), lambda x: f"{x:.4f}", False), bold(g(lambda v: v["tx"]["mard"]), lambda x: f"{x:.4f}"),
            bold(g(lambda v: v["tx"]["within10_pct"]), pc, False), bold(g(lambda v: v["gene"]["spearman"]), lambda x: f"{x:.4f}", False),
            bold(g(lambda v: v["gene"]["mard"]), lambda x: f"{x:.4f}"), bold(g(lambda v: v["wall"]), s2), bold(g(lambda v: v["rss"]), mb)]
    for i, (lab, _, _) in enumerate(pipes):
        P(f"| {lab} | " + " | ".join(c[i] for c in cols) + " |")
        if vals[i]:
            v = vals[i]
            rows.append(dict(pipeline=lab, tx_spearman=v["tx"]["spearman"], tx_mard=v["tx"]["mard"], tx_within10_pct=v["tx"]["within10_pct"],
                             gene_spearman=v["gene"]["spearman"], gene_mard=v["gene"]["mard"], wall_s=round(v["wall"], 2), peak_mb=v["rss"]))
    P("")
    write_csv("rna_quant", rows)

    rows = []
    P("### RNA-seq: transcriptome index build\n")
    P("| tool | build time | peak RAM | on disk |")
    P("|---|---:|---:|---:|")
    ids = [("salmon", "rna/idx/salmon/tx"), ("salmon1", "rna/idx/salmon1/tx"), ("kallisto", "rna/idx/kallisto/tx"), ("wave", "rna/idx/wave/tx"),
           ("bowtie2", "rna/idx/bowtie2/tx"), ("bwa", "rna/idx/bwa/tx"), ("minimap2", "rna/idx/minimap2/tx"), ("mm2pure", "rna/idx/mm2pure/tx")]
    vals = [(R.get(k), DISK.get(k)) for _, k in ids]
    cw = bold([r["wall_s"] if ok(r) else None for r, _ in vals], s2)
    cr = bold([r["peak_rss_mb"] if ok(r) else None for r, _ in vals], mb)
    cd = bold([d for _, d in vals], lambda x: f"{x:,.1f} MB")
    for i, (t, k) in enumerate(ids):
        P(f"| {NAME[t]} | {cw[i]} | {cr[i]} | {cd[i]} |")
        rows.append(dict(tool=NAME[t], wall_s=vals[i][0]["wall_s"] if ok(vals[i][0]) else None,
                         peak_mb=vals[i][0]["peak_rss_mb"] if ok(vals[i][0]) else None, disk_mb=vals[i][1]))
    P("")
    write_csv("rna_index", rows)

    rows = []
    P("### RNA-seq: reads aligned to the transcriptome — which transcript\n")
    P("A read usually fits several isoforms equally well, so *right transcript* for a primary alignment is partly a coin flip; *right gene* is the cleaner measure.\n")
    P("| aligner | mapped | right gene | right transcript | alignments per mapped read | wall | peak RAM |")
    P("|---|---:|---:|---:|---:|---:|---:|")
    tools = ["wave", "bowtie2", "bwa", "minimap2", "mm2pure"]
    rs = [R.get(f"rna/txmap/{t}") for t in tools]
    e = [r["evals"]["txmap"] if ok(r) and "evals" in r else None for r in rs]
    cols = [bold([x["mapped_pct"] if x else None for x in e], pc, False), bold([x["gene_correct_pct"] if x else None for x in e], pc, False),
            bold([x["transcript_correct_pct"] if x else None for x in e], pc, False),
            [f"{x['alignments_per_mapped_read']:.2f}" if x else "—" for x in e],
            bold([r["wall_s"] if ok(r) else None for r in rs], s2), bold([r["peak_rss_mb"] if ok(r) else None for r in rs], mb)]
    for i, t in enumerate(tools):
        P(f"| {NAME[t]} | " + " | ".join(c[i] for c in cols) + " |")
        if e[i]:
            rows.append(dict(aligner=NAME[t], **e[i], wall_s=rs[i]["wall_s"], peak_mb=rs[i]["peak_rss_mb"]))
    P("")
    write_csv("rna_txmap", rows)

    rows = []
    P("### RNA-seq: reads aligned to the genome (chr21)\n")
    P("HISAT2 and minimap2 `splice:sr` are spliced aligners; Wave, bwa, bowtie2 and minimap2-pure-rs (`sr`) are not, so a read "
      "that crosses an exon junction can at best be split into pieces. *Bases placed* = share of all read bases aligned to their "
      "true genomic position (primary and supplementary alignments). No annotation was given to any tool.\n")
    P("| aligner | mapped | right locus | bases placed | spliced reads with exact junctions | wrong at MAPQ ≥ 20 | wall | peak RAM |")
    P("|---|---:|---:|---:|---:|---:|---:|---:|")
    tools = ["hisat2", "minimap2", "wave", "bwa", "bowtie2", "mm2pure"]
    rs = [R.get(f"rna/genome/{t}") for t in tools]
    e = [r["evals"]["genome"] if ok(r) and "evals" in r else None for r in rs]
    cols = [bold([x["mapped_pct"] if x else None for x in e], pc, False), bold([x["locus_correct_pct"] if x else None for x in e], pc, False),
            bold([x["bases_placed_pct"] if x else None for x in e], pc, False), bold([x["spliced_exact_pct"] if x else None for x in e], pc, False),
            bold([x["q20_wrong"] if x else None for x in e], lambda x: f"{x:,}"),
            bold([r["wall_s"] if ok(r) else None for r in rs], s2), bold([r["peak_rss_mb"] if ok(r) else None for r in rs], mb)]
    for i, t in enumerate(tools):
        lab = NAME[t] + (" (`splice:sr`)" if t == "minimap2" else "")
        P(f"| {lab} | " + " | ".join(c[i] for c in cols) + " |")
        if e[i]:
            rows.append(dict(aligner=lab, **e[i], wall_s=rs[i]["wall_s"], peak_mb=rs[i]["peak_rss_mb"]))
    P("")
    write_csv("rna_genome", rows)

print("\n".join(out))
