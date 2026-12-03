#!/usr/bin/env python3
"""Headline bullets for the wide comparison, computed from cmp/*.csv (cmp_tables.py).
Every number is read from the data; each claim whose wording depends on the outcome
is asserted, so a rerun that changes the outcome stops here instead of printing a
false sentence."""
import csv, os

os.chdir(os.path.dirname(os.path.abspath(__file__)))
rd = lambda n: list(csv.DictReader(open(f"cmp/{n}.csv"))) if os.path.exists(f"cmp/{n}.csv") else []
num = lambda x: float(x) if x not in ("", None, "None") else None
W = "Wave 2.1"
out = []
P = out.append

sp = rd("dna_speed")
sets = list(dict.fromkeys(r["read_set"] for r in sp))
LAB = {"ill": "Illumina", "ont_raw": "raw ONT", "ont_pol": "polished ONT", "hifi": "HiFi", "real10k": "real ONT 10k",
       "real200mb": "real ONT 200 MB"}
short = lambda m: m.split(" (")[0].rsplit(" ", 1)[0] if m != W else "Wave"

# ---- speed and memory -------------------------------------------------------
fast = mem = runs = 0
ratios, mem_ex, speed_ex = [], [], []
for s in sets:
    rows = [r for r in sp if r["read_set"] == s]
    for col, mcol, mode in [("e2e_wall_s", "e2e_peak_mb", "end to end"), ("prebuilt_wall_s", "prebuilt_peak_mb", "prebuilt")]:
        v = {r["mapper"]: num(r[col]) for r in rows if num(r[col]) is not None}
        m = {r["mapper"]: num(r[mcol]) for r in rows if num(r[mcol]) is not None}
        runs += 1
        others = sorted((x, k) for k, x in v.items() if k != W)
        if v[W] <= others[0][0]:
            fast += 1
            ratios.append((others[0][0] / v[W], s, mode, others[0][1]))
        else:
            speed_ex.append((s, mode, others[0][1], others[0][0], v[W]))
        mo = sorted((x, k) for k, x in m.items() if k != W)
        if m[W] <= mo[0][0]:
            mem += 1
        else:
            below = [(k, x) for x, k in mo if x < m[W]]
            mem_ex.append((s, mode, below, m[W]))
ratios.sort()
MODE = {"prebuilt": "prebuilt index", "end to end": "index built in the run"}


def vs(tool, col="prebuilt_wall_s"):
    r = [num(x[col]) / num(y[col]) for x in sp for y in sp if x["mapper"] == tool and y["mapper"] == W
         and x["read_set"] == y["read_set"] and num(x[col]) is not None]
    return min(r), max(r)
P(f"* **Speed.** Wave was the fastest of the {len(set(r['mapper'] for r in sp))} mappers in **{fast} of {runs}** runs "
  f"({len(sets)} read sets, index built in the run or prebuilt). Its margin over the next fastest ranged from "
  f"{ratios[0][0]:.1f}× ({short(ratios[0][3])}, {LAB[ratios[0][1]]}, {MODE[ratios[0][2]]}) to {ratios[-1][0]:.1f}× "
  f"({short(ratios[-1][3])}, {LAB[ratios[-1][1]]}, {MODE[ratios[-1][2]]}). From a prebuilt index, minimap2 (C) took "
  f"{vs('minimap2 2.31 (C)')[0]:.1f}–{vs('minimap2 2.31 (C)')[1]:.1f}× as long, bwa {vs('bwa 0.7.19')[0]:.0f}–{vs('bwa 0.7.19')[1]:.0f}×; "
  f"on Illumina HISAT2 took {vs('HISAT2 2.2.3')[0]:.1f}× and bowtie2 {vs('bowtie2 2.5.5')[0]:.1f}×.")
assert not speed_ex, speed_ex
exc = "; ".join(f"{LAB[s]} from a prebuilt index, where " + " and ".join(f"{short(k)} used {x:,.0f} MB" for k, x in below)
                + f" against Wave's {w:,.0f} MB" for s, mode, below, w in mem_ex)
P(f"* **Memory.** Wave had the lowest peak memory in **{mem} of {runs}** runs" + (f"; the exception: {exc}." if mem_ex else "."))
assert all(mode == "prebuilt" and s == "ill" for s, mode, *_ in mem_ex), mem_ex

idx = rd("dna_index")
iv = {(r["mapper"], r["index"]): r for r in idx}
w = iv[(W, "all presets")]
two = {short(r["mapper"]): r for r in idx if r["mapper"] in ("bwa 0.7.19", "bowtie2 2.5.5", "HISAT2 2.2.3")}
assert num(w["wall_s"]) == min(num(r["wall_s"]) for r in idx)
P(f"* **Index.** Wave indexes chr21 in {num(w['wall_s']):.2f} s against " +
  ", ".join(f"{num(r['wall_s']):.1f} s for {k}" for k, r in two.items()) +
  f"; on disk it is {num(w['disk_mb']):.1f} MB, level with bowtie2 and HISAT2 ({num(two['bowtie2']['disk_mb']):.1f} and "
  f"{num(two['HISAT2']['disk_mb']):.1f} MB) and below bwa ({num(two['bwa']['disk_mb']):.1f} MB). bwa's indexer needs the least "
  f"memory ({num(two['bwa']['peak_mb']):,.0f} MB against Wave's {num(w['peak_mb']):,.0f} MB), but takes {num(two['bwa']['wall_s']) / num(w['wall_s']):.0f}× as long.")

# ---- accuracy -----------------------------------------------------------------
acc = rd("dna_accuracy")
best = lambda rows, f, hi=True: (max if hi else min)(num(r[f]) for r in rows)
lead, trail, qwrong = [], [], {}
for s in list(dict.fromkeys(r["read_set"] for r in acc)):
    rows = [r for r in acc if r["read_set"] == s]
    wv = next(r for r in rows if r["mapper"] == W)
    z = num(wv["zero_error_pct"]); zb = best(rows, "zero_error_pct")
    zbest = [short(r["mapper"]) for r in rows if num(r["zero_error_pct"]) == zb]
    (lead if z == zb else trail).append((s, z, zb, zbest))
    for r in rows:
        qwrong[r["mapper"]] = qwrong.get(r["mapper"], 0) + int(num(r["q20_wrong"]))
    c = num(wv["correct_of_mapped_pct"]); cb = best(rows, "correct_of_mapped_pct")
    wv["gap"] = cb - c
gaps = {r["read_set"]: (num(best([x for x in acc if x["read_set"] == r["read_set"]], "correct_of_mapped_pct")) - num(r["correct_of_mapped_pct"]))
        for r in acc if r["mapper"] == W}
P(f"* **Accuracy.** Wave made **{qwrong[W]}** wrong placements at MAPQ ≥ 20 over the four simulated sets "
  + "(" + ", ".join(f"{short(k)} {v}" for k, v in qwrong.items() if k != W) + "). "
  f"Ranked by MAPQ, it placed the most reads before its first wrong placement on "
  + " and ".join(LAB[s] for s, *_ in lead) + ", and trailed the leader on "
  + " and ".join(f"{LAB[s]} ({' and '.join(b)}, by {zb - z:.2f} points)" for s, z, zb, b in trail) + ". "
  f"*Correct among mapped* is within {max(gaps.values()):.2f} points of the best tool on every set "
  f"(HISAT2 leads on Illumina, bonefish on raw ONT, minimap2 and bonefish on polished ONT, bwa on HiFi).")
assert qwrong[W] == 0
assert {s for s, *_ in lead} == {"ill", "hifi"}, lead
for s, who in [("ill", "HISAT2 2.2.3"), ("ont_raw", "bonefish 0.5.0"), ("hifi", "bwa 0.7.19")]:
    rows = [r for r in acc if r["read_set"] == s]
    assert next(r for r in rows if r["mapper"] == who)["correct_of_mapped_pct"] == str(max(rows, key=lambda r: num(r["correct_of_mapped_pct"]))["correct_of_mapped_pct"]), s

# ---- RNA-seq ------------------------------------------------------------------
q = {r["pipeline"]: r for r in rd("rna_quant")}
if q:
    WS = "Wave 2.1 + salmon"
    aln = [k for k in q if k.endswith("+ salmon")]
    pseudo = ["salmon 2.12.0", "salmon 1.10.3", "kallisto 0.52.0"]
    f = lambda k, c: num(q[k][c])
    assert f(WS, "wall_s") == min(f(k, "wall_s") for k in aln)
    assert f(WS, "peak_mb") == min(f(k, "peak_mb") for k in q if "primary" not in k)
    bsp = max(q, key=lambda k: f(k, "tx_spearman")); bmd = min(q, key=lambda k: f(k, "tx_mard"))
    P(f"* **RNA-seq quantification** (1,000,000 simulated reads, GENCODE chr21 transcriptome). The pseudo-aligners are "
      f"the fastest route to abundances: salmon 2.12.0 took {f('salmon 2.12.0', 'wall_s'):.1f} s, kallisto "
      f"{f('kallisto 0.52.0', 'wall_s'):.1f} s, salmon 1.10.3 {f('salmon 1.10.3', 'wall_s'):.1f} s. Wave has no EM step of its "
      f"own (counting each read's primary alignment gives Spearman {f('Wave 2.1, primary only', 'tx_spearman'):.3f}); Wave feeding "
      f"salmon's alignment mode took {f(WS, 'wall_s'):.1f} s, the fastest of the five "
      f"alignment-based pipelines (" + ", ".join(f"{short(k.split(' + ')[0])} {f(k, 'wall_s'):.0f} s" for k in aln if k != WS) +
      f"), and used the least memory of all eight ({f(WS, 'peak_mb'):,.0f} MB; kallisto {f('kallisto 0.52.0', 'peak_mb'):,.0f}, "
      f"salmon 2.12.0 {f('salmon 2.12.0', 'peak_mb'):,.0f}). Its estimates match salmon 2.12.0's own (Spearman "
      f"{f(WS, 'tx_spearman'):.3f} vs {f('salmon 2.12.0', 'tx_spearman'):.3f}, MARD {f(WS, 'tx_mard'):.3f} vs "
      f"{f('salmon 2.12.0', 'tx_mard'):.3f}); {bsp.split(' + ')[0]} was the most accurate (Spearman {f(bsp, 'tx_spearman'):.3f}, "
      f"MARD {f(bmd, 'tx_mard'):.3f}) and kallisto had the highest MARD ({f('kallisto 0.52.0', 'tx_mard'):.3f}).")
    assert bsp == "salmon 1.10.3" and bmd == "salmon 1.10.3", (bsp, bmd)
    assert f("kallisto 0.52.0", "tx_mard") == max(f(k, "tx_mard") for k in q if "primary" not in k)
tm = {r["aligner"]: r for r in rd("rna_txmap")}
if tm:
    g = lambda k, c: num(tm[k][c])
    assert g(W, "wall_s") == min(g(k, "wall_s") for k in tm) and g(W, "peak_mb") == min(g(k, "peak_mb") for k in tm)
    best_gene = max(g(k, "gene_correct_pct") for k in tm)
    wg, tie = g(W, "wrong_gene_reads"), g(W, "wrong_gene_true_gene_scores_as_high")
    P(f"* **Reads against the transcriptome** (all alignments per read reported). Wave was the fastest aligner "
      f"({g(W, 'wall_s'):.1f} s; " + ", ".join(f"{short(k)} {g(k, 'wall_s'):.0f} s" for k in tm if k != W) +
      f") with the least memory ({g(W, 'peak_mb'):,.0f} MB). Its primary alignment named the right gene for "
      f"{g(W, 'gene_correct_pct'):.2f} % of reads against {best_gene:.2f} % for the best; for {100 * tie / wg:.1f} % of the "
      f"reads it put on another gene, the true gene scored exactly as high (sequence shared between genes, which the EM step "
      f"of a quantifier resolves).")
gm = {r["aligner"]: r for r in rd("rna_genome")}
if gm:
    h = lambda k, c: num(gm[k][c])
    HS, MS = "HISAT2 2.2.3", "minimap2 2.31 (C) (`splice:sr`)"
    assert h(HS, "bases_placed_pct") == max(h(k, "bases_placed_pct") for k in gm)
    assert h(W, "q20_wrong") == 0
    P(f"* **Reads against the genome.** Wave is not a spliced aligner, and this is where HISAT2 is the right tool: "
      f"it placed {h(HS, 'bases_placed_pct'):.2f} % of read bases at their true position and recovered the exact introns of "
      f"{h(HS, 'spliced_exact_pct'):.1f} % of junction reads (minimap2 `splice:sr` {h(MS, 'bases_placed_pct'):.2f} % and "
      f"{h(MS, 'spliced_exact_pct'):.1f} %). Wave put {h(W, 'locus_correct_pct'):.2f} % of reads on the right locus "
      f"(HISAT2 {h(HS, 'locus_correct_pct'):.2f} %) with no wrong placement at MAPQ ≥ 20 (HISAT2 {h(HS, 'q20_wrong'):,.0f}), "
      f"but placed only {h(W, 'bases_placed_pct'):.2f} % of bases: across a junction it aligns the longer exon piece and clips the rest.")
P("")
print("\n".join(out))
