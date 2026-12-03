#!/usr/bin/env python3
"""README benchmark tables, generated from the same dash/*.csv files as the
report dashboard (so the two cannot disagree). Run after dash_data.py."""
import csv, os

os.chdir(os.path.dirname(os.path.abspath(__file__)))


def load(name):
    with open(f"dash/{name}.csv") as f:
        return list(csv.DictReader(f))


M = [("wave", "Wave 2.1"), ("bonefish", "bonefish 0.5.0"), ("mm2pure", "minimap2-pure-rs 0.5.3")]
out = []
P = out.append


def best_cells(vals, fmt, lower=True):
    real = [v for v in vals if v is not None]
    b = (min(real) if lower else max(real)) if real else None
    return [("**" + fmt(v) + "**" if v == b else fmt(v)) if v is not None else "—" for v in vals]


runs = load("mapping_runs")
R = {r["run"]: r for r in runs}
sets = []
for r in runs:
    if r["read_set"] not in [s[0] for s in sets]:
        sets.append((r["read_set"], r["read_set_label"], r["origin"], int(r["reads"]), float(r["read_mb"])))
P("### Speed and memory, GRCh38 chr21, 2 threads\n")
P("Bold = best. *On the fly* = the run starts from the FASTA (index built inside the run); *prebuilt* = index built beforehand.\n")
P("| read set | metric | " + " | ".join(n for _, n in M) + " |")
P("|---|---|" + "---:|" * len(M))
for sid, lab, origin, n, mb in sets:
    name = f"{lab} ({origin}, {n:,} reads, {mb:.1f} Mb)"
    for tag, ml in [("build", "wall, on the fly"), ("pre", "wall, prebuilt")]:
        v = [float(R[f"{sid}/{m}/{tag}"]["wall_s"]) for m, _ in M]
        P(f"| {name} | {ml} | " + " | ".join(best_cells(v, lambda x: f"{x:.2f} s")) + " |")
        name = ""
    for tag, ml in [("build", "peak RAM, on the fly"), ("pre", "peak RAM, prebuilt")]:
        v = [float(R[f"{sid}/{m}/{tag}"]["peak_ram_mb"]) for m, _ in M]
        P(f"| | {ml} | " + " | ".join(best_cells(v, lambda x: f"{x:,.0f} MB")) + " |")
P("")

acc = load("accuracy_sim")
P("### Accuracy on simulated reads (true origin known)\n")
P("Correct = primary on the true contig and strand, overlapping the true interval by ≥ 10 % of the shorter span. "
  "*Placed before the first wrong placement* ranks a mapper's placements by MAPQ and counts the reads above the lowest "
  "cut-off that still has no wrong one.\n")
P("| read set | metric | " + " | ".join(n for _, n in M) + " |")
P("|---|---|" + "---:|" * len(M))
for sid in dict.fromkeys(r["read_set"] for r in acc):
    rows = {r["mapper_id"]: r for r in acc if r["read_set"] == sid}
    lab = rows["wave"]["read_set_label"]
    for f, ml, lower, fm in [("correct_of_mapped_pct", "correct among mapped", False, lambda x: f"{x:.2f} %"),
                             ("mapq20_pct", "placed at MAPQ ≥ 20", False, lambda x: f"{x:.2f} %"),
                             ("mapq20_wrong", "wrong at MAPQ ≥ 20", True, lambda x: f"{x:.0f}"),
                             ("zero_error_pct", "placed before the first wrong placement", False, lambda x: f"{x:.2f} %")]:
        v = [float(rows[m][f]) for m, _ in M]
        P(f"| {lab} | {ml} | " + " | ".join(best_cells(v, fm, lower)) + " |")
        lab = ""
    if rows["wave"]["chimeras"]:
        v = [float(rows[m]["chimeras_split"]) for m, _ in M]
        n = int(rows["wave"]["chimeras"])
        P("| | chimeras split correctly | " + " | ".join(best_cells(v, lambda x: f"{x:.0f}/{n}", False)) + " |")
P("")

real = load("real_ont")
P("### Real ONT reads (DG3e6) against chr21 — placement profile\n")
P("Most reads have no true locus on chr21 alone (~1.5 % of a human genome); this shows how each mapper treats reads whose origin is absent, not sensitivity.\n")
P("| read set | metric | " + " | ".join(n for _, n in M) + " |")
P("|---|---|" + "---:|" * len(M))
for sid in dict.fromkeys(r["read_set"] for r in real):
    rows = {r["mapper_id"]: r for r in real if r["read_set"] == sid}
    lab = rows["wave"]["read_set_label"]
    for f, ml, fm in [("mapq20_pct", "placed at MAPQ ≥ 20", lambda x: f"{x:.1f} %"), ("mapq_lt20_pct", "placed at MAPQ < 20", lambda x: f"{x:.1f} %"),
                      ("unplaced_pct", "unplaced", lambda x: f"{x:.1f} %"), ("short_lt200_pct", "primary aligned < 200 bp", lambda x: f"{x:.1f} %"),
                      ("split_reads", "split reads", lambda x: f"{x:,.0f}"), ("median_identity", "median identity", lambda x: f"{x:.3f}")]:
        P(f"| {lab} | {ml} | " + " | ".join(fm(float(rows[m][f])) for m, _ in M) + " |")
        lab = ""
P("")

idx = {r["key"]: r for r in load("index_builds")}
P("### Index build, 2 threads\n")
P("| reference | metric | " + " | ".join(n for _, n in M) + " |")
P("|---|---|" + "---:|" * len(M))
for rid in ["chr21", "s347", "t2t"]:
    rows = [idx.get(f"{rid}/{m}") for m, _ in M]
    first = next(r for r in rows if r)
    lab = f"{first['reference']} ({float(first['reference_mb']):,.1f} Mb)"
    def cell(r, f, fm):
        if not r:
            return "—"
        if r["outcome"] != "built":
            return f"killed at {float(r['peak_ram_mb']):,.0f} MB" if f == "peak_ram_mb" else f"killed after {float(r['wall_s']):.1f} s"
        return fm(float(r[f]))
    for f, ml, fm in [("wall_s", "build time", lambda x: f"{x:.2f} s"), ("peak_ram_mb", "peak RAM", lambda x: f"{x:,.0f} MB"),
                      ("index_disk_mb", "index on disk", lambda x: f"{x:,.0f} MB")]:
        cells = [cell(r, f, fm) if not (f == "index_disk_mb" and r and r["outcome"] != "built") else "—" for r in rows]
        okv = [float(r[f]) if r and r["outcome"] == "built" and r[f] else None for r in rows]
        b = min([v for v in okv if v is not None], default=None)
        cells = ["**" + c + "**" if okv[i] is not None and okv[i] == b else c for i, c in enumerate(cells)]
        P(f"| {lab} | {ml} | " + " | ".join(cells) + " |")
        lab = ""
P("")
P("Killed = stopped by the kernel at the job memory limit (5,976 MB) with default settings.\n")

sm = load("scale_mapping")
P("### Mapping 10,000 real reads against the larger references\n")
P("| reference | mapper | index | setting | outcome | wall | peak RAM |")
P("|---|---|---|---|---|---:|---:|")
for r in sm:
    w = f"{float(r['wall_s']):.2f} s" if r["wall_s"] else "—"
    m = f"{float(r['peak_ram_mb']):,.0f} MB" if r["peak_ram_mb"] else "—"
    P(f"| {r['reference']} | {r['mapper']} | {r['index']} | {r['setting']} | {r['outcome']} | {w} | {m} |")
P("")

ver = load("wave_versions")
P("### Wave 1.2.0 → 2.1 on the same subsets (GRCh38 chr21, index built on the fly)\n")
P("| reads | Wave | outcome | wall | peak RAM | reads/s | placed at MAPQ ≥ 20 | wrong at MAPQ ≥ 20 |")
P("|---|---|---|---:|---:|---:|---:|---:|")
for r in ver:
    rps = f"{float(r['reads_per_s']):,.0f}" if r["reads_per_s"] else "—"
    q = f"{float(r['mapq20_pct']):.2f} %" if r["mapq20_pct"] else "—"
    wr = r["mapq20_wrong"] if r["mapq20_wrong"] else "—"
    P(f"| {r['subset_label']} | {r['version']} | {r['outcome']} | {float(r['wall_s']):.2f} s | {float(r['peak_ram_mb']):,.0f} MB | {rps} | {q} | {wr} |")
P("")

sc = load("sam_checks")
P("### SAM validation (all chr21 outputs)\n")
P("| mapper | SAM files | records checked | violations |")
P("|---|---:|---:|---:|")
for m, n in M:
    rows = [r for r in sc if r["mapper_id"] == m]
    P(f"| {n} | {len(rows)} | {sum(int(r['records']) for r in rows):,} | {sum(int(r['violations']) for r in rows)} |")
P("")
P("Checks per record: htslib-style decode, CIGAR query length = SEQ length, clips + aligned = read length, SEQ/QUAL = the read, exactly one primary per read, NM recount, SA present and listing exactly the other alignments.\n")

if os.path.exists("dash/checked_build.csv"):
    P("### Overflow-checked build (`--profile checked`: release speed, debug-build integer checks)\n")
    P("| data set | exit | SAM records | same as release build |")
    P("|---|---:|---:|---|")
    for r in load("checked_build"):
        P(f"| {r['label']} | {r['exit']} | {int(r['records']):,} | {r['identical']} |")
    P("")

if os.path.exists("dash/hydra_checks.csv"):
    P("### HydraMPP equivalence (raw ONT set, prebuilt chr21 index)\n")
    P("| run | wall | SHA-256 of SAM without `@PG` (first 16 hex) | same as plain |")
    P("|---|---:|---|---|")
    for r in load("hydra_checks"):
        P(f"| {r['mode']} | {float(r['wall_s']):.2f} s | `{r['sha256']}` | {r['identical']} |")
    P("")
print("\n".join(out))
