#!/usr/bin/env python3
"""Collect every benchmark result into the CSV files behind the report dashboard.

Reads the JSONL/JSON result files written by runjobs.py and the helper scripts,
writes dash/*.csv. Memory is ru_maxrss/1024, i.e. MiB, labelled MB throughout.
"""
import collections, csv, json, os, sys

os.chdir(os.path.dirname(os.path.abspath(__file__)))
OUT = "dash"
os.makedirs(OUT, exist_ok=True)


def jl(path):
    if not os.path.exists(path):
        return {}
    return {r["id"]: r for r in map(json.loads, open(path))}


def fq_stats(path):
    n = b = 0
    with open(path) as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                n += 1
                b += len(line) - 1
    return n, b


def fa_len(path):
    n = 0
    with open(path) as f:
        for line in f:
            if line[0] != ">":
                n += len(line.rstrip("\n"))
    return n


def write(name, cols, rows):
    with open(f"{OUT}/{name}.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for r in rows:
            w.writerow(["" if r.get(c) is None else r[c] for c in cols])
    print(f"{name}.csv: {len(rows)} rows")


def r2(x, d=2):
    return None if x is None else round(x, d)


MAPPERS = [("wave", "Wave 2.1"), ("bonefish", "bonefish 0.5.0"), ("mm2pure", "minimap2-pure-rs 0.5.3")]
MNAME = dict(MAPPERS)
SETS = [
    # id, label, origin, fastq, wave preset, bonefish preset, minimap2-pure-rs preset
    ("ont_raw", "ONT raw", "simulated", "chr21/ont_raw.fq", "ont", "dna", "map-ont"),
    ("ont_pol", "ONT polished", "simulated", "chr21/ont_pol.fq", "ont-hq", "dna", "map-ont"),
    ("hifi", "PacBio HiFi", "simulated", "chr21/hifi.fq", "hifi", "hifi", "map-hifi"),
    ("ill", "Illumina 2×150, as single-end", "simulated", "chr21/ill_se.fq", "sr", "dna", "sr"),
    ("real10k", "Real ONT DG3e6, 10k subset", "real", "real/real10k.fq", "ont", "dna", "map-ont"),
    ("real200mb", "Real ONT DG3e6, 200 MB subset", "real", "real/real200mb.fq", "ont", "dna", "map-ont"),
]
SLABEL = {s[0]: s[1] for s in SETS}
F = jl("results_final2.jsonl")
T = jl("results_t2t_final.jsonl")
STATS = {s[0]: fq_stats(s[3]) for s in SETS}

# ---- 1. mapping runs on chr21 -------------------------------------------------
rows = []
for sid, lab, origin, fq, wp, bp, mp in SETS:
    n, b = STATS[sid]
    preset = {"wave": wp, "bonefish": bp, "mm2pure": mp}
    for mode, mlab in [("build", "built on the fly"), ("pre", "prebuilt")]:
        for mid, mname in MAPPERS:
            r = F[f"{mode}/{mid}/{sid}"]
            assert r["exit"] == 0, r
            rows.append(dict(run=f"{sid}/{mid}/{mode}", read_set=sid, read_set_label=lab, origin=origin,
                             reads=n, read_mb=r2(b / 1e6, 1), mapper_id=mid, mapper=mname, preset=preset[mid],
                             index=mlab, wall_s=r["wall_s"], peak_ram_mb=round(r["peak_rss_mb"]),
                             reads_per_s=round(n / r["wall_s"])))
write("mapping_runs", ["run", "read_set", "read_set_label", "origin", "reads", "read_mb", "mapper_id", "mapper",
                       "preset", "index", "wall_s", "peak_ram_mb", "reads_per_s"], rows)

# ---- 2. accuracy on simulated reads ------------------------------------------
TRUTH = {"ont_raw": "chr21/ont_raw.truth", "ont_pol": "chr21/ont_pol.truth", "hifi": "chr21/hifi.truth", "ill": "chr21/ill_se.truth"}
SHORT = {"wave": "w", "bonefish": "bf", "mm2pure": "mm"}


def zero_error_placed(sam, truth):
    """Reads placed at or above the lowest MAPQ cut-off with no wrong placement."""
    from evalsam import records, parse_cigar, ref_span, load_truth, is_correct, base_name
    T = load_truth(truth)
    by_q, wrong_q = collections.Counter(), collections.Counter()
    for p in records(sam):
        fl = int(p[1])
        if fl & (4 | 256 | 2048):
            continue
        name = p[0] if p[0] in T else base_name(p[0])
        s0 = int(p[3]) - 1
        ok = is_correct(p[2], s0, s0 + ref_span(parse_cigar(p[5])), '-' if fl & 16 else '+', T[name])
        q = int(p[4])
        by_q[q] += 1
        wrong_q[q] += not ok
    best = cum = 0
    for q in sorted(by_q, reverse=True):
        if wrong_q[q]:
            break
        cum += by_q[q]
        best = cum
    return best


rows = []
for sid, lab, origin, *_ in SETS[:4]:
    for mid, mname in MAPPERS:
        e = F[f"build/{mid}/{sid}"]["eval"]
        z = zero_error_placed(f"out/f_{SHORT[mid]}_{sid}.sam", TRUTH[sid])
        rows.append(dict(key=f"{sid}/{mid}", read_set=sid, read_set_label=lab, mapper_id=mid, mapper=mname,
                         reads=e["reads"], mapped_pct=r2(e["mapped_pct"]), correct_of_mapped_pct=r2(e["precision_pct"]),
                         mapq20_pct=r2(e["q20_pct"]), mapq20_wrong=e["q20_wrong"],
                         zero_error_pct=r2(100 * z / e["reads"]),
                         chimeras=e.get("chimeras") or None,
                         chimeras_split=e.get("chimeras_split_found") if e.get("chimeras") else None))
write("accuracy_sim", ["key", "read_set", "read_set_label", "mapper_id", "mapper", "reads", "mapped_pct",
                       "correct_of_mapped_pct", "mapq20_pct", "mapq20_wrong", "zero_error_pct", "chimeras", "chimeras_split"], rows)

# ---- 3. real ONT placement profile (chr21) -----------------------------------
rows = []
for sid, lab, *_ in SETS[4:]:
    for mid, mname in MAPPERS:
        e = F[f"build/{mid}/{sid}"]["eval"]
        rows.append(dict(key=f"{sid}/{mid}", read_set=sid, read_set_label=lab, mapper_id=mid, mapper=mname,
                         reads=e["reads"], mapq20_pct=r2(e["q20_pct"], 1), mapq_lt20_pct=r2(e["placed_lowq_pct"], 1),
                         unplaced_pct=r2(e["unplaced_pct"], 1), short_lt200_pct=r2(e["aligned_lt200_pct"], 1),
                         split_reads=e["split_reads"], median_identity=r2(e["median_identity"], 4)))
write("real_ont", ["key", "read_set", "read_set_label", "mapper_id", "mapper", "reads", "mapq20_pct", "mapq_lt20_pct",
                   "unplaced_pct", "short_lt200_pct", "split_reads", "median_identity"], rows)

# ---- 4. index builds at three reference sizes --------------------------------
REFS = [("chr21", "GRCh38 chr21", fa_len("ref/grch38_chr21.fa")),
        ("s347", "347 Mb scale set (chr21 + 300 Mb synthetic)", fa_len("ref/scale347.fa")),
        ("t2t", "T2T-CHM13-sized set (chr21 + synthetic)", 3_117_275_501)]
idx_ids = {"chr21": {"wave": "idx/wave/chr21", "bonefish": "idx/bonefish/chr21", "mm2pure": "idx/mm2pure-map-ont/chr21"},
           "s347": {"wave": "idx/wave/s347", "bonefish": "idx/bonefish/s347", "mm2pure": "idx/mm2pure-map-ont/s347"},
           "t2t": {"wave": "t2t/idx/wave", "bonefish": "t2t/idx/bonefish", "mm2pure": "t2t/idx/mm2pure"}}
def fsize(path):
    return os.path.getsize(path) if os.path.exists(path) else None
disk = {"chr21": {"wave": fsize("out/f_chr21.wav2"), "bonefish": fsize("out/f_chr21.bf.idx"), "mm2pure": fsize("out/f_chr21.mm.ont.mmi")},
        "s347": {"wave": fsize("out/f_s347.wav2"), "bonefish": fsize("out/f_s347.bf.idx"), "mm2pure": fsize("out/f_s347.mm.mmi")},
        "t2t": {"wave": fsize("out/t2t.wav2")}}
# Index files deleted to free disk after they were measured (2026-11-20; MB as
# recorded then). Wave's indexes are byte-identical across the 2.1 reruns.
RECORDED_MB = {("s347", "wave"): 452, ("s347", "bonefish"): 930, ("s347", "mm2pure"): 1107, ("t2t", "wave"): 3484}
for (rid, mid), mbv in RECORDED_MB.items():
    if disk[rid].get(mid) is None:
        disk[rid][mid] = mbv * 2**20
rows = []
for rid, rlab, rlen in REFS:
    for mid, mname in MAPPERS:
        r = (F if rid != "t2t" else T).get(idx_ids[rid][mid])
        if not r:
            continue
        ok = r["exit"] == 0
        d = disk[rid].get(mid)
        rows.append(dict(key=f"{rid}/{mid}", reference_id=rid, reference=rlab, reference_mb=r2(rlen / 1e6, 1),
                         mapper_id=mid, mapper=mname, outcome="built" if ok else "killed at memory limit",
                         wall_s=r["wall_s"], peak_ram_mb=round(r["peak_rss_mb"]),
                         index_disk_mb=round(d / 2**20) if (ok and d) else None))
write("index_builds", ["key", "reference_id", "reference", "reference_mb", "mapper_id", "mapper", "outcome", "wall_s",
                       "peak_ram_mb", "index_disk_mb"], rows)

# ---- 5. mapping 10k real reads against the larger references -----------------
rows = []
def add(rid, mid, index, setting, r, note=None):
    if not r:
        return
    ok = r["exit"] == 0
    e = r.get("eval") or {}
    rows.append(dict(key=f"{rid}/{mid}/{index}/{setting}", reference_id=rid,
                     reference={"s347": "347 Mb", "t2t": "3.12 Gb"}[rid], mapper_id=mid, mapper=MNAME[mid],
                     index=index, setting=setting,
                     outcome="completed" if ok else (note or "failed"), wall_s=r["wall_s"] if ok else None,
                     peak_ram_mb=round(r["peak_rss_mb"]) if ok else None,
                     mapq20_pct=r2(e.get("q20_pct"), 2) if e else None))
for mid in ["wave", "bonefish", "mm2pure"]:
    add("s347", mid, "built on the fly", "default", F.get(f"s347-build/{mid}/real10k"))
    add("s347", mid, "prebuilt", "default", F.get(f"s347-pre/{mid}/real10k"))
add("t2t", "wave", "built on the fly", "default", T.get("t2t/build/wave/real10k"))
add("t2t", "wave", "prebuilt", "default", T.get("t2t/pre/wave/real10k"))
for mid in ["bonefish", "mm2pure"]:
    r = dict(T[f"t2t/idx/{mid}"]); r["exit"] = 1
    add("t2t", mid, "prebuilt", "default", r, "index build killed at memory limit")
    add("t2t", mid, "built on the fly", "-I 600M split index", T.get(f"t2t/build-I600M/{mid}/real10k"),
        "killed at memory limit")
write("scale_mapping", ["key", "reference_id", "reference", "mapper_id", "mapper", "index", "setting", "outcome",
                        "wall_s", "peak_ram_mb", "mapq20_pct"], rows)

# ---- 6. SAM validation --------------------------------------------------------
V = json.load(open("validation.json"))
rows = []
for k, v in V.items():
    mid, sid = k.split("/")
    checks = [c for c in v if c != "records"]
    rows.append(dict(key=k, mapper_id=mid, mapper=MNAME[mid], read_set=sid, read_set_label=SLABEL[sid],
                     records=v["records"], checks=len(checks), violations=sum(v[c] for c in checks)))
write("sam_checks", ["key", "mapper_id", "mapper", "read_set", "read_set_label", "records", "checks", "violations"], rows)

# ---- 7. Wave 1.2.0 vs 2.0 on the same subsets ---------------------------------
B = N = jl("results_v1v2.jsonl")
SUB = [("ont_raw_1k", "ONT raw, 1,000 reads", "chr21/ont_raw_1k.fq"), ("hifi_300", "PacBio HiFi, 300 reads", "chr21/hifi_300.fq"),
       ("ill_20k", "Illumina, 20,000 reads", "chr21/ill_20k.fq"), ("real1k", "Real ONT DG3e6, 1,000 reads", "real/real1k.fq")]
rows = []
for sid, lab, fq in SUB:
    n, _ = fq_stats(fq)
    for ver, r in [("1.2.0", B.get(f"wave120/{sid}_subset" if sid != "real1k" else "wave120/real1k_subset")),
                   ("2.1.0", N.get(f"v2/{sid}"))]:
        if not r:
            continue
        ok = r["exit"] == 0
        e = r.get("eval") or {}
        rows.append(dict(key=f"{sid}/{ver}", subset=sid, subset_label=lab, reads=n, version=ver,
                         outcome="completed" if ok else "killed at memory limit",
                         wall_s=r["wall_s"], peak_ram_mb=round(r["peak_rss_mb"]),
                         reads_per_s=round(n / r["wall_s"]) if ok else None,
                         mapped_pct=r2(e.get("mapped_pct")), correct_of_mapped_pct=r2(e.get("precision_pct")),
                         mapq20_pct=r2(e.get("q20_pct")), mapq20_wrong=e.get("q20_wrong")))
write("wave_versions", ["key", "subset", "subset_label", "reads", "version", "outcome", "wall_s", "peak_ram_mb",
                        "reads_per_s", "mapped_pct", "correct_of_mapped_pct", "mapq20_pct", "mapq20_wrong"], rows)

# ---- 8. identity distribution (written by identity_hist.py) -------------------
if os.path.exists(f"{OUT}/identity_real200mb.csv"):
    print("identity_real200mb.csv: kept")

# ---- 8b. overflow-checked build (written by checked_run.sh) -----------------
if os.path.exists("results_checked.json"):
    C = json.load(open("results_checked.json"))
    rows = [dict(key=k, label=v["label"], exit=v["exit"], records=v["records"], identical=v["identical"]) for k, v in C.items()]
    write("checked_build", ["key", "label", "exit", "records", "identical"], rows)

# ---- 9. HydraMPP equivalence (written by hydra_check.sh) ---------------------
if os.path.exists("results_hydra.json"):
    H = json.load(open("results_hydra.json"))
    base = H["plain"]["sha256"]
    rows = [dict(run=k, mode=v["mode"], wall_s=v["wall_s"], sha256=v["sha256"][:16],
                 identical=("yes" if v["sha256"] == base else "no")) for k, v in H.items()]
    write("hydra_checks", ["run", "mode", "wall_s", "sha256", "identical"], rows)

# ---- 10. reads Wave misplaces where another mapper is right (ties.sh) --------
if os.path.exists("results_ties.json"):
    TI = json.load(open("results_ties.json"))
    lab = {r["read_set"]: r["read_set_label"] for r in csv.DictReader(open(f"{OUT}/accuracy_sim.csv"))}
    rows = [dict(read_set=k, read_set_label=lab.get(k, k), misplaced=v["wave_wrong_other_right"], max_mapq=v["max_mapq"],
                 ties=v["tie"], pick_scores_higher=v["true_locus_scores_lower"], true_scores_higher=v["true_locus_scores_higher"],
                 true_not_among_alternatives=v["true_locus_not_among_alternatives"]) for k, v in TI.items()]
    write("misplaced_reads", ["read_set", "read_set_label", "misplaced", "max_mapq", "ties", "pick_scores_higher",
                              "true_scores_higher", "true_not_among_alternatives"], rows)

# ---- 11. reruns: the record each one replaced, from the kept first-pass files --
def jl(path):
    return {json.loads(l)["id"]: json.loads(l) for l in open(path)} if os.path.exists(path) else {}
FP, PRE, PREV = jl("results_final2_firstpass.jsonl"), jl("results_final2_pre_srfix.jsonl"), jl("results_v1v2_pre_srfix.jsonl")
NOW, V12 = jl("results_final2.jsonl"), jl("results_v1v2.jsonl")
T2T = jl("results_t2t_final.jsonl")
RR = [json.loads(l) for l in open("results_t2t_idx_rerun.jsonl")] if os.path.exists("results_t2t_idx_rerun.jsonl") else []
rows = []
for mid, rid in [("wave", "idx/wave/s347"), ("bonefish", "idx/bonefish/s347"), ("mm2pure", "idx/mm2pure-map-ont/s347")]:
    if rid in FP and rid in NOW:
        rows.append(dict(key=f"s347_index_{mid}", what=f"347 Mb index build, {MNAME[mid]}: first pass → rerun",
                         before=FP[rid]["wall_s"], after=NOW[rid]["wall_s"], unit="s"))
for i, r in enumerate(RR, 1):
    rows.append(dict(key=f"t2t_index_wave_{i}", what=f"3.12 Gb index build, {MNAME['wave']}: matrix run → standalone rerun {i}",
                     before=T2T["t2t/idx/wave"]["wall_s"], after=r["wall_s"], unit="s"))
for rid, what in [("build/wave/ill", "Illumina, index built on the fly"), ("pre/wave/ill", "Illumina, prebuilt index")]:
    if rid in PRE and rid in NOW:
        rows.append(dict(key=rid.replace("/", "_"), what=f"{what}, {MNAME['wave']}: before → after the short-read fix",
                         before=PRE[rid]["wall_s"], after=NOW[rid]["wall_s"], unit="s"))
if "build/wave/ill" in PRE:
    rows.append(dict(key="ill_correct_of_mapped", what=f"Illumina correct among mapped, {MNAME['wave']}: before → after the short-read fix",
                     before=r2(PRE["build/wave/ill"]["eval"]["precision_pct"]), after=r2(NOW["build/wave/ill"]["eval"]["precision_pct"]), unit="%"))
if "v2/ill_20k" in PREV:
    rows.append(dict(key="ill_20k_wave", what=f"Illumina 20,000-read subset, {MNAME['wave']}: before → after the short-read fix",
                     before=PREV["v2/ill_20k"]["wall_s"], after=V12["v2/ill_20k"]["wall_s"], unit="s"))
write("reruns", ["key", "what", "before", "after", "unit"], rows)
