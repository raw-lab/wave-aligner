#!/usr/bin/env python3
"""Reads Wave places wrongly while bonefish or minimap2-pure-rs places them correctly.

For each such read: Wave's MAPQ, and what Wave's own `-N 5` run reports at the true
locus — a secondary scoring the same as the primary (a tie between copies), lower (the
pick really scores higher), higher (a selection error), or none among the alternatives.
Wave scores both loci with one scheme, so the comparison is like for like.
Run by ties.sh after the benchmark; writes results_ties.json."""
import collections, json, os, sys
os.chdir(os.path.dirname(os.path.abspath(__file__)))
from evalsam import records, parse_cigar, ref_span, tags, load_truth, is_correct, base_name

SETS = [("ont_raw", "chr21/ont_raw.truth"), ("ont_pol", "chr21/ont_pol.truth"),
        ("hifi", "chr21/hifi.truth"), ("ill", "chr21/ill_se.truth")]


def primaries(sam, T):
    out = {}
    for p in records(sam):
        flag = int(p[1]); name = p[0]
        if name not in T and base_name(name) in T: name = base_name(name)
        if flag & 256 or flag & 2048: continue
        if flag & 4: out.setdefault(name, None); continue
        s = int(p[3]) - 1; e = s + ref_span(parse_cigar(p[5]))
        out[name] = (is_correct(p[2], s, e, '-' if flag & 16 else '+', T[name]), int(p[4]), s)
    return out


res = {}
for ds, tp in SETS:
    T = load_truth(tp)
    R = {k: primaries(f"out/f_{k}_{ds}.sam", T) for k in ["w", "bf", "mm"]}
    alts = collections.defaultdict(list)
    for p in records(f"out/n5_{ds}.sam"):
        flag = int(p[1]); name = p[0]
        if name not in T and base_name(name) in T: name = base_name(name)
        if flag & 4 or flag & 2048: continue
        s = int(p[3]) - 1; e = s + ref_span(parse_cigar(p[5]))
        alts[name].append((bool(flag & 256), is_correct(p[2], s, e, '-' if flag & 16 else '+', T[name]), tags(p)["AS"], s))
    mq = collections.Counter(); cls = collections.Counter()
    for name in T:
        w, b, m = (R[k].get(name) for k in ["w", "bf", "mm"])
        if not w or w[0] or not ((b and b[0]) or (m and m[0])):
            continue
        mq[w[1]] += 1
        a = alts.get(name, [])
        prim = [x for x in a if not x[0]]
        assert prim and prim[0][3] == w[2], f"{ds} {name}: -N 5 primary differs from the benchmark run"
        true_alt = [x[2] for x in a if x[0] and x[1]]
        if not true_alt:
            cls["true_locus_not_among_alternatives"] += 1
            continue
        d = prim[0][2] - max(true_alt)
        cls["tie" if d == 0 else ("true_locus_scores_lower" if d > 0 else "true_locus_scores_higher")] += 1
    res[ds] = {"wave_wrong_other_right": sum(mq.values()), "max_mapq": max(mq) if mq else None,
               "mapq_counts": {str(k): v for k, v in sorted(mq.items())}, **{k: cls.get(k, 0) for k in
               ["tie", "true_locus_scores_lower", "true_locus_scores_higher", "true_locus_not_among_alternatives"]}}
    print(ds, res[ds], flush=True)
json.dump(res, open("results_ties.json", "w"), indent=1)
