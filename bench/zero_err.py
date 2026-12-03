#!/usr/bin/env python3
"""zero_err.py SAM TRUTH -> JSON {"reads_before_first_wrong": n, "zero_error_pct": x}

Ranks a mapper's primary placements by MAPQ and counts the reads at or above the
lowest cut-off that still has no wrong placement (same rule as dash_data.py), so
mappers with different MAPQ scales are compared without picking a threshold."""
import collections, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evalsam import records, parse_cigar, ref_span, load_truth, is_correct, resolver

sam, truth = sys.argv[1], sys.argv[2]
T = load_truth(truth)
resolve = resolver(T)
by_q, wrong_q = collections.Counter(), collections.Counter()
for p in records(sam):
    fl = int(p[1])
    name = resolve(p[0], fl)
    if fl & (4 | 256 | 2048):
        continue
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
print(json.dumps({"reads_before_first_wrong": best, "zero_error_pct": round(100 * best / len(T), 2)}))
