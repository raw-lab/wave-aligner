#!/usr/bin/env python3
"""cmp_repeat.py RESULTS.jsonl JOBS.json OUT_JOBS.json [MAX_S] [N]

Timing repeats for the wide comparison: every index-build and mapping job of the
first pass that finished in under MAX_S seconds (default 120) is queued N more
times (default 3) with its output sent to /dev/null and no scoring, so every
tool's time is the median of N runs writing nothing to disk (cmp_tables.py).
Longer jobs keep their single first-pass time (which wrote its SAM to disk)."""
import json, sys

res = {r["id"]: r for r in map(json.loads, open(sys.argv[1]))}
jobs = json.load(open(sys.argv[2]))
max_s = float(sys.argv[4]) if len(sys.argv) > 4 else 120.0
n = int(sys.argv[5]) if len(sys.argv) > 5 else 3
rep = []
for k in range(1, n + 1):
    for j in jobs:
        r = res.get(j["id"])
        if not r or r["exit"] != 0 or r["timed_out"] or r["wall_s"] >= max_s:
            continue
        if "txquant" in j["id"]:   # reads the SAM its aligner job wrote (since removed)
            continue
        x = {key: j[key] for key in ("cmd", "timeout", "pre") if key in j}
        x["id"] = f"{j['id']}#r{k}"
        x["out"] = "/dev/null" if j.get("out") else None
        rep.append(x)
json.dump(rep, open(sys.argv[3], "w"), indent=1)
print(len(rep), "repeat jobs", file=sys.stderr)
