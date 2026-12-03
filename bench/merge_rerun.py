#!/usr/bin/env python3
"""merge_rerun.py MAIN.jsonl NEW.jsonl NOTE [REP.jsonl NEW_REP.jsonl]
Replace MAIN's records by NEW's (same id), keeping the replaced first-pass values in
a note; with REP files, drop REP's repeats of those ids and append NEW_REP's."""
import json, sys
main, new, note = sys.argv[1], sys.argv[2], sys.argv[3]
M = [json.loads(l) for l in open(main)]
N = {json.loads(l)["id"]: json.loads(l) for l in open(new)}
out = []
for r in M:
    if r["id"] in N:
        x = N.pop(r["id"])
        x["note"] = f"{note}; before: {r['wall_s']} s / {r['peak_rss_mb']} MB"
        out.append(x)
    else:
        out.append(r)
out += list(N.values())
open(main, "w").write("".join(json.dumps(r) + "\n" for r in out))
if len(sys.argv) > 5:
    rep, nrep = sys.argv[4], sys.argv[5]
    ids = {json.loads(l)["id"].split("#r")[0] for l in open(nrep)}
    R = [json.loads(l) for l in open(rep)]
    R = [r for r in R if r["id"].split("#r")[0] not in ids] + [json.loads(l) for l in open(nrep)]
    open(rep, "w").write("".join(json.dumps(r) + "\n" for r in R))
