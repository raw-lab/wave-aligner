#!/usr/bin/env python3
"""Route the Wave reruns of the 2.1 benchmark (results_final2_wave_rerun.jsonl) into
results_final2.jsonl, results_t2t_final.jsonl and results_v1v2.jsonl, replacing the
records with the same id and noting the values they replace. The replaced files are
kept as *_pre_final.jsonl."""
import json, os, shutil

os.chdir(os.path.dirname(os.path.abspath(__file__)))
NEW = {json.loads(l)["id"]: json.loads(l) for l in open("results_final2_wave_rerun.jsonl")}
NOTE = "rerun with the final 2.1 binary (windowed pipeline; same output apart from masked-read rescue)"
for f in ["results_final2.jsonl", "results_t2t_final.jsonl", "results_v1v2.jsonl"]:
    shutil.copy(f, f.replace(".jsonl", "_pre_final.jsonl"))
    out = []
    for l in open(f):
        r = json.loads(l)
        if r["id"] in NEW:
            x = NEW.pop(r["id"])
            x["note"] = f"{NOTE}; before: {r['wall_s']} s / {r['peak_rss_mb']} MB"
            r = x
        out.append(json.dumps(r) + "\n")
    open(f, "w").write("".join(out))
assert not NEW, f"not placed: {list(NEW)}"
print("merged")
