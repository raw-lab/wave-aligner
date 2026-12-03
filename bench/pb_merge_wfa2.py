#!/usr/bin/env python3
"""Merge the Wave 2.2 + WFA reruns (after the per-read allowance fix) into the
benchmark results. The replaced records are kept in
results_pb_{dna,rna}{,_rep}_wfa_preallowfix.jsonl; each new record carries a note."""
import json, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
NOTE = "rerun after the per-read WFA allowance fix (2.2.0 final binary)"
for kind in ["dna", "rna"]:
    for suf in ["", "_rep"]:
        main, new = f"results_pb_{kind}{suf}.jsonl", f"results_pb_{kind}_wfa2{suf}.jsonl"
        old = [json.loads(l) for l in open(main)]
        repl = [json.loads(l) for l in open(new)]
        ids = {r["id"] for r in repl}
        kept, gone = [r for r in old if r["id"] not in ids], [r for r in old if r["id"] in ids]
        with open(f"results_pb_{kind}{suf}_wfa_preallowfix.jsonl", "w") as f:
            for r in gone:
                f.write(json.dumps(r) + "\n")
        with open(main, "w") as f:
            for r in kept:
                f.write(json.dumps(r) + "\n")
            for r in repl:
                f.write(json.dumps({**r, "note": NOTE}) + "\n")
        print(main, "replaced", len(gone), "with", len(repl))
