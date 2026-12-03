#!/usr/bin/env python3
"""Truth files for the read subsets used in the 1.2.0-vs-2.x comparison:
chr21/{ont_raw_1k,hifi_300,ill_20k}.truth = the full truth restricted to the subset's reads."""
import os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
for sid, fq, tr in [("ont_raw_1k", "chr21/ont_raw_1k.fq", "chr21/ont_raw.truth"),
                    ("hifi_300", "chr21/hifi_300.fq", "chr21/hifi.truth"),
                    ("ill_20k", "chr21/ill_20k.fq", "chr21/ill_se.truth")]:
    with open(fq) as f:
        names = {l[1:].split()[0] for i, l in enumerate(f) if i % 4 == 0}
    with open(tr) as f, open(f"chr21/{sid}.truth", "w") as o:
        o.writelines(l for l in f if l.split("\t", 1)[0] in names)
