#!/usr/bin/env python3
"""Identity distribution of confident placements (primary, MAPQ >= 20) of the real
DG3e6 200 MB subset against chr21, per mapper -> dash/identity_real200mb.csv."""
import csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evalsam import records, parse_cigar, tags, gc_identity
os.chdir(os.path.dirname(os.path.abspath(__file__)))
MAPPERS = [("wave", "Wave 2.1", "w"), ("bonefish", "bonefish 0.5.0", "bf"), ("mm2pure", "minimap2-pure-rs 0.5.3", "mm")]
LO, STEP, NB = 0.60, 0.01, 40
os.makedirs("dash", exist_ok=True)
rows = []
for mid, name, short in MAPPERS:
    h = [0] * NB
    n = below = 0
    for p in records(f"out/f_{short}_real200mb.sam"):
        flag = int(p[1])
        if flag & (4 | 256 | 2048) or int(p[4]) < 20:
            continue
        t = tags(p)
        if "NM" not in t:
            continue
        gi = gc_identity(parse_cigar(p[5]), t["NM"])
        if gi is None:
            continue
        n += 1
        b = int((gi - LO) / STEP + 1e-9)
        if b < 0:
            below += 1
            continue
        h[min(b, NB - 1)] += 1
    for b in range(NB):
        rows.append(dict(mapper_id=mid, mapper=name, bin_lo=round(LO + b * STEP, 2), bin_hi=round(LO + (b + 1) * STEP, 2),
                         n=h[b], share_pct=round(100 * h[b] / n, 3) if n else 0))
    print(name, "placements", n, "below", LO, below)
with open("dash/identity_real200mb.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
