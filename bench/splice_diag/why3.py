#!/usr/bin/env python3
"""Split missed short-overhang junctions into reads that were re-examined (output
after the main stream) and reads that were not; for re-examined ones show the end."""
import sys, re, collections
sam, d = sys.argv[1], sys.argv[2]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
truth = {}
with open(f"{d}/reads.truth.tsv") as f:
    next(f)
    for l in f:
        x = l.rstrip("\n").split("\t")
        bl = [tuple(map(int, b.split("-"))) for b in x[8].split(";")]
        if len(bl) > 1: truth[x[0]] = (x[7], bl)
def introns_of(pos, cig):
    r = pos; out = []
    for n, op in CIG.findall(cig):
        n = int(n)
        if op in 'M=XD': r += n
        elif op == 'N': out.append((r, r + n)); r += n
    return out
order = []; prim = {}; last = -1; tail_start = None
for l in open(sam):
    if l[0] == '@': continue
    p = l.split('\t')
    fl = int(p[1])
    rid = int(p[0][1:])
    if tail_start is None and rid < last - 1000: tail_start = len(order)
    if not order or order[-1] != p[0]: order.append(p[0])
    last = max(last, rid)
    if fl & 0x904: continue
    prim[p[0]] = (int(p[3]) - 1, p[5], fl & 16, [t.strip() for t in p[11:] if t[:2] in ('NM', 'AS')])
tail = set(order[tail_start:]) if tail_start else set()
print('re-examined reads (tail):', len(tail))
cat = collections.Counter(); ex = collections.defaultdict(list)
for r, (gs, bl) in truth.items():
    if r not in prim: continue
    pos, cig, rev, tags = prim[r]
    if bool(rev) != (gs == '-'): continue
    tin = [(bl[i][1], bl[i + 1][0]) for i in range(len(bl) - 1)]
    ins = introns_of(pos, cig)
    if ins == tin: continue
    for i, j in enumerate(tin):
        if j in ins: continue
        ovh = min(bl[i][1]-bl[i][0], bl[i+1][1]-bl[i+1][0])
        if ovh >= 20: continue
        k = (min(ovh // 5 * 5, 15), 'tail' if r in tail else 'main')
        cat[k] += 1
        if len(ex[k]) < 4: ex[k].append((r, cig, j, bl, tags))
for k, v in sorted(cat.items()): print(v, k)
for k in sorted(ex):
    print('==', k)
    for e in ex[k]: print('  ', e)
