#!/usr/bin/env python3
"""Categorise spliced reads whose primary does not carry exactly the true introns."""
import sys, re, collections
sam, d = sys.argv[1], sys.argv[2]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
truth = {}
with open(f"{d}/reads.truth.tsv") as f:
    next(f)
    for l in f:
        x = l.rstrip("\n").split("\t")
        bl = [tuple(map(int, b.split("-"))) for b in x[8].split(";")]
        if len(bl) > 1:
            truth[x[0]] = (x[6], x[7], bl)
def parse(pos, cig):
    r = pos; introns = []; qs = 0; first = True; clipL = clipR = 0
    for n, op in CIG.findall(cig):
        n = int(n)
        if op == 'S':
            if first: clipL = n
            else: clipR = n
        elif op in 'M=XD': r += n
        elif op == 'N': introns.append((r, r + n)); r += n
        first = False
    return introns, clipL, clipR
cat = collections.Counter(); ex = collections.defaultdict(list)
seen_j = collections.Counter()
recs = {}
for l in open(sam):
    if l[0] == '@': continue
    p = l.split('\t', 6)
    fl = int(p[1])
    if fl & 0x904: continue
    if p[0] in truth:
        recs[p[0]] = (p[2], int(p[3]) - 1, fl & 16, p[5], int(p[4]))
for r, (ch, gs, bl) in truth.items():
    tin = [(bl[i][1], bl[i + 1][0]) for i in range(len(bl) - 1)]
    for j in tin: seen_j[j] += 0
    if r not in recs: cat['unmapped'] += 1; continue
    c, pos, rev, cig, mq = recs[r]
    introns, cl, cr = parse(pos, cig)
    ovh = min(bl[0][1] - bl[0][0], bl[-1][1] - bl[-1][0])
    if introns == tin: cat['exact'] += 1; continue
    span_ok = c == ch and bool(rev) == (gs == '-')
    if not span_ok: cat['wrong strand/chrom'] += 1; continue
    if not introns: k = 'no intron'
    elif set(introns) < set(tin): k = 'missing some'
    elif len(introns) == len(tin):
        dd = [(a[0]-b[0], a[1]-b[1]) for a, b in zip(introns, tin) if a != b]
        k = 'shifted' if all(abs(x) < 50 and abs(y) < 50 for x, y in dd) else 'wrong intron'
    elif set(tin) < set(introns): k = 'extra intron'
    else: k = 'other'
    k2 = f"{k} | ovh<{'5' if ovh<5 else '10' if ovh<10 else '20' if ovh<20 else '20+'}"
    cat[k2] += 1
    if len(ex[k2]) < 4: ex[k2].append((r, cig, pos, tin, bl, mq))
tot = len(truth)
for k, v in sorted(cat.items(), key=lambda x: -x[1]):
    print(f"{v:8d} {100*v/tot:6.2f}%  {k}")
if len(sys.argv) > 3:
    for k, v in ex.items():
        print('==', k)
        for e in v: print('  ', e)
