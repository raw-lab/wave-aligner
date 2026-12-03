#!/usr/bin/env python3
"""For spliced reads whose primary misses a true intron: is that intron seen in
other primaries of the run (a DB proxy), and is the read's end clipped/mismatched?"""
import sys, re, collections
sam, d = sys.argv[1], sys.argv[2]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
truth = {}
anch = collections.Counter()
with open(f"{d}/reads.truth.tsv") as f:
    next(f)
    for l in f:
        x = l.rstrip("\n").split("\t")
        bl = [tuple(map(int, b.split("-"))) for b in x[8].split(";")]
        if len(bl) > 1:
            truth[x[0]] = (x[7], bl)
            for i in range(len(bl)-1):
                if bl[i][1]-bl[i][0] >= 12 and bl[i+1][1]-bl[i+1][0] >= 12: anch[(bl[i][1], bl[i+1][0])] += 1
def introns_of(pos, cig):
    r = pos; out = []
    for n, op in CIG.findall(cig):
        n = int(n)
        if op in 'M=XD': r += n
        elif op == 'N': out.append((r, r + n)); r += n
    return out
seen = collections.Counter(); prim = {}
for l in open(sam):
    if l[0] == '@': continue
    p = l.split('\t')
    fl = int(p[1])
    if fl & 0x904: continue
    ins = introns_of(int(p[3]) - 1, p[5])
    for j in ins: seen[j] += 1
    if p[0] in truth: prim[p[0]] = (int(p[3]) - 1, p[5], fl & 16, [t for t in p[11:] if t.startswith('NM') or t.startswith('XS')])
cat = collections.Counter(); ex = collections.defaultdict(list)
for r, (gs, bl) in truth.items():
    if r not in prim: continue
    pos, cig, rev, tags = prim[r]
    if bool(rev) != (gs == '-'): continue
    tin = [(bl[i][1], bl[i + 1][0]) for i in range(len(bl) - 1)]
    ins = introns_of(pos, cig)
    if ins == tin: continue
    miss = [j for j in tin if j not in ins]
    if not miss or any(j not in tin for j in ins): continue
    for j in miss:
        i = tin.index(j)
        ovh = min(bl[i][1]-bl[i][0], bl[i+1][1]-bl[i+1][0])
        side = 'L' if i == 0 and bl[0][1]-bl[0][0] < 20 else 'R' if i == len(tin)-1 and bl[-1][1]-bl[-1][0] < 20 else 'mid'
        k = (f"ovh{min(ovh,20):2d}", side, 'inDB' if seen[j] >= 1 else 'notseen', 'anch>=1' if anch[j] else 'noanch')
        cat[k] += 1
        if len(ex[k]) < 3: ex[k].append((r, cig, pos, j, bl, seen[j], anch[j], tags))
for k, v in sorted(cat.items(), key=lambda x: -x[1])[:40]:
    print(v, k)
if len(sys.argv) > 3:
    for k in sorted(ex, key=lambda k: -cat[k])[:8]:
        print('==', k)
        for e in ex[k]: print('  ', e)
