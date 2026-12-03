#!/usr/bin/env python3
"""Score long-read (cDNA) genome alignments against sim_rna_long.py's truth. Prints JSON.

  eval_rna_long.py SAM DATA_DIR

Reads carry indels, so a read base has no fixed genomic position; scoring is
by reference intervals instead:
  locus_correct   primary on the true strand, overlapping the true span
  introns         every true intron of every read: found exactly (both ends)
                  in the read's primary (recall), within 5 bp (recall_5bp);
                  reported primary introns that are true introns of their
                  read (precision)
  spliced_exact   spliced reads whose primary carries exactly the true introns
  exon_bases      true exonic bases covered by the read's primary/supplementary
                  alignment blocks on the true strand (recall), and aligned
                  bases that are true exonic bases of the read (precision)
  q20_wrong       primaries at MAPQ >= 20 off the true locus
"""
import sys, json, re

path, d = sys.argv[1], sys.argv[2]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def blocks_of(pos, cigar):
    b, introns, r = [], [], pos
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "M=X":
            if b and b[-1][1] == r: b[-1][1] += n
            else: b.append([r, r + n])
            r += n
        elif op == "D":
            if b: b[-1][1] += n
            r += n
        elif op == "N":
            introns.append((r, r + n)); r += n
    return b, introns


def overlap(a, b):
    """Total overlap of two sorted interval lists."""
    i = j = tot = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo < hi: tot += hi - lo
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return tot


truth = {}
with open(f"{d}/reads.truth.tsv") as f:
    next(f)
    for l in f:
        r, _, _, _, _, _, ch, gs, bl, _ = l.rstrip("\n").split("\t")
        truth[r] = (ch, gs, [tuple(map(int, b.split("-"))) for b in bl.split(";")])
n = len(truth)
st = dict(mapped=0, locus=0, q20=0, q20_wrong=0, true_introns=0, found=0, found5=0, reported=0, reported_true=0,
          spliced=0, spliced_ok=0, tbases=0, cov=0, abases=0, aok=0)
for ch, gs, bb in truth.values():
    st["true_introns"] += len(bb) - 1
    st["spliced"] += len(bb) > 1
    st["tbases"] += sum(e - s for s, e in bb)


def score(r, recs):
    ch, gs, bb = truth[r]
    tin = [(bb[i][1], bb[i + 1][0]) for i in range(len(bb) - 1)]
    prim = None
    blocks_all = []
    for p in recs:
        fl = int(p[1])
        if fl & 4 or fl & 256:
            continue
        if not fl & 2048:
            prim = p
        b, _ = blocks_of(int(p[3]) - 1, p[5])
        st["abases"] += sum(e - s for s, e in b)
        if p[2] == ch and bool(fl & 16) == (gs == "-"):
            blocks_all.extend(b)
    blocks_all.sort()
    merged = []
    for s, e in blocks_all:
        if merged and s <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], e)
        else: merged.append([s, e])
    ov = overlap(merged, bb)
    st["cov"] += ov
    st["aok"] += ov
    if prim is None:
        return
    st["mapped"] += 1
    fl = int(prim[1]); mq = int(prim[4])
    b, introns = blocks_of(int(prim[3]) - 1, prim[5])
    ok = prim[2] == ch and bool(fl & 16) == (gs == "-") and b and b[0][0] < bb[-1][1] and b[-1][1] > bb[0][0]
    st["locus"] += ok
    if mq >= 20:
        st["q20"] += 1; st["q20_wrong"] += not ok
    st["reported"] += len(introns)
    ts = set(tin)
    st["reported_true"] += sum(1 for x in introns if ok and x in ts)
    if ok:
        st["found"] += sum(1 for x in tin if x in set(introns))
        st["found5"] += sum(1 for x in tin if any(abs(x[0] - y[0]) <= 5 and abs(x[1] - y[1]) <= 5 for y in introns))
        if tin and introns == tin:
            st["spliced_ok"] += 1


cur, recs = None, []
with open(path) as f:
    for l in f:
        if l[0] == "@":
            continue
        p = l.split("\t", 11)
        if p[0] != cur:
            if cur is not None:
                score(cur, recs)
            cur, recs = p[0], []
        recs.append(p)
if cur is not None:
    score(cur, recs)
pc = lambda a, b: round(100 * a / max(1, b), 2)
print(json.dumps(dict(reads=n, mapped_pct=pc(st["mapped"], n), locus_correct_pct=pc(st["locus"], n),
                      intron_recall_pct=pc(st["found"], st["true_introns"]), intron_recall_5bp_pct=pc(st["found5"], st["true_introns"]),
                      intron_precision_pct=pc(st["reported_true"], st["reported"]),
                      spliced_reads=st["spliced"], spliced_exact_pct=pc(st["spliced_ok"], st["spliced"]),
                      exon_base_recall_pct=pc(st["cov"], st["tbases"]), exon_base_precision_pct=pc(st["aok"], st["abases"]),
                      q20_pct=pc(st["q20"], n), q20_wrong=st["q20_wrong"])))
