#!/usr/bin/env python3
"""Score RNA-seq outputs against the simulation truth (sim_rna.py). Prints JSON.

  eval_rna.py quant  FILE {salmon|kallisto|samcount}  DATA_DIR
      Transcript abundance: estimated reads per transcript vs reads simulated.
      `samcount` counts each read's primary alignment in a SAM against the
      transcriptome (no EM), for comparison.
  eval_rna.py txmap  SAM DATA_DIR
      Reads aligned to the transcriptome: primary on the true transcript, or on
      a transcript of the true gene.
  eval_rna.py genome SAM DATA_DIR
      Reads aligned to the genome: primary on the true locus and strand; share of
      read bases placed at their true genomic position (primary + supplementary,
      each base once); spliced reads whose primary carries exactly the true introns.
"""
import sys, json, math, re, collections

mode, path = sys.argv[1], sys.argv[2]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def load_tx(d):
    gene, length = {}, {}
    for l in open(f"{d}/tx2gene.tsv"):
        t, g, _, _, L = l.rstrip("\n").split("\t")
        gene[t], length[t] = g, int(L)
    true = {}
    with open(f"{d}/tx_truth.tsv") as f:
        next(f)
        for l in f:
            t, g, L, tpm, n = l.rstrip("\n").split("\t")
            true[t] = int(n)
    return gene, length, true


def sam_records(p):
    with open(p) as f:
        for l in f:
            if l[0] != "@":
                yield l.split("\t", 11)


def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2.0
        i = j + 1
    return r


def pearson(x, y):
    n = len(x); mx = sum(x) / n; my = sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x); syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx and syy else float("nan")


def acc_metrics(est, true):
    keys = sorted(true)
    e = [est.get(k, 0.0) for k in keys]; t = [float(true[k]) for k in keys]
    mard = sum(0.0 if a + b == 0 else abs(a - b) / (a + b) for a, b in zip(e, t)) / len(keys)
    expressed = [i for i, b in enumerate(t) if b > 0]
    within10 = sum(1 for i in expressed if abs(e[i] - t[i]) <= 0.1 * t[i]) / len(expressed)
    fp = sum(1 for a, b in zip(e, t) if b == 0 and a >= 1) / max(1, sum(1 for b in t if b == 0))
    return dict(n=len(keys), spearman=round(pearson(ranks(e), ranks(t)), 4),
                pearson_log=round(pearson([math.log2(a + 1) for a in e], [math.log2(b + 1) for b in t]), 4),
                mard=round(mard, 4), within10_pct=round(100 * within10, 2), unexpressed_ge1_read_pct=round(100 * fp, 2),
                assigned_reads=round(sum(e)), true_reads=int(sum(t)))


def blocks_of(pos, cigar):
    """Reference blocks of an alignment (N splits blocks), and its introns."""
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


if mode == "quant":
    fmt, d = sys.argv[3], sys.argv[4]
    gene, length, true = load_tx(d)
    est = {}
    if fmt == "salmon":
        with open(path) as f:
            h = next(f).rstrip("\n").split("\t")
            for l in f:
                x = dict(zip(h, l.rstrip("\n").split("\t"))); est[x["Name"]] = float(x["NumReads"])
    elif fmt == "kallisto":
        with open(path) as f:
            h = next(f).rstrip("\n").split("\t")
            for l in f:
                x = dict(zip(h, l.rstrip("\n").split("\t"))); est[x["target_id"]] = float(x["est_counts"])
    else:
        for p in sam_records(path):
            if int(p[1]) & 0x904 == 0:
                est[p[2]] = est.get(p[2], 0) + 1
    gt, ge = collections.Counter(), collections.Counter()
    for t, n in true.items(): gt[gene[t]] += n
    for t, n in est.items(): ge[gene.get(t, t)] += n
    print(json.dumps(dict(transcript=acc_metrics(est, true), gene=acc_metrics(dict(ge), dict(gt)))))

elif mode == "txmap":
    d = sys.argv[3]
    gene, _, _ = load_tx(d)
    truth = {}
    with open(f"{d}/reads.truth.tsv") as f:
        next(f)
        for l in f:
            x = l.split("\t", 3); truth[x[0]] = (x[1], x[2])
    n = len(truth); mapped = tx_ok = gene_ok = 0
    nalign = 0
    wrong_gene = wrong_gene_tie = 0

    def AS(p):
        for t in p[11].split("\t") if len(p) > 11 else []:
            if t.startswith("AS:i:"):
                return int(t[5:])
        return None

    def score(r, recs):
        """One read's records (adjacent in the output): primary on the right
        transcript / gene; if on another gene, does the true gene have an
        alignment scoring as high (a tie between genes)?"""
        global mapped, tx_ok, gene_ok, nalign, wrong_gene, wrong_gene_tie
        t, g = truth[r]
        prim = None
        best_true = None
        for p in recs:
            fl = int(p[1])
            if fl & 4:
                continue
            nalign += 1
            if not fl & 0x900:
                prim = p
            if gene.get(p[2]) == g:
                a = AS(p)
                if a is not None and (best_true is None or a > best_true):
                    best_true = a
        if prim is None:
            return
        mapped += 1
        tx_ok += prim[2] == t
        if gene.get(prim[2]) == g:
            gene_ok += 1
        else:
            wrong_gene += 1
            a = AS(prim)
            wrong_gene_tie += a is not None and best_true is not None and best_true >= a

    cur, recs = None, []
    for p in sam_records(path):
        if p[0] != cur:
            if cur is not None:
                score(cur, recs)
            cur, recs = p[0], []
        recs.append(p)
    if cur is not None:
        score(cur, recs)
    print(json.dumps(dict(reads=n, mapped_pct=round(100 * mapped / n, 2), transcript_correct_pct=round(100 * tx_ok / n, 2),
                          gene_correct_pct=round(100 * gene_ok / n, 2), alignments_per_mapped_read=round(nalign / max(1, mapped), 2),
                          wrong_gene_reads=wrong_gene, wrong_gene_true_gene_scores_as_high=wrong_gene_tie)))

elif mode == "genome":
    # Records of one read are adjacent in every aligner's output, so reads are
    # scored one at a time (memory stays flat for millions of reads).
    d = sys.argv[3]
    truth = {}
    with open(f"{d}/reads.truth.tsv") as f:
        next(f)
        for l in f:
            r, _, _, _, _, _, ch, gs, bl, _ = l.rstrip("\n").split("\t")
            truth[r] = (ch, gs, bl)
    n = len(truth)
    tot_bases = good_bases = mapped = locus = spliced_ok = q20 = q20_wrong = 0
    spliced = 0
    for ch, gs, bl in truth.values():
        bb = [tuple(map(int, b.split("-"))) for b in bl.split(";")]
        tot_bases += sum(e - s for s, e in bb)
        spliced += len(bb) > 1

    def score(r, recs):
        global good_bases, mapped, locus, spliced_ok, q20, q20_wrong
        ch, gs, bl = truth[r]
        bb = [tuple(map(int, b.split("-"))) for b in bl.split(";")]
        tp = []
        for s, e in bb:
            tp.extend(range(s, e))
        L = len(tp)
        good = set()
        prim = None
        for p in recs:
            fl = int(p[1])
            if fl & 4 or fl & 256:
                continue
            rev = bool(fl & 16)
            if not fl & 2048:
                prim = p
            if p[2] != ch or rev != (gs == "-"):
                continue
            q, rpos = 0, int(p[3]) - 1
            for k, op in CIG.findall(p[5]):
                k = int(k)
                if op in "M=X":
                    for i in range(k):
                        if q + i < L and tp[q + i] == rpos + i:
                            good.add(q + i)
                    q += k; rpos += k
                elif op in "ISH":
                    q += k
                elif op in "DN":
                    rpos += k
        good_bases += len(good)
        if prim is None:
            return
        mapped += 1
        fl = int(prim[1]); rev = bool(fl & 16); mq = int(prim[4])
        blocks, introns = blocks_of(int(prim[3]) - 1, prim[5])
        ok = prim[2] == ch and rev == (gs == "-") and blocks and blocks[0][0] < bb[-1][1] and blocks[-1][1] > bb[0][0]
        locus += ok
        if mq >= 20:
            q20 += 1; q20_wrong += not ok
        tr_introns = [(bb[i][1], bb[i + 1][0]) for i in range(len(bb) - 1)]
        if tr_introns and ok and introns == tr_introns:
            spliced_ok += 1

    cur, recs = None, []
    for p in sam_records(path):
        if p[0] != cur:
            if cur is not None:
                score(cur, recs)
            cur, recs = p[0], []
        recs.append(p)
    if cur is not None:
        score(cur, recs)
    print(json.dumps(dict(reads=n, mapped_pct=round(100 * mapped / n, 2), locus_correct_pct=round(100 * locus / n, 2),
                          bases_placed_pct=round(100 * good_bases / tot_bases, 2), q20_pct=round(100 * q20 / n, 2), q20_wrong=q20_wrong,
                          spliced_reads=spliced, spliced_exact_pct=round(100 * spliced_ok / max(1, spliced), 2))))
