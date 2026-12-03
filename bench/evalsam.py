#!/usr/bin/env python3
"""SAM evaluation for the Wave benchmark.

  truth  SAM TRUTH            -> accuracy vs simulated truth (primary records)
  real   SAM                  -> real-read stats (as in Rick's fig 3)
  check  SAM REF.fa READS.fq  -> validation matrix (as in Rick's fig 2)

All modes print one JSON object.
"""
import sys, json, re, gzip, collections

CIG = re.compile(r'(\d+)([MIDNSHP=X])')

def parse_cigar(c):
    return [(int(n), op) for n, op in CIG.findall(c)] if c != '*' else []

def ref_span(cig):
    return sum(n for n, op in cig if op in 'MDN=X')

def qlen_consumed(cig):
    return sum(n for n, op in cig if op in 'MIS=X')

def records(path):
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as f:
        for line in f:
            if line[0] == '@':
                continue
            p = line.rstrip('\n').split('\t')
            yield p

def tags(p):
    d = {}
    for t in p[11:]:
        k, ty, v = t.split(':', 2)
        d[k] = int(v) if ty == 'i' else v
    return d

def base_name(n):
    return n[:-2] if n.endswith('/1') or n.endswith('/2') else n

def resolver(T):
    """Map SAM read names to the truth file's spelling. bwa drops a trailing /1 or
    /2, so when both mates of a pair are mapped as single-end reads they share a
    name; the first primary (or unmapped) record of a name is then /1 and the second
    /2 (output keeps input order, where every /1 read precedes its /2), and
    secondary/supplementary records belong to the read opened last."""
    import collections as _c
    count, last = _c.Counter(), {}
    def res(n, flag=0):
        if n in T:
            return n
        if base_name(n) in T:
            return base_name(n)
        c1, c2 = n + '/1' in T, n + '/2' in T
        if c1 and c2:
            if flag & 0x900:
                return last.get(n, n + '/1')
            count[n] += 1
            last[n] = n + ('/1' if count[n] == 1 else '/2')
            return last[n]
        return n + '/1' if c1 else (n + '/2' if c2 else n)
    return res

def load_truth(path):
    T = {}
    for line in open(path):
        f = line.rstrip('\n').split('\t')
        segs = [(f[1], int(f[2]), int(f[3]), f[4])]
        if len(f) > 6:
            segs.append((f[6], int(f[7]), int(f[8]), f[9]))
        T[f[0]] = segs
    return T

def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))

def is_correct(chrom, s, e, strand, segs, ratio=0.1):
    for (c, ts, te, tst) in segs:
        if c == chrom and tst == strand and overlap(s, e, ts, te) >= ratio * min(te - ts, e - s):
            return True
    return False

def mode_truth(sam, truth_path):
    T = load_truth(truth_path)
    resolve = resolver(T)
    prim = {}
    supp = collections.defaultdict(list)
    for p in records(sam):
        flag = int(p[1])
        name = resolve(p[0], flag)
        if flag & 4 or flag & 256:
            if not (flag & 256) and not (flag & 2048):
                prim.setdefault(name, None)
            continue
        cig = parse_cigar(p[5])
        s = int(p[3]) - 1
        e = s + ref_span(cig)
        rec = (p[2], s, e, '-' if flag & 16 else '+', int(p[4]))
        if flag & 2048:
            supp[name].append(rec)
        else:
            prim[name] = rec
    n = len(T)
    mapped = correct = q20 = q20c = wrong_q20 = q60 = q60_wrong = 0
    chim = chim_split = 0
    for name, segs in T.items():
        r = prim.get(name)
        if len(segs) > 1:
            chim += 1
        if not r:
            continue
        mapped += 1
        ok = is_correct(r[0], r[1], r[2], r[3], segs)
        correct += ok
        if r[4] >= 20:
            q20 += 1; q20c += ok; wrong_q20 += (not ok)
        if r[4] >= 60:
            q60 += 1; q60_wrong += (not ok)
        if len(segs) > 1 and ok:
            # split detected = a supplementary record hits the other segment
            for s2 in supp.get(name, []):
                if is_correct(s2[0], s2[1], s2[2], s2[3], segs) and not (
                        overlap(s2[1], s2[2], r[1], r[2]) > 0 and s2[3] == r[3]):
                    chim_split += 1
                    break
    return dict(reads=n, mapped=mapped, mapped_pct=100 * mapped / n,
                correct_pct=100 * correct / n,
                precision_pct=100 * correct / max(1, mapped),
                q20=q20, q20_pct=100 * q20 / n, q20_wrong=wrong_q20,
                q20_err_ppm=1e6 * wrong_q20 / max(1, q20),
                q60=q60, q60_wrong=q60_wrong,
                chimeras=chim, chimeras_split_found=chim_split)

def gc_identity(cig, nm):
    """Gap-compressed identity (minimap2 'de'): 1 - (subs + gap opens)/(matches + gap opens)."""
    m = sum(n for n, op in cig if op in 'M=X')
    ins_b = sum(n for n, op in cig if op == 'I'); del_b = sum(n for n, op in cig if op == 'D')
    gaps = sum(1 for n, op in cig if op in 'ID')
    subs = nm - ins_b - del_b
    if m + gaps == 0:
        return None
    return 1.0 - (subs + gaps) / (m + gaps)

def mode_real(sam):
    reads = {}
    nsupp = 0
    split_reads = set()
    idents = []
    for p in records(sam):
        flag = int(p[1]); name = p[0]
        if flag & 256:
            continue
        if flag & 4:
            reads.setdefault(name, None); continue
        cig = parse_cigar(p[5])
        if flag & 2048:
            nsupp += 1; split_reads.add(name); continue
        t = tags(p)
        aligned = sum(n for n, op in cig if op in 'M=XI')
        reads[name] = (int(p[4]), aligned, p[2], int(p[3]), flag & 16)
        if 'NM' in t:
            gi = gc_identity(cig, t['NM'])
            if gi is not None:
                idents.append(gi)
    n = len(reads)
    vals = [v for v in reads.values() if v]
    q20 = sum(1 for v in vals if v[0] >= 20)
    lowq = sum(1 for v in vals if v[0] < 20)
    short = sum(1 for v in vals if v[1] < 200)
    idents.sort()
    med = idents[len(idents) // 2] if idents else None
    return dict(reads=n, mapped=len(vals), q20_pct=100 * q20 / n, placed_lowq_pct=100 * lowq / n,
                unplaced_pct=100 * (n - len(vals)) / n, aligned_lt200_pct=100 * short / n,
                split_reads=len(split_reads), supplementary=nsupp,
                split_pct_of_mapped=100 * len(split_reads) / max(1, len(vals)),
                median_identity=med,
                identity_p10=idents[len(idents) // 10] if idents else None)

def read_fasta(path):
    seqs = {}; name = None; buf = []
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as f:
        for line in f:
            if line[0] == '>':
                if name: seqs[name] = ''.join(buf).upper()
                name = line[1:].split()[0]; buf = []
            else:
                buf.append(line.strip())
    if name: seqs[name] = ''.join(buf).upper()
    return seqs

def read_fastq(path):
    R = {}
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as f:
        while True:
            h = f.readline()
            if not h: break
            s = f.readline().strip(); f.readline(); q = f.readline().strip()
            R[h[1:].split()[0]] = (s.upper(), q)
    return R

COMP = str.maketrans('ACGTN', 'TGCAN')
def rc(s): return s.translate(COMP)[::-1]

def mode_check(sam, ref_path, reads_path):
    REF = read_fasta(ref_path)
    READS = read_fastq(reads_path)
    v = collections.Counter()
    prim_count = collections.Counter()
    aln_by_read = collections.defaultdict(list)
    sa_by_read = {}
    nrec = 0
    for p in records(sam):
        nrec += 1
        flag = int(p[1]); name = p[0]
        if name not in READS and base_name(name) in READS:
            name = base_name(name)
        if not (flag & 256) and not (flag & 2048):
            prim_count[name] += 1
        if flag & 4:
            continue
        cig = parse_cigar(p[5]); seq = p[9]; qual = p[10]
        t = tags(p)
        rd = READS.get(name)
        if rd is None:
            v['orphan_record'] += 1; continue
        rlen = len(rd[0])
        if seq != '*' and qlen_consumed(cig) != len(seq):
            v['cigar_ne_seq'] += 1
        if (flag & 2048) and seq == '*':
            v['supp_without_seq'] += 1
        hard = sum(n for n, op in cig if op == 'H')
        if qlen_consumed(cig) + hard != rlen:
            v['clips_plus_aligned_ne_readlen'] += 1
        if seq != '*':
            full = rc(rd[0]) if flag & 16 else rd[0]
            lead_h = cig[0][0] if cig and cig[0][1] == 'H' else 0
            if full[lead_h:lead_h + len(seq)] != seq:
                v['seq_ne_read'] += 1
            if qual != '*':
                fq = rd[1][::-1] if flag & 16 else rd[1]
                if fq[lead_h:lead_h + len(qual)] != qual:
                    v['qual_ne_read'] += 1
        # NM recount
        if 'NM' in t and seq != '*':
            ref = REF.get(p[2], '')
            rp = int(p[3]) - 1; qp = 0; nm = 0
            for n, op in cig:
                if op in 'M=X':
                    a = seq[qp:qp + n]; b = ref[rp:rp + n]
                    nm += sum(1 for x, y in zip(a, b) if x != y)
                    qp += n; rp += n
                elif op == 'I':
                    nm += n; qp += n
                elif op == 'D':
                    nm += n; rp += n
                elif op == 'S':
                    qp += n
            if nm != t['NM']:
                v['nm_mismatch'] += 1
        rec = (p[2], int(p[3]), '-' if flag & 16 else '+', p[5], int(p[4]), t.get('NM'))
        if not (flag & 256):
            aln_by_read[name].append(rec)
            if 'SA' in t:
                sa_by_read.setdefault(name, []).append((rec, t['SA']))
    for name in READS:
        c = prim_count.get(name, 0)
        if c != 1:
            v['not_exactly_one_primary'] += 1
    for name, alns in aln_by_read.items():
        if len(alns) > 1:
            # each record's SA must list exactly the other alignments
            sas = sa_by_read.get(name, [])
            if len(sas) != len(alns):
                v['sa_missing'] += 1; continue
            for rec, sa in sas:
                listed = set((e.split(',')[0], int(e.split(',')[1]), e.split(',')[2])
                             for e in sa.strip(';').split(';'))
                others = set((a[0], a[1], a[2]) for a in alns if a != rec)
                if listed != others:
                    v['sa_wrong'] += 1; break
    # htslib decodability
    try:
        import pysam
        with pysam.AlignmentFile(sam, 'r') as fh:
            for _ in fh:
                pass
        v['htslib_decode_fail'] += 0
    except Exception as e:
        v['htslib_decode_fail'] += 1
    out = dict(records=nrec)
    for k in ['htslib_decode_fail', 'cigar_ne_seq', 'supp_without_seq', 'clips_plus_aligned_ne_readlen',
              'seq_ne_read', 'qual_ne_read', 'not_exactly_one_primary', 'nm_mismatch', 'sa_missing',
              'sa_wrong', 'orphan_record']:
        out[k] = v.get(k, 0)
    return out

if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'truth':
        print(json.dumps(mode_truth(sys.argv[2], sys.argv[3])))
    elif m == 'real':
        print(json.dumps(mode_real(sys.argv[2])))
    elif m == 'check':
        print(json.dumps(mode_check(sys.argv[2], sys.argv[3], sys.argv[4])))
