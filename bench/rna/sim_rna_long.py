#!/usr/bin/env python3
"""Simulate nanopore-like cDNA long reads from the transcripts of sim_rna.py,
with the genomic blocks of every read known.

Usage: sim_rna_long.py GENOME.fa GENES.gtf SHORT_DATA_DIR OUTDIR N_READS SEED

Expression comes from SHORT_DATA_DIR/tx_truth.tsv (the same transcriptome and
TPMs as the short-read set). Model: a read is one cDNA molecule, picked in
proportion to TPM (not length); half are full length, the rest lose a uniform
share of the 5' end (5'-degraded / incompletely reverse-transcribed), and each
loses 0-15 bases at the 3' end; either strand is sequenced. Errors: 3 %
substitutions, 2 % insertions, 2 % deletions (indel lengths geometric, mean
1.4), uniform along the read — about 7 % overall, raw-nanopore-like.

Writes OUTDIR/reads.fq and OUTDIR/reads.truth.tsv in sim_rna.py's format
(read, transcript, gene, tx start, tx end, read strand, chrom, genomic strand,
genomic blocks, introns). The blocks are those of the transcript segment the
read was copied from; sequencing errors do not move them.
"""
import sys, re, collections
import numpy as np

genome_fa, gtf, short_dir, outdir, n_reads, seed = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(seed)
P_SUB, P_INS, P_DEL, P_EXT = 0.03, 0.02, 0.02, 0.3

seqs, name, buf = {}, None, []
for line in open(genome_fa):
    if line.startswith(">"):
        if name: seqs[name] = "".join(buf).upper()
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
if name: seqs[name] = "".join(buf).upper()

attr = re.compile(r'(\S+) "([^"]*)"')
tx = collections.OrderedDict()
for line in open(gtf):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "exon": continue
    a = dict(attr.findall(f[8]))
    t = tx.setdefault(a["transcript_id"], dict(chrom=f[0], strand=f[6], gene=a["gene_id"], exons=[]))
    t["exons"].append((int(f[3]) - 1, int(f[4])))
COMP = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s.translate(COMP)[::-1]
for tid, t in tx.items():
    t["exons"].sort()
    s = "".join(seqs[t["chrom"]][a:b] for a, b in t["exons"])
    t["seq"] = s if t["strand"] == "+" else rc(s)
    t["len"] = len(s)

def blocks(t, a, b):
    """Transcript interval [a, b) -> ascending genomic blocks."""
    L = t["len"]
    if t["strand"] == "-":
        a, b = L - b, L - a
    out, off = [], 0
    for s, e in t["exons"]:
        n = e - s
        lo, hi = max(a, off), min(b, off + n)
        if lo < hi:
            out.append((s + lo - off, s + hi - off))
        off += n
    m = []
    for s, e in out:
        if m and m[-1][1] == s: m[-1] = (m[-1][0], e)
        else: m.append((s, e))
    return m

tpm = {}
with open(f"{short_dir}/tx_truth.tsv") as f:
    next(f)
    for l in f:
        t, g, L, p, n = l.rstrip("\n").split("\t")
        tpm[t] = float(p)
ids = [t for t in tx if tpm.get(t, 0) > 0 and tx[t]["len"] >= 200]
w = np.array([tpm[t] for t in ids])
pick = rng.choice(len(ids), size=n_reads, p=w / w.sum())
BASES = "ACGT"

def geom():
    k = 1
    while rng.random() < P_EXT:
        k += 1
    return k

def mutate(s):
    """Copy s with substitutions, insertions and deletions (events drawn per base)."""
    n = len(s)
    ev = rng.random(n)
    out = []
    i = 0
    for j in np.flatnonzero(ev < P_SUB + P_INS + P_DEL):
        if j < i:
            continue  # inside a deletion
        out.append(s[i:j])
        e = ev[j]
        if e < P_SUB:
            c = s[j]
            out.append(BASES[(BASES.index(c) + 1 + int(rng.integers(0, 3))) % 4] if c in BASES else "A")
            i = j + 1
        elif e < P_SUB + P_INS:
            out.append("".join(BASES[x] for x in rng.integers(0, 4, geom())))
            out.append(s[j])
            i = j + 1
        else:
            i = j + geom()
    out.append(s[i:])
    return "".join(out)

nerr = 0
with open(f"{outdir}/reads.fq", "w") as fq, open(f"{outdir}/reads.truth.tsv", "w") as tr:
    tr.write("read\ttranscript\tgene\ttx_start\ttx_end\tread_strand\tchrom\tgenomic_strand\tblocks\tintrons\n")
    for r in range(n_reads):
        tid = ids[pick[r]]
        t = tx[tid]
        L = t["len"]
        te = L - int(rng.integers(0, 16))
        ts = 0 if rng.random() < 0.5 else int(rng.random() * max(1, te - 150))
        fwd = rng.random() < 0.5
        s = t["seq"][ts:te]
        if not fwd:
            s = rc(s)
        m = mutate(s)
        gs = ("+" if fwd else "-") if t["strand"] == "+" else ("-" if fwd else "+")
        bl = blocks(t, ts, te)
        fq.write(f"@L{r}\n{m}\n+\n{'+' * len(m)}\n")
        tr.write(f"L{r}\t{tid}\t{t['gene']}\t{ts}\t{te}\t{'+' if fwd else '-'}\t{t['chrom']}\t{gs}\t"
                 + ";".join(f"{x}-{y}" for x, y in bl) + f"\t{len(bl) - 1}\n")
print(f"{n_reads} reads from {len(ids)} expressed transcripts", file=sys.stderr)
