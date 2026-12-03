#!/usr/bin/env python3
"""Simulate single-end 150 bp Illumina-like RNA-seq reads from GENCODE transcripts,
with the transcript of origin, the genomic blocks and the abundance known.

Usage: sim_rna.py GENOME.fa GENES.gtf OUTDIR N_READS SEED

Writes OUTDIR/
  tx.fa            every transcript in the GTF (the quantification reference)
  tx2gene.tsv      transcript, gene, gene name, gene type, length
  tx_truth.tsv     transcript, gene, length, true TPM, reads simulated
  reads.fq         reads (unstranded library: either fragment end is read)
  reads.truth.tsv  read, transcript, gene, tx start, tx end, read strand on the
                   transcript, chrom, genomic strand, genomic blocks (0-based,
                   half-open, ascending), introns spanned

Model: 70 % of transcripts >= 300 bp are expressed; TPM ~ lognormal(0, 2);
reads are drawn in proportion to TPM x effective length (length - 250 + 1);
fragment length ~ N(250, 25) clipped to [160, transcript length]; substitution
errors rise from 0.1 % at the first base to 1 % at the last (Phred 30 -> 20);
no indels. Shorter transcripts stay in tx.fa with TPM 0.
"""
import sys, re, collections
import numpy as np

genome_fa, gtf, outdir, n_reads, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
RL, FMU, FSD = 150, 250, 25
rng = np.random.default_rng(seed)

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
    t = tx.setdefault(a["transcript_id"], dict(chrom=f[0], strand=f[6], gene=a["gene_id"], gname=a.get("gene_name", ""),
                                              gtype=a.get("gene_type", ""), exons=[]))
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
    # merge blocks that touch (adjacent exons with no intron)
    m = []
    for s, e in out:
        if m and m[-1][1] == s: m[-1] = (m[-1][0], e)
        else: m.append((s, e))
    return m

ids = list(tx)
L = np.array([tx[t]["len"] for t in ids])
expressed = (rng.random(len(ids)) < 0.7) & (L >= 300)
tpm = np.where(expressed, np.exp(rng.normal(0.0, 2.0, len(ids))), 0.0)
tpm = tpm / tpm.sum() * 1e6
eff = np.maximum(L - FMU + 1, 1)
w = tpm * eff
counts = rng.multinomial(n_reads, w / w.sum())

with open(f"{outdir}/tx.fa", "w") as f:
    for t in ids:
        s = tx[t]["seq"]
        f.write(f">{t}\n" + "\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + "\n")
with open(f"{outdir}/tx2gene.tsv", "w") as f:
    for t in ids:
        x = tx[t]; f.write(f"{t}\t{x['gene']}\t{x['gname']}\t{x['gtype']}\t{x['len']}\n")
with open(f"{outdir}/tx_truth.tsv", "w") as f:
    f.write("transcript\tgene\tlength\ttpm\treads\n")
    for i, t in enumerate(ids):
        f.write(f"{t}\t{tx[t]['gene']}\t{L[i]}\t{tpm[i]:.6g}\t{counts[i]}\n")

# per-read fragments, in a shuffled order so files are not grouped by transcript
which = np.repeat(np.arange(len(ids)), counts)
rng.shuffle(which)
flen = np.clip(np.rint(rng.normal(FMU, FSD, n_reads)).astype(int), 160, L[which])
start = (rng.random(n_reads) * (L[which] - flen + 1)).astype(int)
fwd = rng.random(n_reads) < 0.5
pos = np.arange(RL)
perr = 0.001 + 0.009 * (pos / (RL - 1)) ** 2
qual = "".join(chr(33 + int(round(-10 * np.log10(p)))) for p in perr)
OTHER = {"A": "CGT", "C": "AGT", "G": "ACT", "T": "ACG", "N": "ACGT"}
err = rng.random((n_reads, RL)) < perr
pick = rng.integers(0, 3, (n_reads, RL))
with open(f"{outdir}/reads.fq", "w") as fq, open(f"{outdir}/reads.truth.tsv", "w") as tr:
    tr.write("read\ttranscript\tgene\ttx_start\ttx_end\tread_strand\tchrom\tgenomic_strand\tblocks\tintrons\n")
    for r in range(n_reads):
        t = tx[ids[which[r]]]
        a = start[r]
        if fwd[r]:
            ts, te = a, a + RL
            s = t["seq"][ts:te]
        else:
            ts, te = a + flen[r] - RL, a + flen[r]
            s = rc(t["seq"][ts:te])
        e = np.flatnonzero(err[r])
        if len(e):
            s = list(s)
            for i in e:
                s[i] = OTHER[s[i]][pick[r, i] % len(OTHER[s[i]])]
            s = "".join(s)
        gs = ("+" if fwd[r] else "-") if t["strand"] == "+" else ("-" if fwd[r] else "+")
        bl = blocks(t, ts, te)
        fq.write(f"@r{r}\n{s}\n+\n{qual}\n")
        tr.write(f"r{r}\t{ids[which[r]]}\t{t['gene']}\t{ts}\t{te}\t{'+' if fwd[r] else '-'}\t{t['chrom']}\t{gs}\t"
                 + ";".join(f"{x}-{y}" for x, y in bl) + f"\t{len(bl) - 1}\n")
print(f"{len(ids)} transcripts ({int(expressed.sum())} expressed), {n_reads} reads, "
      f"mean errors/read {err.sum() / n_reads:.2f}", file=sys.stderr)
