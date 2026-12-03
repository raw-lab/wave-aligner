#!/usr/bin/env python3
"""Read simulator for the Wave benchmark (ground truth for every read).

Platforms (per-read error models):
  illumina  2x150 paired (insert ~N(400,50)); 0.2% sub, 0.01% ins/del
  hifi      PacBio HiFi; lognormal length ~15 kb; ~0.25% err, indel-dominated
            (homopolymer-biased)
  ont_raw   ONT R10.4.1-like raw reads; lengths resampled from the real DG3e6
            reads; per-read error drawn so median identity ~98.8% with a tail
            to ~88% (matches the real-read identity curve); homopolymer-biased
            indels; 2% chimeric (two distant segments, random strands)
  ont_pol   polished/corrected ONT; same lengths; ~0.25% err

Truth TSV: name, chrom, start(0-based), end, strand, kind[, seg2 fields for chimeras]
Usage: sim.py REF.fa OUTDIR SEED REAL_ONT.fq.gz
"""
import sys, gzip, numpy as np

ref_fa, outdir, seed, real_fq = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
rng = np.random.default_rng(seed)

# ---- reference ----
chroms = []
name, buf = None, []
for line in open(ref_fa):
    if line.startswith('>'):
        if name: chroms.append((name, ''.join(buf).upper()))
        name, buf = line[1:].split()[0], []
    else:
        buf.append(line.strip())
if name: chroms.append((name, ''.join(buf).upper()))
LUT = np.full(256, 4, dtype=np.uint8)
for i, c in enumerate(b'ACGT'): LUT[c] = i
refs = [(n, LUT[np.frombuffer(s.encode(), dtype=np.uint8)]) for n, s in chroms]
sizes = np.array([len(s) for _, s in refs], dtype=np.float64)
# N prefix sums for fast "segment has no N" checks
npref = [np.concatenate([[0], np.cumsum(s == 4)]) for _, s in refs]
BASES = np.frombuffer(b'ACGT', dtype=np.uint8)
COMP = np.array([3, 2, 1, 0, 4], dtype=np.uint8)

def pick(L):
    for _ in range(1000):
        ci = rng.choice(len(refs), p=sizes / sizes.sum())
        n = len(refs[ci][1])
        if n <= L: continue
        st = int(rng.integers(0, n - L))
        if npref[ci][st + L] - npref[ci][st] == 0:
            return ci, st
    raise RuntimeError('no N-free segment of length %d' % L)

def hp_mask(seg):
    """True at bases inside homopolymer runs of length >= 4."""
    if len(seg) < 4: return np.zeros(len(seg), bool)
    change = np.concatenate([[True], seg[1:] != seg[:-1]])
    run_id = np.cumsum(change) - 1
    run_len = np.bincount(run_id)
    return run_len[run_id] >= 4

def mutate(seg, ps, pi, pd, hp_bias):
    L = len(seg)
    hp = hp_mask(seg) if hp_bias > 1 else np.zeros(L, bool)
    mult = np.where(hp, hp_bias, 1.0)
    r = rng.random(L)
    is_del = r < pd * mult
    is_sub = (~is_del) & (r < pd * mult + ps)
    out = seg.copy()
    if is_sub.any():
        out[is_sub] = (seg[is_sub] + rng.integers(1, 4, is_sub.sum())) % 4
    ins_after = rng.random(L) < pi * mult
    keep = ~is_del
    # build with insertions: repeat each kept base (1 + ins_len) times, then overwrite inserted slots
    ins_len = np.where(ins_after, rng.geometric(0.75, L), 0)
    ins_len[~keep] = np.where(ins_after[~keep], ins_len[~keep], 0)
    counts = keep.astype(np.int64) + ins_len
    res = np.repeat(out, counts)
    # positions of inserted bases: within each base's block, slots after the first (if kept)
    if ins_len.sum():
        starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
        first_ins = starts + keep.astype(np.int64)
        idx = np.concatenate([np.arange(a, a + n) for a, n in zip(first_ins[ins_len > 0], ins_len[ins_len > 0])])
        res[idx] = rng.integers(0, 4, len(idx))
    return res

def to_str(a, rc):
    if rc: a = COMP[a[::-1]]
    return BASES[np.minimum(a, 3)].tobytes().decode()

def qual(n, q):
    return chr(33 + q) * n

def write_reads(path_fq, path_truth, reads):
    with open(path_fq, 'w') as f, open(path_truth, 'w') as t:
        for nm, s, q, truth in reads:
            f.write(f'@{nm}\n{s}\n+\n{q}\n')
            t.write(nm + '\t' + '\t'.join(map(str, truth)) + '\n')

# ---- real ONT length distribution ----
real_lens = []
with gzip.open(real_fq, 'rt') as f:
    for i, line in enumerate(f):
        if i % 4 == 1: real_lens.append(len(line) - 1)
real_lens = np.array(real_lens)

def ont_err_rate():
    # median ~1.2% total error, 15% tail up to ~12%
    if rng.random() < 0.15:
        return float(rng.uniform(0.03, 0.12))
    return float(np.clip(rng.lognormal(np.log(0.012), 0.35), 0.003, 0.03))

def sim_long(kind, n, lengths_fn, err_fn, split, hp_bias, chim_frac):
    reads = []
    for i in range(n):
        L = int(lengths_fn())
        e = err_fn()
        ps, pi, pd = e * split[0], e * split[1], e * split[2]
        if rng.random() < chim_frac:
            L1 = max(500, int(L * rng.uniform(0.3, 0.7))); L2 = max(500, L - L1)
            c1, s1 = pick(L1); c2, s2 = pick(L2)
            r1, r2 = rng.random() < 0.5, rng.random() < 0.5
            a = mutate(refs[c1][1][s1:s1 + L1], ps, pi, pd, hp_bias)
            b = mutate(refs[c2][1][s2:s2 + L2], ps, pi, pd, hp_bias)
            seq = to_str(a, r1) + to_str(b, r2)
            truth = (refs[c1][0], s1, s1 + L1, '-' if r1 else '+', kind + '_chim',
                     refs[c2][0], s2, s2 + L2, '-' if r2 else '+')
        else:
            c, s = pick(L)
            rc = rng.random() < 0.5
            seq = to_str(mutate(refs[c][1][s:s + L], ps, pi, pd, hp_bias), rc)
            truth = (refs[c][0], s, s + L, '-' if rc else '+', kind)
        q = 20 if e > 0.02 else 30
        reads.append((f'{kind}_{i}', seq, qual(len(seq), q), truth))
    return reads

# ---- HiFi ----
hifi = sim_long('hifi', 2000,
                lambda: np.clip(rng.lognormal(np.log(15000), 0.25), 5000, 30000),
                lambda: float(np.clip(rng.lognormal(np.log(0.0025), 0.4), 0.0005, 0.01)),
                (0.2, 0.4, 0.4), 3.0, 0.0)
write_reads(f'{outdir}/hifi.fq', f'{outdir}/hifi.truth', hifi)
# ---- ONT raw ----
ont_len = lambda: np.clip(real_lens[rng.integers(0, len(real_lens))], 200, 100000)
ont = sim_long('ont', 6000, ont_len, ont_err_rate, (0.35, 0.25, 0.40), 3.0, 0.02)
write_reads(f'{outdir}/ont_raw.fq', f'{outdir}/ont_raw.truth', ont)
# ---- ONT polished ----
pol = sim_long('pol', 6000, ont_len,
               lambda: float(np.clip(rng.lognormal(np.log(0.0025), 0.35), 0.0005, 0.008)),
               (0.3, 0.3, 0.4), 2.0, 0.0)
write_reads(f'{outdir}/ont_pol.fq', f'{outdir}/ont_pol.truth', pol)
# ---- Illumina 2x150 ----
r1s, r2s = [], []
for i in range(50000):
    ins = int(np.clip(rng.normal(400, 50), 200, 700))
    c, s = pick(ins)
    frag = refs[c][1][s:s + ins]
    rc = rng.random() < 0.5
    if rc: frag = COMP[frag[::-1]]
    a = mutate(frag[:150], 0.002, 0.0001, 0.0001, 1.0)
    b = mutate(COMP[frag[::-1]][:150], 0.002, 0.0001, 0.0001, 1.0)
    # truth in reference coordinates for each mate
    if not rc:
        t1 = (refs[c][0], s, s + 150, '+', 'ill'); t2 = (refs[c][0], s + ins - 150, s + ins, '-', 'ill')
    else:
        t1 = (refs[c][0], s + ins - 150, s + ins, '-', 'ill'); t2 = (refs[c][0], s, s + 150, '+', 'ill')
    r1s.append((f'ill_{i}/1', to_str(a, False), qual(len(a), 35), t1))
    r2s.append((f'ill_{i}/2', to_str(b, False), qual(len(b), 35), t2))
write_reads(f'{outdir}/ill_R1.fq', f'{outdir}/ill_R1.truth', r1s)
write_reads(f'{outdir}/ill_R2.fq', f'{outdir}/ill_R2.truth', r2s)
print('done', {k: len(v) for k, v in dict(hifi=hifi, ont=ont, pol=pol, ill=r1s).items()})
