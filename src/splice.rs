//! Splice-aware alignment for RNA-seq and cDNA reads (`wave align --splice`).
//!
//! Splice mode changes three things, all opt-in (the DNA presets never reach
//! this module):
//!
//! 1. **Chaining** may let the reference skip ahead by an intron
//!    (`mapper::Mapper::chain`): a skip of `d ≥ min_intron` bases costs
//!    `min(linear, log2 d)` instead of being refused.
//! 2. **Junction placement** ([`split`]): between the last anchor of one exon
//!    segment and the first anchor of the next, the read stretch (plus up to
//!    `delta` bases of each anchor, so a junction is never forced to an anchor
//!    edge) is cut into a left part that continues the upstream exon and a
//!    right part that leads into the downstream exon. The cut and both intron
//!    ends maximise alignment score plus a splice-motif score: GT‥AG and its
//!    reverse complement CT‥AC are free, GC‥AG, AT‥AC and theirs cost a little,
//!    anything else costs more than a mismatch. Most junctions are placed by an
//!    ungapped scan in O(n); a banded gap-affine DP from both sides handles
//!    junctions with nearby indels (long reads).
//! 3. **Junction rescue** ([`JuncDb`] + `mapper::Mapper::rescue`): a read end
//!    that overhangs a junction by fewer bases than a seed cannot be chained
//!    across it. Junctions seen in confidently spliced alignments during the
//!    run are collected; after the run, reads whose ends look clipped or
//!    mismatched are re-examined against them. The database is complete before
//!    any rescue, so results do not depend on read order or thread count.

use crate::dp::Scoring;
use crate::mmidx::MmIndex;

const NEG: i32 = i32::MIN / 4;

/// Splice-mode parameters (score units of the preset's [`Scoring`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpliceParams {
    /// Shortest reference skip treated as an intron (shorter ones are deletions).
    pub min_intron: u32,
    /// Longest intron considered.
    pub max_intron: u32,
    /// Penalty of a GC‥AG (or CT‥GC) junction.
    pub pen_gc: i32,
    /// Penalty of an AT‥AC (or GT‥AT) junction.
    pub pen_at: i32,
    /// Penalty of a non-canonical junction.
    pub pen_nc: i32,
    /// Bases a junction may move into a flanking anchor.
    pub delta: u32,
    /// Max half-width of the junction DP band.
    pub band: i32,
    /// First pass: an alignment end with a mismatch, indel or clip within this
    /// many bases is re-examined against the junction database.
    pub end_win: u32,
    /// First pass: a clipped end needs at least this many clipped bases to be
    /// re-examined (0 = any clip, or a mismatch within `end_win`).
    pub min_clip: u32,
    /// Database: aligned bases needed on both sides of an observed junction.
    pub db_min_ovh: u32,
    /// Database: observations needed for a non-canonical junction.
    pub db_min_nc: u32,
    /// Rescue: bases an alignment end may be pulled back to meet a junction.
    pub rescue_back: u32,
    /// Rescue: read bases a junction must carry past itself (unless it reaches
    /// the read end) to be used.
    pub min_ext: u32,
    /// Largest score drop below an all-match alignment at which a junction is
    /// still placed (plus `jdrop_slope`/100 per read base of the junction
    /// window, for noisy reads); a worse one is retried through a hidden exon,
    /// then splits the alignment.
    pub max_jdrop: i32,
    pub jdrop_slope: i32,
    /// Hidden-exon search: seed length, seeds needed on one diagonal, shortest
    /// read stretch searched, longest reference stretch scanned.
    pub mid_k: u32,
    pub mid_hits: u32,
    pub mid_min_gap: u32,
    pub mid_max_scan: u32,
    /// Penalty for each canonical splice site whose flanking base breaks the
    /// consensus (GT/CT followed by a purine; AG/AC preceded by a pyrimidine:
    /// GTR‥YAG on either strand).
    pub flank: i32,
}

impl SpliceParams {
    /// Short reads (Illumina RNA-seq; `sr` scoring a=2 b=8).
    pub fn short_reads() -> Self {
        SpliceParams {
            min_intron: 20,
            max_intron: 500_000,
            pen_gc: 6,
            pen_at: 10,
            pen_nc: 20,
            delta: 8,
            band: 8,
            end_win: 12,
            min_clip: 0,
            db_min_ovh: 12,
            db_min_nc: 2,
            rescue_back: 12,
            min_ext: 10,
            max_jdrop: 30,
            jdrop_slope: 0,
            mid_k: 11,
            mid_hits: 1,
            mid_min_gap: 12,
            mid_max_scan: 200_000,
            flank: 1,
        }
    }
    /// Long reads (nanopore / PacBio cDNA; long-read scoring a=2 b=4).
    pub fn long_reads() -> Self {
        SpliceParams {
            min_intron: 20,
            max_intron: 500_000,
            pen_gc: 4,
            pen_at: 6,
            pen_nc: 16,
            delta: 10,
            band: 48,
            end_win: 0,
            min_clip: 8,
            db_min_ovh: 20,
            db_min_nc: 3,
            rescue_back: 24,
            min_ext: 20,
            max_jdrop: 30,
            jdrop_slope: 100,
            mid_k: 11,
            mid_hits: 2,
            mid_min_gap: 20,
            mid_max_scan: 200_000,
            flank: 2,
        }
    }
    /// Penalty of a junction with this motif when the transcript strand is
    /// `strand` (0 = either): a canonical motif of the other strand counts as
    /// non-canonical.
    #[inline]
    pub fn pen_on(&self, m: Motif, strand: u8) -> i32 {
        if strand != 0 && m.strand() != 0 && m.strand() != strand {
            self.pen_nc
        } else {
            self.pen(m)
        }
    }
    /// Penalty of a junction with this motif.
    #[inline]
    pub fn pen(&self, m: Motif) -> i32 {
        match m {
            Motif::GtAg | Motif::CtAc => 0,
            Motif::GcAg | Motif::CtGc => self.pen_gc,
            Motif::AtAc | Motif::GtAt => self.pen_at,
            Motif::Other => self.pen_nc,
        }
    }
}

/// Splice motif of an intron: forward-strand dinucleotides at its first and
/// last two bases. `CtAc`, `CtGc` and `GtAt` are the reverse complements of
/// `GtAg`, `GcAg` and `AtAc` (a minus-strand transcript).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Motif {
    GtAg,
    GcAg,
    AtAc,
    CtAc,
    CtGc,
    GtAt,
    Other,
}

impl Motif {
    /// Motif from 2-bit codes: `d0 d1` = first two intron bases, `a0 a1` = last two.
    #[inline]
    pub fn of(d0: u8, d1: u8, a0: u8, a1: u8) -> Motif {
        match (donor_class(d0, d1), acc_class(a0, a1)) {
            (0, 0) => Motif::GtAg,
            (1, 0) => Motif::GcAg,
            (2, 1) => Motif::AtAc,
            (3, 1) => Motif::CtAc,
            (3, 2) => Motif::CtGc,
            (0, 3) => Motif::GtAt,
            _ => Motif::Other,
        }
    }
    /// Transcript strand implied by the motif (`b'+'`, `b'-'`, or 0).
    #[inline]
    pub fn strand(self) -> u8 {
        match self {
            Motif::GtAg | Motif::GcAg | Motif::AtAc => b'+',
            Motif::CtAc | Motif::CtGc | Motif::GtAt => b'-',
            Motif::Other => 0,
        }
    }
}

/// Class of the first two intron bases: 0 GT, 1 GC, 2 AT, 3 CT, 4 other.
#[inline]
fn donor_class(b0: u8, b1: u8) -> usize {
    match (b0, b1) {
        (2, 3) => 0,
        (2, 1) => 1,
        (0, 3) => 2,
        (1, 3) => 3,
        _ => 4,
    }
}

/// Class of the last two intron bases: 0 AG, 1 AC, 2 GC, 3 AT, 4 other.
#[inline]
fn acc_class(b0: u8, b1: u8) -> usize {
    match (b0, b1) {
        (0, 2) => 0,
        (0, 1) => 1,
        (2, 1) => 2,
        (0, 3) => 3,
        _ => 4,
    }
}

/// (donor class, acceptor class, motif) of every non-"other" motif.
const PAIRS: [(usize, usize, Motif); 6] = [
    (0, 0, Motif::GtAg),
    (3, 1, Motif::CtAc),
    (1, 0, Motif::GcAg),
    (3, 2, Motif::CtGc),
    (2, 1, Motif::AtAc),
    (0, 3, Motif::GtAt),
];

#[inline(always)]
fn subst(a: u8, b: u8, sc: &Scoring) -> i32 {
    if a > 3 || b > 3 {
        -sc.n
    } else if a == b {
        sc.a
    } else {
        -sc.b
    }
}

/// A placed junction: `q[..x]` aligns to `l[..lj]`, `q[x..]` to the last `rj`
/// bases of `r`; the intron runs from `l[lj]` to just before `r[r.len() - rj]`.
#[derive(Clone, Copy, Debug)]
pub struct Split {
    pub x: usize,
    pub lj: usize,
    pub rj: usize,
    /// Alignment score of both parts minus the motif penalty.
    pub score: i32,
    pub pen: i32,
    pub motif: Motif,
}

/// Scratch for [`split`].
#[derive(Default)]
pub struct SpliceScratch {
    pre: Vec<i32>,
    suf: Vec<i32>,
    fb: Vec<[(i32, u32); 5]>,
    bb: Vec<[(i32, u32); 5]>,
    h: Vec<i32>,
    hp: Vec<i32>,
    f: Vec<i32>,
    fp: Vec<i32>,
    qr: Vec<u8>,
    rr: Vec<u8>,
    ktab: Vec<(u32, u32)>,
    hits: Vec<(i64, u32, u32)>,
    /// Junctions placed by the gapped DP (diagnostics).
    pub gapped: u64,
    /// Junctions placed by the ungapped scan.
    pub ungapped: u64,
}

/// Flank penalty of a candidate intron start at `t[j]` (forward strand).
#[inline]
fn donor_flank(t: &[u8], j: usize, sp: &SpliceParams) -> i32 {
    let c = donor_class(t[j], t[j + 1]);
    if (c == 0 || c == 3) && j + 2 < t.len() && (t[j + 2] == 1 || t[j + 2] == 3) {
        sp.flank // GT/CT not followed by a purine
    } else {
        0
    }
}

/// Flank penalty of a candidate intron end at `t[p - 2..p]` (forward strand).
#[inline]
fn acc_flank(t: &[u8], p: usize, sp: &SpliceParams) -> i32 {
    let c = acc_class(t[p - 2], t[p - 1]);
    if (c == 0 || c == 1) && p >= 3 && (t[p - 3] == 0 || t[p - 3] == 2) {
        sp.flank // AG/AC not preceded by a pyrimidine
    } else {
        0
    }
}

/// Place one junction (see the module docs). `l` starts where `q[0]` aligns
/// and should extend `q.len() + band + 2` bases; `r` ends where `q`'s last base
/// aligns and should start as far back. With `strand` = `b'+'`/`b'-'`, only
/// that strand's motifs count as canonical. Returns `None` if no split fits.
#[allow(clippy::too_many_arguments)]
pub fn split(q: &[u8], l: &[u8], r: &[u8], sc: &Scoring, sp: &SpliceParams, band: i32, strand: u8, s: &mut SpliceScratch) -> Option<Split> {
    let n = q.len();
    // Ungapped scan: the left part continues the upstream anchor's diagonal,
    // the right part the downstream one's; O(n).
    let mut best: Option<Split> = None;
    if l.len() >= n + 2 && r.len() >= n + 2 {
        let roff = r.len() - n;
        s.pre.clear();
        s.pre.push(0);
        for i in 0..n {
            let v = s.pre[i] + subst(q[i], l[i], sc);
            s.pre.push(v);
        }
        s.suf.clear();
        s.suf.resize(n + 1, 0);
        for i in (0..n).rev() {
            s.suf[i] = s.suf[i + 1] + subst(q[i], r[roff + i], sc);
        }
        for x in 0..=n {
            let motif = Motif::of(l[x], l[x + 1], r[roff + x - 2], r[roff + x - 1]);
            let pen = sp.pen_on(motif, strand);
            let v = s.pre[x] + s.suf[x] - pen - donor_flank(l, x, sp) - acc_flank(r, roff + x, sp);
            if best.map_or(true, |b| v > b.score) {
                best = Some(Split { x, lj: x, rj: n - x, score: v, pen, motif });
            }
        }
        // Any gapped alignment of q scores at most a·n − (o + e), so an
        // ungapped split within that of a·n cannot be beaten by the DP.
        if best.is_some_and(|b| sc.a * n as i32 - b.score <= sc.o + sc.e) {
            s.ungapped += 1;
            return best;
        }
    }
    // Gapped: best end per motif class of every prefix of q against l, and of
    // every suffix of q against r (computed on reversed sequences), combined.
    s.gapped += 1;
    let mut fb = std::mem::take(&mut s.fb);
    let mut bb = std::mem::take(&mut s.bb);
    dp_ends(q, l, sc, sp, band, false, &mut fb, s);
    s.qr.clear();
    s.qr.extend(q.iter().rev());
    s.rr.clear();
    s.rr.extend(r.iter().rev());
    let (qr, rr) = (std::mem::take(&mut s.qr), std::mem::take(&mut s.rr));
    dp_ends(&qr, &rr, sc, sp, band, true, &mut bb, s);
    s.qr = qr;
    s.rr = rr;
    for x in 0..=n {
        let (f, b) = (&fb[x], &bb[n - x]);
        for &(dc, ac, motif) in PAIRS.iter() {
            if f[dc].0 <= NEG / 2 || b[ac].0 <= NEG / 2 || (strand != 0 && motif.strand() != strand) {
                continue;
            }
            let pen = sp.pen(motif);
            let v = f[dc].0 + b[ac].0 - pen;
            if best.map_or(true, |bs| v > bs.score) {
                best = Some(Split { x, lj: f[dc].1 as usize, rj: b[ac].1 as usize, score: v, pen, motif });
            }
        }
        if f[4].0 > NEG / 2 && b[4].0 > NEG / 2 {
            let (lj, rj) = (f[4].1 as usize, b[4].1 as usize);
            let motif = Motif::of(l[lj], l[lj + 1], r[r.len() - rj - 2], r[r.len() - rj - 1]);
            let pen = sp.pen_on(motif, strand);
            let v = f[4].0 + b[4].0 - pen;
            if best.map_or(true, |bs| v > bs.score) {
                best = Some(Split { x, lj, rj, score: v, pen, motif });
            }
        }
    }
    s.fb = fb;
    s.bb = bb;
    best
}

/// Hidden-exon seed: the longest exact block `(q_off, t_off, len)` around a
/// `k`-mer of `q` found in `t`, on the diagonal (±3) that collects the most
/// such seeds, provided it collects at least `min_hits`. `q` is a few dozen to
/// a few hundred bases, `t` up to an intron pair long: `q`'s k-mers go in a
/// small hash table and `t` is scanned once.
pub fn seed_block(q: &[u8], t: &[u8], k: usize, min_hits: usize, s: &mut SpliceScratch) -> Option<(usize, usize, usize)> {
    if k == 0 || k > 15 || q.len() < k || t.len() < k {
        return None;
    }
    let nk = q.len() - k + 1;
    let size = (2 * nk).next_power_of_two().max(16);
    let bits = size.trailing_zeros();
    let kmask: u32 = (1u32 << (2 * k)) - 1;
    let slot = |code: u32| (code.wrapping_mul(0x9E37_79B1) >> (32 - bits)) as usize;
    s.ktab.clear();
    s.ktab.resize(size, (0, 0));
    let (mut code, mut l) = (0u32, 0usize);
    for (i, &c) in q.iter().enumerate() {
        if c > 3 {
            l = 0;
            continue;
        }
        code = ((code << 2) | c as u32) & kmask;
        l += 1;
        if l >= k {
            let mut h = slot(code);
            loop {
                let e = s.ktab[h];
                if e.0 == 0 {
                    s.ktab[h] = (code + 1, (i + 1 - k) as u32);
                    break;
                }
                if e.0 == code + 1 {
                    break; // keep the first occurrence
                }
                h = (h + 1) & (size - 1);
            }
        }
    }
    s.hits.clear();
    let (mut code, mut l) = (0u32, 0usize);
    for (j, &c) in t.iter().enumerate() {
        if c > 3 {
            l = 0;
            continue;
        }
        code = ((code << 2) | c as u32) & kmask;
        l += 1;
        if l >= k {
            let mut h = slot(code);
            loop {
                let e = s.ktab[h];
                if e.0 == 0 {
                    break;
                }
                if e.0 == code + 1 {
                    let tp = (j + 1 - k) as u32;
                    s.hits.push((tp as i64 - e.1 as i64, e.1, tp));
                    break;
                }
                h = (h + 1) & (size - 1);
            }
        }
    }
    if s.hits.len() < min_hits.max(1) {
        return None;
    }
    s.hits.sort_unstable();
    let (mut bi, mut bn) = (0usize, 0usize);
    let mut j = 0usize;
    for i in 0..s.hits.len() {
        if j < i {
            j = i;
        }
        while j + 1 < s.hits.len() && s.hits[j + 1].0 - s.hits[i].0 <= 3 {
            j += 1;
        }
        if j + 1 - i > bn {
            bn = j + 1 - i;
            bi = i;
        }
    }
    if bn < min_hits.max(1) {
        return None;
    }
    // longest exact block through a seed of the best cluster
    let mut best: Option<(usize, usize, usize)> = None;
    for &(_, qp, tp) in &s.hits[bi..bi + bn] {
        let (mut qs, mut ts) = (qp as usize, tp as usize);
        while qs > 0 && ts > 0 && q[qs - 1] == t[ts - 1] && q[qs - 1] < 4 {
            qs -= 1;
            ts -= 1;
        }
        let (mut qe, mut te) = (qp as usize + k, tp as usize + k);
        while qe < q.len() && te < t.len() && q[qe] == t[te] && q[qe] < 4 {
            qe += 1;
            te += 1;
        }
        if best.map_or(true, |b| qe - qs > b.2) {
            best = Some((qs, ts, qe - qs));
        }
    }
    best
}

/// Gap-affine DP of `q` against `t`, start anchored at (0, 0), free end in
/// `t`, band `w` around the main diagonal. `out[i][c]` = best (score, j) over
/// alignments of `q[..i]` to `t[..j]` whose next two `t` bases are in class
/// `c` (donor classes, or acceptor classes of the reversed sequence when
/// `rev`); `c = 4` is any class. `j` is limited to `t.len() - 2` so the class
/// is defined.
#[allow(clippy::too_many_arguments)]
fn dp_ends(q: &[u8], t: &[u8], sc: &Scoring, sp: &SpliceParams, w: i32, rev: bool, out: &mut Vec<[(i32, u32); 5]>, s: &mut SpliceScratch) {
    let (n, m) = (q.len(), t.len());
    out.clear();
    out.resize(n + 1, [(NEG, 0); 5]);
    if m < 2 {
        return;
    }
    let (o, e) = (sc.o, sc.e);
    let oe = o + e;
    let w = w.max(1) as usize;
    let jmax = m - 2; // last j with a defined class
    for v in [&mut s.h, &mut s.hp, &mut s.f, &mut s.fp] {
        v.clear();
        v.resize(m + 2, NEG);
    }
    let class = |j: usize| -> usize {
        if rev {
            acc_class(t[j + 1], t[j])
        } else {
            donor_class(t[j], t[j + 1])
        }
    };
    // consensus flank of canonical sites (the base after GT/CT; on the
    // reversed side, the base before AG/AC)
    let flank = |c: usize, j: usize| -> i32 {
        let off = j + 2 < t.len();
        if !off || sp.flank == 0 {
            return 0;
        }
        let b = t[j + 2];
        if rev {
            if (c == 0 || c == 1) && (b == 0 || b == 2) { sp.flank } else { 0 }
        } else if (c == 0 || c == 3) && (b == 1 || b == 3) {
            sp.flank
        } else {
            0
        }
    };
    let record = |row: &[(i32, usize)], o: &mut [(i32, u32); 5]| {
        for &(v, j) in row {
            let c = class(j);
            let vf = v - flank(c, j);
            if vf > o[c].0 {
                o[c] = (vf, j as u32);
            }
            if v > o[4].0 {
                o[4] = (v, j as u32);
            }
        }
    };
    let mut row: Vec<(i32, usize)> = Vec::with_capacity(2 * w + 2);
    // row 0
    row.clear();
    for j in 0..=w.min(m) {
        let v = if j == 0 { 0 } else { -(o + e * j as i32) };
        s.hp[j] = v;
        if j <= jmax {
            row.push((v, j));
        }
    }
    record(&row, &mut out[0]);
    for i in 1..=n {
        let jlo = i.saturating_sub(w);
        let jhi = (i + w).min(m);
        if jlo > m {
            break;
        }
        row.clear();
        let qc = q[i - 1];
        let mut h_left = NEG;
        let mut e_st = NEG;
        for j in jlo..=jhi {
            let (hv, fv);
            if j == 0 {
                hv = -(o + e * i as i32);
                fv = hv;
                e_st = NEG;
            } else {
                let diag = s.hp[j - 1] + subst(qc, t[j - 1], sc);
                e_st = (h_left - oe).max(e_st - e);
                fv = (s.hp[j] - oe).max(s.fp[j] - e);
                hv = diag.max(e_st).max(fv);
            }
            s.h[j] = hv;
            s.f[j] = fv;
            h_left = hv;
            if j <= jmax {
                row.push((hv, j));
            }
        }
        // cells the next row reads outside this band must be -inf
        if jlo > 0 {
            s.h[jlo - 1] = NEG;
            s.f[jlo - 1] = NEG;
        }
        if jhi < m {
            s.h[jhi + 1] = NEG;
            s.f[jhi + 1] = NEG;
        }
        record(&row, &mut out[i]);
        std::mem::swap(&mut s.h, &mut s.hp);
        std::mem::swap(&mut s.f, &mut s.fp);
    }
}

/// One junction of the database: intron `[d, a)` in global reference
/// coordinates (`d` = first intron base, `a` = first base of the next exon).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Junc {
    pub d: u32,
    pub a: u32,
    /// Observations in the first pass.
    pub n: u32,
    pub motif: Motif,
}

/// Junctions observed during a run, searchable by donor and by acceptor.
#[derive(Default, Debug)]
pub struct JuncDb {
    by_d: Vec<Junc>,
    by_a: Vec<u32>,
}

impl JuncDb {
    /// Build from `(d << 32 | a, observations)` pairs; non-canonical junctions
    /// need `db_min_nc` observations.
    pub fn build<I: IntoIterator<Item = (u64, u32)>>(idx: &MmIndex, obs: I, sp: &SpliceParams) -> JuncDb {
        let mut v: Vec<Junc> = Vec::new();
        let mut buf = Vec::new();
        let total = idx.seq.len();
        for (key, n) in obs {
            let (d, a) = ((key >> 32) as u32, key as u32);
            if a <= d || (a as u64) > total || a - d < sp.min_intron {
                continue;
            }
            idx.seq.fetch_codes(d as u64, d as u64 + 2, &mut buf);
            let (d0, d1) = (buf[0], buf[1]);
            idx.seq.fetch_codes(a as u64 - 2, a as u64, &mut buf);
            let motif = Motif::of(d0, d1, buf[0], buf[1]);
            if motif == Motif::Other && n < sp.db_min_nc {
                continue;
            }
            v.push(Junc { d, a, n, motif });
        }
        v.sort_unstable_by_key(|j| (j.d, j.a));
        let mut by_a: Vec<u32> = (0..v.len() as u32).collect();
        by_a.sort_unstable_by_key(|&i| (v[i as usize].a, v[i as usize].d));
        JuncDb { by_d: v, by_a }
    }
    pub fn len(&self) -> usize {
        self.by_d.len()
    }
    pub fn is_empty(&self) -> bool {
        self.by_d.is_empty()
    }
    /// Junctions whose donor is in `[lo, hi)`.
    pub fn donors_in(&self, lo: u32, hi: u32) -> &[Junc] {
        let s = self.by_d.partition_point(|j| j.d < lo);
        let e = self.by_d.partition_point(|j| j.d < hi);
        &self.by_d[s..e.max(s)]
    }
    /// Junctions whose acceptor is in `[lo, hi)`.
    pub fn acceptors_in(&self, lo: u32, hi: u32) -> impl Iterator<Item = &Junc> + '_ {
        let s = self.by_a.partition_point(|&i| self.by_d[i as usize].a < lo);
        let e = self.by_a.partition_point(|&i| self.by_d[i as usize].a < hi);
        self.by_a[s..e.max(s)].iter().map(move |&i| &self.by_d[i as usize])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn codes(s: &[u8]) -> Vec<u8> {
        s.iter().map(|&b| crate::mmidx::NT4[b as usize]).collect()
    }
    fn sc() -> Scoring {
        Scoring { a: 2, b: 8, o: 12, e: 2, o2: 32, e2: 1, n: 1 }
    }

    #[test]
    fn motif_classes_both_strands() {
        let c = |s: &str| codes(s.as_bytes());
        let m = |d: &str, a: &str| {
            let (d, a) = (c(d), c(a));
            Motif::of(d[0], d[1], a[0], a[1])
        };
        assert_eq!(m("GT", "AG"), Motif::GtAg);
        assert_eq!(m("CT", "AC"), Motif::CtAc);
        assert_eq!(m("GC", "AG"), Motif::GcAg);
        assert_eq!(m("CT", "GC"), Motif::CtGc);
        assert_eq!(m("AT", "AC"), Motif::AtAc);
        assert_eq!(m("GT", "AT"), Motif::GtAt);
        assert_eq!(m("GG", "AG"), Motif::Other);
        assert_eq!(Motif::GtAg.strand(), b'+');
        assert_eq!(Motif::CtAc.strand(), b'-');
    }

    /// exon1 + GT…AG intron + exon2: the junction lands on the motif even when
    /// the exon end repeats the intron end (a 2-base ambiguity the motif breaks).
    #[test]
    fn split_prefers_canonical_motif() {
        let ex1 = b"ACGTTGCAACGTAGGCTCAG"; // ends like the intron (…CAG): 4 tied cuts
        let ex2 = b"CTTGACCAGTGGATCCATGA";
        let intron = b"GTAAGTCCCATTTTCCCTAACCCTTTCAG"; // GT ... AG
        let mut g = Vec::new();
        g.extend_from_slice(ex1);
        g.extend_from_slice(intron);
        g.extend_from_slice(ex2);
        let mut read = Vec::new();
        read.extend_from_slice(&ex1[10..]);
        read.extend_from_slice(&ex2[..10]);
        let (q, gc) = (codes(&read), codes(&g));
        let l = &gc[10..10 + q.len() + 10];
        let rend = ex1.len() + intron.len() + 10;
        let r = &gc[rend - q.len() - 10..rend];
        let mut s = SpliceScratch::default();
        let sp = SpliceParams::short_reads();
        let x = split(&q, l, r, &sc(), &sp, 8, 0, &mut s).unwrap();
        assert_eq!((x.x, x.lj, x.rj, x.motif), (10, 10, 10, Motif::GtAg));
        assert_eq!(x.score, 2 * q.len() as i32); // GTAAGT…TTTCAG: both flanks fit
    }

    /// A 1-base deletion next to the junction forces the gapped path, which
    /// still finds the exact intron.
    #[test]
    fn split_gapped_handles_indel_near_junction() {
        let ex1 = b"TTGACCTAGCATCGGATCAACGTTAGCAT";
        let ex2 = b"GGCATTCAGTACCTGAAGCTTTGCAATCG";
        let intron = b"GTGAGTACTTTCTGTCCTTTTCCATCCCTCAG";
        let mut g = Vec::new();
        g.extend_from_slice(ex1);
        g.extend_from_slice(intron);
        g.extend_from_slice(ex2);
        let mut read = Vec::new();
        read.extend_from_slice(&ex1[5..]);
        read.remove(read.len() - 4); // deletion 4 bases before the junction
        read.extend_from_slice(&ex2[..20]);
        let (q, gc) = (codes(&read), codes(&g));
        let band = 8;
        let l = &gc[5..(5 + q.len() + band + 2).min(gc.len())];
        let rend = ex1.len() + intron.len() + 20;
        let r = &gc[rend - (q.len() + band + 2)..rend];
        let mut s = SpliceScratch::default();
        let sp = SpliceParams::short_reads();
        let x = split(&q, l, r, &sc(), &sp, band as i32, 0, &mut s).unwrap();
        assert_eq!(s.gapped, 1);
        assert_eq!(x.motif, Motif::GtAg);
        // intron start in genome coordinates = 5 + lj; intron end = rend - rj
        assert_eq!(5 + x.lj, ex1.len());
        assert_eq!(rend - x.rj, ex1.len() + intron.len());
        assert_eq!(x.x, ex1.len() - 5 - 1);
    }
}
