//! Base-level alignment kernels for the v2 mapper.
//!
//! * [`Aligner::global`] — banded gap-affine **global** alignment of the short
//!   stretch between two exact anchors (both ends fixed). Most gaps are filled by
//!   an ungapped scan first; only gaps that need an indel pay for the DP.
//! * [`Aligner::extend`] — banded gap-affine **extension** from a fixed origin
//!   with free end on both sequences and z-drop termination (read ends beyond
//!   the outermost anchors; what is not extended becomes a clip).
//!
//! Sequences are 2-bit codes (0..3, 4 = ambiguous). Scores: `+a` match, `-b`
//! mismatch, `-n` against an ambiguous base, gap of length L costs `o + e·L`.
//! CIGAR ops are emitted as `=`/`X`/`I`/`D` (I consumes query, D consumes ref).

use crate::cigar::{push_op, CigarOp};
use crate::wfa_gap::WfaGap;

/// Kernel for between-anchor gaps that the ungapped and single-indel fast
/// paths cannot close.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GapFill {
    /// Banded gap-affine dynamic programming (the 2.1 behaviour).
    #[default]
    Dp,
    /// Banded gap-affine wavefront alignment over the same band. A gap whose
    /// WFA work would exceed `budget_pct` percent of the DP's cell count, or
    /// that holds an ambiguous base, is handed to the DP. Within a read, WFA
    /// is attempted while its work so far (declined attempts included) stays
    /// within `read_pct` percent of the DP cells it has replaced (plus a small
    /// allowance), so a divergent read stops paying for attempts the DP would
    /// beat.
    Wfa { budget_pct: u32, read_pct: u32 },
}

/// Default per-read WFA work allowance, percent of the DP cells it replaces.
pub const WFA_READ_PCT: u32 = 100;
/// WFA work every read may spend before the per-read allowance applies.
const WFA_READ_SLACK: u64 = 1024;

/// Default WFA work budget per gap, as a percentage of the banded DP's cells.
pub const WFA_BUDGET_PCT: u32 = 200;

/// Alignment scoring.
#[derive(Clone, Copy, Debug)]
pub struct Scoring {
    pub a: i32,
    pub b: i32,
    pub o: i32,
    pub e: i32,
    /// Second (long-gap) affine piece used for the z-drop / split decision:
    /// a gap costs `min(o + e·L, o2 + e2·L)`.
    pub o2: i32,
    pub e2: i32,
    pub n: i32,
}

impl Scoring {
    #[inline]
    pub fn gap(&self, l: i32) -> i32 {
        (self.o + self.e * l).min(self.o2 + self.e2 * l)
    }
}

const NEG: i32 = i32::MIN / 4;
// traceback bits
const FROM_DIAG: u8 = 0;
const FROM_E: u8 = 1; // deletion state (consumes target)
const FROM_F: u8 = 2; // insertion state (consumes query)
const E_EXT: u8 = 4;
const F_EXT: u8 = 8;

/// Reusable DP scratch.
#[derive(Default)]
pub struct Aligner {
    /// DP cells evaluated (diagnostics).
    pub cells: u64,
    /// DP rows evaluated (diagnostics).
    pub rows: u64,
    h: Vec<i32>,
    f: Vec<i32>,
    hp: Vec<i32>,
    fp: Vec<i32>,
    tb: Vec<u8>,
    ops: Vec<CigarOp>,
    /// Gap kernel used by [`Aligner::global`].
    pub fill: GapFill,
    /// WFA scratch and counters (used when `fill` is [`GapFill::Wfa`]).
    pub wf: WfaGap,
    /// WFA work and replaced DP cells in the current read.
    read_work: u64,
    read_cells: u64,
}

/// Result of an extension.
#[derive(Clone, Debug, Default)]
pub struct Ext {
    /// Query bases consumed.
    pub qlen: usize,
    /// Target bases consumed.
    pub tlen: usize,
    pub score: i32,
    /// Ops from the origin outward.
    pub cigar: Vec<CigarOp>,
}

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

impl Aligner {
    pub fn new() -> Self {
        Self::default()
    }

    /// Start a new read (resets the per-read WFA allowance).
    pub fn new_read(&mut self) {
        self.read_work = 0;
        self.read_cells = 0;
    }

    /// Global alignment of `q` vs `t`; appends ops to `out` and returns the
    /// score. `band` is the half-width added around the diagonal range implied
    /// by the length difference.
    pub fn global(&mut self, q: &[u8], t: &[u8], sc: &Scoring, band: i32, out: &mut Vec<CigarOp>) -> i32 {
        let (n, m) = (q.len(), t.len());
        if n == 0 && m == 0 {
            return 0;
        }
        if n == 0 {
            push_op(out, b'D', m as u32);
            return -(sc.o + sc.e * m as i32);
        }
        if m == 0 {
            push_op(out, b'I', n as u32);
            return -(sc.o + sc.e * n as i32);
        }
        // Ungapped fast path for equal-length gaps with at most 2 mismatches
        // (provably optimal for b ≤ 2(o+e)−2a: any gapped path needs ≥1 I+D pair).
        if n == m {
            let mut mm = 0;
            for i in 0..n {
                if q[i] != t[i] || q[i] > 3 {
                    mm += 1;
                    if mm > 2 {
                        break;
                    }
                }
            }
            if mm <= 2 {
                let mut s = 0;
                for i in 0..n {
                    let ok = q[i] == t[i] && q[i] < 4;
                    push_op(out, if ok { b'=' } else { b'X' }, 1);
                    s += subst(q[i], t[i], sc);
                }
                return s;
            }
        }
        // Single-indel fast path: if a common prefix + common suffix cover the
        // shorter side, one indel of the length difference (left-aligned) with no
        // mismatches is optimal — the length difference forces at least that gap.
        if n != m {
            let mn = n.min(m);
            let mut lp = 0usize;
            while lp < mn && q[lp] == t[lp] && q[lp] < 4 {
                lp += 1;
            }
            let mut ls = 0usize;
            while ls < mn && q[n - 1 - ls] == t[m - 1 - ls] && q[n - 1 - ls] < 4 {
                ls += 1;
            }
            if lp + ls >= mn {
                let p = mn - ls.min(mn); // leftmost valid indel position
                let p = p.min(lp);
                let l = (n as i64 - m as i64).unsigned_abs() as u32;
                if p > 0 {
                    push_op(out, b'=', p as u32);
                }
                push_op(out, if n > m { b'I' } else { b'D' }, l);
                if mn > p {
                    push_op(out, b'=', (mn - p) as u32);
                }
                return sc.a * mn as i32 - (sc.o + sc.e * l as i32);
            }
        }
        let diff = m as i64 - n as i64;
        let dlo = diff.min(0) - band as i64;
        let dhi = diff.max(0) + band as i64;
        if let GapFill::Wfa { budget_pct, read_pct } = self.fill {
            let cells = (n as u64) * ((dhi - dlo + 1) as u64);
            if self.read_work <= self.read_cells.saturating_mul(read_pct as u64) / 100 + WFA_READ_SLACK {
                let w0 = self.wf.work;
                let r = self.wf.align(q, t, sc, dlo, dhi, cells.saturating_mul(budget_pct as u64) / 100, out);
                self.read_work += self.wf.work - w0;
                if let Some(s) = r {
                    // only cells WFA actually replaced earn allowance
                    self.read_cells += cells;
                    return s;
                }
            }
        }
        let (ei, ej, score) = self.core(q, t, sc, dlo, dhi, None);
        debug_assert_eq!((ei, ej), (n, m));
        self.traceback(q, t, dlo, dhi, ei, ej);
        for op in self.ops.iter().rev() {
            push_op(out, op.op, op.len);
        }
        score
    }

    /// Extend from the origin of `q`/`t` (both read forward from index 0).
    /// Stops when the best score cannot be recovered (`zdrop`), when the band
    /// leaves the target, or at the query end. `end_bonus` (≥0) is added if the
    /// whole query is consumed (discourages clipping a nearly-complete end).
    pub fn extend(&mut self, q: &[u8], t: &[u8], sc: &Scoring, band: i32, zdrop: i32, end_bonus: i32) -> Ext {
        let (n, m) = (q.len(), t.len());
        if n == 0 || m == 0 {
            return Ext::default();
        }
        // Ungapped probe: the whole query matches the target prefix with at most
        // one mismatch that is not near the end (where clipping could win).
        if m >= n {
            let mut mm = 0usize;
            let mut last_mm = 0usize;
            for i in 0..n {
                if q[i] != t[i] || q[i] > 3 {
                    mm += 1;
                    last_mm = i;
                    if mm > 1 {
                        break;
                    }
                }
            }
            if mm == 0 || (mm == 1 && last_mm + 4 < n) {
                let mut cig = Vec::new();
                let mut s = 0;
                for i in 0..n {
                    let ok = q[i] == t[i] && q[i] < 4;
                    push_op(&mut cig, if ok { b'=' } else { b'X' }, 1);
                    s += subst(q[i], t[i], sc);
                }
                return Ext { qlen: n, tlen: n, score: s + end_bonus, cigar: cig };
            }
        }
        let (ei, ej, score) = self.core(q, t, sc, -(band as i64), band as i64, Some((zdrop, end_bonus)));
        if ei == 0 {
            return Ext::default();
        }
        self.traceback(q, t, -(band as i64), band as i64, ei, ej);
        let mut cig = Vec::with_capacity(self.ops.len());
        for op in self.ops.iter().rev() {
            push_op(&mut cig, op.op, op.len);
        }
        Ext { qlen: ei, tlen: ej, score, cigar: cig }
    }

    /// Banded Gotoh over diagonals `d = j − i ∈ [dlo, dhi]`. Global mode
    /// (`ext = None`) returns cell `(n, m)`; extension mode returns the best cell
    /// (or the query end when its score plus `end_bonus` is at least as good)
    /// and stops on z-drop or a stall. Traceback rows are appended to `self.tb`.
    fn core(&mut self, q: &[u8], t: &[u8], sc: &Scoring, dlo: i64, dhi: i64, ext: Option<(i32, i32)>) -> (usize, usize, i32) {
        if ext.is_some() {
            self.core_impl::<true>(q, t, sc, dlo, dhi, ext.unwrap())
        } else {
            self.core_impl::<false>(q, t, sc, dlo, dhi, (0, 0))
        }
    }

    #[inline(never)]
    fn core_impl<const EXT: bool>(&mut self, q: &[u8], t: &[u8], sc: &Scoring, dlo: i64, dhi: i64, zx: (i32, i32)) -> (usize, usize, i32) {
        let (n, m) = (q.len(), t.len());
        let w = (dhi - dlo + 1) as usize;
        let (o, e) = (sc.o, sc.e);
        let oe = o + e;
        let mut h = std::mem::take(&mut self.h);
        let mut f = std::mem::take(&mut self.f);
        let mut hp = std::mem::take(&mut self.hp);
        let mut fp = std::mem::take(&mut self.fp);
        // one sentinel slot at w so `di + 1` never needs a bounds branch
        for v in [&mut h, &mut f, &mut hp, &mut fp] {
            v.clear();
            v.resize(w + 1, NEG);
        }
        self.tb.clear();
        self.tb.resize(w, 0);
        for di in 0..w {
            let j = dlo + di as i64;
            if j < 0 || j > m as i64 {
                continue;
            }
            let j = j as usize;
            if j == 0 {
                hp[di] = 0;
            } else {
                hp[di] = -(o + e * j as i32);
                self.tb[di] = FROM_E | if j > 1 { E_EXT } else { 0 };
            }
        }
        // substitution profile per query code: prof[qc][tc]
        let mut prof = [[0i32; 8]; 5];
        for (qc, row) in prof.iter_mut().enumerate() {
            for (tc, v) in row.iter_mut().enumerate().take(5) {
                *v = subst(qc as u8, tc as u8, sc);
            }
        }
        let stall = if EXT { (zx.0 / (4 * sc.a.max(1))).max(32) as usize } else { usize::MAX };
        let (mut best, mut bi, mut bj) = (0i32, 0usize, 0usize);
        let mut end_best = NEG;
        let mut end_j = 0usize;
        for i in 1..=n {
            let pr = &prof[q[i - 1].min(4) as usize];
            let row = self.tb.len();
            self.tb.resize(row + w, 0);
            let di_lo = (-(i as i64) - dlo).max(0) as usize;
            let di_hi = (m as i64 - i as i64 - dlo).min(w as i64 - 1);
            if di_hi < di_lo as i64 {
                for v in h.iter_mut() {
                    *v = NEG;
                }
                for v in f.iter_mut() {
                    *v = NEG;
                }
                std::mem::swap(&mut hp, &mut h);
                std::mem::swap(&mut fp, &mut f);
                if EXT {
                    break;
                }
                continue;
            }
            let di_hi = di_hi as usize;
            self.cells += (di_hi + 1 - di_lo) as u64;
            self.rows += 1;
            for v in h[..di_lo].iter_mut() {
                *v = NEG;
            }
            for v in f[..di_lo].iter_mut() {
                *v = NEG;
            }
            let mut start = di_lo;
            let mut h_left = NEG;
            let mut e_left = NEG;
            let mut row_max = NEG;
            let mut row_max_j = 0usize;
            // first column (j == 0) handled outside the hot loop
            if (i as i64 + dlo + di_lo as i64) == 0 {
                let hv = -(o + e * i as i32);
                h[di_lo] = hv;
                f[di_lo] = hv;
                self.tb[row + di_lo] = FROM_F | if i > 1 { F_EXT } else { 0 };
                h_left = hv;
                if EXT {
                    row_max = hv;
                }
                start += 1;
            }
            // j = i + dlo + di. `i + dlo` itself may be negative (the band
            // reaches left of column 0), so the first in-band column is formed in
            // signed arithmetic; it is ≥ 1 here.
            let j_first = (i as i64 + dlo + start as i64) as usize;
            if start <= di_hi {
                // Zipped slices: no per-cell bounds checks. t[j-1] for j = j_first..
                let tseg = &t[j_first - 1..j_first + (di_hi - start)];
                let tbs = &mut self.tb[row + start..row + di_hi + 1];
                let hd = &hp[start..=di_hi];
                let hu = &hp[start + 1..=di_hi + 1];
                let fu = &fp[start + 1..=di_hi + 1];
                let (ho, fo) = (&mut h[start..=di_hi], &mut f[start..=di_hi]);
                let mut x = 0usize;
                for ((((((&tc, &hdv), &huv), &fuv), hov), fov), tbv) in tseg
                    .iter()
                    .zip(hd)
                    .zip(hu)
                    .zip(fu)
                    .zip(ho.iter_mut())
                    .zip(fo.iter_mut())
                    .zip(tbs.iter_mut())
                {
                    let diag = hdv + pr[(tc & 7) as usize];
                    let e_open = h_left - oe;
                    let e_ext = e_left - e;
                    let ev = e_ext.max(e_open);
                    let f_open = huv - oe;
                    let f_ext = fuv - e;
                    let fv = f_ext.max(f_open);
                    let he = diag.max(ev);
                    let hv = he.max(fv);
                    let src_f = (fv > he) as u8;
                    let src_e = ((ev > diag) as u8) & (1 - src_f);
                    *tbv = (src_f << 1) | src_e | (((e_ext > e_open) as u8) << 2) | (((f_ext > f_open) as u8) << 3);
                    *hov = hv;
                    *fov = fv;
                    h_left = hv;
                    e_left = ev;
                    if EXT && hv > row_max {
                        row_max = hv;
                        row_max_j = j_first + x;
                    }
                    x += 1;
                }
            }
            for v in h[di_hi + 1..].iter_mut() {
                *v = NEG;
            }
            for v in f[di_hi + 1..].iter_mut() {
                *v = NEG;
            }
            std::mem::swap(&mut hp, &mut h);
            std::mem::swap(&mut fp, &mut f);
            if EXT {
                let (zdrop, _) = zx;
                if row_max > best {
                    best = row_max;
                    bi = i;
                    bj = row_max_j;
                }
                if i == n {
                    end_best = row_max;
                    end_j = row_max_j;
                }
                if row_max <= NEG / 2 {
                    break;
                }
                let dd = ((i as i64 - bi as i64) - (row_max_j as i64 - bj as i64)).abs() as i32;
                if best - row_max > zdrop + e * dd {
                    break;
                }
                // a true alignment improves its best almost every row; junk never does
                if i - bi > stall {
                    break;
                }
            }
        }
        let res = if !EXT {
            let dfin = (m as i64 - n as i64 - dlo) as usize;
            (n, m, hp[dfin])
        } else {
            let end_bonus = zx.1;
            if end_best > NEG / 2 && end_best + end_bonus >= best {
                (n, end_j, end_best + end_bonus)
            } else {
                (bi, bj, best)
            }
        };
        self.h = h;
        self.f = f;
        self.hp = hp;
        self.fp = fp;
        res
    }

    /// Banded DP score over diagonals `dlo..=dhi` with no fast path (tests).
    #[cfg(test)]
    pub(crate) fn dp_global_banded(&mut self, q: &[u8], t: &[u8], sc: &Scoring, dlo: i64, dhi: i64) -> i32 {
        self.core(q, t, sc, dlo, dhi, None).2
    }

    /// Trace back from `(ti, tj)` into `self.ops` (reverse order).
    fn traceback(&mut self, q: &[u8], t: &[u8], dlo: i64, dhi: i64, ti: usize, tj: usize) {
        let w = (dhi - dlo + 1) as usize;
        self.ops.clear();
        let (mut i, mut j) = (ti, tj);
        let mut state = 0u8;
        while i > 0 || j > 0 {
            let di = (j as i64 - i as i64 - dlo) as usize;
            let v = self.tb[i * w + di];
            if state == 0 {
                state = v & 3;
                if state == FROM_DIAG {
                    if i == 0 || j == 0 {
                        state = if i == 0 { FROM_E } else { FROM_F };
                        continue;
                    }
                    let ok = q[i - 1] == t[j - 1] && q[i - 1] < 4;
                    push_op(&mut self.ops, if ok { b'=' } else { b'X' }, 1);
                    i -= 1;
                    j -= 1;
                    continue;
                }
            }
            if state == FROM_E {
                push_op(&mut self.ops, b'D', 1);
                let ext = v & E_EXT != 0;
                j -= 1;
                if !ext {
                    state = 0;
                }
            } else {
                push_op(&mut self.ops, b'I', 1);
                let ext = v & F_EXT != 0;
                i -= 1;
                if !ext {
                    state = 0;
                }
            }
        }
    }
}

/// Score a CIGAR under `sc` (gap cost uses the convex two-piece form).
pub fn cigar_score(cig: &[CigarOp], sc: &Scoring) -> i32 {
    let mut s = 0;
    for c in cig {
        let l = c.len as i32;
        s += match c.op {
            b'=' | b'M' => sc.a * l,
            b'X' => -sc.b * l,
            b'I' | b'D' => -sc.gap(l),
            _ => 0,
        };
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn codes(s: &[u8]) -> Vec<u8> {
        s.iter().map(|&b| crate::mmidx::NT4[b as usize]).collect()
    }
    fn sc() -> Scoring {
        Scoring { a: 2, b: 4, o: 4, e: 2, o2: 24, e2: 1, n: 1 }
    }
    fn apply(q: &[u8], t: &[u8], cig: &[CigarOp]) -> bool {
        // check the CIGAR is consistent with the sequences
        let (mut i, mut j) = (0usize, 0usize);
        for c in cig {
            for _ in 0..c.len {
                match c.op {
                    b'=' => {
                        if q[i] != t[j] {
                            return false;
                        }
                        i += 1;
                        j += 1;
                    }
                    b'X' => {
                        if q[i] == t[j] {
                            return false;
                        }
                        i += 1;
                        j += 1;
                    }
                    b'I' => i += 1,
                    b'D' => j += 1,
                    _ => return false,
                }
            }
        }
        i == q.len() && j == t.len()
    }

    /// Exhaustive Gotoh reference for the global score.
    fn gotoh(q: &[u8], t: &[u8], s: &Scoring) -> i32 {
        let (n, m) = (q.len(), t.len());
        let mut h = vec![vec![NEG; m + 1]; n + 1];
        let mut e = vec![vec![NEG; m + 1]; n + 1];
        let mut f = vec![vec![NEG; m + 1]; n + 1];
        h[0][0] = 0;
        for j in 1..=m {
            h[0][j] = -(s.o + s.e * j as i32);
            e[0][j] = h[0][j];
        }
        for i in 1..=n {
            h[i][0] = -(s.o + s.e * i as i32);
            f[i][0] = h[i][0];
            for j in 1..=m {
                e[i][j] = (h[i][j - 1] - s.o - s.e).max(e[i][j - 1] - s.e);
                f[i][j] = (h[i - 1][j] - s.o - s.e).max(f[i - 1][j] - s.e);
                h[i][j] = (h[i - 1][j - 1] + subst(q[i - 1], t[j - 1], s)).max(e[i][j]).max(f[i][j]);
            }
        }
        h[n][m]
    }

    #[test]
    fn global_matches_gotoh_fuzz() {
        let mut z = 12345u64;
        let mut rnd = |n: u64| {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (z >> 33) % n
        };
        let mut al = Aligner::new();
        for _ in 0..3000 {
            let n = rnd(40) as usize;
            let t: Vec<u8> = (0..n).map(|_| rnd(4) as u8).collect();
            let mut q = t.clone();
            for _ in 0..rnd(5) {
                let r = rnd(3);
                if q.is_empty() {
                    break;
                }
                let p = rnd(q.len() as u64) as usize;
                match r {
                    0 => q[p] = (q[p] + 1 + rnd(3) as u8) % 4,
                    1 => {
                        q.remove(p);
                    }
                    _ => q.insert(p, rnd(4) as u8),
                }
            }
            let s = sc();
            let mut out = Vec::new();
            let band = (q.len() as i32 - t.len() as i32).abs() + 64;
            let got = al.global(&q, &t, &s, band, &mut out);
            assert!(apply(&q, &t, &out), "cigar consistent");
            let want = gotoh(&q, &t, &s);
            // ungapped fast path may be suboptimal by < 1 gap pair; DP path exact
            assert!(got <= want && got >= want - 2 * (s.o + s.e), "got {got} want {want}");
            if q.len() != t.len() {
                assert_eq!(got, want, "DP path must be optimal");
            }
        }
    }

    #[test]
    fn extend_clips_junk() {
        let t = codes(b"ACGTTGCAACGGTACCATGCATTGACCAGTAGCATCAGGACTTACGAGT");
        let mut q = t[..30].to_vec();
        q.extend(codes(b"TTTTTTTTTTTTTTTTTTTT"));
        let mut al = Aligner::new();
        let x = al.extend(&q, &t, &sc(), 16, 20, 0);
        assert!(x.qlen >= 28 && x.qlen <= 32, "extends ~30 then stops: {}", x.qlen);
        assert!(apply(&q[..x.qlen], &t[..x.tlen], &x.cigar));
    }

    #[test]
    fn extend_through_indel() {
        let t = codes(b"ACGTTGCAACGGTACCATGCATTGACCAGTAGCATCAGGACTTACGAGTACGATCGA");
        let mut q = t[..20].to_vec();
        q.extend_from_slice(&t[22..]); // 2bp deletion
        let mut al = Aligner::new();
        let x = al.extend(&q, &t, &sc(), 16, 100, 0);
        assert_eq!(x.qlen, q.len());
        assert!(x.cigar.iter().any(|c| c.op == b'D' && c.len == 2));
        assert!(apply(&q[..x.qlen], &t[..x.tlen], &x.cigar));
    }
}

#[cfg(test)]
mod bench {
    use super::*;
    /// `cargo test --release -p wave-core dp::bench -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn dp_ns_per_cell() {
        let band: i32 = std::env::var("BAND").ok().and_then(|v| v.parse().ok()).unwrap_or(14);
        #[allow(non_snake_case)]
        let BAND = band;
        let mut z = 7u64;
        let mut rnd = |n: u64| {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (z >> 33) % n
        };
        let sc = Scoring { a: 2, b: 4, o: 4, e: 2, o2: 24, e2: 1, n: 1 };
        let mut pairs = Vec::new();
        for _ in 0..2000 {
            let t: Vec<u8> = (0..100).map(|_| rnd(4) as u8).collect();
            let mut q = t.clone();
            for _ in 0..15 {
                let p = rnd(q.len() as u64) as usize;
                match rnd(3) {
                    0 => q[p] = (q[p] + 1) % 4,
                    1 => {
                        q.remove(p);
                    }
                    _ => q.insert(p, rnd(4) as u8),
                }
            }
            pairs.push((q, t));
        }
        let mut al = Aligner::new();
        let mut out = Vec::new();
        let t0 = std::time::Instant::now();
        let mut s = 0i64;
        for _ in 0..20 {
            for (q, t) in &pairs {
                out.clear();
                s += al.global(q, t, &sc, BAND, &mut out) as i64;
            }
        }
        let dt = t0.elapsed().as_secs_f64();
        eprintln!("global: {:.2} ns/cell ({} cells, {:.3}s) chk {}", dt * 1e9 / al.cells as f64, al.cells, dt, s);
        let c0 = al.cells;
        let t0 = std::time::Instant::now();
        for _ in 0..20 {
            for (q, t) in &pairs {
                let x = al.extend(q, t, &sc, 64, 400, 0);
                s += x.score as i64;
            }
        }
        let dt = t0.elapsed().as_secs_f64();
        eprintln!("extend: {:.2} ns/cell ({} cells) chk {}", dt * 1e9 / (al.cells - c0) as f64, al.cells - c0, s);
    }
}
