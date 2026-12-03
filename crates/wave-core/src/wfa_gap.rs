//! Gap-affine **global** wavefront alignment (WFA; Marco-Sola et al. 2021) for
//! the stretch of read between two exact anchors.
//!
//! Wave scores an alignment with a match bonus (`+a` match, `−b` mismatch, gap
//! of length L `−(o + e·L)`). WFA needs penalties with a free match, so the
//! scores are mapped by the usual global transformation
//!
//! * mismatch `x = 2(a + b)`, gap open `go = 2o`, gap extend `ge = 2e + a`,
//!
//! under which every global alignment of `n` query and `m` target bases has
//! `score = (a·(n + m) − penalty) / 2`; minimising the penalty maximises the
//! score. Penalties are divided by their common divisor before the run.
//!
//! The wavefronts are confined to the diagonal band the banded DP uses
//! ([`crate::dp::Aligner::global`]), so both kernels return the same optimum
//! for the same gap. The DP does `length × band` work; WFA does work in
//! proportion to `penalty × live diagonals`, which is much less when the gap
//! holds few differences. Ties between equal-scoring alignments may resolve
//! differently.
//!
//! Both sequences are aligned reversed: greedy match extension then puts every
//! gap at its leftmost equivalent position in forward coordinates, the same
//! convention as the DP traceback, and the backtrace emits forward-order
//! operations directly.
//!
//! [`WfaGap::align`] declines (returns `None`, writes nothing) on ambiguous
//! bases, which have their own score in the DP, and when its work budget runs
//! out; the caller then runs the DP. No unsafe code.

use crate::cigar::{push_op, CigarOp};
use crate::dp::Scoring;

const NULL: i32 = i32::MIN / 2;

/// One wavefront: furthest-reaching target offsets for diagonals `lo..=hi`
/// (`k = j − i`), stored at `offs[base..]`. `lo > hi` is empty.
#[derive(Clone, Copy)]
struct Wf {
    lo: i32,
    hi: i32,
    base: usize,
}

const EMPTY: Wf = Wf { lo: 1, hi: 0, base: 0 };

impl Wf {
    #[inline(always)]
    fn get(&self, offs: &[i32], k: i32) -> i32 {
        if k < self.lo || k > self.hi {
            NULL
        } else {
            offs[self.base + (k - self.lo) as usize]
        }
    }
    #[inline(always)]
    fn empty(&self) -> bool {
        self.lo > self.hi
    }
}

/// Union of the diagonal ranges of non-empty wavefronts.
#[inline(always)]
fn span(ws: &[Wf]) -> (i32, i32) {
    let (mut lo, mut hi) = (i32::MAX, i32::MIN);
    for w in ws {
        if !w.empty() {
            lo = lo.min(w.lo);
            hi = hi.max(w.hi);
        }
    }
    (lo, hi)
}

/// Matching bases from `q[i..]` / `t[j..]`, eight at a time.
#[inline(always)]
fn ext(q: &[u8], t: &[u8], mut i: usize, mut j: usize) -> usize {
    let j0 = j;
    while i + 8 <= q.len() && j + 8 <= t.len() {
        let a = u64::from_le_bytes(q[i..i + 8].try_into().expect("8 bytes"));
        let b = u64::from_le_bytes(t[j..j + 8].try_into().expect("8 bytes"));
        let d = a ^ b;
        if d != 0 {
            return j + (d.trailing_zeros() / 8) as usize - j0;
        }
        i += 8;
        j += 8;
    }
    while i < q.len() && j < t.len() && q[i] == t[j] {
        i += 1;
        j += 1;
    }
    j - j0
}

fn gcd(a: i32, b: i32) -> i32 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Reusable WFA scratch and counters.
#[derive(Default)]
pub struct WfaGap {
    /// Gaps aligned by WFA.
    pub done: u64,
    /// Gaps handed back to the DP (ambiguous base or budget spent).
    pub declined: u64,
    /// Work units spent: diagonals computed plus matched bases / 8.
    pub work: u64,
    offs: Vec<i32>,
    wm: Vec<Wf>,
    wi: Vec<Wf>,
    wd: Vec<Wf>,
    rq: Vec<u8>,
    rt: Vec<u8>,
    ops: Vec<CigarOp>,
}

impl WfaGap {
    pub fn new() -> Self {
        Self::default()
    }

    /// Global alignment of `q` against `t` (2-bit codes) with paths confined to
    /// diagonals `dlo..=dhi` (`d = j − i`; the band must contain `0` and
    /// `m − n`). Appends the CIGAR (`=`/`X`/`I`/`D`) to `out` and returns the
    /// score, or returns `None` without touching `out` when a base is
    /// ambiguous, the scoring cannot be mapped to positive penalties, or more
    /// than `budget` work units would be spent.
    #[allow(clippy::too_many_arguments)]
    pub fn align(&mut self, q: &[u8], t: &[u8], sc: &Scoring, dlo: i64, dhi: i64, budget: u64, out: &mut Vec<CigarOp>) -> Option<i32> {
        let (n, m) = (q.len(), t.len());
        let ok_len = n < (1 << 28) && m < (1 << 28);
        let (x0, o0, e0) = (2 * (sc.a + sc.b), 2 * sc.o, 2 * sc.e + sc.a);
        let ok_sc = sc.a >= 0 && x0 > 0 && o0 >= 0 && e0 > 0;
        let kend = m as i64 - n as i64;
        let ok_band = dlo <= 0i64.min(kend) && dhi >= 0i64.max(kend);
        if !ok_len || !ok_sc || !ok_band || q.iter().chain(t.iter()).any(|&c| c > 3) {
            self.declined += 1;
            return None;
        }
        let g = gcd(gcd(x0, o0), e0).max(1);
        let (x, go, ge) = ((x0 / g) as usize, (o0 / g) as usize, (e0 / g) as usize);
        let goe = go + ge;
        let (n32, m32) = (n as i32, m as i32);
        let kend = kend as i32;
        let blo = dlo.max(-(n as i64)) as i32;
        let bhi = dhi.min(m as i64) as i32;

        self.rq.clear();
        self.rq.extend(q.iter().rev());
        self.rt.clear();
        self.rt.extend(t.iter().rev());
        self.offs.clear();
        self.wm.clear();
        self.wi.clear();
        self.wd.clear();
        let (rq, rt) = (&self.rq, &self.rt);
        let offs = &mut self.offs;

        let h = ext(rq, rt, 0, 0) as i32;
        let mut work = 1 + (h as u64) / 8;
        offs.push(h);
        self.wm.push(Wf { lo: 0, hi: 0, base: 0 });
        self.wi.push(EMPTY);
        self.wd.push(EMPTY);
        let mut s = 0usize;
        let mut reached = kend == 0 && h >= m32;
        while !reached {
            if work > budget {
                self.work += work;
                self.declined += 1;
                return None;
            }
            s += 1;
            let mx = if s >= x { self.wm[s - x] } else { EMPTY };
            let mo = if s >= goe { self.wm[s - goe] } else { EMPTY };
            let de = if s >= ge { self.wd[s - ge] } else { EMPTY };
            let ie = if s >= ge { self.wi[s - ge] } else { EMPTY };

            // D (consumes target only): from diagonal k − 1, offset + 1.
            let wd = gap_comp(offs, [mo, de], 1, blo, bhi, n32, m32, &mut work);
            // I (consumes query only): from diagonal k + 1, same offset.
            let wi = gap_comp(offs, [mo, ie], -1, blo, bhi, n32, m32, &mut work);
            // M: mismatch on the same diagonal, or close a gap; then extend.
            let wm = match_comp(offs, mx, wd, wi, blo, bhi, n32, m32, rq, rt, &mut work);
            self.wd.push(wd);
            self.wi.push(wi);
            self.wm.push(wm);
            reached = wm.get(offs, kend) >= m32;
        }
        self.work += work;
        if !self.backtrace(s, kend, n32, m32, x, go, ge) {
            // Inconsistent wavefronts would be a bug; the DP is always correct.
            debug_assert!(false, "WFA backtrace failed");
            self.declined += 1;
            return None;
        }
        self.done += 1;
        for op in &self.ops {
            push_op(out, op.op, op.len);
        }
        let pen = s as i64 * g as i64;
        let two_s = sc.a as i64 * (n + m) as i64 - pen;
        debug_assert!(two_s % 2 == 0);
        Some((two_s / 2) as i32)
    }

    /// Walk from `(s, kend)` in the M component back to the origin, emitting
    /// forward-order operations into `self.ops` (the run was on reversed
    /// sequences). On ties a mismatch is preferred to a gap and a gap open to
    /// a gap extension.
    #[allow(clippy::too_many_arguments)]
    fn backtrace(&mut self, s_end: usize, kend: i32, n32: i32, m32: i32, x: usize, go: usize, ge: usize) -> bool {
        let offs = &self.offs;
        let ops = &mut self.ops;
        ops.clear();
        let goe = go + ge;
        let (mut s, mut k, mut h) = (s_end, kend, m32);
        // 0 = M, 1 = D, 2 = I
        let mut comp = 0u8;
        loop {
            match comp {
                0 => {
                    if s == 0 {
                        if k != 0 || h < 0 {
                            return false;
                        }
                        if h > 0 {
                            push_op(ops, b'=', h as u32);
                        }
                        return true;
                    }
                    let cx = if s >= x {
                        let a = self.wm[s - x].get(offs, k);
                        if a >= 0 && a < m32 && a - k < n32 {
                            a + 1
                        } else {
                            NULL
                        }
                    } else {
                        NULL
                    };
                    let cd = self.wd[s].get(offs, k);
                    let ci = self.wi[s].get(offs, k);
                    let h0 = cx.max(cd).max(ci);
                    if h0 < 0 || h0 > h {
                        return false;
                    }
                    if h > h0 {
                        push_op(ops, b'=', (h - h0) as u32);
                    }
                    h = h0;
                    if cx == h0 {
                        push_op(ops, b'X', 1);
                        h -= 1;
                        s -= x;
                    } else if cd == h0 {
                        comp = 1;
                    } else {
                        comp = 2;
                    }
                }
                1 => {
                    push_op(ops, b'D', 1);
                    let fm = if s >= goe { self.wm[s - goe].get(offs, k - 1) } else { NULL };
                    let fd = if s >= ge { self.wd[s - ge].get(offs, k - 1) } else { NULL };
                    if fm >= 0 && fm + 1 == h {
                        s -= goe;
                        comp = 0;
                    } else if fd >= 0 && fd + 1 == h {
                        s -= ge;
                    } else {
                        return false;
                    }
                    k -= 1;
                    h -= 1;
                }
                _ => {
                    push_op(ops, b'I', 1);
                    let fm = if s >= goe { self.wm[s - goe].get(offs, k + 1) } else { NULL };
                    let fi = if s >= ge { self.wi[s - ge].get(offs, k + 1) } else { NULL };
                    if fm >= 0 && fm == h {
                        s -= goe;
                        comp = 0;
                    } else if fi >= 0 && fi == h {
                        s -= ge;
                    } else {
                        return false;
                    }
                    k += 1;
                }
            }
        }
    }
}

/// Append a dense window for diagonals `lo..=hi` (all null) to the arena and
/// split it from the earlier wavefronts it is computed from.
#[inline(always)]
fn window(offs: &mut Vec<i32>, lo: i32, hi: i32) -> (usize, &[i32], &mut [i32]) {
    let base = offs.len();
    offs.resize(base + (hi - lo + 1) as usize, NULL);
    let (src, dst) = offs.split_at_mut(base);
    (base, src, dst)
}

/// `dst[k] = max(dst[k], src[k − shift] + add)` over the overlap.
#[inline(always)]
fn max_into(dst: &mut [i32], lo: i32, hi: i32, src: &[i32], w: Wf, shift: i32, add: i32) {
    if w.empty() {
        return;
    }
    let (k0, k1) = ((w.lo + shift).max(lo), (w.hi + shift).min(hi));
    if k0 > k1 {
        return;
    }
    let a = &src[w.base + (k0 - shift - w.lo) as usize..=w.base + (k1 - shift - w.lo) as usize];
    let d = &mut dst[(k0 - lo) as usize..=(k1 - lo) as usize];
    for (x, &y) in d.iter_mut().zip(a) {
        *x = (*x).max(y + add);
    }
}

/// Trim null diagonals from both ends of the window at `base`.
#[inline(always)]
fn trim(offs: &mut Vec<i32>, base: usize, lo: i32) -> Wf {
    let d = &offs[base..];
    match (d.iter().position(|&v| v >= 0), d.iter().rposition(|&v| v >= 0)) {
        (Some(f), Some(l)) => Wf { lo: lo + f as i32, hi: lo + l as i32, base: base + f },
        _ => {
            offs.truncate(base);
            EMPTY
        }
    }
}

/// Gap component: `shift = +1` deletion (consumes target: from `k − 1`,
/// offset + 1), `shift = −1` insertion (consumes query: from `k + 1`, same
/// offset). Sources are the open (M at `s − go − ge`) and extend (same
/// component at `s − ge`) wavefronts.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn gap_comp(offs: &mut Vec<i32>, srcs: [Wf; 2], shift: i32, blo: i32, bhi: i32, n32: i32, m32: i32, work: &mut u64) -> Wf {
    let (lo, hi) = span(&srcs);
    if lo > hi {
        return EMPTY;
    }
    let (lo, hi) = ((lo + shift).max(blo), (hi + shift).min(bhi));
    if lo > hi {
        return EMPTY;
    }
    let add = (shift > 0) as i32;
    let (base, src, dst) = window(offs, lo, hi);
    for w in srcs {
        max_into(dst, lo, hi, src, w, shift, add);
    }
    // stay inside the matrix: j ≤ m, i = j − k ≤ n
    for (x, k) in dst.iter_mut().zip(lo..) {
        if *x > m32 || *x - k > n32 {
            *x = NULL;
        }
    }
    *work += (hi - lo + 1) as u64;
    trim(offs, base, lo)
}

/// Match component: a mismatch from `mx` on the same diagonal, or the end
/// of a gap from `wd`/`wi` at this score; then greedy match extension.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn match_comp(offs: &mut Vec<i32>, mx: Wf, wd: Wf, wi: Wf, blo: i32, bhi: i32, n32: i32, m32: i32, rq: &[u8], rt: &[u8], work: &mut u64) -> Wf {
    let (lo, hi) = span(&[mx, wd, wi]);
    let (lo, hi) = (lo.max(blo), hi.min(bhi));
    if lo > hi {
        return EMPTY;
    }
    let (base, src, dst) = window(offs, lo, hi);
    if !mx.empty() {
        let (k0, k1) = (mx.lo.max(lo), mx.hi.min(hi));
        if k0 <= k1 {
            let a = &src[mx.base + (k0 - mx.lo) as usize..=mx.base + (k1 - mx.lo) as usize];
            let d = &mut dst[(k0 - lo) as usize..=(k1 - lo) as usize];
            for ((x, &y), k) in d.iter_mut().zip(a).zip(k0..) {
                // a mismatch needs one more base on both sides
                if y >= 0 && y < m32 && y - k < n32 {
                    *x = y + 1;
                }
            }
        }
    }
    max_into(dst, lo, hi, src, wd, 0, 0);
    max_into(dst, lo, hi, src, wi, 0, 0);
    let mut matched = 0usize;
    for (x, k) in dst.iter_mut().zip(lo..) {
        if *x >= 0 {
            let l = ext(rq, rt, (*x - k) as usize, *x as usize);
            matched += l;
            *x += l as i32;
        }
    }
    *work += (hi - lo + 1) as u64 + (matched / 8) as u64;
    trim(offs, base, lo)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dp::{Aligner, Scoring};

    fn presets() -> [Scoring; 3] {
        [
            Scoring { a: 2, b: 4, o: 4, e: 2, o2: 24, e2: 1, n: 1 },
            Scoring { a: 1, b: 4, o: 6, e: 2, o2: 26, e2: 1, n: 1 },
            Scoring { a: 2, b: 8, o: 12, e: 2, o2: 32, e2: 1, n: 1 },
        ]
    }

    /// Replay a CIGAR: it must consume both sequences exactly, `=`/`X` must
    /// agree with the bases, and its single-affine score must equal `want`.
    fn check(q: &[u8], t: &[u8], cig: &[CigarOp], sc: &Scoring, want: i32) {
        let (mut i, mut j, mut s) = (0usize, 0usize, 0i32);
        for c in cig {
            let l = c.len as usize;
            match c.op {
                b'=' => {
                    assert!(q[i..i + l] == t[j..j + l], "= over mismatching bases");
                    s += sc.a * l as i32;
                    i += l;
                    j += l;
                }
                b'X' => {
                    for z in 0..l {
                        assert_ne!(q[i + z], t[j + z], "X over matching bases");
                    }
                    s -= sc.b * l as i32;
                    i += l;
                    j += l;
                }
                b'I' => {
                    s -= sc.o + sc.e * l as i32;
                    i += l;
                }
                b'D' => {
                    s -= sc.o + sc.e * l as i32;
                    j += l;
                }
                _ => panic!("unexpected op"),
            }
        }
        assert_eq!((i, j), (q.len(), t.len()), "CIGAR does not span both sequences");
        assert_eq!(s, want, "CIGAR score differs from the returned score");
    }

    /// Deterministic xorshift.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
    }

    fn mutate(r: &mut Rng, t: &[u8], rate: u64) -> Vec<u8> {
        let mut q = Vec::with_capacity(t.len() + 8);
        let mut i = 0;
        while i < t.len() {
            match r.below(1000) {
                x if x < rate => q.push(((t[i] as u64 + 1 + r.below(3)) % 4) as u8),
                x if x < rate + rate / 2 => {
                    for _ in 0..=r.below(4) {
                        q.push(r.below(4) as u8);
                    }
                    q.push(t[i]);
                }
                x if x < 2 * rate => {
                    i += r.below(4) as usize;
                }
                _ => q.push(t[i]),
            }
            i += 1;
        }
        q
    }

    /// Same banded optimum as the DP's banded Gotoh, over thousands of random
    /// gaps, three presets and a range of divergences and bands.
    #[test]
    fn matches_banded_dp_fuzz() {
        let mut r = Rng(0x9e37_79b9_7f4a_7c15);
        let mut wf = WfaGap::new();
        let mut al = Aligner::new();
        let mut cases = 0;
        for sc in presets() {
            for it in 0..1500 {
                let len = 1 + r.below(if it % 10 == 0 { 400 } else { 90 }) as usize;
                let t: Vec<u8> = (0..len).map(|_| r.below(4) as u8).collect();
                let rate = [5u64, 20, 60, 150][it % 4];
                let q = mutate(&mut r, &t, rate);
                if q.is_empty() {
                    continue;
                }
                let band = 1 + r.below(24) as i64;
                let diff = t.len() as i64 - q.len() as i64;
                let (dlo, dhi) = (diff.min(0) - band, diff.max(0) + band);
                let mut cw = Vec::new();
                let sw = wf.align(&q, &t, &sc, dlo, dhi, u64::MAX, &mut cw).expect("pure ACGT, no budget");
                check(&q, &t, &cw, &sc, sw);
                let sd = al.dp_global_banded(&q, &t, &sc, dlo, dhi);
                assert_eq!(sw, sd, "WFA {sw} vs DP {sd}: q={q:?} t={t:?} band={band}");
                cases += 1;
            }
        }
        assert!(cases > 4000);
    }

    /// Gaps in a repeat are placed leftmost, as the DP traceback does.
    #[test]
    fn gaps_left_aligned() {
        let sc = presets()[0];
        let mut wf = WfaGap::new();
        // q = AAAC, t = AAAAC: one deletion, leftmost
        let (q, t) = (vec![0u8, 0, 0, 1], vec![0u8, 0, 0, 0, 1]);
        let mut c = Vec::new();
        let s = wf.align(&q, &t, &sc, -4, 5, u64::MAX, &mut c).unwrap();
        let ops: Vec<(u8, u32)> = c.iter().map(|o| (o.op, o.len)).collect();
        assert_eq!(ops, vec![(b'D', 1), (b'=', 4)]);
        assert_eq!(s, 4 * sc.a - sc.o - sc.e);
        // insertion inside a dinucleotide repeat: ACACACG vs ACACG -> 2I leftmost
        let q = vec![0u8, 1, 0, 1, 0, 1, 2];
        let t = vec![0u8, 1, 0, 1, 2];
        let mut c = Vec::new();
        wf.align(&q, &t, &sc, -6, 4, u64::MAX, &mut c).unwrap();
        let ops: Vec<(u8, u32)> = c.iter().map(|o| (o.op, o.len)).collect();
        assert_eq!(ops, vec![(b'I', 2), (b'=', 5)]);
    }

    /// Declines without writing on ambiguous bases or an exhausted budget.
    #[test]
    fn declines_cleanly() {
        let sc = presets()[0];
        let mut wf = WfaGap::new();
        let mut c = Vec::new();
        assert!(wf.align(&[0, 4, 1], &[0, 1, 1], &sc, -3, 3, u64::MAX, &mut c).is_none());
        let mut r = Rng(7);
        let t: Vec<u8> = (0..300).map(|_| r.below(4) as u8).collect();
        let q: Vec<u8> = (0..300).map(|_| r.below(4) as u8).collect();
        assert!(wf.align(&q, &t, &sc, -20, 20, 50, &mut c).is_none());
        assert!(c.is_empty());
        assert_eq!(wf.declined, 2);
    }
}

#[cfg(test)]
mod bench {

    use crate::dp::{Aligner, GapFill, Scoring};

    /// `cargo test --release -p wave-core wfa_vs_dp_speed -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn wfa_vs_dp_speed() {
        let sc = Scoring { a: 2, b: 4, o: 4, e: 2, o2: 24, e2: 1, n: 1 };
        let mut z = 7u64;
        let mut rnd = |n: u64| {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (z >> 33) % n
        };
        for len in [40usize, 100, 300] {
            for edits_pct in [1usize, 3, 5, 10, 15] {
                let mut pairs = Vec::new();
                for _ in 0..2000 {
                    let t: Vec<u8> = (0..len).map(|_| rnd(4) as u8).collect();
                    let mut q = t.clone();
                    for _ in 0..(len * edits_pct).div_ceil(100) {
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
                let band = 8 + (len as i32 / 16).min(100);
                let mut res = Vec::new();
                for fill in [GapFill::Dp, GapFill::Wfa { budget_pct: u32::MAX, read_pct: u32::MAX }] {
                    let mut al = Aligner::new();
                    al.fill = fill;
                    let mut out = Vec::new();
                    let mut s = 0i64;
                    let t0 = std::time::Instant::now();
                    for _ in 0..10 {
                        for (q, t) in &pairs {
                            out.clear();
                            s += al.global(q, t, &sc, band, &mut out) as i64;
                        }
                    }
                    let dt = t0.elapsed().as_secs_f64() * 1e9 / (10.0 * pairs.len() as f64);
                    res.push((dt, s, al.cells / 10, al.wf.work / 10));
                }
                assert_eq!(res[0].1, res[1].1);
                eprintln!(
                    "len {len:>3} edits {edits_pct:>2}%: DP {:>8.0} ns/gap ({:.2} ns/cell)  WFA {:>8.0} ns/gap ({:.2} ns/unit)  speedup {:.2}x",
                    res[0].0,
                    res[0].0 * pairs.len() as f64 / res[0].2.max(1) as f64,
                    res[1].0,
                    res[1].0 * pairs.len() as f64 / res[1].3.max(1) as f64,
                    res[0].0 / res[1].0
                );
            }
        }
    }
}
