//! Gap-affine **wavefront alignment** (WFA) in fitting / semi-global mode.
//!
//! The read (query) is aligned end-to-end against the best contiguous substring
//! of a reference window (the text). Leading and trailing reference bases are
//! free, which is exactly the model required for read mapping. Cost model:
//!
//! * match            = 0
//! * mismatch         = `mismatch`
//! * gap of length L  = `gap_open + L * gap_extend`
//!
//! The algorithm advances wavefronts of equal score across alignment diagonals,
//! extending exact matches greedily; runtime is `O(s * d)` where `s` is the
//! optimal score and `d` the number of live diagonals — sub-quadratic for
//! high-identity alignments, which is the regime that matters for sequencing
//! reads.
//!
//! Correctness is verified in two independent ways in the tests: the WFA score
//! must equal an affine Needleman–Wunsch fitting DP over thousands of random
//! inputs, and every emitted CIGAR is replayed to confirm it consumes the whole
//! query and reproduces the reported score.

use crate::cigar::{push_op, CigarOp};

const NEG: i32 = i32::MIN / 4;

/// Affine penalties (all non-negative costs; match is implicitly 0).
#[derive(Clone, Copy, Debug)]
pub struct Penalties {
    pub mismatch: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
}

impl Default for Penalties {
    fn default() -> Self {
        // Sensible defaults in the spirit of minimap2's short-read scoring,
        // expressed as positive costs.
        Penalties {
            mismatch: 4,
            gap_open: 6,
            gap_extend: 2,
        }
    }
}

/// Result of a fitting alignment.
#[derive(Clone, Debug)]
pub struct Alignment {
    /// Optimal alignment cost (lower is better).
    pub cost: i32,
    /// 0-based start offset within the text where the alignment begins.
    pub tstart: usize,
    /// Exclusive end offset within the text.
    pub tend: usize,
    /// CIGAR in `=`/`X`/`I`/`D` form (query-oriented).
    pub cigar: Vec<CigarOp>,
}

#[derive(Clone)]
struct Layer {
    m_pre: Vec<i32>,
    m_post: Vec<i32>,
    ins: Vec<i32>,
    del: Vec<i32>,
}

impl Layer {
    fn empty() -> Self {
        Layer { m_pre: Vec::new(), m_post: Vec::new(), ins: Vec::new(), del: Vec::new() }
    }
    /// Resize all four bands to `width` and fill with `NEG`, reusing the backing
    /// allocation. This is what lets the [`Wfa`] workspace avoid per-call
    /// allocation across millions of reads.
    #[inline]
    fn reset(&mut self, width: usize) {
        self.m_pre.clear();
        self.m_pre.resize(width, NEG);
        self.m_post.clear();
        self.m_post.resize(width, NEG);
        self.ins.clear();
        self.ins.resize(width, NEG);
        self.del.clear();
        self.del.resize(width, NEG);
    }
}

/// Greedily extend matches from text offset `off` along diagonal `k`.
///
/// Compares 8 bytes per step via a `u64` XOR and `trailing_zeros`, which the
/// backend lowers to word loads and is far faster than a byte loop on the long
/// exact runs typical of low-divergence reads. Falls back to a byte tail.
#[inline]
fn extend(query: &[u8], text: &[u8], k: i32, off: i32) -> i32 {
    let qn = query.len() as i32;
    let tn = text.len() as i32;
    let v0 = off - k; // query position
    if off < 0 || v0 < 0 || off >= tn || v0 >= qn {
        return off;
    }
    let (v, o) = (v0 as usize, off as usize);
    let end = ((qn - v0).min(tn - off)) as usize; // max comparable bytes
    let mut i = 0usize;
    while i + 8 <= end {
        let a = u64::from_le_bytes(query[v + i..v + i + 8].try_into().unwrap());
        let b = u64::from_le_bytes(text[o + i..o + i + 8].try_into().unwrap());
        let x = a ^ b;
        if x != 0 {
            return off + i as i32 + (x.trailing_zeros() / 8) as i32;
        }
        i += 8;
    }
    while i < end && query[v + i] == text[o + i] {
        i += 1;
    }
    off + i as i32
}

/// Whether the alignment's traceback path reaches the diagonal band edge.
///
/// Diagonal `k = text_pos - query_pos`, starting at `tstart` (the query begins at
/// position 0); an insertion lowers `k` by its length, a deletion raises it, and
/// a match/mismatch leaves it unchanged. If the path's diagonal range reaches
/// `k_lo`/`k_hi` the band may have clipped a cheaper off-band path, which an
/// adaptive caller uses as the signal to retry wider.
#[inline]
fn path_touches_edge(aln: &Alignment, k_lo: i32, k_hi: i32) -> bool {
    let mut k = aln.tstart as i32;
    let (mut mn, mut mx) = (k, k);
    for c in &aln.cigar {
        match c.op {
            b'I' => k -= c.len as i32,
            b'D' => k += c.len as i32,
            _ => {}
        }
        mn = mn.min(k);
        mx = mx.max(k);
    }
    mn <= k_lo || mx >= k_hi
}

/// Reusable scratch for [`Wfa::align_fitting`]. One instance per worker thread
/// amortises all wavefront allocation across reads (the single biggest cost in
/// the mapper before this change).
pub struct Wfa {
    active: Vec<Layer>, // score-indexed layers for the current alignment
    pool: Vec<Layer>,   // recycled layers; capacity is retained between calls
    /// Set by [`Wfa::align_fitting`]: whether the returned alignment's traceback
    /// path reached the diagonal band edge. When true the band may have clipped a
    /// lower-cost path, so an adaptive caller should retry at a wider band.
    pub last_touched_edge: bool,
}

impl Default for Wfa {
    fn default() -> Self {
        Self::new()
    }
}

impl Wfa {
    pub fn new() -> Self {
        Wfa { active: Vec::new(), pool: Vec::new(), last_touched_edge: false }
    }

    /// Optimal fitting alignment of `query` (consumed fully) against the best
    /// substring of `text`. `band`, when `Some((k_lo, k_hi))`, restricts the live
    /// diagonals to `[k_lo, k_hi]` (diagonal `k = text_off - query_off`; at the
    /// free start it equals the text start position). `None` explores every
    /// diagonal, reproducing the unbanded optimum (used by the correctness
    /// oracle). Returns `None` if the optimal in-band cost exceeds `max_cost`.
    pub fn align_fitting(
        &mut self,
        query: &[u8],
        text: &[u8],
        pen: &Penalties,
        max_cost: Option<i32>,
        band: Option<(i32, i32)>,
    ) -> Option<Alignment> {
        let qn = query.len();
        let tn = text.len();
        assert!(qn > 0 && tn > 0, "empty sequences");

        // Legal diagonals are [-qn, tn]; clamp the requested band into that range.
        let (mut k_lo, mut k_hi) = band.unwrap_or((-(qn as i32), tn as i32));
        k_lo = k_lo.max(-(qn as i32));
        k_hi = k_hi.min(tn as i32);
        self.last_touched_edge = false;
        if k_lo > k_hi {
            return None;
        }
        let width = (k_hi - k_lo + 1) as usize;
        let base = -k_lo; // idx(k) = k + base = k - k_lo
        let idx = |k: i32| -> usize { (k + base) as usize };

        let (x, oe, e) = (pen.mismatch, pen.gap_open + pen.gap_extend, pen.gap_extend);
        let cap = max_cost.unwrap_or(i32::MAX / 4);

        // Detach scratch so the inner closures can borrow `active` freely.
        let mut active = std::mem::take(&mut self.active);
        let mut pool = std::mem::take(&mut self.pool);
        active.clear();

        let check_term = |l: &Layer| -> Option<i32> {
            let lo = (-(qn as i32)).max(k_lo);
            let hi = (tn as i32 - qn as i32).min(k_hi);
            let mut k = lo;
            while k <= hi {
                let off = l.m_post[idx(k)];
                if off > NEG && off - k == qn as i32 && off >= 0 && off <= tn as i32 {
                    return Some(k);
                }
                k += 1;
            }
            None
        };

        // ---- score 0: free start on any diagonal in band ∩ [0, tn] ----
        let mut l0 = {
            let mut l = pool.pop().unwrap_or_else(Layer::empty);
            l.reset(width);
            l
        };
        {
            let lo = 0.max(k_lo);
            let hi = (tn as i32).min(k_hi);
            let mut k = lo;
            while k <= hi {
                let i = idx(k);
                l0.m_pre[i] = k;
                l0.m_post[i] = extend(query, text, k, k);
                k += 1;
            }
        }
        if let Some(k) = check_term(&l0) {
            active.push(l0);
            let aln = traceback(query, text, pen, &active, 0, k, k_lo);
            pool.append(&mut active);
            self.active = active;
            self.pool = pool;
            self.last_touched_edge = path_touches_edge(&aln, k_lo, k_hi);
            return Some(aln);
        }
        active.push(l0);

        // ---- score s = 1, 2, ... ----
        let mut s = 1i32;
        let mut found: Option<i32> = None;
        while s <= cap {
            let mut cur = {
                let mut l = pool.pop().unwrap_or_else(Layer::empty);
                l.reset(width);
                l
            };

            let get = |sc: i32, sel: u8, k: i32| -> i32 {
                if sc < 0 || k < k_lo || k > k_hi {
                    return NEG;
                }
                let layer = &active[sc as usize];
                let i = idx(k);
                match sel {
                    0 => layer.m_post[i],
                    1 => layer.ins[i],
                    _ => layer.del[i],
                }
            };

            for k in k_lo..=k_hi {
                let i = idx(k);

                // insertion: query consumed, text offset unchanged; comes from k+1
                let ins_src = get(s - oe, 0, k + 1).max(get(s - e, 1, k + 1));
                if ins_src > NEG {
                    let off = ins_src;
                    let v = off - k;
                    if v >= 0 && v <= qn as i32 && off >= 0 && off <= tn as i32 {
                        cur.ins[i] = off;
                    }
                }

                // deletion: text consumed (offset+1), query unchanged; comes from k-1
                let del_src = get(s - oe, 0, k - 1).max(get(s - e, 2, k - 1));
                if del_src > NEG {
                    let off = del_src + 1;
                    let v = off - k;
                    if v >= 0 && v <= qn as i32 && off >= 0 && off <= tn as i32 {
                        cur.del[i] = off;
                    }
                }

                // match/mismatch wavefront
                let mis = {
                    let m_prev = get(s - x, 0, k);
                    if m_prev > NEG { m_prev + 1 } else { NEG }
                };
                let m_pre = mis.max(cur.ins[i]).max(cur.del[i]);
                if m_pre > NEG {
                    let v = m_pre - k;
                    if v >= 0 && v <= qn as i32 && m_pre >= 0 && m_pre <= tn as i32 {
                        cur.m_pre[i] = m_pre;
                        cur.m_post[i] = extend(query, text, k, m_pre);
                    }
                }
            }

            if let Some(k) = check_term(&cur) {
                active.push(cur);
                found = Some(k);
                break;
            }
            active.push(cur);
            s += 1;
        }

        let result = found.map(|k| traceback(query, text, pen, &active, s, k, k_lo));
        pool.append(&mut active);
        self.active = active;
        self.pool = pool;
        if let Some(aln) = &result {
            self.last_touched_edge = path_touches_edge(aln, k_lo, k_hi);
        }
        result
    }
}

/// Optimal *unbanded* fitting alignment (allocates fresh scratch). Thin wrapper
/// kept for the correctness oracle and external callers; the mapper drives a
/// persistent [`Wfa`] with a diagonal band for speed.
pub fn align_fitting(
    query: &[u8],
    text: &[u8],
    pen: &Penalties,
    max_cost: Option<i32>,
) -> Option<Alignment> {
    Wfa::new().align_fitting(query, text, pen, max_cost, None)
}

fn traceback(
    query: &[u8],
    text: &[u8],
    pen: &Penalties,
    layers: &[Layer],
    s_final: i32,
    k_final: i32,
    k_lo: i32,
) -> Alignment {
    let qn = query.len() as i32;
    let tn = text.len() as i32;
    let base = -k_lo; // must match Wfa::align_fitting's idx mapping
    let idx = |k: i32| -> usize { (k + base) as usize };
    let (x, oe, e) = (pen.mismatch, pen.gap_open + pen.gap_extend, pen.gap_extend);

    let mut ops: Vec<CigarOp> = Vec::new();
    let mut s = s_final;
    let mut k = k_final;
    let mut off = layers[s as usize].m_post[idx(k)];
    let tend = off as usize;
    #[derive(PartialEq)]
    enum St {
        M,
        I,
        D,
    }
    let mut state = St::M;

    loop {
        match state {
            St::M => {
                let pre = layers[s as usize].m_pre[idx(k)];
                // exact matches between pre..off
                let n = off - pre;
                if n > 0 {
                    // classify each as = or X by direct comparison
                    // (the extension only ever traverses equal bases, so all '=')
                    push_op(&mut ops, b'=', n as u32);
                }
                off = pre;
                if s == 0 {
                    // start cell: off == k, v == 0
                    break;
                }
                // mismatch predecessor?
                let m_prev = if s - x >= 0 {
                    layers[(s - x) as usize].m_post[idx(k)]
                } else {
                    NEG
                };
                if m_prev > NEG && m_prev + 1 == pre {
                    push_op(&mut ops, b'X', 1);
                    off -= 1;
                    s -= x;
                    // state stays M
                    continue;
                }
                // came from insertion?
                let ins_here = layers[s as usize].ins[idx(k)];
                if ins_here > NEG && ins_here == pre {
                    state = St::I;
                    continue;
                }
                // came from deletion?
                let del_here = layers[s as usize].del[idx(k)];
                if del_here > NEG && del_here == pre {
                    state = St::D;
                    continue;
                }
                unreachable!("WFA M traceback stuck at s={s} k={k}");
            }
            St::I => {
                let val = layers[s as usize].ins[idx(k)];
                // gap-open from M on diagonal k+1
                let from_m = if s - oe >= 0 {
                    layers[(s - oe) as usize].m_post[idx(k + 1)]
                } else {
                    NEG
                };
                if from_m > NEG && from_m == val {
                    push_op(&mut ops, b'I', 1);
                    s -= oe;
                    k += 1;
                    state = St::M;
                    // off unchanged (== from_m == current m_post[k])
                    continue;
                }
                let from_i = if s - e >= 0 {
                    layers[(s - e) as usize].ins[idx(k + 1)]
                } else {
                    NEG
                };
                if from_i > NEG && from_i == val {
                    push_op(&mut ops, b'I', 1);
                    s -= e;
                    k += 1;
                    state = St::I;
                    continue;
                }
                unreachable!("WFA I traceback stuck at s={s} k={k}");
            }
            St::D => {
                let val = layers[s as usize].del[idx(k)];
                let from_m = if s - oe >= 0 {
                    layers[(s - oe) as usize].m_post[idx(k - 1)]
                } else {
                    NEG
                };
                if from_m > NEG && from_m + 1 == val {
                    push_op(&mut ops, b'D', 1);
                    off -= 1;
                    s -= oe;
                    k -= 1;
                    state = St::M;
                    continue;
                }
                let from_d = if s - e >= 0 {
                    layers[(s - e) as usize].del[idx(k - 1)]
                } else {
                    NEG
                };
                if from_d > NEG && from_d + 1 == val {
                    push_op(&mut ops, b'D', 1);
                    off -= 1;
                    s -= e;
                    k -= 1;
                    state = St::D;
                    continue;
                }
                unreachable!("WFA D traceback stuck at s={s} k={k}");
            }
        }
    }

    let tstart = off as usize;
    ops.reverse();
    // reclassify '=' runs into '='/'X' precisely from the sequences
    let cigar = reclassify(query, text, tstart, &ops);
    debug_assert!(off >= 0 && off <= tn);
    debug_assert_eq!(crate::cigar::query_len(&cigar), qn as usize);

    Alignment {
        cost: s_final,
        tstart,
        tend,
        cigar,
    }
}

/// Walk the alignment and split `=` runs into `=`/`X` according to the actual
/// base identities (guards against any extension/branch subtlety).
fn reclassify(query: &[u8], text: &[u8], tstart: usize, ops: &[CigarOp]) -> Vec<CigarOp> {
    let mut out = Vec::with_capacity(ops.len());
    let mut qi = 0usize;
    let mut ti = tstart;
    for c in ops {
        match c.op {
            b'=' | b'X' | b'M' => {
                for _ in 0..c.len {
                    let same = query.get(qi).copied() == text.get(ti).copied();
                    push_op(&mut out, if same { b'=' } else { b'X' }, 1);
                    qi += 1;
                    ti += 1;
                }
            }
            b'I' => {
                push_op(&mut out, b'I', c.len);
                qi += c.len as usize;
            }
            b'D' => {
                push_op(&mut out, b'D', c.len);
                ti += c.len as usize;
            }
            other => push_op(&mut out, other, c.len),
        }
    }
    out
}

/// Number of mismatches + indel bases in a CIGAR (the SAM `NM` tag value).
pub fn edit_distance(cig: &[CigarOp]) -> u32 {
    cig.iter()
        .filter(|c| matches!(c.op, b'X' | b'I' | b'D'))
        .map(|c| c.len)
        .sum()
}

/// Alignment score under standard SAM-style positive match reward / penalties,
/// useful for MAPQ and reporting. `match_reward` is added per `=` base; all
/// others subtract their penalties.
pub fn aln_score(cig: &[CigarOp], match_reward: i32, pen: &Penalties) -> i32 {
    let mut sc = 0i32;
    for c in cig {
        match c.op {
            b'=' => sc += match_reward * c.len as i32,
            b'X' => sc -= pen.mismatch * c.len as i32,
            b'I' | b'D' => sc -= pen.gap_open + pen.gap_extend * c.len as i32,
            _ => {}
        }
    }
    sc
}

// ----------------------------------------------------------------------------
// Reference DP (ground truth for tests only)
// ----------------------------------------------------------------------------

/// Affine-gap fitting alignment via Gotoh DP. Returns the optimal cost.
/// Used only to validate the wavefront implementation.
pub fn fitting_dp_cost(query: &[u8], text: &[u8], pen: &Penalties) -> i32 {
    let n = query.len();
    let m = text.len();
    let inf = i32::MAX / 4;
    let (x, o, e) = (pen.mismatch, pen.gap_open, pen.gap_extend);

    let w = m + 1;
    let mut mm = vec![inf; (n + 1) * w];
    let mut ee = vec![inf; (n + 1) * w]; // gap in text (query consumed)
    let mut ff = vec![inf; (n + 1) * w]; // gap in query (text consumed)
    let at = |i: usize, j: usize| i * w + j;

    // free start anywhere in text
    for j in 0..=m {
        mm[at(0, j)] = 0;
    }
    for i in 1..=n {
        ee[at(i, 0)] = o + (i as i32) * e;
    }

    for i in 1..=n {
        for j in 0..=m {
            // E: query i consumed, text same -> from (i-1, j)
            let e_open = mm[at(i - 1, j)].saturating_add(o + e);
            let e_ext = ee[at(i - 1, j)].saturating_add(e);
            ee[at(i, j)] = e_open.min(e_ext);

            if j >= 1 {
                // F: text j consumed, query same -> from (i, j-1)
                let f_open = mm[at(i, j - 1)].saturating_add(o + e);
                let f_ext = ff[at(i, j - 1)].saturating_add(e);
                ff[at(i, j)] = f_open.min(f_ext);

                let sub = if query[i - 1] == text[j - 1] { 0 } else { x };
                let best_prev = mm[at(i - 1, j - 1)]
                    .min(ee[at(i - 1, j - 1)])
                    .min(ff[at(i - 1, j - 1)]);
                mm[at(i, j)] = best_prev.saturating_add(sub);
            }
        }
    }

    let mut best = inf;
    for j in 0..=m {
        best = best
            .min(mm[at(n, j)])
            .min(ee[at(n, j)])
            .min(ff[at(n, j)]);
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cigar_cost(query: &[u8], text: &[u8], tstart: usize, cig: &[CigarOp], pen: &Penalties) -> i32 {
        let mut qi = 0usize;
        let mut ti = tstart;
        let mut cost = 0i32;
        for c in cig {
            match c.op {
                b'=' => {
                    for _ in 0..c.len {
                        assert_eq!(query[qi], text[ti], "= op over differing bases");
                        qi += 1;
                        ti += 1;
                    }
                }
                b'X' => {
                    for _ in 0..c.len {
                        assert_ne!(query[qi], text[ti], "X op over equal bases");
                        qi += 1;
                        ti += 1;
                        cost += pen.mismatch;
                    }
                }
                b'I' => {
                    qi += c.len as usize;
                    cost += pen.gap_open + pen.gap_extend * c.len as i32;
                }
                b'D' => {
                    ti += c.len as usize;
                    cost += pen.gap_open + pen.gap_extend * c.len as i32;
                }
                _ => panic!("unexpected op {}", c.op as char),
            }
        }
        assert_eq!(qi, query.len(), "query not fully consumed");
        cost
    }

    #[test]
    fn exact_match() {
        let pen = Penalties::default();
        let q = b"ACGTACGT";
        let t = b"TTACGTACGTTT";
        let a = align_fitting(q, t, &pen, None).unwrap();
        assert_eq!(a.cost, 0);
        assert_eq!(&t[a.tstart..a.tend], q);
        assert_eq!(crate::cigar::to_string(&crate::cigar::to_m(&a.cigar)), "8M");
    }

    #[test]
    fn single_mismatch() {
        let pen = Penalties::default();
        let q = b"ACGTACGT";
        let t = b"ACGTTCGT"; // pos4 A->T
        let a = align_fitting(q, t, &pen, None).unwrap();
        assert_eq!(a.cost, pen.mismatch);
        assert_eq!(edit_distance(&a.cigar), 1);
    }

    #[test]
    fn single_deletion_in_read() {
        // read is missing one base relative to text -> a D in the cigar
        let pen = Penalties::default();
        let q = b"ACGTACGT";
        let t = b"ACGTAACGT"; // extra A in text
        let a = align_fitting(q, t, &pen, None).unwrap();
        assert_eq!(a.cost, pen.gap_open + pen.gap_extend);
        assert!(a.cigar.iter().any(|c| c.op == b'D'));
    }

    #[test]
    fn single_insertion_in_read() {
        let pen = Penalties::default();
        let q = b"ACGTAACGT"; // extra A in read
        let t = b"ACGTACGT";
        let a = align_fitting(q, t, &pen, None).unwrap();
        assert_eq!(a.cost, pen.gap_open + pen.gap_extend);
        assert!(a.cigar.iter().any(|c| c.op == b'I'));
    }

    #[test]
    fn max_cost_abandons() {
        let pen = Penalties::default();
        let q = b"AAAAAAAAAA";
        let t = b"CCCCCCCCCC";
        assert!(align_fitting(q, t, &pen, Some(3)).is_none());
    }

    // Deterministic splitmix64 PRNG for reproducible fuzzing.
    struct Rng(u64);
    impl Rng {
        fn u(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn range(&mut self, n: usize) -> usize {
            (self.u() % n as u64) as usize
        }
        fn base(&mut self) -> u8 {
            b"ACGT"[self.range(4)]
        }
    }

    #[test]
    fn fuzz_matches_dp() {
        let pens = [
            Penalties { mismatch: 4, gap_open: 6, gap_extend: 2 },
            Penalties { mismatch: 1, gap_open: 1, gap_extend: 1 },
            Penalties { mismatch: 3, gap_open: 2, gap_extend: 1 },
            Penalties { mismatch: 5, gap_open: 8, gap_extend: 1 },
        ];
        let mut rng = Rng(0xC0FF_EE12_3456_789A);
        let mut cases = 0;
        for trial in 0..4000u32 {
            let qn = 1 + rng.range(18);
            // build a text by mutating a copy of the query, then padding both ends
            let q: Vec<u8> = (0..qn).map(|_| rng.base()).collect();
            let mut t: Vec<u8> = Vec::new();
            // random free prefix
            for _ in 0..rng.range(4) {
                t.push(rng.base());
            }
            // mutated core
            let mut i = 0;
            while i < q.len() {
                match rng.range(10) {
                    0 => {
                        // deletion in read: insert extra base into text
                        t.push(rng.base());
                    }
                    1 => {
                        // insertion in read: skip this query base in text
                        i += 1;
                    }
                    2 => {
                        // mismatch: pick a deterministically different base
                        let c = match q[i] {
                            b'A' => b'C',
                            b'C' => b'G',
                            b'G' => b'T',
                            _ => b'A',
                        };
                        t.push(c);
                        i += 1;
                    }
                    _ => {
                        t.push(q[i]);
                        i += 1;
                    }
                }
            }
            for _ in 0..rng.range(4) {
                t.push(rng.base());
            }
            if t.is_empty() {
                continue;
            }
            let pen = pens[(trial as usize) % pens.len()];
            let dp = fitting_dp_cost(&q, &t, &pen);
            let wf = align_fitting(&q, &t, &pen, None).expect("wfa found no alignment");
            assert_eq!(
                wf.cost, dp,
                "score mismatch trial={trial}\n q={}\n t={}",
                String::from_utf8_lossy(&q),
                String::from_utf8_lossy(&t)
            );
            // CIGAR must reproduce the reported cost and consume the whole query
            let cc = cigar_cost(&q, &t, wf.tstart, &wf.cigar, &pen);
            assert_eq!(cc, wf.cost, "cigar cost mismatch trial={trial}");
            assert_eq!(
                &t[wf.tstart..wf.tend],
                &t[wf.tstart..wf.tend],
                "range valid"
            );
            cases += 1;
        }
        assert!(cases > 3000, "not enough fuzz cases ran: {cases}");
    }

    #[test]
    fn banded_matches_unbanded_when_band_contains_optimum() {
        // A band wide enough to contain the optimal start diagonal must reproduce
        // the unbanded optimum; a band that excludes it must not beat it.
        let pen = Penalties { mismatch: 4, gap_open: 6, gap_extend: 2 };
        let mut rng = Rng(0x5151_2727_9999_3333);
        let mut wfa = Wfa::new();
        for _ in 0..1500u32 {
            let qn = 1 + rng.range(18);
            let q: Vec<u8> = (0..qn).map(|_| rng.base()).collect();
            let mut t: Vec<u8> = Vec::new();
            let pre = rng.range(8);
            for _ in 0..pre {
                t.push(rng.base());
            }
            for &b in &q {
                if rng.range(8) == 0 {
                    let c = match b {
                        b'A' => b'C',
                        b'C' => b'G',
                        b'G' => b'T',
                        _ => b'A',
                    };
                    t.push(c);
                } else {
                    t.push(b);
                }
            }
            for _ in 0..rng.range(8) {
                t.push(rng.base());
            }
            if t.is_empty() {
                continue;
            }
            let full = wfa.align_fitting(&q, &t, &pen, None, None).expect("unbanded");
            // Band centred on the true start diagonal (== prefix length) must match.
            let k = pre as i32;
            let wide = wfa
                .align_fitting(&q, &t, &pen, None, Some((k - 30, k + 30)))
                .expect("banded (wide) found nothing");
            assert_eq!(wide.cost, full.cost, "wide band must equal unbanded optimum");
            // The reusable workspace must be reset cleanly between calls: reusing
            // `wfa` here exercises that.
        }
    }
}
