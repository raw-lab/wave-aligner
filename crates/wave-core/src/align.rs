//! Read mapping orchestration: the pipeline from a raw read to placed
//! alignments.
//!
//! ```text
//! read ──▶ tile into windows ──▶ informative seeds per tile ──▶ HDC embed
//!      ──▶ LSH ANN query ──▶ (read_pos, ref_pos) anchors
//!      ──▶ per-contig diagonal chaining ──▶ top-K candidate loci
//!      ──▶ gap-affine wavefront alignment per locus ──▶ best + secondaries
//! ```
//!
//! Both strands are tried (the reverse-complemented read is aligned to the
//! forward reference, matching the SAM convention of reference-oriented records).
//! A short read is simply the single-tile case of the same machinery, so genomic
//! short reads and long noisy reads share one code path.

use crate::cigar::{query_len, ref_len, CigarOp};
use crate::index::WaveIndex;
use crate::seq::revcomp;
use crate::wfa::{self, aln_score, edit_distance, Penalties};

use crate::fxhash::FxHashMap;

/// Alignment-time parameters.
#[derive(Clone, Copy, Debug)]
pub struct AlignParams {
    /// Penalties (mismatch / gap-open / gap-extend) as positive costs.
    pub pen: Penalties,
    /// Match reward used for the positive SAM-style alignment score / MAPQ.
    pub match_reward: i32,
    /// Candidate loci taken into wavefront alignment (the top-k by support).
    pub top_k: usize,
    /// Report secondary alignments in addition to the primary.
    pub report_secondary: bool,
    /// Max allowed alignment cost as a fraction of `read_len * mismatch`
    /// — bounds wavefront work and rejects nonsense placements. Alignments whose
    /// optimal cost exceeds the resulting cap are discarded.
    pub max_div: f32,
}

impl Default for AlignParams {
    fn default() -> Self {
        AlignParams {
            pen: Penalties::default(),
            match_reward: 2,
            top_k: 5,
            report_secondary: false,
            max_div: 0.20,
        }
    }
}

/// One placed alignment.
#[derive(Clone, Debug)]
pub struct AlnHit {
    pub contig: usize,
    /// 0-based reference start.
    pub pos: usize,
    pub strand_rc: bool,
    pub mapq: u8,
    /// CIGAR with soft-clips (`S`) at unaligned read ends and `=`/`X`/`I`/`D`.
    pub cigar: Vec<CigarOp>,
    /// SAM `NM` (mismatches + indel bases).
    pub nm: u32,
    /// Positive alignment score.
    pub score: i32,
    /// Wavefront cost (lower better).
    pub cost: i32,
    pub secondary: bool,
}

/// Result of mapping one read.
#[derive(Clone, Debug, Default)]
pub struct ReadAlignment {
    pub mapped: bool,
    pub primary: Option<AlnHit>,
    pub secondaries: Vec<AlnHit>,
}

struct Cluster {
    contig: usize,
    diag_lo: i64,
    diag_hi: i64,
    support: u32,
    /// Number of minimizer anchors supporting the locus (the ranking key): a true
    /// locus shares many minimizers with the reference; spurious hits are
    /// singletons.
    best: u64,
    /// Query span (in the oriented-query coordinates this cluster aligns) covered
    /// by the chained anchors: `[qa_lo, qa_hi)`. Clip-back keeps this span, so an
    /// internal indel between two anchored flanks is never a clip boundary.
    qa_lo: u32,
    qa_hi: u32,
    /// The chained anchors as `(query_pos, ref_pos)` in oriented-query coordinates
    /// (each is an exact k-mer match). Used by the deletion chain-aligner to split
    /// a two-flank read at the anchor diagonal jump.
    anchors: Vec<(u32, u32)>,
}


/// Bases actually aligned (`=`/`X`) — used to reject all-clip placements.
fn matched_bases(cig: &[CigarOp]) -> u32 {
    cig.iter().filter(|c| matches!(c.op, b'=' | b'X')).map(|c| c.len).sum()
}

fn mapq_from(best: i32, second: Option<i32>) -> u8 {
    if best <= 0 {
        return 0;
    }
    match second {
        None => 60,
        Some(s) => {
            if s >= best {
                return 0;
            }
            let frac = (best - s) as f32 / best as f32; // (0,1]
            (60.0 * frac).round().clamp(0.0, 60.0) as u8
        }
    }
}

/// Gather candidate loci on one strand by tiling, ANN-querying and diagonal
/// chaining. Returns clusters sorted by descending support.
/// Diagonal tolerance when chaining colinear minimizer anchors into a locus.
/// Generous enough to absorb small indels, tight enough that distinct (even
/// nearby repeat) loci stay separate at base resolution.
const MIN_CHAIN_GAP: i64 = 64;

/// Generate candidate loci for both strands from minimizer anchors, in one pass.
///
/// Read minimizers are matched against the reference minimizer index (canonical
/// hashes, so both strands at once). A match on the same strand contributes a
/// forward anchor at diagonal `ref_pos - read_pos`; an opposite-strand match
/// contributes a reverse anchor in reverse-complement-read coordinates. Anchors
/// are chained by diagonal per contig/strand into [`Cluster`]s carrying a
/// *base-resolution* diagonal range, which lets the wavefront band be set
/// directly with no separate refinement step. Returned `(strand_rc, cluster)`
/// pairs are ranked by support (true loci share many minimizers; spurious hits
/// are singletons).
fn collect_candidates(index: &WaveIndex, read: &[u8], _ap: &AlignParams) -> Vec<(bool, Cluster)> {
    let mp = index.params.minimizer;
    let rlen = read.len() as i64;
    let k = mp.k as i64;

    // (diagonal, query_pos) anchors per contig, split by orientation.
    let mut fwd: FxHashMap<u32, Vec<(i64, i64)>> = FxHashMap::default();
    let mut rev: FxHashMap<u32, Vec<(i64, i64)>> = FxHashMap::default();
    MIN_SCRATCH.with(|cell| {
        let (h, dq, mins) = &mut *cell.borrow_mut();
        crate::minimizer::minimizers_into(read, mp.k, mp.w, h, dq, mins);
        for m in mins.iter() {
            for hit in index.minimizers.hits(m.hash) {
                if hit.rc == m.rc {
                    let qp = m.pos as i64;
                    fwd.entry(hit.contig).or_default().push((hit.pos as i64 - qp, qp));
                } else {
                    // opposite strand: map to RC-read coordinates
                    let qp = rlen - m.pos as i64 - k;
                    rev.entry(hit.contig).or_default().push((hit.pos as i64 - qp, qp));
                }
            }
        }
    });

    let mut out: Vec<(bool, Cluster)> = Vec::new();
    for (strand_rc, mut map) in [(false, fwd), (true, rev)] {
        for (contig, v) in map.drain() {
            let mut v = v;
            v.sort_unstable_by_key(|&(d, _)| d);
            let mut i = 0;
            while i < v.len() {
                let mut j = i + 1;
                let lo = v[i].0;
                let mut hi = v[i].0;
                let mut qlo = v[i].1;
                let mut qhi = v[i].1;
                let mut support = 1u32;
                let mut anchors: Vec<(u32, u32)> = vec![(v[i].1 as u32, (v[i].0 + v[i].1) as u32)];
                while j < v.len() && v[j].0 - v[j - 1].0 <= MIN_CHAIN_GAP {
                    hi = v[j].0;
                    qlo = qlo.min(v[j].1);
                    qhi = qhi.max(v[j].1);
                    anchors.push((v[j].1 as u32, (v[j].0 + v[j].1) as u32));
                    support += 1;
                    j += 1;
                }
                let s = support as u64;
                out.push((
                    strand_rc,
                    Cluster {
                        contig: contig as usize,
                        diag_lo: lo,
                        diag_hi: hi,
                        support,
                        best: s,
                        qa_lo: qlo.max(0) as u32,
                        qa_hi: (qhi + k).min(rlen) as u32,
                        anchors,
                    },
                ));
                i = j;
            }
        }
    }

    // Rank by support: a true locus shares many minimizers; random collisions
    // are singletons. (Exact minimizer matches are reliable, unlike the noisy
    // HDC distances the old ranking had to defend against.)
    out.sort_unstable_by(|a, b| b.1.support.cmp(&a.1.support).then(b.1.diag_lo.cmp(&a.1.diag_lo)));
    out
}

/// Align one read against the index, returning the best placement (and optional
/// secondaries). `read` is the original (forward) read sequence.
use std::cell::RefCell;
thread_local! {
    /// Per-thread minimizer scratch (hash buffer, deque, output), reused per read.
    static MIN_SCRATCH: RefCell<(
        Vec<Option<(u64, u32, bool)>>,
        std::collections::VecDeque<usize>,
        Vec<crate::minimizer::Minimizer>,
    )> = RefCell::new((Vec::new(), std::collections::VecDeque::new(), Vec::new()));
    /// Per-thread wavefront scratch — amortises all WFA allocation across reads.
    static WFA: RefCell<wfa::Wfa> = RefCell::new(wfa::Wfa::new());
}

/// Minimum aligned (`=`/`X`) bases for a placement to be reported.
const MIN_ALIGN: u32 = 30;
/// Divergence head-room the wavefront is allowed to explore in the soft-clip
/// recovery pass so that a clippable tail can be aligned-through (as one gap) and
/// then trimmed by [`clip_back`]. Only paid for by reads that fail the tight pass.
const CLIP_DIV: f32 = 0.40;
/// Maximum total indel length permitted in an alignment core, as a fraction of
/// the query length. Indels are bounded by total length (a few structural
/// events) rather than counted against the substitution-rate ceiling.
const INDEL_FRAC: f32 = 0.30;
/// Adaptive-band tight half-width. The gap-affine fitting first runs on a band
/// only this wide around the anchor diagonals; a clean or near-diagonal read
/// (indel ≤ this) resolves here in a fraction of the live diagonals of the full
/// slack band. If the resulting path presses the tight edge (a larger indel) or
/// nothing aligns, the caller retries at the full slack width — so only strictly
/// interior alignments take the fast path and everything else is unchanged.
const ADAPT_TIGHT: i32 = 16;
/// Cost head-room (in substitution-equivalents) below which a no-indel tight-band
/// alignment is accepted without the wider re-check. Set low enough that a
/// threaded indel — which pays ~`indel_len` mismatches — exceeds it and forces the
/// fallback, but high enough to admit clean and lightly-substituted reads.
const ADAPT_ACCEPT_SUBS: i32 = 6;


/// Column score / query span / reference span for one CIGAR op.
#[inline]
fn op_cost(c: &CigarOp, match_reward: i32, pen: &Penalties) -> (i64, u32, u32) {
    match c.op {
        b'=' => (match_reward as i64 * c.len as i64, c.len, c.len),
        b'X' => (-(pen.mismatch as i64) * c.len as i64, c.len, c.len),
        b'I' => (-(pen.gap_open as i64 + pen.gap_extend as i64 * c.len as i64), c.len, 0),
        b'D' => (-(pen.gap_open as i64 + pen.gap_extend as i64 * c.len as i64), 0, c.len),
        b'S' => (0, c.len, 0),
        _ => (0, 0, 0),
    }
}

/// Trim leading/trailing low-scoring CIGAR columns to soft clips.
///
/// When the anchored query span `qa = [qa_lo, qa_hi)` is supplied (from the
/// minimizer chain), the kept core spans the outermost substantial anchors —
/// minimizer matches *and* any long exact-match run (≥ `MIN_RUN`) the wavefront
/// found. A real flank (even a short one reached across an indel) contains a
/// match run; foreign/junk sequence does not align in long runs at this locus.
/// Everything between the outermost anchors (an internal indel included) is kept,
/// and the alignment is then grown outward through positively-scoring columns and
/// clipped only at genuine junk. This is seed-and-extend trimming: an end-proximal
/// large indel keeps both flanks (correct POS) while a chimeric/adapter tail is
/// cleanly soft-clipped. `qa = None` falls back to a free maximal-scoring segment.
///
/// Returns `(clipped_cigar, reference_bases_trimmed_from_front)`.
fn clip_back(
    cigar: &[CigarOp],
    match_reward: i32,
    pen: &Penalties,
    qa: Option<(u32, u32)>,
) -> (Vec<CigarOp>, usize) {
    if cigar.is_empty() {
        return (Vec::new(), 0);
    }
    let n = cigar.len();

    // Per-op query span (to locate the minimizer-anchored core).
    let mut qstart = vec![0u32; n];
    let mut qend = vec![0u32; n];
    let mut qpos = 0u32;
    for (idx, c) in cigar.iter().enumerate() {
        let (_, q, _) = op_cost(c, match_reward, pen);
        qstart[idx] = qpos;
        qpos += q;
        qend[idx] = qpos;
    }

    // Core = outermost anchors: minimizer span ∪ long (≥ MIN_RUN) match runs.
    const MIN_RUN: u32 = 9;
    let qa_amin = qa.and_then(|(lo, _)| (0..n).find(|&i| qend[i] > lo));
    let qa_amax = qa.and_then(|(_, hi)| (0..n).rev().find(|&i| qstart[i] < hi));
    let run_amin = (0..n).find(|&i| cigar[i].op == b'=' && cigar[i].len >= MIN_RUN);
    let run_amax = (0..n).rev().find(|&i| cigar[i].op == b'=' && cigar[i].len >= MIN_RUN);
    let amin = [qa_amin, run_amin].into_iter().flatten().min();
    let amax = [qa_amax, run_amax].into_iter().flatten().max();

    let (best_i, best_j) = match (amin, amax) {
        (Some(amin), Some(amax)) if amin <= amax => {
            // Identity-driven extension with one asymmetry: a deletion (D) costs
            // nothing here, so the extension can cross a deletion to reach a
            // high-identity flank shorter than MIN_RUN. Insertions stay *paid*, so
            // foreign/junk query bases (a chimeric tail) can't be absorbed as a run
            // of insertions instead of being soft-clipped.
            let ext = |c: &CigarOp| -> i64 {
                match c.op {
                    b'=' => match_reward as i64 * c.len as i64,
                    b'X' => -(pen.mismatch as i64) * c.len as i64,
                    b'D' => 0,
                    b'I' => -(pen.gap_open as i64 + pen.gap_extend as i64 * c.len as i64),
                    _ => 0,
                }
            };
            let mut bi = amin;
            let (mut r, mut best_left) = (0i64, 0i64);
            let mut idx = amin;
            while idx > 0 {
                idx -= 1;
                r += ext(&cigar[idx]);
                if r > best_left {
                    best_left = r;
                    bi = idx;
                }
            }
            let mut bj = amax + 1;
            let (mut r, mut best_right) = (0i64, 0i64);
            for idx in (amax + 1)..n {
                r += ext(&cigar[idx]);
                if r > best_right {
                    best_right = r;
                    bj = idx + 1;
                }
            }
            // A kept range must start/end on a query column, never a dangling I/D.
            while bi < bj && matches!(cigar[bi].op, b'D' | b'I') {
                bi += 1;
            }
            while bj > bi && matches!(cigar[bj - 1].op, b'D' | b'I') {
                bj -= 1;
            }
            (bi, bj)
        }
        _ => free_mss(cigar, match_reward, pen),
    };

    let lead_q: u32 = cigar[..best_i].iter().map(|c| op_cost(c, match_reward, pen).1).sum();
    let lead_t: u32 = cigar[..best_i].iter().map(|c| op_cost(c, match_reward, pen).2).sum();
    let trail_q: u32 = cigar[best_j..].iter().map(|c| op_cost(c, match_reward, pen).1).sum();

    let mut out: Vec<CigarOp> = Vec::with_capacity(n + 2);
    if lead_q > 0 {
        out.push(CigarOp::new(b'S', lead_q));
    }
    out.extend_from_slice(&cigar[best_i..best_j]);
    if trail_q > 0 {
        out.push(CigarOp::new(b'S', trail_q));
    }
    (out, lead_t as usize)
}

/// Free maximal-scoring contiguous op range (Kadane); the restart condition keeps
/// the core beginning and ending on a positive (`=`) column.
fn free_mss(cigar: &[CigarOp], match_reward: i32, pen: &Penalties) -> (usize, usize) {
    let n = cigar.len();
    let (mut best_sum, mut best_i, mut best_j) = (i64::MIN, 0usize, n);
    let (mut cur_sum, mut cur_start) = (0i64, 0usize);
    for (idx, c) in cigar.iter().enumerate() {
        let (s, _, _) = op_cost(c, match_reward, pen);
        if cur_sum <= 0 {
            cur_start = idx;
            cur_sum = s;
        } else {
            cur_sum += s;
        }
        if cur_sum > best_sum {
            best_sum = cur_sum;
            best_i = cur_start;
            best_j = idx + 1;
        }
    }
    (best_i, best_j)
}

/// Two-piece chain alignment for a read whose minimizer anchors bracket a
/// deletion. The cluster's anchors fall into a low-diagonal group (the left
/// flank, diagonal ≈ `diag_lo`) at low query positions and a high-diagonal group
/// (the right flank, diagonal ≈ `diag_hi`) at high query positions, with
/// `diag_hi − diag_lo` the deletion length. A single free-start fitting alignment
/// tends to *thread* a short left flank as insertions into coincidental matches in
/// the deleted region (cheaper than paying the gap), shifting the reported POS.
///
/// Instead we pin the left flank to `diag_lo` with a tight band — so its start
/// cannot drift — then align the remainder on a band spanning `diag_lo…diag_hi`,
/// and impose the deletion structurally from the gap between the two pieces. The
/// left piece fixes POS correctly even if the short junction tail still threads
/// inside the right piece. Returns an `Alignment` whose `tstart`/`tend` are
/// relative to `region` (so it drops into the normal post-processing), or `None`
/// if the anchors are not a clean two-flank deletion layout.
fn chain_align_deletion(
    q: &[u8],
    region: &[u8],
    cl: &Cluster,
    start: usize,
    k: usize,
    pen: &Penalties,
    cap: i32,
    wfa: &mut wfa::Wfa,
) -> Option<wfa::Alignment> {
    let qlen = q.len();
    let mid = (cl.diag_lo + cl.diag_hi) / 2;
    // Last left-group anchor (max qpos below mid), first right-group anchor
    // (min qpos above mid).
    let mut a_left: Option<(u32, u32)> = None;
    let mut a_right: Option<(u32, u32)> = None;
    for &(qp, rp) in &cl.anchors {
        let d = rp as i64 - qp as i64;
        if d <= mid {
            if a_left.map_or(true, |(q0, _)| qp > q0) {
                a_left = Some((qp, rp));
            }
        } else if a_right.map_or(true, |(q0, _)| qp < q0) {
            a_right = Some((qp, rp));
        }
    }
    let (alq, _alr) = a_left?;
    let (arq, _arr) = a_right?;
    // Clean layout: the left anchor must end before the right anchor begins.
    if (alq as usize) + k > arq as usize {
        return None;
    }
    // Only intervene when a flank is short enough to be threading-prone. When both
    // flanks are long the free fitting already places the deletion correctly and
    // more cleanly, so decline and let the standard path handle it.
    let left_flank = arq as usize;
    let right_flank = qlen.saturating_sub(alq as usize + k);
    if left_flank.min(right_flank) >= 40 {
        return None;
    }
    // Split just past the last left anchor: q[0..q_split] is a clean left flank.
    let q_split = (alq as usize + k).min(qlen - 1);
    if q_split == 0 {
        return None;
    }
    const W: i64 = 10;
    let start_i = start as i64;
    let ds = q_split as i64;
    // Left piece: tight band on diag_lo (k at free start = diag_lo − start).
    let kl = cl.diag_lo - start_i;
    let a1 = wfa.align_fitting(
        &q[..q_split],
        region,
        pen,
        Some(cap),
        Some(((kl - W) as i32, (kl + W) as i32)),
    )?;
    // Right piece: band spans diag_lo…diag_hi shifted by the split (k at free
    // start = diag + q_split − start), so the junction tail may sit on diag_lo
    // and then transition across the deletion to diag_hi.
    let kr_lo = (cl.diag_lo + ds - start_i - W) as i32;
    let kr_hi = (cl.diag_hi + ds - start_i + W) as i32;
    let a2 = wfa.align_fitting(&q[q_split..], region, pen, Some(cap), Some((kr_lo, kr_hi)))?;
    let del = a2.tstart as i64 - a1.tend as i64;
    if del <= 0 {
        return None;
    }
    let mut cigar = a1.cigar.clone();
    crate::cigar::push_op(&mut cigar, b'D', del as u32);
    for c in &a2.cigar {
        crate::cigar::push_op(&mut cigar, c.op, c.len);
    }
    Some(wfa::Alignment {
        cost: a1.cost + a2.cost + pen.gap_open + pen.gap_extend * del as i32,
        tstart: a1.tstart,
        tend: a2.tend,
        cigar,
    })
}

/// Align the read against one candidate locus: extract the region, refine to a
/// base-resolution diagonal band, run the (reusable) banded wavefront, soft-clip
/// the ends and apply the mappability filter. Returns a hit or `None`.
#[allow(clippy::too_many_arguments)]
fn align_candidate(
    index: &WaveIndex,
    read: &[u8],
    rc: &[u8],
    ap: &AlignParams,
    strand_rc: bool,
    cl: &Cluster,
    cap: i32,
    slack: i32,
    wfa: &mut wfa::Wfa,
) -> Option<AlnHit> {
    let q: &[u8] = if strand_rc { rc } else { read };
    let qlen = q.len();
    let clen = index.contigs[cl.contig].len;
    // Minimizer diagonals are base-resolution, so the region need only cover the
    // alignment plus the indel slack (no window-granularity uncertainty).
    let margin = (slack as i64 + 16).max(qlen as i64 / 8);
    let start = (cl.diag_lo - margin).max(0) as usize;
    let mut end = (cl.diag_hi + qlen as i64 + margin).max(0) as usize;
    end = end.min(clen);
    if end <= start {
        return None;
    }
    let mut region_buf: Vec<u8> = Vec::new();
    index.contig_region(cl.contig, start, end, &mut region_buf);
    let region = &region_buf[..];
    if region.is_empty() {
        return None;
    }
    // Band follows from the anchor diagonals (k at the free start = ref position
    // of query[0] minus region start), widened by the indel slack.
    let start_i = start as i64;
    let k_lo = (cl.diag_lo - start_i - slack as i64).max(-(qlen as i64)) as i32;
    let k_hi = (cl.diag_hi - start_i + slack as i64) as i32;
    let band = Some((k_lo, k_hi));
    // For a clear deletion structure (anchors bracket a diagonal jump ≥ 18 bp),
    // use the two-piece chain aligner, which pins the left flank and imposes the
    // deletion from the anchors instead of letting a free fitting thread it.
    let del_span = cl.diag_hi - cl.diag_lo;
    let k = index.params.minimizer.k as usize;
    let aln = if del_span >= 18 {
        chain_align_deletion(q, region, cl, start, k, &ap.pen, cap, wfa)
            .or_else(|| wfa.align_fitting(q, region, &ap.pen, Some(cap), band))
            .or_else(|| wfa.align_fitting(q, region, &ap.pen, Some(cap), None))?
    } else {
        // Adaptive band. Try a tight band first: a clean or near-diagonal read
        // (indel ≤ ADAPT_TIGHT) resolves here over far fewer live diagonals. Only
        // if the alignment's traceback path presses the tight edge (a larger
        // indel) or nothing aligns do we fall back to the full slack band, and
        // then to the unbanded search — i.e. every edge-pressing/missing read gets
        // exactly the non-adaptive result; only strictly interior alignments take
        // the fast path.
        let tight = ADAPT_TIGHT.min(slack);
        let tb_lo = (cl.diag_lo - start_i - tight as i64).max(-(qlen as i64)) as i32;
        let tb_hi = (cl.diag_hi - start_i + tight as i64) as i32;
        let mut aln_opt = wfa.align_fitting(q, region, &ap.pen, Some(cap), Some((tb_lo, tb_hi)));
        // Accept the tight result only when it is a genuinely clean, strictly
        // interior alignment: no indel op, low cost, and not pressing the edge.
        // A large indel that the tight band cannot represent shows up either as an
        // edge-pressing path or as a *threaded* substitution run (no indel op but
        // high cost) that stays on-diagonal — the cost gate catches the latter,
        // which edge detection alone would miss. Anything failing these gates
        // falls back to the full slack band, so indel reads always get the
        // non-adaptive placement; only clean reads take the fast path.
        let accept = match &aln_opt {
            Some(a) => {
                !wfa.last_touched_edge
                    && a.cost <= ADAPT_ACCEPT_SUBS * ap.pen.mismatch
                    && !a.cigar.iter().any(|c| c.op == b'I' || c.op == b'D')
            }
            None => false,
        };
        if !accept {
            aln_opt = wfa.align_fitting(q, region, &ap.pen, Some(cap), band);
        }
        if aln_opt.is_none() {
            // Defensive fallback for an unusually large indel that drifts out of band.
            aln_opt = wfa.align_fitting(q, region, &ap.pen, Some(cap), None);
        }
        aln_opt?
    };

    // Soft-clip poorly-aligned ends, then judge the surviving core.
    let (cigar, lead_ref) = clip_back(&aln.cigar, ap.match_reward, &ap.pen, Some((cl.qa_lo, cl.qa_hi)));
    let matched = matched_bases(&cigar);
    if matched < MIN_ALIGN.min(qlen as u32) {
        return None;
    }
    // Judge the surviving core. Substitutions are rate-limited by `max_div`,
    // while indels are a separate, length-bounded allowance: a single 25 bp gap
    // is one structural event and should not be scored as 25 substitutions (the
    // bug that made the strict short-read preset reject any read with a real
    // indel). The reported NM below is still the full edit distance.
    let mut subs = 0u32;
    let mut indel = 0u32;
    let mut aligned = 0u32; // =/X columns
    for c in &cigar {
        match c.op {
            b'=' => aligned += c.len,
            b'X' => {
                aligned += c.len;
                subs += c.len;
            }
            b'I' | b'D' => indel += c.len,
            _ => {}
        }
    }
    if subs as f32 > ap.max_div * aligned as f32 + 1.0 {
        return None;
    }
    // Bound total indel by the alignment *span* (matched + indel columns), not the
    // query length: a deletion shortens the query, so a 40 bp deletion in a 110 bp
    // read is 40/150 of the span, not 40/110 — measuring against the query would
    // spuriously reject legitimate large deletions while still mapping the
    // (longer-query) insertion of the same size.
    let span = aligned + indel;
    if indel as f32 > INDEL_FRAC * span as f32 + 2.0 {
        return None;
    }
    let nm = edit_distance(&cigar);
    debug_assert_eq!(query_len(&cigar), qlen);
    let score = aln_score(&cigar, ap.match_reward, &ap.pen);
    Some(AlnHit {
        contig: cl.contig,
        pos: start + aln.tstart + lead_ref,
        strand_rc,
        mapq: 0,
        cigar,
        nm,
        score,
        cost: aln.cost,
        secondary: false,
    })
}

/// Align one read against a prebuilt [`WaveIndex`].
///
/// `read` is expected to be upper-case ACGT/N (the reference is upper-cased at
/// index build, and the wavefront compares raw bytes). The CLI normalises input
/// before calling this; direct library callers should do the same.
pub fn align_read(index: &WaveIndex, read: &[u8], ap: &AlignParams) -> ReadAlignment {
    if read.is_empty() {
        return ReadAlignment::default();
    }
    let rc = revcomp(read);
    let qn = read.len() as i32;

    // Two cost ceilings: a tight one for the fast common path, and a higher one
    // used only for soft-clip recovery (pass 2). Both include a gap budget so a
    // single moderate indel (a structural event, not many substitutions) does
    // not blow the substitution-rate ceiling.
    let subst_budget = (qn as f32 * ap.pen.mismatch as f32 * ap.max_div).ceil() as i32;
    let max_indel = (INDEL_FRAC * qn as f32).round() as i32;
    let gap_budget = ap.pen.gap_open + max_indel * ap.pen.gap_extend;
    let tight_cap = (subst_budget + gap_budget).max(ap.pen.gap_open + ap.pen.gap_extend);
    let clip_cap = ((qn as f32 * ap.pen.mismatch as f32 * CLIP_DIV).ceil() as i32 + gap_budget)
        .max(tight_cap);
    // Diagonal band half-width. The minimizer anchors already bracket an anchored
    // indel, so the band only needs to cover the largest *unanchored* indel
    // excursion (~40 bp) plus wobble; 48 was empirically the tightest width with
    // no accuracy loss (88 was ~1.8× wider than necessary and pure overhead).
    let slack = (clip_cap / ap.pen.gap_extend).clamp(8, 40) + 8;

    // Gather candidates from both strands in one minimizer pass, ranked by
    // support, so the true locus is tried first and a clean read resolves in a
    // single wavefront call.
    let mut cands = collect_candidates(index, read, ap);
    cands.truncate(2 * ap.top_k);
    if cands.is_empty() {
        return ReadAlignment { mapped: false, primary: None, secondaries: Vec::new() };
    }
    let top_best = cands[0].1.best;

    let mut hits: Vec<AlnHit> = Vec::new();

    WFA.with(|cell| {
        let mut wfa = cell.borrow_mut();

        // Pass 1 — tight cap. Clean reads resolve here in ~1 wavefront call
        // (best-first ordering + early-exit on a perfect, unambiguous hit).
        for (ci, (strand_rc, cl)) in cands.iter().enumerate() {
            if !hits.is_empty() && (cl.best as u128) * 100 < (top_best as u128) * 80 {
                break;
            }
            if let Some(h) = align_candidate(index, read, &rc, ap, *strand_rc, cl, tight_cap, slack, &mut wfa) {
                let cost0 = h.cost == 0;
                hits.push(h);
                if cost0 {
                    let next_best = cands.get(ci + 1).map(|c| c.1.best).unwrap_or(0);
                    if next_best < top_best {
                        break;
                    }
                }
            }
        }

        // Pass 2 — soft-clip recovery. Only when nothing aligned end-to-end under
        // the tight cap (chimeras, adapter/junk tails, locally-divergent reads).
        // Runs the high cap on just the strongest few anchors, so the common case
        // never pays for it. clip_back then trims the unalignable portion to `S`.
        if hits.is_empty() && clip_cap > tight_cap {
            for (strand_rc, cl) in cands.iter().take(2) {
                if let Some(h) = align_candidate(index, read, &rc, ap, *strand_rc, cl, clip_cap, slack, &mut wfa) {
                    hits.push(h);
                }
            }
        }
    });

    if hits.is_empty() {
        return ReadAlignment { mapped: false, primary: None, secondaries: Vec::new() };
    }

    // Deduplicate near-identical placements (same contig/strand, overlapping pos).
    hits.sort_unstable_by(|a, b| b.score.cmp(&a.score).then(a.cost.cmp(&b.cost)));
    let mut kept: Vec<AlnHit> = Vec::new();
    for h in hits {
        let dup = kept.iter().any(|k| {
            k.contig == h.contig
                && k.strand_rc == h.strand_rc
                && (k.pos as i64 - h.pos as i64).abs() < ref_len(&k.cigar) as i64
        });
        if !dup {
            kept.push(h);
        }
    }

    let best_score = kept[0].score;
    let second_score = kept.get(1).map(|h| h.score);
    let mapq = mapq_from(best_score, second_score);

    let mut primary = kept.remove(0);
    primary.mapq = mapq;
    primary.secondary = false;

    let mut secondaries = Vec::new();
    if ap.report_secondary {
        for mut s in kept {
            s.secondary = true;
            s.mapq = 0;
            secondaries.push(s);
        }
    }

    ReadAlignment { mapped: true, primary: Some(primary), secondaries }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::IndexParams;

    fn synth(len: usize, seed: u64) -> Vec<u8> {
        let mut z = seed;
        (0..len)
            .map(|_| {
                z = z.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(z >> 33) as usize & 3]
            })
            .collect()
    }

    #[test]
    fn maps_exact_substring() {
        let genome = synth(5000, 7);
        let idx = WaveIndex::build(vec![("chr1".into(), genome.clone())], IndexParams::default());
        // a clean 150 bp read drawn from position 2000
        let read = &genome[2000..2150];
        let res = align_read(&idx, read, &AlignParams::default());
        let p = res.primary.expect("should map");
        assert_eq!(p.contig, 0);
        assert!(!p.strand_rc);
        assert_eq!(p.pos, 2000, "mapped pos");
        assert_eq!(p.nm, 0, "perfect read has NM=0");
        assert!(p.mapq >= 50);
    }

    #[test]
    fn maps_reverse_strand() {
        let genome = synth(4000, 11);
        let idx = WaveIndex::build(vec![("c".into(), genome.clone())], IndexParams::default());
        let fwd = &genome[1500..1650];
        let read = revcomp(fwd); // sequencing the other strand
        let res = align_read(&idx, &read, &AlignParams::default());
        let p = res.primary.expect("should map");
        assert!(p.strand_rc, "should be reverse strand");
        assert_eq!(p.pos, 1500);
        assert_eq!(p.nm, 0);
    }

    #[test]
    fn maps_with_substitutions_and_indel() {
        let genome = synth(6000, 3);
        let idx = WaveIndex::build(vec![("g".into(), genome.clone())], IndexParams::default());
        let mut read = genome[3000..3200].to_vec();
        // introduce 3 substitutions and one 2bp deletion in the read
        read[20] = if read[20] == b'A' { b'C' } else { b'A' };
        read[80] = if read[80] == b'G' { b'T' } else { b'G' };
        read[150] = if read[150] == b'C' { b'A' } else { b'C' };
        read.drain(100..102); // delete 2 bp (read now 198 bp)
        let res = align_read(&idx, &read, &AlignParams::default());
        let p = res.primary.expect("should map");
        assert_eq!(p.contig, 0);
        // start should be at 3000 (allowing the aligner to find the true origin)
        assert_eq!(p.pos, 3000);
        assert!(p.nm >= 4 && p.nm <= 8, "nm={} unexpected", p.nm);
        assert_eq!(query_len(&p.cigar), read.len());
    }

    #[test]
    fn unmappable_read_is_unmapped() {
        let genome = synth(3000, 5);
        let idx = WaveIndex::build(vec![("g".into(), genome)], IndexParams::default());
        let junk = synth(150, 999_999); // unrelated sequence
        let res = align_read(&idx, &junk, &AlignParams::default());
        // Either unmapped, or mapped with very low MAPQ; must not crash and must
        // not claim a confident NM=0 placement.
        if let Some(p) = res.primary {
            assert!(p.nm > 0 || p.mapq < 10);
        }
    }

    /// Regression: under a wide band with many ANN hits, spurious diagonal
    /// chains accumulate higher `support` than a true single-anchor locus and
    /// used to push it past the `top_k` cutoff, leaving exact reads near the
    /// contig start unmapped. Clusters are now ranked by their strongest single
    /// anchor first, so the true locus survives.
    /// Exact reads anchored at the very first contig positions are a worst case
    /// for any seeder (few flanking minimizers). They must still map to their
    /// origin with NM=0.
    #[test]
    fn exact_read_at_start_maps() {
        let genome = synth(100_000, 42);
        let idx = WaveIndex::build(vec![("ref1".into(), genome.clone())], IndexParams::default());
        let ap = AlignParams { top_k: 8, max_div: 0.25, ..AlignParams::default() };
        for &start in &[0usize, 1, 2, 3, 10] {
            let read = &genome[start..start + 150];
            let res = align_read(&idx, read, &ap);
            let p = res
                .primary
                .unwrap_or_else(|| panic!("exact read at pos {start} must map"));
            assert_eq!(p.contig, 0);
            assert!(!p.strand_rc);
            assert_eq!(p.pos, start, "exact read should map to its origin");
            assert_eq!(p.nm, 0, "perfect read has NM=0");
        }
    }

    /// Regression: a single moderate indel (here 25 bp) must not be scored as
    /// 25 substitutions and rejected by the substitution-rate gate. Both a
    /// deletion and an insertion read must map to their origin under the strict
    /// (short-read) divergence setting.
    #[test]
    fn moderate_indel_maps_under_strict_div() {
        let genome = synth(100_000, 7);
        let idx = WaveIndex::build(vec![("ref1".into(), genome.clone())], IndexParams::default());
        // strict substitution ceiling like the short preset
        let ap = AlignParams { top_k: 5, max_div: 0.10, ..AlignParams::default() };
        let p = 40_000usize;
        // 25 bp deletion at the read centre
        let mut del = Vec::new();
        del.extend_from_slice(&genome[p..p + 75]);
        del.extend_from_slice(&genome[p + 100..p + 175]);
        let r = align_read(&idx, &del, &ap).primary.expect("deletion read must map");
        assert_eq!(r.contig, 0);
        assert_eq!(r.pos, p, "deletion read maps to origin");
        assert!(r.cigar.iter().any(|c| c.op == b'D' && c.len == 25), "has the 25 bp deletion");
        // 25 bp insertion at the read centre
        let ins_seg = synth(25, 999);
        let mut ins = Vec::new();
        ins.extend_from_slice(&genome[p..p + 63]);
        ins.extend_from_slice(&ins_seg);
        ins.extend_from_slice(&genome[p + 63..p + 125]);
        let r = align_read(&idx, &ins, &ap).primary.expect("insertion read must map");
        assert_eq!(r.pos, p, "insertion read maps to origin");
        assert!(r.cigar.iter().any(|c| c.op == b'I' && c.len == 25), "has the 25 bp insertion");
    }

    /// Regression for the seed-chain-align fix: a 30 bp deletion behind a *short*
    /// (30 bp) leading flank. A single free-start fitting alignment threads the
    /// short flank as insertions into the deleted region and shifts POS downstream
    /// (the documented failure); the two-piece chain aligner pins the flank to its
    /// diagonal and imposes the deletion, so POS stays at the true origin.
    #[test]
    fn end_proximal_deletion_keeps_flank() {
        let genome = synth(100_000, 13);
        let idx = WaveIndex::build(vec![("ref1".into(), genome.clone())], IndexParams::default());
        let ap = AlignParams { top_k: 5, max_div: 0.10, ..AlignParams::default() };
        let p = 50_000usize;
        // 30 bp leading flank, 30 bp deletion, 90 bp trailing flank.
        let mut r = Vec::new();
        r.extend_from_slice(&genome[p..p + 30]);
        r.extend_from_slice(&genome[p + 60..p + 150]);
        let hit = align_read(&idx, &r, &ap).primary.expect("must map");
        assert_eq!(hit.pos, p, "short leading flank kept → POS at origin, not shifted past the gap");
        assert!(hit.cigar.first().map_or(false, |c| c.op == b'='), "starts on a match, not a clip");
        assert!(hit.cigar.iter().any(|c| c.op == b'D' && c.len == 30), "imposes the 30 bp deletion");
    }

    /// A deletion behind a leading flank too short to carry a minimizer (≲20 bp)
    /// has no left anchor, so the chain aligner cannot fire and the read may still
    /// mis-place — the residual documented limitation. This test only pins that it
    /// still *maps* (no crash / total loss), not that POS is exact.
    #[test]
    fn very_short_flank_deletion_still_maps() {
        let genome = synth(100_000, 13);
        let idx = WaveIndex::build(vec![("ref1".into(), genome.clone())], IndexParams::default());
        let ap = AlignParams { top_k: 5, max_div: 0.10, ..AlignParams::default() };
        let p = 50_000usize;
        let mut r = Vec::new();
        r.extend_from_slice(&genome[p..p + 18]);
        r.extend_from_slice(&genome[p + 48..p + 180]);
        assert!(align_read(&idx, &r, &ap).primary.is_some(), "short-flank read still maps somewhere");
    }

    /// A chimeric read (two halves from distant loci) must soft-clip one half
    /// cleanly rather than absorb it as an insertion run — the property the
    /// identity-driven, insertion-paid extension protects.
    #[test]
    fn chimera_is_soft_clipped() {
        let genome = synth(100_000, 21);
        let idx = WaveIndex::build(vec![("ref1".into(), genome.clone())], IndexParams::default());
        let ap = AlignParams { top_k: 8, max_div: 0.25, ..AlignParams::default() };
        let mut r = Vec::new();
        r.extend_from_slice(&genome[20_000..20_075]);
        r.extend_from_slice(&genome[60_000..60_075]);
        let hit = align_read(&idx, &r, &ap).primary.expect("chimera maps one half");
        let clip: u32 = hit.cigar.iter().filter(|c| c.op == b'S').map(|c| c.len).sum();
        let ins: u32 = hit.cigar.iter().filter(|c| c.op == b'I').map(|c| c.len).sum();
        assert!(clip >= 60, "the foreign half is soft-clipped (got {clip}S)");
        assert!(ins <= 5, "foreign half not absorbed as insertions (got {ins}I)");
    }
}
