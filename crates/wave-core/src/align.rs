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
use crate::seed::select_seeds;
use crate::seq::revcomp;
use crate::wfa::{self, aln_score, edit_distance, Penalties};
use crate::index::window_starts;
use std::collections::HashMap;

/// Alignment-time parameters.
#[derive(Clone, Copy, Debug)]
pub struct AlignParams {
    /// Penalties (mismatch / gap-open / gap-extend) as positive costs.
    pub pen: Penalties,
    /// Match reward used for the positive SAM-style alignment score / MAPQ.
    pub match_reward: i32,
    /// Candidate loci taken into wavefront alignment (the "top-5").
    pub top_k: usize,
    /// Max ANN hits gathered per read tile.
    pub max_hits: usize,
    /// Diagonal clustering bandwidth (bp) for chaining tile anchors.
    pub band: usize,
    /// Minimum informative seeds in a tile before it is queried.
    pub min_tile_seeds: usize,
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
            max_hits: 8,
            band: 256,
            min_tile_seeds: 1,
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
    inv_dist: u64,
}

/// Convert leading/trailing insertion runs into soft clips (`S`): read bases that
/// hang past the aligned core consume query but not reference, exactly like `I`,
/// but are reported as clipped rather than as a penalised gap.
fn softclip_ends(cig: &[CigarOp]) -> Vec<CigarOp> {
    if cig.is_empty() {
        return Vec::new();
    }
    let mut v = cig.to_vec();
    if let Some(first) = v.first().copied() {
        if first.op == b'I' {
            v[0] = CigarOp::new(b'S', first.len);
        }
    }
    if let Some(last) = v.last().copied() {
        if last.op == b'I' {
            let n = v.len() - 1;
            v[n] = CigarOp::new(b'S', last.len);
        }
    }
    v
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
fn candidate_clusters(index: &WaveIndex, read: &[u8], ap: &AlignParams) -> Vec<Cluster> {
    let w = index.params.window;
    let step = index.params.step;
    let dim = index.params.ann.dim;

    // anchors per contig: (diagonal, inverse-distance weight)
    let mut per_contig: HashMap<usize, Vec<(i64, u64)>> = HashMap::new();
    let mut acc = Vec::new();
    let mut hv = crate::hdc::HyperVec::zeros(dim);

    for ts in window_starts(read.len(), w, step) {
        let te = (ts + w).min(read.len());
        let seeds = select_seeds(&read[ts..te], &index.params.seed);
        if seeds.len() < ap.min_tile_seeds {
            continue;
        }
        let codes: Vec<u64> = seeds.iter().map(|s| s.canon).collect();
        index.embedder.embed_into(&codes, &mut acc, &mut hv);
        for (wid, dist) in index.ann.query(&hv, ap.max_hits) {
            let (c, ws) = index.window_locus(wid as usize);
            let diag = ws as i64 - ts as i64; // ref - read
            let inv = (dim as u64).saturating_sub(dist as u64) + 1;
            per_contig.entry(c).or_default().push((diag, inv));
        }
    }

    // Cluster anchors by diagonal within `band`.
    let band = ap.band as i64;
    let mut clusters = Vec::new();
    for (contig, mut v) in per_contig {
        v.sort_unstable_by_key(|&(d, _)| d);
        let mut i = 0;
        while i < v.len() {
            let mut j = i + 1;
            let lo = v[i].0;
            let mut hi = v[i].0;
            let mut inv = v[i].1;
            let mut support = 1u32;
            while j < v.len() && v[j].0 - v[j - 1].0 <= band {
                hi = v[j].0;
                inv += v[j].1;
                support += 1;
                j += 1;
            }
            clusters.push(Cluster { contig, diag_lo: lo, diag_hi: hi, support, inv_dist: inv });
            i = j;
        }
    }

    clusters.sort_unstable_by(|a, b| {
        b.support.cmp(&a.support).then(b.inv_dist.cmp(&a.inv_dist))
    });
    clusters
}

/// Align one read against the index, returning the best placement (and optional
/// secondaries). `read` is the original (forward) read sequence.
pub fn align_read(index: &WaveIndex, read: &[u8], ap: &AlignParams) -> ReadAlignment {
    if read.is_empty() {
        return ReadAlignment::default();
    }
    let rc = revcomp(read);
    let cap = ((read.len() as f32) * (ap.pen.mismatch as f32) * ap.max_div).ceil() as i32;
    let cap = cap.max(ap.pen.gap_open + ap.pen.gap_extend); // allow at least one gap

    // Collect candidate alignments from both strands.
    let mut hits: Vec<AlnHit> = Vec::new();

    for (strand_rc, q) in [(false, read), (true, rc.as_slice())] {
        let mut clusters = candidate_clusters(index, q, ap);
        clusters.truncate(ap.top_k);
        for cl in &clusters {
            let clen = index.contigs[cl.contig].len;
            let margin = ap.band.max(q.len() / 8 + 16) as i64;
            let start = (cl.diag_lo - margin).max(0) as usize;
            let mut end = (cl.diag_hi + q.len() as i64 + margin).max(0) as usize;
            end = end.min(clen);
            if end <= start {
                continue;
            }
            let region = &index.contig_seq(cl.contig)[start..end];
            if region.is_empty() {
                continue;
            }
            let aln = match wfa::align_fitting(q, region, &ap.pen, Some(cap)) {
                Some(a) => a,
                None => continue,
            };
            let cigar = softclip_ends(&aln.cigar);
            if matched_bases(&cigar) == 0 {
                continue;
            }
            debug_assert_eq!(query_len(&cigar), q.len());
            let pos = start + aln.tstart;
            let nm = edit_distance(&aln.cigar); // X+I+D over the aligned core
            let score = aln_score(&cigar, ap.match_reward, &ap.pen);
            hits.push(AlnHit {
                contig: cl.contig,
                pos,
                strand_rc,
                mapq: 0,
                cigar,
                nm,
                score,
                cost: aln.cost,
                secondary: false,
            });
        }
    }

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
}
