//! Wave v2 read mapper.
//!
//! ```text
//! read ─▶ (w,k) minimizers ─▶ index lookup (repeat-masked) ─▶ anchors
//!      ─▶ colinear DP chaining ─▶ chains ─▶ primary / supplementary / secondary
//!      ─▶ anchor-guided base alignment of primary-set chains only:
//!           ungapped-or-banded global fill between anchors,
//!           z-drop extension at the ends, z-drop splits in the middle
//!      ─▶ records with MAPQ, NM, AS, SA
//! ```
//!
//! The decisive property for speed on real data is that **no base-level
//! alignment happens before chaining**: a read with no true locus (most reads
//! against a partial reference) produces only short, low-scoring chains from
//! scattered repeat hits and is rejected after a few microseconds of integer DP,
//! and secondary loci are never aligned unless asked for.

use crate::cigar::{push_op, CigarOp};
use crate::dp::{cigar_score, Aligner, GapFill, Scoring};
use crate::mmidx::{sketch_into, Mini, MmIndex, SketchBuf, NT4};
use crate::splice::{self, JuncDb, Motif, SpliceParams, SpliceScratch};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// Stage timers (ns), collected only when `WAVE_PROF` is set.
pub static PROF: [AtomicU64; 8] = [
    AtomicU64::new(0),
    AtomicU64::new(0),
    AtomicU64::new(0),
    AtomicU64::new(0),
    AtomicU64::new(0),
    AtomicU64::new(0),
    AtomicU64::new(0),
    AtomicU64::new(0),
];
pub static NANCH: AtomicU64 = AtomicU64::new(0);
pub static NITER: AtomicU64 = AtomicU64::new(0);
/// WFA gap-fill counters (gaps aligned, gaps declined to the DP, work units),
/// collected only when `WAVE_PROF` is set.
pub static WFAC: [AtomicU64; 3] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];
pub static GAPH: [AtomicU64; 5] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];
pub static GAPN: [AtomicU64; 5] = [AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0), AtomicU64::new(0)];
pub const PROF_NAMES: [&str; 8] = ["sketch", "anchor sort", "chain", "align ends", "align gaps", "lookup+emit", "#ext-cells", "#gap-cells"];
fn debug_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("WAVE_DEBUG").is_some())
}
fn prof_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("WAVE_PROF").is_some())
}
#[inline]
fn tick(on: bool) -> Option<std::time::Instant> {
    if on { Some(std::time::Instant::now()) } else { None }
}
#[inline]
fn tock(t: Option<std::time::Instant>, slot: usize) {
    if let Some(t) = t {
        PROF[slot].fetch_add(t.elapsed().as_nanos() as u64, Relaxed);
    }
}

/// Per-read anchor budget (anchors per query minimizer) before the read's own
/// occurrence cap is lowered (`WAVE_APM` overrides, for tuning).
fn anchors_per_min() -> u64 {
    static V: std::sync::OnceLock<u64> = std::sync::OnceLock::new();
    *V.get_or_init(|| std::env::var("WAVE_APM").ok().and_then(|v| v.parse().ok()).unwrap_or(8))
}

/// Mapping options (see [`MapOpts::preset`]).
#[derive(Clone, Copy, Debug)]
pub struct MapOpts {
    pub sc: Scoring,
    /// Top fraction of distinct minimizers treated as repetitive (`-f`).
    pub occ_frac: f64,
    /// Clamp for the repetitive-occurrence threshold.
    pub occ_lo: u32,
    pub occ_hi: u32,
    /// Max ref/query distance between chained anchors.
    pub max_gap: i32,
    /// Max diagonal drift between chained anchors.
    pub bw: i32,
    pub max_iter: usize,
    pub max_skip: usize,
    pub min_cnt: usize,
    pub min_chain_score: i32,
    /// Query-overlap fraction that makes a chain secondary to a better one.
    pub mask_level: f32,
    /// Secondary chains scoring below this fraction of their parent are not reported.
    pub pri_ratio: f32,
    /// Secondary alignments to report (0 = none).
    pub best_n: usize,
    /// Max supplementary alignments per read.
    pub max_supp: usize,
    /// Overlapping chains scoring ≥ this fraction of a primary-set chain are
    /// base-aligned as competitors (best alignment wins; MAPQ from the gap).
    pub comp_ratio: f32,
    /// Max competitors aligned per primary-set chain.
    pub max_comp: usize,
    /// Query sketch window as a percentage of the index w (100 = same). A
    /// (c·w)-window minimizer is
    /// also a w-window minimizer, so accurate long reads can be sketched sparser
    /// against the same index: fewer anchors, same exact seeds.
    pub query_w_pct: usize,
    /// Differential sites not counted as MAPQ evidence (systematic-error
    /// allowance: ½ for long reads with homopolymer errors, so one differential
    /// site never makes a confident placement and two can; 0 for Illumina).
    pub site_allow: f32,
    pub zdrop: i32,
    pub ext_band: i32,
    pub gap_band: i32,
    pub end_bonus: i32,
    /// Minimum alignment score to report an alignment.
    pub min_dp_score: i32,
    /// Short-read mode (MAPQ from alignment scores; ends extended end-to-end).
    pub sr: bool,
    /// Kernel for between-anchor gaps (banded DP, or WFA with DP fallback).
    pub gap_fill: GapFill,
    /// Splice-aware mode (RNA-seq / cDNA): intron-aware chaining, motif-aware
    /// junction placement, `N` CIGAR operations (see [`crate::splice`]).
    pub splice: bool,
    /// Splice-mode parameters (used only when `splice`).
    pub sp: SpliceParams,
}

impl MapOpts {
    /// Built-in presets (with the query-window multiplier optionally overridden by
    /// `WAVE_QWP`, percent of the index window, for tuning).
    pub fn preset_tuned(name: &str) -> Option<Self> {
        let mut o = Self::preset(name)?;
        if let Some(v) = std::env::var("WAVE_QWP").ok().and_then(|v| v.parse().ok()) {
            o.query_w_pct = v;
        }
        Some(o)
    }
    /// Splice-aware variant of a preset (`--splice`): reference skips of
    /// `min_intron`‥`max_intron` bases chain as introns and are placed on splice
    /// motifs. Long reads sketch the query at the index's own density (exons can
    /// be short).
    pub fn spliced(self) -> Self {
        let mut o = self;
        o.splice = true;
        if !o.sr {
            o.query_w_pct = 100;
        }
        o
    }

    /// Built-in presets: `ont` (raw nanopore), `ont-hq`/`pol` (Q20+/polished
    /// nanopore), `hifi` (PacBio HiFi/CCS), `sr` (Illumina); `splice:sr`,
    /// `splice` (= `splice:ont`) and `splice:hq` are their [`MapOpts::spliced`]
    /// forms.
    pub fn preset(name: &str) -> Option<Self> {
        match name {
            "splice:sr" | "rna-sr" => return Self::preset("sr").map(Self::spliced),
            "splice" | "splice:ont" | "cdna" => return Self::preset("ont").map(Self::spliced),
            "splice:hq" | "splice:hifi" | "isoseq" => return Self::preset("ont-hq").map(Self::spliced),
            _ => {}
        }
        let lr = MapOpts {
            sc: Scoring { a: 2, b: 4, o: 4, e: 2, o2: 24, e2: 1, n: 1 },
            occ_frac: 2e-4,
            occ_lo: 10,
            occ_hi: 1000,
            max_gap: 5000,
            bw: 500,
            max_iter: 1000,
            max_skip: 25,
            min_cnt: 3,
            min_chain_score: 40,
            mask_level: 0.5,
            pri_ratio: 0.8,
            best_n: 0,
            max_supp: 8,
            comp_ratio: 0.8,
            max_comp: 3,
            query_w_pct: 130,
            site_allow: 0.5,
            zdrop: 400,
            ext_band: 200,
            gap_band: 100,
            end_bonus: 0,
            min_dp_score: 40,
            sr: false,
            gap_fill: GapFill::Dp,
            splice: false,
            sp: SpliceParams::long_reads(),
        };
        Some(match name {
            "ont" | "map-ont" | "lr" | "long" => lr,
            "ont-hq" | "pol" | "ont-pol" | "lr:hq" => MapOpts {
                sc: Scoring { a: 1, b: 4, o: 6, e: 2, o2: 26, e2: 1, n: 1 },
                zdrop: 200,
                query_w_pct: 200,
                ..lr
            },
            "hifi" | "map-hifi" | "ccs" => MapOpts {
                sc: Scoring { a: 1, b: 4, o: 6, e: 2, o2: 26, e2: 1, n: 1 },
                zdrop: 200,
                query_w_pct: 200,
                ..lr
            },
            "sr" | "short" | "illumina" => MapOpts {
                sc: Scoring { a: 2, b: 8, o: 12, e: 2, o2: 32, e2: 1, n: 1 },
                occ_frac: 2e-4,
                occ_lo: 100,
                occ_hi: 5000,
                max_gap: 100,
                bw: 100,
                max_iter: 50,
                max_skip: 25,
                min_cnt: 2,
                min_chain_score: 25,
                mask_level: 0.5,
                pri_ratio: 0.5,
                best_n: 0,
                max_supp: 2,
                comp_ratio: 0.6,
                max_comp: 5,
                query_w_pct: 100,
                site_allow: 0.0,
                zdrop: 100,
                ext_band: 100,
                gap_band: 40,
                end_bonus: 10,
                min_dp_score: 40,
                sr: true,
                gap_fill: GapFill::Dp,
                splice: false,
                sp: SpliceParams::short_reads(),
            },
            _ => return None,
        })
    }
}

/// Record type.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Primary,
    Supplementary,
    Secondary,
}

/// One alignment of a read.
#[derive(Clone, Debug)]
pub struct Aln {
    pub contig: usize,
    /// 0-based contig-local reference start.
    pub pos: u64,
    pub rev: bool,
    /// Aligned interval in the *oriented* read (reverse-complemented when `rev`).
    pub qs: usize,
    pub qe: usize,
    /// Core ops (`=`/`X`/`I`/`D`), no clips.
    pub cigar: Vec<CigarOp>,
    pub nm: u32,
    pub score: i32,
    pub mapq: u8,
    pub kind: Kind,
    /// Reference span.
    pub rlen: u64,
    /// Transcript strand from the splice motifs of its introns (`b'+'`, `b'-'`,
    /// or 0: unspliced, non-canonical or not in splice mode); SAM `XS:A`.
    pub strand: u8,
}

/// Mapping result for one read.
#[derive(Clone, Debug, Default)]
pub struct ReadMap {
    pub qlen: usize,
    pub alns: Vec<Aln>,
}

/// Per-thread scratch.
#[derive(Default)]
pub struct Scratch {
    sk: SketchBuf,
    mins: Vec<Mini>,
    hs: Vec<u32>,
    spans: Vec<(u32, u32)>,
    ar: Vec<i64>,
    aq: Vec<i64>,
    hist: Vec<u32>,
    sub: SubScratch,
    anchors: Vec<u64>,
    seg: Vec<u32>,
    f: Vec<i32>,
    p: Vec<i32>,
    t: Vec<i32>,
    used: Vec<bool>,
    order: Vec<u32>,
    q4: Vec<u8>,
    rc4: Vec<u8>,
    tbuf: Vec<u8>,
    rq: Vec<u8>,
    rt: Vec<u8>,
    al: Aligner,
    ops: Vec<CigarOp>,
    // splice mode
    segs: Vec<(usize, usize)>,
    segw: Vec<(u64, u64)>,
    segbufs: Vec<Vec<u8>>,
    /// Junction placement scratch and counters.
    pub sx: SpliceScratch,
    rbuf: Vec<u8>,
    jl: Vec<u8>,
    jr: Vec<u8>,
    jm: Vec<u8>,
}

#[derive(Clone, Debug)]
struct Chain {
    rev: bool,
    contig: usize,
    score: i32,
    cnt: usize,
    /// (q, r) anchors ascending; q in oriented-read coords, r global.
    anchors: Vec<(u32, u32)>,
    /// Forward-read query interval (for overlap tests).
    fqs: u32,
    fqe: u32,
    parent: i32,
    sub: i32,
    n_sub: u32,
}

/// The mapper: an index plus options plus derived thresholds.
pub struct Mapper<'a> {
    pub idx: &'a MmIndex,
    pub opts: MapOpts,
    max_occ: u32,
    gap_pen: Vec<i32>,
}

impl<'a> Mapper<'a> {
    pub fn new(idx: &'a MmIndex, opts: MapOpts) -> Self {
        let max_occ = idx.occ_threshold(opts.occ_frac, opts.occ_lo, opts.occ_hi);
        let k = idx.k as f32;
        let gap_pen = (0..=opts.bw.max(1) as usize)
            .map(|dd| {
                if dd == 0 {
                    0
                } else {
                    (0.01 * k * dd as f32 + 0.5 * ((dd + 1) as f32).log2()) as i32
                }
            })
            .collect();
        Mapper { idx, opts, max_occ, gap_pen }
    }

    /// Repetitive-minimizer occurrence threshold in effect.
    pub fn max_occ(&self) -> u32 {
        self.max_occ
    }

    /// Map one read (ASCII bases).
    pub fn map(&self, seq: &[u8], s: &mut Scratch) -> ReadMap {
        s.al.fill = self.opts.gap_fill;
        s.al.new_read();
        let qlen = seq.len();
        let k = self.idx.k;
        let mut out = ReadMap { qlen, alns: Vec::new() };
        if qlen < k || qlen >= (1 << 31) {
            return out;
        }
        let pon = prof_on();
        let t0 = tick(pon);
        // ---- seeds -> anchors
        let qw = (self.idx.w * self.opts.query_w_pct.max(100) / 100).clamp(self.idx.w, 255);
        sketch_into(seq, k, qw, &mut s.sk, &mut s.mins);
        tock(t0, 0);
        let t0 = tick(pon);
        s.anchors.clear();
        s.hs.clear();
        s.hs.extend(s.mins.iter().map(|m| m.h));
        self.idx.lookup_many(&s.hs, &mut s.spans);
        // Per-read anchor budget: if the read's minimizers would emit more than
        // `ANCHORS_PER_MIN` anchors per minimizer (satellites, dense repeats),
        // lower this read's occurrence cap — dropping the most repetitive
        // minimizers first — until the budget fits. Unique-region reads (≈1–3
        // anchors per minimizer) are unaffected.
        let mut occ_cap = self.max_occ;
        {
            let total: u64 = s.spans.iter().filter(|x| x.1 <= self.max_occ).map(|x| x.1 as u64).sum();
            let budget = anchors_per_min() * s.mins.len() as u64 + 1000;
            if total > budget {
                s.hist.clear();
                s.hist.resize(self.max_occ as usize + 1, 0);
                for x in s.spans.iter() {
                    if x.1 > 0 && x.1 <= self.max_occ {
                        s.hist[x.1 as usize] += 1;
                    }
                }
                let mut acc = 0u64;
                let mut cap = 1u32;
                for (n, &c) in s.hist.iter().enumerate().skip(1) {
                    acc += n as u64 * c as u64;
                    if acc > budget {
                        break;
                    }
                    cap = n as u32;
                }
                occ_cap = cap.max(1);
            }
        }
        let mut rep_len = 0u32;
        let mut rep_end = 0u32;
        for (mi, m) in s.mins.iter().enumerate() {
            let (st, n) = s.spans[mi];
            if n == 0 {
                continue;
            }
            let (st, n) = (st as usize, n as usize);
            if n as u32 > occ_cap {
                let (a, b) = (m.pos, m.pos + k as u32);
                if a >= rep_end {
                    rep_len += b - a;
                } else if b > rep_end {
                    rep_len += b - rep_end;
                }
                rep_end = rep_end.max(b);
                continue;
            }
            for i in st..st + n {
                let h = self.idx.hit(i);
                let (rev, q) = if h.rev == m.rev {
                    (0u64, m.pos as u64)
                } else {
                    (1u64, (qlen - m.pos as usize - k) as u64)
                };
                s.anchors.push((rev << 63) | ((h.gpos as u64) << 31) | q);
            }
        }
        if s.anchors.is_empty() && rep_len > 0 {
            // Every seed of this read was masked as repetitive (a read inside a
            // repeat family, e.g. an Alu-rich lncRNA exon). Rather than leave it
            // unmapped, seed it with its least repetitive minimizers, as many as
            // the per-read anchor budget allows; `rep_len` keeps the whole read
            // counted as repeat, so it maps with MAPQ near 0.
            let budget = anchors_per_min() * s.mins.len() as u64 + 1000;
            s.hist.clear();
            s.hist.extend(s.spans.iter().map(|x| x.1).filter(|&n| n > 0));
            s.hist.sort_unstable();
            let (mut acc, mut cap) = (0u64, 0u32);
            for &n in s.hist.iter() {
                if acc + n as u64 > budget {
                    break;
                }
                acc += n as u64;
                cap = n;
            }
            for (mi, m) in s.mins.iter().enumerate() {
                let (st, n) = s.spans[mi];
                if n == 0 || n > cap {
                    continue;
                }
                for i in st as usize..st as usize + n as usize {
                    let h = self.idx.hit(i);
                    let (rev, q) = if h.rev == m.rev {
                        (0u64, m.pos as u64)
                    } else {
                        (1u64, (qlen - m.pos as usize - k) as u64)
                    };
                    s.anchors.push((rev << 63) | ((h.gpos as u64) << 31) | q);
                }
            }
        }
        tock(t0, 5);
        if s.anchors.is_empty() {
            return out;
        }

        if pon {
            NANCH.fetch_add(s.anchors.len() as u64, Relaxed);
        }
        let t1 = tick(pon);
        s.anchors.sort_unstable();
        tock(t1, 1);
        let t2 = tick(pon);
        let chains = self.chain(qlen, s);
        tock(t2, 2);
        if chains.is_empty() {
            return out;
        }
        // ---- base-level alignment of the primary set
        s.q4.clear();
        s.q4.extend(seq.iter().map(|&b| NT4[b as usize]));
        s.rc4.clear();
        s.rc4.extend(s.q4.iter().rev().map(|&c| if c < 4 { 3 - c } else { 4 }));
        let uniq_ratio = {
            let sum: i64 = chains.iter().filter(|c| c.parent < 0).map(|c| c.score as i64).sum();
            sum as f32 / (sum as f32 + rep_len as f32).max(1.0)
        };
        let mut prim_alns: Vec<Aln> = Vec::new();
        let mut n_prim = 0usize;
        let mut aligned_secs: Vec<Aln> = Vec::new();
        for (ci, c) in chains.iter().enumerate() {
            if c.parent >= 0 {
                continue;
            }
            if n_prim > self.opts.max_supp {
                break;
            }
            n_prim += 1;
            // Close competitors (overlapping chains within comp_ratio of this
            // one) are base-aligned too: the best *alignment* wins the slot and
            // MAPQ comes from the alignment-score gap, which separates paralogs
            // that chaining alone scores as near-ties. Long reads skip this when
            // the chain covers < 30 % of the read (a fragment; aligning paralogs
            // of it is costly). Short reads always do it: in a repeat most
            // minimizers are masked, so every copy chains the same few seeds
            // (tied chain scores over 20–35 bp) and only the alignment tells the
            // exact copy from the 2-mismatch ones.
            let comps: Vec<usize> = chains
                .iter()
                .enumerate()
                .filter(|(_, x)| {
                    x.parent == ci as i32
                        && x.score as f32 >= self.opts.comp_ratio * c.score as f32
                        && (self.opts.sr || (c.fqe - c.fqs) as usize * 10 >= qlen * 3)
                })
                .map(|(i, _)| i)
                .take(self.opts.max_comp)
                .collect();
            let mut cands: Vec<(usize, Vec<Aln>, i32)> = Vec::with_capacity(1 + comps.len());
            let mut spans: Vec<usize> = Vec::with_capacity(1 + comps.len());
            for &xi in std::iter::once(&ci).chain(comps.iter()) {
                let pieces = if self.opts.splice { self.align_chain_splice(&chains[xi], qlen, s) } else { self.align_chain(&chains[xi], qlen, s) };
                // total over z-drop pieces: a split true alignment must not lose
                // to an unsplit paralog just because its best piece is shorter
                let total: i32 = pieces.iter().map(|p| p.score.max(0)).sum();
                spans.push(pieces.iter().map(|p| p.qe - p.qs).sum());
                cands.push((xi, pieces, if total > 0 { total } else { i32::MIN }));
            }
            // winner: best alignment score; ties keep the higher chain (first)
            let mut wi = 0usize;
            for i in 1..cands.len() {
                if cands[i].2 > cands[wi].2 {
                    wi = i;
                }
            }
            let dp1 = cands[wi].2;
            let second = cands.iter().enumerate().filter(|(i, _)| *i != wi).max_by_key(|(_, x)| x.2).map(|(i, _)| i);
            let dp2 = second.map(|i| cands[i].2);
            let span_diff = second.map(|i| spans[wi].abs_diff(spans[i])).unwrap_or(0);
            let wchain = &chains[cands[wi].0];
            if debug_on() {
                eprintln!(
                    "[dbg] prim-set chain#{ci} score {} cnt {} sub {} n_sub {} rev {} pos {} fq [{},{}) | comps {:?} | dp {:?} winner {}",
                    c.score,
                    c.cnt,
                    c.sub,
                    c.n_sub,
                    c.rev,
                    c.anchors[0].1,
                    c.fqs,
                    c.fqe,
                    comps.iter().map(|&x| (chains[x].score, chains[x].rev, chains[x].anchors[0].1)).collect::<Vec<_>>(),
                    cands.iter().map(|x| x.2).collect::<Vec<_>>(),
                    wi
                );
                for (xi, x) in chains.iter().enumerate().filter(|(_, x)| x.parent == ci as i32).take(6) {
                    eprintln!("[dbg]    sub chain#{xi} score {} cnt {} rev {} pos {} fq [{},{})", x.score, x.cnt, x.rev, x.anchors[0].1, x.fqs, x.fqe);
                }
            }
            let mapq = match dp2 {
                Some(d2) if dp1 > 0 => {
                    let best_piece = cands[wi].1.iter().max_by_key(|p| p.score).unwrap();
                    self.dp_mapq(wchain, c, dp1, d2.max(0), span_diff, best_piece, uniq_ratio)
                }
                _ => self.chain_mapq(c, uniq_ratio),
            };
            for (i, (_, pieces, _)) in cands.into_iter().enumerate() {
                for mut a in pieces {
                    if a.score < self.opts.min_dp_score {
                        continue;
                    }
                    if i == wi {
                        a.mapq = mapq;
                        prim_alns.push(a);
                    } else if self.opts.best_n > 0 {
                        a.kind = Kind::Secondary;
                        a.mapq = 0;
                        aligned_secs.push(a);
                    }
                }
            }
        }
        if prim_alns.is_empty() {
            return out;
        }
        // primary = best alignment score; the rest supplementary, unless they
        // largely overlap an already kept alignment on the read
        prim_alns.sort_by(|a, b| b.score.cmp(&a.score));
        let mut kept: Vec<Aln> = Vec::with_capacity(prim_alns.len());
        for a in prim_alns {
            let (fs, fe) = fwd_iv(&a, qlen);
            let dup = kept.iter().any(|b| {
                let (gs, ge) = fwd_iv(b, qlen);
                let ov = fe.min(ge).saturating_sub(fs.max(gs));
                ov as f32 > self.opts.mask_level * (fe - fs).min(ge - gs) as f32
            });
            if !dup {
                kept.push(a);
            }
        }
        kept[0].kind = Kind::Primary;
        for a in kept.iter_mut().skip(1) {
            a.kind = Kind::Supplementary;
        }
        if self.opts.sr && kept.len() > 1 {
            // a short read is not expected to split; keep only clear secondary pieces
            let best = kept[0].score;
            kept.retain(|a| a.kind == Kind::Primary || a.score * 2 >= best);
        }
        // optional secondaries
        if self.opts.best_n > 0 {
            let mut secs: Vec<Aln> = aligned_secs;
            secs.truncate(self.opts.best_n);
            let have = secs.len();
            for c in chains.iter().filter(|c| c.parent >= 0).skip(have) {
                if secs.len() >= self.opts.best_n {
                    break;
                }
                let par = &chains[c.parent as usize];
                if (c.score as f32) < self.opts.pri_ratio * par.score as f32 {
                    continue;
                }
                let pieces = if self.opts.splice { self.align_chain_splice(c, qlen, s) } else { self.align_chain(c, qlen, s) };
                for mut a in pieces {
                    if a.score >= self.opts.min_dp_score {
                        a.kind = Kind::Secondary;
                        a.mapq = 0;
                        secs.push(a);
                    }
                }
            }
            // A read that fits more copies than were aligned as competitors (many
            // isoforms of one gene, say) can have a secondary aligned only here
            // that outscores the primary: the best alignment becomes the primary,
            // at MAPQ 0, and the old primary and its pieces become secondaries.
            let mut bi = None;
            for (i, a) in secs.iter().enumerate() {
                if a.score > bi.map_or(kept[0].score, |j: usize| secs[j].score) {
                    bi = Some(i);
                }
            }
            if let Some(i) = bi {
                let mut np = secs.remove(i);
                np.kind = Kind::Primary;
                np.mapq = 0;
                let mut old = std::mem::replace(&mut kept, vec![np]);
                for a in old.iter_mut() {
                    a.kind = Kind::Secondary;
                    a.mapq = 0;
                }
                secs.splice(0..0, old);
                secs.truncate(self.opts.best_n);
            }
            kept.extend(secs);
        }
        out.alns = kept;
        out
    }

    /// Colinear chaining over sorted anchors (minimap2-style DP with the
    /// dominated-predecessor skip heuristic), backtracking, and parent/secondary
    /// assignment by query overlap.
    fn chain(&self, qlen: usize, s: &mut Scratch) -> Vec<Chain> {
        if self.opts.splice {
            self.chain_impl::<true>(qlen, s)
        } else {
            self.chain_impl::<false>(qlen, s)
        }
    }

    /// Chaining; with `SPLICE`, a predecessor up to `max_intron` further back
    /// on the reference (but not on the read) is an intron, at
    /// `min(linear, log2)` cost (minimap2's cDNA chaining cost).
    fn chain_impl<const SPLICE: bool>(&self, qlen: usize, s: &mut Scratch) -> Vec<Chain> {
        let o = &self.opts;
        let k = self.idx.k as i32;
        let n = s.anchors.len();
        s.f.clear();
        s.f.resize(n, 0);
        s.p.clear();
        s.p.resize(n, -1);
        s.t.clear();
        s.t.resize(n, -1);
        // group start per anchor: same strand + same contig
        s.seg.clear();
        s.seg.resize(n, 0);
        let mut g0 = 0usize;
        let mut cur_rev = u64::MAX;
        let mut contig_end = 0u64;
        for i in 0..n {
            let a = s.anchors[i];
            let rev = a >> 63;
            let r = (a >> 31) & 0xFFFF_FFFF;
            if rev != cur_rev || r >= contig_end {
                g0 = i;
                cur_rev = rev;
                let ci = self.idx.contig_of(r);
                let c = &self.idx.contigs[ci];
                contig_end = c.off + c.len;
            }
            s.seg[i] = g0 as u32;
        }
        let max_gap = o.max_gap as i64;
        let bw = o.bw as i64;
        let max_dr = if SPLICE { max_gap + o.sp.max_intron as i64 } else { max_gap };
        let (min_intron, max_intron) = (o.sp.min_intron as i64, o.sp.max_intron as i64);
        s.ar.clear();
        s.aq.clear();
        for &a in s.anchors.iter() {
            s.ar.push(((a >> 31) & 0xFFFF_FFFF) as i64);
            s.aq.push((a & 0x7FFF_FFFF) as i64);
        }
        for i in 0..n {
            let ri = s.ar[i];
            let qi = s.aq[i];
            let mut st = s.seg[i] as usize;
            if i - st > o.max_iter {
                st = i - o.max_iter;
            }
            let mut max_f = k;
            let mut max_j: i32 = -1;
            let mut n_skip = 0usize;
            let mut j = i;
            while j > st {
                j -= 1;
                let dr = ri - s.ar[j];
                if dr > max_dr {
                    break;
                }
                if dr == 0 {
                    continue;
                }
                let dq = qi - s.aq[j];
                if dq <= 0 || dq > max_gap {
                    continue;
                }
                let dd = (dr - dq).abs();
                let dg = dr.min(dq) as i32;
                let mut sc = dg.min(k);
                if SPLICE && dr - dq >= min_intron {
                    // intron (or long deletion)
                    if dd > max_intron {
                        continue;
                    }
                    let lin = if dd <= bw { self.gap_pen[dd as usize] } else { i32::MAX };
                    sc -= lin.min(((dd + 1) as u64).ilog2() as i32);
                } else {
                    if dd > bw {
                        continue;
                    }
                    if dd > 0 || dg > k {
                        sc -= self.gap_pen[dd as usize];
                    }
                }
                let v = s.f[j] + sc;
                if v > max_f {
                    max_f = v;
                    max_j = j as i32;
                    if n_skip > 0 {
                        n_skip -= 1;
                    }
                    // Exact continuation (same diagonal, overlapping or abutting
                    // k-mers): an earlier predecessor on this chain cannot beat
                    // it, so stop here (the condition under which minimap2's RMQ
                    // chaining also skips its inner DP).
                    if dd == 0 && dg <= k {
                        if s.p[j] >= 0 {
                            s.t[s.p[j] as usize] = i as i32;
                        }
                        break;
                    }
                } else if s.t[j] == i as i32 {
                    n_skip += 1;
                    if n_skip > o.max_skip {
                        break;
                    }
                }
                if s.p[j] >= 0 {
                    s.t[s.p[j] as usize] = i as i32;
                }
            }
            s.f[i] = max_f;
            s.p[i] = max_j;
            if prof_on() {
                NITER.fetch_add((i - j) as u64, Relaxed);
            }

        }
        // Backtrack. Only leaves (anchors that are nobody's predecessor) can end
        // a chain, and leaves below the score floor are noise, so the candidate
        // set is tiny; each traced path is trimmed back to its max-score anchor
        // (a chain end is where its score peaks).
        s.used.clear();
        s.used.resize(n, false); // first used as "has successor"
        for i in 0..n {
            if s.p[i] >= 0 {
                s.used[s.p[i] as usize] = true;
            }
        }
        s.order.clear();
        for i in 0..n {
            if !s.used[i] && s.f[i] >= o.min_chain_score {
                s.order.push(i as u32);
            }
        }
        s.order.sort_unstable_by(|&a, &b| s.f[b as usize].cmp(&s.f[a as usize]).then(a.cmp(&b)));
        for u in s.used.iter_mut() {
            *u = false;
        }
        let mut chains: Vec<Chain> = Vec::new();
        let mut tmp: Vec<u32> = Vec::new();
        for &leaf in s.order.iter() {
            let leaf = leaf as usize;
            if s.used[leaf] {
                continue;
            }
            tmp.clear();
            let mut j = leaf as i32;
            while j >= 0 && !s.used[j as usize] {
                s.used[j as usize] = true;
                tmp.push(j as u32);
                j = s.p[j as usize];
            }
            // trim the tail after the peak (tmp is leaf-first)
            let mut peak = 0usize;
            for (x, &a) in tmp.iter().enumerate() {
                if s.f[a as usize] > s.f[tmp[peak] as usize] {
                    peak = x;
                }
            }
            let end = tmp[peak] as usize;
            let tmp = &tmp[peak..];
            let score = s.f[end] - if j >= 0 { s.f[j as usize] } else { 0 };
            if tmp.len() < o.min_cnt || score < o.min_chain_score {
                continue;
            }
            let a0 = s.anchors[end];
            let rev = (a0 >> 63) == 1;
            let anchors: Vec<(u32, u32)> = tmp
                .iter()
                .rev()
                .map(|&x| {
                    let a = s.anchors[x as usize];
                    ((a & 0x7FFF_FFFF) as u32, ((a >> 31) & 0xFFFF_FFFF) as u32)
                })
                .collect();
            let qs = anchors[0].0;
            let qe = anchors[anchors.len() - 1].0 + k as u32;
            let (fqs, fqe) = if rev { (qlen as u32 - qe, qlen as u32 - qs) } else { (qs, qe) };
            let contig = self.idx.contig_of(anchors[0].1 as u64);
            chains.push(Chain {
                rev,
                contig,
                score,
                cnt: anchors.len(),
                anchors,
                fqs,
                fqe,
                parent: -1,
                sub: 0,
                n_sub: 0,
            });
            if chains.len() >= 64 {
                break;
            }
        }
        chains.sort_by(|a, b| b.score.cmp(&a.score));
        // parent assignment by query overlap
        let mut prims: Vec<usize> = Vec::new();
        for ci in 0..chains.len() {
            let (cs, ce) = (chains[ci].fqs, chains[ci].fqe);
            let mut parent = None;
            for &pi in &prims {
                let (ps, pe) = (chains[pi].fqs, chains[pi].fqe);
                let ov = ce.min(pe).saturating_sub(cs.max(ps));
                let short = (ce - cs).min(pe - ps);
                if ov as f32 >= o.mask_level * short as f32 {
                    parent = Some(pi);
                    break;
                }
            }
            match parent {
                Some(pi) => {
                    chains[ci].parent = pi as i32;
                    let sc = chains[ci].score;
                    let p = &mut chains[pi];
                    p.sub = p.sub.max(sc);
                    if sc as f32 >= o.pri_ratio * p.score as f32 {
                        p.n_sub += 1;
                    }
                }
                None => prims.push(ci),
            }
        }
        chains
    }

    /// Phred weight of one net differential site when the read's own error
    /// rate is too high to weigh it (see `dp_mapq`).
    const SYSTEMATIC_SITE_PHRED: f32 = 6.0;

    /// MAPQ from alignment scores of the winner (`dp1`) and the best aligned
    /// competitor (`dp2`) — minimap2's identity-weighted form, capped by a
    /// BWA-like score-gap term for long reads.
    fn dp_mapq(&self, w: &Chain, p: &Chain, dp1: i32, dp2: i32, span_diff: usize, best: &Aln, uniq_ratio: f32) -> u8 {
        let a = self.opts.sc.a as f32;
        let (mut mlen, mut blen) = (0u32, 0u32);
        for c in &best.cigar {
            match c.op {
                b'=' => {
                    mlen += c.len;
                    blen += c.len;
                }
                b'X' | b'I' | b'D' => blen += c.len,
                _ => {}
            }
        }
        let identity = if blen > 0 { mlen as f32 / blen as f32 } else { 0.0 };
        let pen_s1 = if w.score > 100 { 1.0 } else { 0.01 * w.score as f32 } * uniq_ratio;
        let pen_cm = if w.cnt > 10 { 1.0 } else { 0.1 * w.cnt as f32 }.min(pen_s1);
        let x = (dp2 as f32 / dp1 as f32).min(1.0);
        let mut q = identity * pen_cm * 40.0 * (1.0 - x * x) * (dp1 as f32 / a).max(1.0).ln();
        if !self.opts.sr {
            let alt = 6.02 * identity * identity * (dp1 - dp2) as f32 / a + 0.499;
            q = q.min(alt);
        }
        // Score-gap evidence: (dp1 − dp2)/(a + b) differential sites, each worth
        // the phred of the read's own per-base error at that site (from the
        // alignment's divergence), discounted ×0.5 and capped — so a 12 kb HiFi
        // read that beats its paralog by 28 sites is confidently placed, while a
        // noisy ONT read needs proportionally more differential sites.
        // Differential-site evidence. Read errors shared by both alignments
        // cancel out of dp1 − dp2, so the advantage counts the sites where the
        // read agrees with this copy and not the paralog: D ≈ Δ/(a+b), after
        // removing any advantage that only reflects a longer aligned span. Each
        // site would have to be a read error to mislead, so it is worth
        // −10·log10(ε) with ε the read's own error rate — discounted ×0.75 for
        // systematic (e.g. homopolymer) errors. A 12 kb HiFi read 28 sites
        // ahead is decisive; a noisy read needs many more sites.
        let eps = (1.0 - identity).max(0.001);
        let per_site = (-10.0 * eps.log10()).clamp(3.0, 30.0) * 0.75;
        let delta = (dp1 - dp2) as f32 - a * span_diff as f32;
        // The first differential site(s) can be a single systematic error (e.g. a
        // homopolymer length the paralogs differ by), so they are not evidence.
        let sites = (delta.max(0.0) / (a + self.opts.sc.b as f32) - self.opts.site_allow).max(0.0);
        // Noisy reads (divergence ≳ 5 %): systematic errors can mimic paralog
        // differences, so the read's own error rate stops being the right weight
        // (taper to zero). What remains is a floor: to mislead, an error has to
        // reproduce the *paralog's* allele, which even a systematic nanopore
        // error (homopolymer length) does at most ~1 time in 4 per site —
        // −10·log10(0.25) ≈ 6 phred per net differential site.
        let quality = ((0.05 - eps) / 0.04).clamp(0.0, 1.0);
        let per_site_eff = (per_site * quality).max(Self::SYSTEMATIC_SITE_PHRED);
        let gap_q = (sites * per_site_eff).min(60.0) * pen_cm;
        q = q.max(gap_q);
        let q_pre = q;
        q -= 4.343 * ((p.n_sub + 1) as f32).ln();
        let mut q = q.round().clamp(0.0, 60.0) as u8;
        if q == 0 && dp1 > dp2 {
            q = 1;
        }
        if debug_on() {
            eprintln!(
                "[mq] dp {dp1}/{dp2} id {identity:.3} span_diff {span_diff} sites {sites:.2} per_site {per_site_eff:.1} gap_q {gap_q:.1} pen_cm {pen_cm:.2} n_sub {} q_pre {q_pre:.1} -> {q}",
                p.n_sub
            );
        }
        q
    }

    /// minimap2-style MAPQ from chain scores.
    fn chain_mapq(&self, c: &Chain, uniq_ratio: f32) -> u8 {
        let pen_s1 = if c.score > 100 { 1.0 } else { 0.01 * c.score as f32 } * uniq_ratio;
        let pen_cm = if c.cnt > 10 { 1.0 } else { 0.1 * c.cnt as f32 }.min(pen_s1);
        let subsc = c.sub.max(self.opts.min_chain_score);
        let x = (subsc as f32 / c.score as f32).min(1.0);
        let mut q = 40.0 * pen_cm * (1.0 - x) * (c.score as f32).ln();
        q -= 4.343 * ((c.n_sub + 1) as f32).ln();
        q.round().clamp(0.0, 60.0) as u8
    }

    /// Anchor-guided alignment of one chain; returns one alignment, or several
    /// when an internal gap z-drops (split into supplementary pieces).
    fn align_chain(&self, c: &Chain, qlen: usize, s: &mut Scratch) -> Vec<Aln> {
        let o = &self.opts;
        let k = self.idx.k as u32;
        let contig = &self.idx.contigs[c.contig];
        let (c0, c1) = (contig.off, contig.off + contig.len);
        // anchors: strictly increasing, non-overlapping unless same diagonal
        let mut an: Vec<(u32, u32, u32)> = Vec::with_capacity(c.anchors.len()); // (q, r, len)
        for &(q, r) in &c.anchors {
            match an.last_mut() {
                None => an.push((q, r, k)),
                Some(last) => {
                    let (lq, lr, ll) = *last;
                    if q >= lq + ll && r >= lr + ll {
                        an.push((q, r, k));
                    } else if q > lq && q - lq == r.wrapping_sub(lr) && r > lr {
                        // same diagonal, overlapping: extend the exact block
                        last.2 = (q + k) - lq;
                    }
                }
            }
        }
        // reference window: anchors span plus room for the end extensions
        let first = an[0];
        let last = *an.last().unwrap();
        let lq_len = first.0 as u64;
        let rq_len = (qlen as u32 - (last.0 + last.2)) as u64;
        let w0 = (first.1 as u64).saturating_sub(lq_len + lq_len / 4 + o.ext_band as u64).max(c0);
        let w1 = ((last.1 + last.2) as u64 + rq_len + rq_len / 4 + o.ext_band as u64).min(c1);
        let mut tbuf = std::mem::take(&mut s.tbuf);
        self.idx.seq.fetch_codes(w0, w1, &mut tbuf);
        let qseq: &[u8] = if c.rev { &s.rc4 } else { &s.q4 };
        let tref = |g: u64| (g - w0) as usize;

        let mut pieces: Vec<Aln> = Vec::new();
        // current piece state
        let mut ops: Vec<CigarOp> = Vec::new();
        // left extension of the first piece
        let pon = prof_on();
        let te = tick(pon);
        let (c0_, r0_) = (s.al.cells, s.al.rows);
        let (mut pqs, mut prs) = (first.0 as usize, first.1 as u64);
        {
            let qn = first.0 as usize;
            if qn > 0 {
                s.rq.clear();
                s.rq.extend(qseq[..qn].iter().rev());
                s.rt.clear();
                s.rt.extend(tbuf[..tref(first.1 as u64)].iter().rev());
                let x = adaptive_extend(&mut s.al, &s.rq, &s.rt, o);
                for op in x.cigar.iter().rev() {
                    push_op(&mut ops, op.op, op.len);
                }
                pqs -= x.qlen;
                prs -= x.tlen as u64;
            }
        }
        tock(te, 3);
        if pon {
            PROF[6].fetch_add(s.al.cells - c0_, Relaxed);
        }
        let _ = r0_;
        let tg = tick(pon);
        let cg_ = s.al.cells;
        push_op(&mut ops, b'=', first.2);
        let mut gap_ops: Vec<CigarOp> = std::mem::take(&mut s.ops);
        for w in an.windows(2) {
            let (a, b) = (w[0], w[1]);
            let (aq_end, ar_end) = (a.0 + a.2, a.1 + a.2);
            let gq = (b.0 - aq_end) as usize;
            let gr = (b.1 - ar_end) as usize;
            let qg = &qseq[aq_end as usize..b.0 as usize];
            let tg = &tbuf[tref(ar_end as u64)..tref(b.1 as u64)];
            gap_ops.clear();
            let c_before = s.al.cells;
            let wf_before = (s.al.wf.done, s.al.wf.declined, s.al.wf.work);
            let filled = if gq.min(gr) >= SUB_MIN {
                fill_subanchored(qg, tg, o, &mut s.al, &mut s.sub, &mut gap_ops)
            } else {
                let band = 8 + (gq.min(gr) as i32 / 16).min(o.gap_band);
                s.al.global(qg, tg, &o.sc, band, &mut gap_ops);
                true
            };
            if pon {
                let cells = s.al.cells - c_before;
                let cls = match gq.max(gr) { 0..=31 => 0, 32..=127 => 1, 128..=511 => 2, 512..=2047 => 3, _ => 4 };
                GAPH[cls].fetch_add(cells, Relaxed);
                GAPN[cls].fetch_add(1, Relaxed);
                WFAC[0].fetch_add(s.al.wf.done - wf_before.0, Relaxed);
                WFAC[1].fetch_add(s.al.wf.declined - wf_before.1, Relaxed);
                WFAC[2].fetch_add(s.al.wf.work - wf_before.2, Relaxed);
            }
            let gsc = if filled { cigar_score(&gap_ops, &o.sc) } else { i32::MIN / 2 };
            let ideal = o.sc.a * gq.min(gr) as i32;
            if !filled || ideal - gsc > o.zdrop {
                // split: close the current piece at a's end, start a new one at b
                pieces.push(self.finish(c, &ops, pqs, aq_end as usize, prs, qlen));
                ops.clear();
                pqs = b.0 as usize;
                prs = b.1 as u64;
            } else {
                for op in &gap_ops {
                    push_op(&mut ops, op.op, op.len);
                }
            }
            push_op(&mut ops, b'=', b.2);
        }
        s.ops = gap_ops;
        tock(tg, 4);
        if pon {
            PROF[7].fetch_add(s.al.cells - cg_, Relaxed);
        }
        let te2 = tick(pon);
        let (c1_, r1_) = (s.al.cells, s.al.rows);
        // right extension of the last piece
        let (qe0, re0) = ((last.0 + last.2) as usize, (last.1 + last.2) as u64);
        let mut qe = qe0;
        if qe0 < qlen {
            let tq = &qseq[qe0..];
            let tt = &tbuf[tref(re0)..];
            let x = adaptive_extend(&mut s.al, tq, tt, o);
            for op in &x.cigar {
                push_op(&mut ops, op.op, op.len);
            }
            qe += x.qlen;
        }
        pieces.push(self.finish(c, &ops, pqs, qe, prs, qlen));
        tock(te2, 3);
        if pon {
            PROF[6].fetch_add(s.al.cells - c1_, Relaxed);
        }
        let _ = r1_;
        s.tbuf = tbuf;
        pieces
    }

    fn finish(&self, c: &Chain, ops: &[CigarOp], qs: usize, qe: usize, rs: u64, _qlen: usize) -> Aln {
        let contig = &self.idx.contigs[c.contig];
        let mut nm = 0u32;
        let mut rlen = 0u64;
        for op in ops {
            match op.op {
                b'X' | b'I' => nm += op.len,
                b'D' => nm += op.len,
                _ => {}
            }
            if matches!(op.op, b'=' | b'X' | b'D' | b'M') {
                rlen += op.len as u64;
            }
        }
        let score = cigar_score(ops, &self.opts.sc);
        Aln {
            contig: c.contig,
            pos: rs - contig.off,
            rev: c.rev,
            qs,
            qe,
            cigar: ops.to_vec(),
            nm,
            score,
            mapq: 0,
            kind: Kind::Primary,
            rlen,
            strand: 0,
        }
    }

    /// Exact anchor blocks of a chain, `(q, r, len)`, strictly increasing;
    /// overlapping anchors on one diagonal merge into one block (as in
    /// [`Self::align_chain`]).
    fn blocks(c: &Chain, k: u32) -> Vec<(u32, u32, u32)> {
        let mut an: Vec<(u32, u32, u32)> = Vec::with_capacity(c.anchors.len());
        for &(q, r) in &c.anchors {
            match an.last_mut() {
                None => an.push((q, r, k)),
                Some(last) => {
                    let (lq, lr, ll) = *last;
                    if q >= lq + ll && r >= lr + ll {
                        an.push((q, r, k));
                    } else if q > lq && q - lq == r.wrapping_sub(lr) && r > lr {
                        last.2 = (q + k) - lq;
                    }
                }
            }
        }
        an
    }

    /// Splice-mode counterpart of [`Self::align_chain`]. The chain is cut into
    /// exon segments wherever the reference skips at least `min_intron` more
    /// bases than the read; each segment is aligned as usual against its own
    /// reference window (an intron is never fetched) and each junction between
    /// segments is placed by [`splice::split`]. A junction that cannot be
    /// placed within the z-drop splits the alignment, like any failed gap.
    fn align_chain_splice(&self, c: &Chain, qlen: usize, s: &mut Scratch) -> Vec<Aln> {
        // Junctions are placed on either strand's motifs; when a read's
        // junctions disagree on the strand, it is realigned with each strand's
        // motifs only and the better total kept (a transcript has one strand).
        let (pieces, plus, minus) = self.align_chain_splice_on(c, qlen, s, 0);
        if plus == 0 || minus == 0 {
            return pieces;
        }
        let total = |p: &[Aln]| p.iter().map(|a| a.score.max(0) as i64).sum::<i64>();
        let mut best = pieces;
        for st in *b"+-" {
            let (alt, _, _) = self.align_chain_splice_on(c, qlen, s, st);
            if total(&alt) >= total(&best) {
                best = alt;
            }
        }
        best
    }

    fn align_chain_splice_on(&self, c: &Chain, qlen: usize, s: &mut Scratch, strand: u8) -> (Vec<Aln>, u32, u32) {
        let o = &self.opts;
        let sp = &o.sp;
        let k = self.idx.k as u32;
        let contig = &self.idx.contigs[c.contig];
        let (c0, c1) = (contig.off, contig.off + contig.len);
        let an = Self::blocks(c, k);
        let nb = an.len();
        // exon segments: block ranges between intron-sized reference skips
        s.segs.clear();
        let mut st = 0usize;
        for i in 1..nb {
            let (a, b) = (an[i - 1], an[i]);
            let gq = (b.0 - (a.0 + a.2)) as i64;
            let gr = (b.1 - (a.1 + a.2)) as i64;
            if gr - gq >= sp.min_intron as i64 {
                s.segs.push((st, i));
                st = i;
            }
        }
        s.segs.push((st, nb));
        let nseg = s.segs.len();
        // reference window of each segment: its blocks, plus room for the end
        // extensions (first/last) or the junction DP (inner sides)
        let jm = 8u64;
        s.segw.clear();
        while s.segbufs.len() < nseg {
            s.segbufs.push(Vec::new());
        }
        for si in 0..nseg {
            let (b0, b1) = s.segs[si];
            let (f, l) = (an[b0], an[b1 - 1]);
            let left = if si == 0 {
                let lq = f.0 as u64;
                lq + lq / 4 + o.ext_band as u64
            } else {
                let p = an[b0 - 1];
                (f.0 - (p.0 + p.2)) as u64 + jm
            };
            let right = if si + 1 == nseg {
                let rq = (qlen as u32 - (l.0 + l.2)) as u64;
                rq + rq / 4 + o.ext_band as u64
            } else {
                let nx = an[b1];
                (nx.0 - (l.0 + l.2)) as u64 + jm
            };
            let w0 = (f.1 as u64).saturating_sub(left).max(c0);
            let w1 = ((l.1 + l.2) as u64 + right).min(c1);
            self.idx.seq.fetch_codes(w0, w1, &mut s.segbufs[si]);
            s.segw.push((w0, w1));
        }
        let qv = std::mem::take(if c.rev { &mut s.rc4 } else { &mut s.q4 });
        let qseq: &[u8] = &qv;
        let (mut vp, mut vm) = (0u32, 0u32);
        let mut pieces: Vec<Aln> = Vec::new();
        let mut ops: Vec<CigarOp> = Vec::new();
        let mut js = JStat::default();
        // left extension of the first segment
        let first = an[0];
        let (mut pqs, mut prs) = (first.0 as usize, first.1 as u64);
        if first.0 > 0 {
            let w0 = s.segw[0].0;
            s.rq.clear();
            s.rq.extend(qseq[..first.0 as usize].iter().rev());
            s.rt.clear();
            s.rt.extend(s.segbufs[0][..(first.1 as u64 - w0) as usize].iter().rev());
            let x = adaptive_extend(&mut s.al, &s.rq, &s.rt, o);
            for op in x.cigar.iter().rev() {
                push_op(&mut ops, op.op, op.len);
            }
            pqs -= x.qlen;
            prs -= x.tlen as u64;
        }
        push_op(&mut ops, b'=', first.2);
        let mut si = 0usize;
        let mut gap_ops: Vec<CigarOp> = std::mem::take(&mut s.ops);
        for bi in 1..nb {
            let (a, b) = (an[bi - 1], an[bi]);
            let (aq_end, ar_end) = (a.0 + a.2, a.1 + a.2);
            if si + 1 < nseg && bi == s.segs[si + 1].0 {
                // ---- junction between segments si and si + 1
                let mut placed = false;
                if let Some(db) = self.junction(qseq, aq_end, ar_end, b, &mut ops, &mut js, (c0, c1), s, strand, 0) {
                    push_op(&mut ops, b'=', b.2 - db);
                    placed = true;
                }
                if !placed {
                    pieces.push(self.finish_splice(c, &ops, pqs, aq_end as usize, prs, &js));
                    (vp, vm) = (vp + js.plus, vm + js.minus);
                    ops.clear();
                    js = JStat::default();
                    pqs = b.0 as usize;
                    prs = b.1 as u64;
                    push_op(&mut ops, b'=', b.2);
                }
                si += 1;
                continue;
            }
            // ---- ordinary gap inside segment si
            let gq = (b.0 - aq_end) as usize;
            let gr = (b.1 - ar_end) as usize;
            let w0 = s.segw[si].0;
            let tb = &s.segbufs[si];
            let qg = &qseq[aq_end as usize..b.0 as usize];
            let tg = &tb[(ar_end as u64 - w0) as usize..(b.1 as u64 - w0) as usize];
            gap_ops.clear();
            let filled = if gq.min(gr) >= SUB_MIN {
                fill_subanchored(qg, tg, o, &mut s.al, &mut s.sub, &mut gap_ops)
            } else {
                let band = 8 + (gq.min(gr) as i32 / 16).min(o.gap_band);
                s.al.global(qg, tg, &o.sc, band, &mut gap_ops);
                true
            };
            let gsc = if filled { cigar_score(&gap_ops, &o.sc) } else { i32::MIN / 2 };
            let ideal = o.sc.a * gq.min(gr) as i32;
            if !filled || ideal - gsc > o.zdrop {
                pieces.push(self.finish_splice(c, &ops, pqs, aq_end as usize, prs, &js));
                (vp, vm) = (vp + js.plus, vm + js.minus);
                ops.clear();
                js = JStat::default();
                pqs = b.0 as usize;
                prs = b.1 as u64;
            } else {
                for op in &gap_ops {
                    push_op(&mut ops, op.op, op.len);
                }
            }
            push_op(&mut ops, b'=', b.2);
        }
        s.ops = gap_ops;
        // right extension of the last segment
        let last = an[nb - 1];
        let (qe0, re0) = ((last.0 + last.2) as usize, (last.1 + last.2) as u64);
        let mut qe = qe0;
        if qe0 < qlen {
            let w0 = s.segw[nseg - 1].0;
            let x = adaptive_extend(&mut s.al, &qseq[qe0..], &s.segbufs[nseg - 1][(re0 - w0) as usize..], o);
            for op in &x.cigar {
                push_op(&mut ops, op.op, op.len);
            }
            qe += x.qlen;
        }
        pieces.push(self.finish_splice(c, &ops, pqs, qe, prs, &js));
        (vp, vm) = (vp + js.plus, vm + js.minus);
        if c.rev {
            s.rc4 = qv;
        } else {
            s.q4 = qv;
        }
        (pieces, vp, vm)
    }

    /// Place the junction(s) between the end `(qa, ra)` of an exact block —
    /// whose bases close `ops` as one `=` run — and the exact block
    /// `b = (qb, rb, len)`. On success the ops through the junction are
    /// appended (after giving back up to `delta` bases of that run, so the
    /// junction is never pinned to a block edge) and the number of `b`'s bases
    /// consumed is returned. A junction that scores too badly may hide an exon
    /// too short to have seeded the chain: the read stretch between the blocks
    /// is then looked up between them on the reference
    /// ([`splice::seed_block`]) and two junctions are placed through what is
    /// found.
    #[allow(clippy::too_many_arguments)]
    fn junction(&self, qseq: &[u8], qa: u32, ra: u32, b: (u32, u32, u32), ops: &mut Vec<CigarOp>, js: &mut JStat, (c0, c1): (u64, u64), s: &mut Scratch, strand: u8, depth: u32) -> Option<u32> {
        let o = &self.opts;
        let sp = &o.sp;
        let trail = match ops.last() {
            Some(op) if op.op == b'=' => op.len,
            _ => 0,
        };
        let da = sp.delta.min(trail);
        let db = sp.delta.min(b.2);
        if b.0 < qa || (b.1 as u64) < ra as u64 + sp.min_intron as u64 {
            return None;
        }
        let (qs0, qe0) = ((qa - da) as usize, (b.0 + db) as usize);
        let n = qe0 - qs0;
        let band = (8 + n as i32 / 4).min(sp.band.max(1));
        let need = (n + band as usize + 2) as u64;
        let lg0 = (ra - da) as u64;
        self.idx.seq.fetch_codes(lg0, (lg0 + need).min(c1), &mut s.jl);
        let rg1 = (b.1 + db) as u64;
        let rg0 = rg1.saturating_sub(need).max(c0);
        self.idx.seq.fetch_codes(rg0, rg1, &mut s.jr);
        let q = &qseq[qs0..qe0];
        // single junction
        let mut single: Option<(Vec<CigarOp>, i32, Motif, i32)> = None; // (ops, motif pen, motif, drop)
        if let Some(x) = splice::split(q, &s.jl, &s.jr, &o.sc, sp, band, strand, &mut s.sx) {
            let ig0 = lg0 + x.lj as u64;
            let ig1 = rg0 + (s.jr.len() - x.rj) as u64;
            let drop = o.sc.a * n as i32 - x.score;
            let limit = sp.max_jdrop + sp.jdrop_slope * n as i32 / 100;
            if ig1 >= ig0 + sp.min_intron as u64 && drop <= limit.min(o.zdrop) {
                let mut v = Vec::new();
                s.al.global(&q[..x.x], &s.jl[..x.lj], &o.sc, band, &mut v);
                push_op(&mut v, b'N', (ig1 - ig0) as u32);
                let rl = s.jr.len();
                s.al.global(&q[x.x..], &s.jr[rl - x.rj..], &o.sc, band, &mut v);
                single = Some((v, x.pen, x.motif, drop));
            }
        }
        let apply = |ops: &mut Vec<CigarOp>, js: &mut JStat, (v, pen, motif, _): (Vec<CigarOp>, i32, Motif, i32)| {
            pop_eq(ops, da);
            for op in &v {
                push_op(ops, op.op, op.len);
            }
            js.add(pen, motif);
        };
        // A clean single junction is taken as is. A poor one may be two
        // junctions around an exon too short to have seeded the chain: the
        // read stretch between the blocks is looked up between them on the
        // reference (`seed_block`) and the better of the two readings kept.
        let gq = b.0 - qa;
        let (lo, hi) = (ra as u64 + sp.min_intron as u64, (b.1 as u64).saturating_sub(sp.min_intron as u64));
        let clean = sp.max_jdrop + sp.jdrop_slope * n as i32 / 200;
        let try_mid = depth == 0 && gq >= sp.mid_min_gap && hi > lo + sp.mid_k as u64 && hi - lo <= sp.mid_max_scan as u64 && single.as_ref().map_or(true, |x| x.3 > clean);
        if !try_mid {
            return single.map(|x| {
                apply(ops, js, x);
                db
            });
        }
        self.idx.seq.fetch_codes(lo, hi, &mut s.jm);
        let found = splice::seed_block(&qseq[qa as usize..b.0 as usize], &s.jm, sp.mid_k as usize, sp.mid_hits as usize, &mut s.sx);
        let Some((mq, mr, ml)) = found else {
            return single.map(|x| {
                apply(ops, js, x);
                db
            });
        };
        let mid = (qa + mq as u32, (lo + mr as u64) as u32, ml as u32);
        let (snap, snap_js) = (ops.clone(), *js);
        let mut two: Option<u32> = None;
        if let Some(d1) = self.junction(qseq, qa, ra, mid, ops, js, (c0, c1), s, strand, depth + 1) {
            push_op(ops, b'=', mid.2 - d1);
            two = self.junction(qseq, mid.0 + mid.2, mid.1 + mid.2, b, ops, js, (c0, c1), s, strand, depth + 1);
        }
        match (two, single) {
            (Some(d2), Some(x)) => {
                // both readings cover the same read and reference span
                let s2 = cigar_score(ops, &o.sc) - js.pen - o.sc.a * d2 as i32;
                let (mut alt, mut alt_js) = (snap, snap_js);
                apply(&mut alt, &mut alt_js, x);
                let s1 = cigar_score(&alt, &o.sc) - alt_js.pen - o.sc.a * db as i32;
                if s1 >= s2 {
                    *ops = alt;
                    *js = alt_js;
                    Some(db)
                } else {
                    Some(d2)
                }
            }
            (Some(d2), None) => Some(d2),
            (None, x) => {
                *ops = snap;
                *js = snap_js;
                x.map(|x| {
                    apply(ops, js, x);
                    db
                })
            }
        }
    }

    /// [`Self::finish`] for spliced ops: `N` joins the reference span, the
    /// junction penalties leave the score, and the motifs set the strand.
    fn finish_splice(&self, c: &Chain, ops: &[CigarOp], qs: usize, qe: usize, rs: u64, js: &JStat) -> Aln {
        let mut a = self.finish(c, ops, qs, qe, rs, 0);
        a.rlen += ops.iter().filter(|o| o.op == b'N').map(|o| o.len as u64).sum::<u64>();
        a.score -= js.pen;
        a.strand = js.strand();
        a
    }

    /// Splice mode, first pass: should this mapping be re-examined against the
    /// junction database? True when an end of a primary or supplementary
    /// alignment is clipped (by at least `min_clip` bases), or — with
    /// `end_win > 0` — has a mismatch or indel within `end_win` bases of the
    /// end: the signature of a read that overhangs a junction by too little
    /// to seed.
    pub fn rescue_candidate(&self, rm: &ReadMap) -> bool {
        if !self.opts.splice {
            return false;
        }
        let sp = &self.opts.sp;
        rm.alns.iter().filter(|a| a.kind != Kind::Secondary).any(|a| {
            end_suspicious(a.cigar.iter(), a.qs, sp) || end_suspicious(a.cigar.iter().rev(), rm.qlen - a.qe, sp)
        })
    }

    /// Splice mode, first pass: junctions of the primary alignment that are
    /// flanked by at least `db_min_ovh` aligned read bases on both sides, as
    /// `d << 32 | a` (global coordinates of the first intron base and of the
    /// first base after the intron).
    pub fn observe(&self, rm: &ReadMap, out: &mut Vec<u64>) {
        let min = self.opts.sp.db_min_ovh;
        for a in rm.alns.iter().filter(|a| a.kind == Kind::Primary) {
            if !a.cigar.iter().any(|o| o.op == b'N') {
                continue;
            }
            let mut r = self.idx.contigs[a.contig].off + a.pos;
            let (mut qb, mut prev_qb) = (0u32, 0u32);
            let mut pending: Option<u64> = None;
            for op in &a.cigar {
                match op.op {
                    b'N' => {
                        if let Some(key) = pending.take() {
                            if prev_qb >= min && qb >= min {
                                out.push(key);
                            }
                        }
                        pending = Some((r << 32) | (r + op.len as u64));
                        prev_qb = qb;
                        qb = 0;
                        r += op.len as u64;
                    }
                    b'=' | b'X' | b'M' => {
                        qb += op.len;
                        r += op.len as u64;
                    }
                    b'I' => qb += op.len,
                    b'D' => r += op.len as u64,
                    _ => {}
                }
            }
            if let Some(key) = pending {
                if prev_qb >= min && qb >= min {
                    out.push(key);
                }
            }
        }
    }

    /// Splice mode, second pass: carry clipped or mismatched alignment ends
    /// across junctions of `db` when that scores better (on a tie, a junction
    /// seen at least twice wins: the read is consistent with it and the run's
    /// other reads say it is spliced there). Returns whether anything changed.
    pub fn rescue(&self, seq: &[u8], rm: &mut ReadMap, db: &JuncDb, s: &mut Scratch) -> bool {
        if db.is_empty() || rm.alns.is_empty() {
            return false;
        }
        s.q4.clear();
        s.q4.extend(seq.iter().map(|&b| NT4[b as usize]));
        s.rc4.clear();
        s.rc4.extend(s.q4.iter().rev().map(|&c| if c < 4 { 3 - c } else { 4 }));
        let qlen = rm.qlen;
        let mut changed = false;
        for a in rm.alns.iter_mut() {
            if a.kind == Kind::Secondary {
                continue;
            }
            for _ in 0..3 {
                if !self.rescue_end(a, qlen, db, s, true) {
                    break;
                }
                changed = true;
            }
            for _ in 0..3 {
                if !self.rescue_end(a, qlen, db, s, false) {
                    break;
                }
                changed = true;
            }
        }
        changed
    }

    /// One rescue step at the right (`right`) or left end of `a`: the end may
    /// be pulled back over up to `rescue_back` aligned bases, or pushed
    /// (ungapped) into its clip, to meet a database junction; the read beyond
    /// the junction is then extended from the junction's other side.
    fn rescue_end(&self, a: &mut Aln, qlen: usize, db: &JuncDb, s: &mut Scratch, right: bool) -> bool {
        let o = &self.opts;
        let sp = &o.sp;
        let contig = &self.idx.contigs[a.contig];
        let (c0, c1) = (contig.off, contig.off + contig.len);
        let q: &[u8] = if a.rev { &s.rc4 } else { &s.q4 };
        let rs = c0 + a.pos;
        let re = rs + a.rlen;
        // score of the last (first) t aligned bases, over the end's =/X run
        let mut tail: Vec<i32> = vec![0];
        {
            let it: Box<dyn Iterator<Item = &CigarOp>> = if right { Box::new(a.cigar.iter().rev()) } else { Box::new(a.cigar.iter()) };
            'run: for op in it {
                let v = match op.op {
                    b'=' => o.sc.a,
                    b'X' => -o.sc.b,
                    _ => break 'run,
                };
                for _ in 0..op.len {
                    if tail.len() > sp.rescue_back as usize {
                        break 'run;
                    }
                    let last = *tail.last().unwrap();
                    tail.push(last + v);
                }
            }
        }
        let back = tail.len() - 1;
        // the clip, aligned ungapped beyond the end: ahead[u] = score of u bases
        let clip = if right { qlen - a.qe } else { a.qs };
        let (g0, g1) = if right { (re, (re + clip as u64).min(c1)) } else { (rs.saturating_sub(clip as u64).max(c0), rs) };
        self.idx.seq.fetch_codes(g0, g1, &mut s.rbuf);
        let avail = (g1 - g0) as usize;
        let mut ahead: Vec<i32> = Vec::with_capacity(avail + 1);
        ahead.push(0);
        for u in 0..avail {
            let (qc, tc) = if right { (q[a.qe + u], s.rbuf[u]) } else { (q[a.qs - 1 - u], s.rbuf[avail - 1 - u]) };
            let last = *ahead.last().unwrap();
            ahead.push(last + if qc == tc && qc < 4 { o.sc.a } else if qc > 3 || tc > 3 { -o.sc.n } else { -o.sc.b });
        }
        let bonus = o.end_bonus;
        let cur_bonus = if clip == 0 { bonus } else { 0 };
        // best (gain, support, |shift|, shift, junction, extension); shift > 0
        // pulls the end back, < 0 pushes it into the clip
        let mut best: Option<(i32, u32, usize, i64, splice::Junc, crate::dp::Ext)> = None;
        let mut consider = |gain: i32, sh: i64, j: &splice::Junc, ext: crate::dp::Ext| {
            if !(gain > 0 || (gain == 0 && j.n >= 2)) {
                return;
            }
            let ash = sh.unsigned_abs() as usize;
            let better = match &best {
                None => true,
                Some((g, n, b, _, _, _)) => gain > *g || (gain == *g && (j.n > *n || (j.n == *n && ash < *b))),
            };
            if better {
                best = Some((gain, j.n, ash, sh, *j, ext));
            }
        };
        let removed = |sh: i64| -> i32 { if sh >= 0 { tail[sh as usize] } else { -ahead[(-sh) as usize] } };
        if right {
            let lo = re.saturating_sub(back as u64) as u32;
            let hi = (re + avail as u64 + 1) as u32;
            for j in db.donors_in(lo, hi) {
                let sh = re as i64 - j.d as i64;
                let x = (a.qe as i64 - sh) as usize;
                if x >= qlen || (j.a as u64) < c0 || j.a as u64 >= c1 {
                    continue;
                }
                let ovh = &q[x..qlen];
                let g1 = (j.a as u64 + (ovh.len() + ovh.len() / 4 + 8 + o.ext_band as usize / 4) as u64).min(c1);
                self.idx.seq.fetch_codes(j.a as u64, g1, &mut s.rt);
                let ext = adaptive_extend(&mut s.al, ovh, &s.rt, o);
                if ext.qlen == 0 || (ext.qlen < ovh.len() && ext.qlen < sp.min_ext as usize) {
                    continue;
                }
                let gain = ext.score - sp.pen(j.motif) - removed(sh) - cur_bonus;
                consider(gain, sh, j, ext);
            }
        } else {
            let lo = rs.saturating_sub(avail as u64) as u32;
            let hi = (rs + back as u64 + 1).min(c1) as u32;
            for j in db.acceptors_in(lo, hi) {
                let sh = j.a as i64 - rs as i64;
                let x = (a.qs as i64 + sh) as usize;
                if x == 0 || (j.d as u64) <= c0 || j.d as u64 > c1 {
                    continue;
                }
                s.rq.clear();
                s.rq.extend(q[..x].iter().rev());
                let span = (x + x / 4 + 8 + o.ext_band as usize / 4) as u64;
                let t0 = (j.d as u64).saturating_sub(span).max(c0);
                self.idx.seq.fetch_codes(t0, j.d as u64, &mut s.tbuf);
                s.rt.clear();
                s.rt.extend(s.tbuf.iter().rev());
                let ext = adaptive_extend(&mut s.al, &s.rq, &s.rt, o);
                if ext.qlen == 0 || (ext.qlen < x && ext.qlen < sp.min_ext as usize) {
                    continue;
                }
                let gain = ext.score - sp.pen(j.motif) - removed(sh) - cur_bonus;
                consider(gain, sh, j, ext);
            }
        }
        let Some((_, _, _, sh, j, ext)) = best else {
            return false;
        };
        if right {
            let x = (a.qe as i64 - sh) as usize;
            if sh >= 0 {
                pop_bases(&mut a.cigar, sh as usize, true);
            } else {
                for u in 0..(-sh) as usize {
                    let (qc, tc) = (q[a.qe + u], s.rbuf[u]);
                    push_op(&mut a.cigar, if qc == tc && qc < 4 { b'=' } else { b'X' }, 1);
                }
            }
            push_op(&mut a.cigar, b'N', j.a - j.d);
            for op in &ext.cigar {
                push_op(&mut a.cigar, op.op, op.len);
            }
            a.qe = x + ext.qlen;
        } else {
            let x = (a.qs as i64 + sh) as usize;
            let mut ops: Vec<CigarOp> = Vec::with_capacity(a.cigar.len() + ext.cigar.len() + 4);
            for op in ext.cigar.iter().rev() {
                push_op(&mut ops, op.op, op.len);
            }
            push_op(&mut ops, b'N', j.a - j.d);
            if sh >= 0 {
                pop_bases(&mut a.cigar, sh as usize, false);
            } else {
                // bases x..qs, aligned ungapped to the reference just before rs
                for (&qc, &tc) in q[x..a.qs].iter().zip(&s.rbuf[avail - (a.qs - x)..avail]) {
                    push_op(&mut ops, if qc == tc && qc < 4 { b'=' } else { b'X' }, 1);
                }
            }
            for op in &a.cigar {
                push_op(&mut ops, op.op, op.len);
            }
            a.cigar = ops;
            a.qs = x - ext.qlen;
            a.pos = j.d as u64 - ext.tlen as u64 - c0;
        }
        self.restat(a, s);
        true
    }

    /// Recompute NM, reference span, score (with junction penalties) and
    /// strand of a spliced alignment from its CIGAR.
    fn restat(&self, a: &mut Aln, s: &mut Scratch) {
        let sp = &self.opts.sp;
        let off = self.idx.contigs[a.contig].off;
        let (mut nm, mut rlen) = (0u32, 0u64);
        let mut js = JStat::default();
        for op in &a.cigar {
            match op.op {
                b'X' | b'I' | b'D' => nm += op.len,
                _ => {}
            }
            if op.op == b'N' {
                let d = off + a.pos + rlen;
                self.idx.seq.fetch_codes(d, d + 2, &mut s.rbuf);
                let (d0, d1) = (s.rbuf[0], s.rbuf[1]);
                let e = d + op.len as u64;
                self.idx.seq.fetch_codes(e - 2, e, &mut s.rbuf);
                let m = Motif::of(d0, d1, s.rbuf[0], s.rbuf[1]);
                js.add(sp.pen(m), m);
            }
            if matches!(op.op, b'=' | b'X' | b'D' | b'M' | b'N') {
                rlen += op.len as u64;
            }
        }
        a.nm = nm;
        a.rlen = rlen;
        a.score = cigar_score(&a.cigar, &self.opts.sc) - js.pen;
        a.strand = js.strand();
    }
}

/// Junction tally of an alignment: total motif penalty and strand votes.
#[derive(Default, Clone, Copy)]
struct JStat {
    pen: i32,
    plus: u32,
    minus: u32,
}

impl JStat {
    fn add(&mut self, pen: i32, m: Motif) {
        self.pen += pen;
        match m.strand() {
            b'+' => self.plus += 1,
            b'-' => self.minus += 1,
            _ => {}
        }
    }
    fn strand(&self) -> u8 {
        if self.plus > self.minus {
            b'+'
        } else if self.minus > self.plus {
            b'-'
        } else {
            0
        }
    }
}

/// Remove `n` bases from the trailing `=` op (which must hold them).
fn pop_eq(ops: &mut Vec<CigarOp>, n: u32) {
    if n == 0 {
        return;
    }
    let last = ops.last_mut().expect("trailing = run");
    debug_assert!(last.op == b'=' && last.len >= n);
    last.len -= n;
    if last.len == 0 {
        ops.pop();
    }
}

/// Remove `n` aligned bases (`=`/`X` ops only) from the end (`right`) or the
/// start of a CIGAR.
fn pop_bases(ops: &mut Vec<CigarOp>, mut n: usize, right: bool) {
    while n > 0 {
        let i = if right { ops.len() - 1 } else { 0 };
        let l = ops[i].len as usize;
        if l <= n {
            n -= l;
            ops.remove(i);
        } else {
            ops[i].len -= n as u32;
            n = 0;
        }
    }
}

/// Is an alignment end suspicious (see [`Mapper::rescue_candidate`])? `ops`
/// iterates from that end; `clip` is the read bases beyond it.
fn end_suspicious<'a, I: Iterator<Item = &'a CigarOp>>(ops: I, clip: usize, sp: &SpliceParams) -> bool {
    if clip > 0 && clip >= sp.min_clip.max(1) as usize {
        return true;
    }
    if sp.end_win == 0 {
        return false;
    }
    let mut seen = 0u32;
    for op in ops {
        match op.op {
            b'X' | b'I' | b'D' => return true,
            b'N' => return false,
            _ => {}
        }
        seen += op.len;
        if seen >= sp.end_win {
            return false;
        }
    }
    false
}

impl ReadMap {
    /// Compact binary form (splice-mode spill files); see [`ReadMap::decode`].
    pub fn encode(&self, out: &mut Vec<u8>) {
        out.extend_from_slice(&(self.qlen as u32).to_le_bytes());
        out.extend_from_slice(&(self.alns.len() as u32).to_le_bytes());
        for a in &self.alns {
            out.extend_from_slice(&(a.contig as u32).to_le_bytes());
            out.extend_from_slice(&a.pos.to_le_bytes());
            out.extend_from_slice(&(a.qs as u32).to_le_bytes());
            out.extend_from_slice(&(a.qe as u32).to_le_bytes());
            out.extend_from_slice(&a.nm.to_le_bytes());
            out.extend_from_slice(&a.score.to_le_bytes());
            out.extend_from_slice(&a.rlen.to_le_bytes());
            let kind = match a.kind {
                Kind::Primary => 0u8,
                Kind::Supplementary => 1,
                Kind::Secondary => 2,
            };
            out.extend_from_slice(&[a.rev as u8, a.mapq, kind, a.strand]);
            out.extend_from_slice(&(a.cigar.len() as u32).to_le_bytes());
            for op in &a.cigar {
                out.push(op.op);
                out.extend_from_slice(&op.len.to_le_bytes());
            }
        }
    }

    /// Inverse of [`ReadMap::encode`]: the mapping and the bytes consumed.
    pub fn decode(b: &[u8]) -> Option<(ReadMap, usize)> {
        let mut p = 0usize;
        let u32_ = |p: &mut usize| -> Option<u32> {
            let v = u32::from_le_bytes(b.get(*p..*p + 4)?.try_into().ok()?);
            *p += 4;
            Some(v)
        };
        let qlen = u32_(&mut p)? as usize;
        let n = u32_(&mut p)? as usize;
        let mut alns = Vec::with_capacity(n);
        for _ in 0..n {
            let contig = u32_(&mut p)? as usize;
            let pos = u64::from_le_bytes(b.get(p..p + 8)?.try_into().ok()?);
            p += 8;
            let qs = u32_(&mut p)? as usize;
            let qe = u32_(&mut p)? as usize;
            let nm = u32_(&mut p)?;
            let score = u32_(&mut p)? as i32;
            let rlen = u64::from_le_bytes(b.get(p..p + 8)?.try_into().ok()?);
            p += 8;
            let f = b.get(p..p + 4)?;
            let (rev, mapq, kind, strand) = (f[0] != 0, f[1], f[2], f[3]);
            p += 4;
            let nc = u32_(&mut p)? as usize;
            let mut cigar = Vec::with_capacity(nc);
            for _ in 0..nc {
                let op = *b.get(p)?;
                p += 1;
                let len = u32_(&mut p)?;
                cigar.push(CigarOp { op, len });
            }
            let kind = match kind {
                0 => Kind::Primary,
                1 => Kind::Supplementary,
                _ => Kind::Secondary,
            };
            alns.push(Aln { contig, pos, rev, qs, qe, cigar, nm, score, mapq, kind, rlen, strand });
        }
        Some((ReadMap { qlen, alns }, p))
    }
}


/// Gaps with at least this many bases on both sides are re-seeded locally.
const SUB_MIN: usize = 64;
/// Local re-seeding k (11-mers: sensitive inside divergent/masked stretches).
const SUB_K: usize = 11;

/// Scratch for local re-seeding.
#[derive(Default)]
pub struct SubScratch {
    rk: Vec<(u32, u32)>,
    hits: Vec<(u32, u32)>,
    best: Vec<(i32, i32)>,
    path: Vec<(u32, u32)>,
}

/// Fill a long gap between two anchors by local re-seeding: every 11-mer of
/// the reference gap is indexed, read 11-mers inside the gap's diagonal band
/// become sub-anchors, a small colinear DP picks a chain of them, and only the
/// short stretches between sub-anchors are aligned. Returns `false` (no ops
/// written) when the gap is long and essentially unseeded — unrelated sequence,
/// which the caller splits instead of paying for a doomed full DP.
fn fill_subanchored(q: &[u8], t: &[u8], o: &MapOpts, al: &mut Aligner, sb: &mut SubScratch, out: &mut Vec<CigarOp>) -> bool {
    let (n, m) = (q.len(), t.len());
    let k = SUB_K;
    let kmask: u32 = (1u32 << (2 * k)) - 1;
    // reference k-mers (code, pos), sorted by code
    sb.rk.clear();
    let (mut code, mut l) = (0u32, 0usize);
    for (p, &c) in t.iter().enumerate() {
        if c > 3 {
            l = 0;
            continue;
        }
        code = ((code << 2) | c as u32) & kmask;
        l += 1;
        if l >= k {
            sb.rk.push((code, (p + 1 - k) as u32));
        }
    }
    sb.rk.sort_unstable();
    // read k-mers inside the diagonal band
    let diff = m as i64 - n as i64;
    let slack = 32 + (n.min(m) as i64) / 8;
    let (dmin, dmax) = (diff.min(0) - slack, diff.max(0) + slack);
    sb.hits.clear();
    let (mut code, mut l) = (0u32, 0usize);
    for (i, &c) in q.iter().enumerate() {
        if c > 3 {
            l = 0;
            continue;
        }
        code = ((code << 2) | c as u32) & kmask;
        l += 1;
        if l < k {
            continue;
        }
        let qi = (i + 1 - k) as i64;
        let lo = sb.rk.partition_point(|x| x.0 < code);
        let mut hi = lo;
        while hi < sb.rk.len() && sb.rk[hi].0 == code {
            hi += 1;
        }
        if hi - lo > 8 {
            continue; // locally repetitive k-mer
        }
        for x in &sb.rk[lo..hi] {
            let d = x.1 as i64 - qi;
            if d >= dmin && d <= dmax {
                sb.hits.push((qi as u32, x.1));
            }
        }
    }
    // colinear DP over hits (sorted by q, then r); short lookback
    let nh = sb.hits.len();
    let mut covered = 0usize;
    sb.path.clear();
    if nh > 0 {
        sb.best.clear();
        sb.best.resize(nh, (0, -1));
        let (mut bmax, mut bend) = (0i32, 0usize);
        for x in 0..nh {
            let (qx, rx) = sb.hits[x];
            let mut bv = k as i32;
            let mut bp = -1i32;
            let lo = x.saturating_sub(48);
            for y in (lo..x).rev() {
                let (qy, ry) = sb.hits[y];
                if qy >= qx || ry >= rx {
                    continue;
                }
                let dq = (qx - qy) as i32;
                let dr = (rx - ry) as i32;
                let dd = (dq - dr).abs();
                if dd > 64 {
                    continue;
                }
                let gain = dq.min(dr).min(k as i32) - dd / 2;
                let v = sb.best[y].0 + gain;
                if v > bv {
                    bv = v;
                    bp = y as i32;
                }
            }
            sb.best[x] = (bv, bp);
            if bv > bmax {
                bmax = bv;
                bend = x;
            }
        }
        let mut y = bend as i32;
        while y >= 0 {
            sb.path.push(sb.hits[y as usize]);
            y = sb.best[y as usize].1;
        }
        sb.path.reverse();
        covered = bmax.max(0) as usize;
    }
    // Essentially unseeded long gap: unrelated sequence — let the caller split.
    if covered * 10 < n.min(m) && n.min(m) >= 256 {
        return false;
    }
    // stitch: (0,0) -> sub-anchors (non-overlapping, colinear) -> (n,m)
    let (mut cq, mut cr) = (0usize, 0usize);
    for &(sq, sr) in sb.path.iter() {
        let (sq, sr) = (sq as usize, sr as usize);
        if sq < cq || sr < cr {
            continue; // overlaps the previous sub-anchor
        }
        let (gq, gr) = (sq - cq, sr - cr);
        let band = 8 + (gq.min(gr) as i32 / 16).min(o.gap_band);
        al.global(&q[cq..sq], &t[cr..sr], &o.sc, band, out);
        // the sub-anchor itself is an exact k-mer match
        push_op(out, b'=', k as u32);
        cq = sq + k;
        cr = sr + k;
    }
    let (gq, gr) = (n - cq, m - cr);
    let band = 8 + (gq.min(gr) as i32 / 16).min(o.gap_band);
    al.global(&q[cq..], &t[cr..], &o.sc, band, out);
    true
}

/// Extension with an adaptive band: a narrow band first; the full band only if
/// the traceback presses the narrow band's edge (a large indel near the end).
fn adaptive_extend(al: &mut Aligner, q: &[u8], t: &[u8], o: &MapOpts) -> crate::dp::Ext {
    const NARROW: i32 = 32;
    if o.ext_band <= NARROW {
        return al.extend(q, t, &o.sc, o.ext_band, o.zdrop, o.end_bonus);
    }
    let x = al.extend(q, t, &o.sc, NARROW, o.zdrop, o.end_bonus);
    let (mut d, mut dmax) = (0i32, 0i32);
    for c in &x.cigar {
        match c.op {
            b'I' => d -= c.len as i32,
            b'D' => d += c.len as i32,
            _ => {}
        }
        dmax = dmax.max(d.abs());
    }
    // Widen only when the narrow path pressed its edge *and* made real progress
    // (a junk flank wanders to the edge too, but scores nothing).
    if dmax + 4 >= NARROW && x.score > 0 && x.qlen * 4 >= q.len().min(t.len()) {
        al.extend(q, t, &o.sc, o.ext_band, o.zdrop, o.end_bonus)
    } else {
        x
    }
}

/// Aligned interval in forward-read coordinates.
#[inline]
fn fwd_iv(a: &Aln, qlen: usize) -> (usize, usize) {
    if a.rev {
        (qlen - a.qe, qlen - a.qs)
    } else {
        (a.qs, a.qe)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mmidx::{BuildOpts, MmIndex};
    use crate::seq::revcomp;

    fn synth(len: usize, seed: u64) -> Vec<u8> {
        let mut z = seed;
        (0..len)
            .map(|_| {
                z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(z >> 33) as usize & 3]
            })
            .collect()
    }

    fn check(idx: &MmIndex, a: &Aln, read: &[u8]) {
        // CIGAR consistent with read & reference; NM recount
        let q: Vec<u8> = if a.rev { revcomp(read) } else { read.to_vec() };
        let mut buf = Vec::new();
        let off = idx.contigs[a.contig].off;
        idx.seq.fetch(off + a.pos, off + a.pos + a.rlen, &mut buf);
        let (mut i, mut j, mut nm) = (a.qs, 0usize, 0u32);
        for op in &a.cigar {
            for _ in 0..op.len {
                match op.op {
                    b'=' => {
                        assert_eq!(q[i], buf[j]);
                        i += 1;
                        j += 1;
                    }
                    b'X' => {
                        assert_ne!(q[i], buf[j]);
                        nm += 1;
                        i += 1;
                        j += 1;
                    }
                    b'I' => {
                        nm += 1;
                        i += 1;
                    }
                    b'D' => {
                        nm += 1;
                        j += 1;
                    }
                    _ => panic!(),
                }
            }
        }
        assert_eq!(i, a.qe);
        assert_eq!(j as u64, a.rlen);
        assert_eq!(nm, a.nm);
    }

    #[test]
    fn maps_long_read_with_errors_both_strands() {
        let g = synth(200_000, 5);
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("ont").unwrap());
        let mut s = Scratch::default();
        let mut z = 99u64;
        let mut rnd = |n: u64| {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (z >> 33) % n
        };
        for trial in 0..20 {
            let st = rnd(190_000 - 6000) as usize;
            let mut r = g[st..st + 5000].to_vec();
            // ~3% errors
            let mut i = 0;
            while i < r.len() {
                match rnd(100) {
                    0 => r[i] = b"ACGT"[(rnd(4)) as usize],
                    1 => {
                        r.remove(i);
                    }
                    2 => r.insert(i, b"ACGT"[rnd(4) as usize]),
                    _ => {}
                }
                i += 1;
            }
            let rev = trial % 2 == 1;
            let read = if rev { revcomp(&r) } else { r.clone() };
            let res = m.map(&read, &mut s);
            let p = res.alns.iter().find(|a| a.kind == Kind::Primary).expect("mapped");
            assert_eq!(p.rev, rev);
            assert!((p.pos as i64 - st as i64).abs() < 50, "pos {} vs {}", p.pos, st);
            assert!(p.mapq >= 30);
            assert!(p.qe - p.qs > 4800);
            check(&idx, p, &read);
        }
    }

    /// WFA gap filling returns the DP's optimum: same placements, scores and
    /// MAPQs for every alignment of every read (only tie-breaking in the CIGAR
    /// may differ), for each preset and over a range of error rates.
    #[test]
    fn wfa_gap_fill_matches_dp() {
        let g = synth(200_000, 11);
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let mut z = 5u64;
        let mut rnd = |n: u64| {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (z >> 33) % n
        };
        let mut wfa_gaps = 0;
        for (preset, len, err) in [("ont", 4000usize, 12u64), ("ont-hq", 4000, 3), ("hifi", 8000, 1), ("sr", 150, 2)] {
            let base = MapOpts::preset(preset).unwrap();
            let md = Mapper::new(&idx, base);
            let mw = Mapper::new(&idx, MapOpts { gap_fill: GapFill::Wfa { budget_pct: 200, read_pct: 100 }, ..base });
            let (mut sd, mut sw) = (Scratch::default(), Scratch::default());
            for _ in 0..30 {
                let st = rnd((g.len() - len - 100) as u64) as usize;
                let mut r = g[st..st + len].to_vec();
                let mut i = 0;
                while i < r.len() {
                    match rnd(100 * 3 / err.max(1) + 3) {
                        0 => r[i] = b"ACGT"[(rnd(4)) as usize],
                        1 => {
                            r.remove(i);
                        }
                        2 => r.insert(i, b"ACGT"[rnd(4) as usize]),
                        _ => {}
                    }
                    i += 1;
                }
                let (a, b) = (md.map(&r, &mut sd), mw.map(&r, &mut sw));
                assert_eq!(a.alns.len(), b.alns.len());
                for (x, y) in a.alns.iter().zip(&b.alns) {
                    assert_eq!((x.contig, x.pos, x.rev, x.qs, x.qe, x.rlen), (y.contig, y.pos, y.rev, y.qs, y.qe, y.rlen));
                    assert_eq!((x.score, x.mapq, x.kind), (y.score, y.mapq, y.kind));
                    check(&idx, y, &r);
                }
            }
            wfa_gaps += sw.al.wf.done;
        }
        assert!(wfa_gaps > 100, "WFA aligned only {wfa_gaps} gaps");
    }

    #[test]
    fn chimera_yields_supplementary() {
        let g = synth(300_000, 8);
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("ont").unwrap());
        let mut s = Scratch::default();
        let mut read = g[10_000..13_000].to_vec();
        read.extend(revcomp(&g[200_000..202_000]));
        let res = m.map(&read, &mut s);
        assert_eq!(res.alns.iter().filter(|a| a.kind == Kind::Primary).count(), 1);
        let sup: Vec<_> = res.alns.iter().filter(|a| a.kind == Kind::Supplementary).collect();
        assert_eq!(sup.len(), 1, "one supplementary");
        for a in &res.alns {
            check(&idx, a, &read);
        }
        let p = res.alns.iter().find(|a| a.kind == Kind::Primary).unwrap();
        assert!(!p.rev && (p.pos as i64 - 10_000).abs() < 20);
        assert!(sup[0].rev && (sup[0].pos as i64 - 200_000).abs() < 20);
    }

    #[test]
    fn short_read_maps_exactly() {
        let g = synth(100_000, 3);
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("sr").unwrap());
        let mut s = Scratch::default();
        for &st in &[0usize, 1, 500, 40_000, 99_850] {
            let read = &g[st..st + 150];
            let res = m.map(read, &mut s);
            let p = &res.alns[0];
            assert_eq!(p.pos as usize, st);
            assert_eq!(p.nm, 0);
            assert_eq!((p.qs, p.qe), (0, 150));
        }
        // 25 bp deletion mid-read
        let mut r = g[50_000..50_075].to_vec();
        r.extend_from_slice(&g[50_100..50_175]);
        let res = m.map(&r, &mut s);
        let p = &res.alns[0];
        assert_eq!(p.pos, 50_000);
        assert!(p.cigar.iter().any(|c| c.op == b'D' && c.len == 25), "{:?}", p.cigar);
        check(&idx, p, &r);
    }

    /// A 120 bp unit R occurs 150 times (its minimizers are masked), so a read
    /// R+U chains only on the few seeds past R's end. Two loci carry R+U: one
    /// exact, one with 4 mismatches inside R. Both chain on identical seeds (a
    /// tie, < 30 % of the read); only base-level alignment of the tied chain
    /// finds the exact copy. A read from either copy must land on its own copy.
    #[test]
    fn short_read_in_masked_repeat_takes_exact_copy() {
        let r = synth(120, 11);
        let u = synth(25, 12);
        let bg = synth(400_000, 13);
        let mut r_mut = r.clone();
        for &i in &[15usize, 40, 65, 90] {
            r_mut[i] = if r_mut[i] == b'A' { b'C' } else { b'A' };
        }
        let mut g = Vec::new();
        let (mut at_mut, mut at_exact) = (0usize, 0usize);
        for c in 0..150usize {
            g.extend_from_slice(&bg[c * 2500..c * 2500 + 2400]);
            if c == 40 {
                at_mut = g.len();
                g.extend_from_slice(&r_mut);
                g.extend_from_slice(&u);
            } else if c == 110 {
                at_exact = g.len();
                g.extend_from_slice(&r);
                g.extend_from_slice(&u);
            } else {
                g.extend_from_slice(&r);
            }
        }
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("sr").unwrap());
        let mut s = Scratch::default();
        for &(st, rev) in &[(at_exact, false), (at_mut, false), (at_exact, true), (at_mut, true)] {
            let fwd = g[st..st + 145].to_vec();
            let read = if rev { revcomp(&fwd) } else { fwd };
            let res = m.map(&read, &mut s);
            let p = res.alns.iter().find(|a| a.kind == Kind::Primary).expect("mapped");
            assert_eq!((p.pos as usize, p.rev, p.nm), (st, rev, 0), "read from {st} (rev {rev})");
            check(&idx, p, &read);
        }
    }

    /// As above, but with eight 4-mismatch copies ahead of the exact one: more
    /// tied chains than are aligned as competitors. With secondaries requested
    /// (`-N`), the exact copy turns up among them and must become the primary.
    #[test]
    fn best_secondary_is_promoted_to_primary() {
        let r = synth(120, 21);
        let u = synth(25, 22);
        let bg = synth(400_000, 23);
        let mut g = Vec::new();
        let mut at_exact = 0usize;
        let mut mutated = 0u64;
        for c in 0..150usize {
            g.extend_from_slice(&bg[c * 2500..c * 2500 + 2400]);
            if (20..28).contains(&c) {
                let mut rm = r.clone();
                for (j, &i) in [10usize, 35, 60, 85].iter().enumerate() {
                    let i = i + (c - 20) % 5 + j;
                    rm[i] = if rm[i] == b'A' { b'C' } else { b'A' };
                }
                mutated += 1;
                g.extend_from_slice(&rm);
                g.extend_from_slice(&u);
            } else if c == 140 {
                at_exact = g.len();
                g.extend_from_slice(&r);
                g.extend_from_slice(&u);
            } else {
                g.extend_from_slice(&r);
            }
        }
        assert_eq!(mutated, 8);
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let mut o = MapOpts::preset("sr").unwrap();
        o.best_n = 20;
        let m = Mapper::new(&idx, o);
        let mut s = Scratch::default();
        let read = g[at_exact..at_exact + 145].to_vec();
        let res = m.map(&read, &mut s);
        let p = res.alns.iter().find(|a| a.kind == Kind::Primary).expect("mapped");
        assert_eq!((p.pos as usize, p.nm), (at_exact, 0));
        assert!(res.alns.iter().all(|a| a.kind == Kind::Primary || a.score <= p.score), "a secondary outscores the primary");
        check(&idx, p, &read);
    }

    /// A synthetic gene: exon1 [50000,50120) + GT…AG intron + exon2
    /// [52000,52200) + GT…AG intron + a 14-base exon3 [53000,53014) + GT…AG
    /// intron + exon4 [54000,54300). Exon ends are chosen so no junction can
    /// slide (exon1 ends in C, exon2 starts with T, …).
    fn gene() -> Vec<u8> {
        let mut g = synth(200_000, 41);
        let mut put = |at: usize, s: &[u8]| g[at..at + s.len()].copy_from_slice(s);
        put(50_119, b"C");
        put(50_120, b"GTAAGT");
        put(51_994, b"TTTCAG");
        put(52_000, b"T");
        put(52_199, b"C");
        put(52_200, b"GTGAGT");
        put(52_994, b"CTTCAG");
        put(53_000, b"T");
        put(53_013, b"C");
        put(53_014, b"GTAAGA");
        put(53_994, b"TCCCAG");
        put(54_000, b"T");
        g
    }
    fn exons(g: &[u8], parts: &[(usize, usize)]) -> Vec<u8> {
        parts.iter().flat_map(|&(a, b)| g[a..b].iter().copied()).collect()
    }
    fn introns(a: &Aln) -> Vec<(u64, u64)> {
        let (mut r, mut v) = (a.pos, Vec::new());
        for op in &a.cigar {
            match op.op {
                b'N' => {
                    v.push((r, r + op.len as u64));
                    r += op.len as u64;
                }
                b'=' | b'X' | b'D' | b'M' => r += op.len as u64,
                _ => {}
            }
        }
        v
    }
    fn check_spliced(idx: &MmIndex, a: &Aln, read: &[u8]) {
        let q: Vec<u8> = if a.rev { revcomp(read) } else { read.to_vec() };
        let mut buf = Vec::new();
        let off = idx.contigs[a.contig].off;
        idx.seq.fetch(off + a.pos, off + a.pos + a.rlen, &mut buf);
        let (mut i, mut j) = (a.qs, 0usize);
        for op in &a.cigar {
            match op.op {
                b'=' => {
                    assert_eq!(q[i..i + op.len as usize], buf[j..j + op.len as usize]);
                    i += op.len as usize;
                    j += op.len as usize;
                }
                b'X' => {
                    i += op.len as usize;
                    j += op.len as usize;
                }
                b'I' => i += op.len as usize,
                b'D' | b'N' => j += op.len as usize,
                _ => panic!(),
            }
        }
        assert_eq!((i, j as u64), (a.qe, a.rlen));
    }

    #[test]
    fn spliced_short_read_both_strands() {
        let g = gene();
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("splice:sr").unwrap());
        let mut s = Scratch::default();
        let fwd = exons(&g, &[(50_040, 50_120), (52_000, 52_070)]);
        for rev in [false, true] {
            let read = if rev { revcomp(&fwd) } else { fwd.clone() };
            let res = m.map(&read, &mut s);
            let p = res.alns.iter().find(|a| a.kind == Kind::Primary).expect("mapped");
            assert_eq!((p.pos, p.rev, p.qs, p.qe, p.nm), (50_040, rev, 0, 150, 0));
            assert_eq!(introns(p), vec![(50_120, 52_000)]);
            assert_eq!(p.strand, b'+');
            check_spliced(&idx, p, &read);
        }
        // the same read without --splice cannot cross the intron in one piece
        let plain = Mapper::new(&idx, MapOpts::preset("sr").unwrap());
        assert!(plain.map(&fwd, &mut s).alns.iter().all(|a| introns(a).is_empty()));
    }

    /// Exon3 is 14 bases: no 15-mer seeds it, so the chain jumps from exon2
    /// to exon4 and the hidden-exon search has to find it.
    #[test]
    fn hidden_short_exon_is_found() {
        let g = gene();
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("splice:sr").unwrap());
        let mut s = Scratch::default();
        let read = exons(&g, &[(52_130, 52_200), (53_000, 53_014), (54_000, 54_066)]);
        let res = m.map(&read, &mut s);
        let p = res.alns.iter().find(|a| a.kind == Kind::Primary).expect("mapped");
        assert_eq!(introns(p), vec![(52_200, 53_000), (53_014, 54_000)], "{:?}", p.cigar);
        assert_eq!((p.qs, p.qe, p.nm), (0, 150, 0));
        check_spliced(&idx, p, &read);
    }

    /// A read that overhangs exon1 by 3 bases cannot be chained across the
    /// intron; the junction learnt from another read rescues it.
    #[test]
    fn short_overhang_rescued_from_junction_db() {
        let g = gene();
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("splice:sr").unwrap());
        let mut s = Scratch::default();
        let anchored = exons(&g, &[(50_060, 50_120), (52_000, 52_090)]);
        let mut obs = Vec::new();
        m.observe(&m.map(&anchored, &mut s), &mut obs);
        assert_eq!(obs, vec![(50_120u64 << 32) | 52_000]);
        let db = JuncDb::build(&idx, obs.iter().map(|&k| (k, 2u32)), &m.opts.sp);
        assert_eq!(db.len(), 1);
        let read = exons(&g, &[(49_973, 50_120), (52_000, 52_003)]);
        let mut rm = m.map(&read, &mut s);
        assert!(m.rescue_candidate(&rm) || introns(&rm.alns[0]).is_empty());
        assert!(introns(&rm.alns[0]).is_empty());
        assert!(m.rescue(&read, &mut rm, &db, &mut s));
        let p = &rm.alns[0];
        assert_eq!(introns(p), vec![(50_120, 52_000)], "{:?}", p.cigar);
        assert_eq!((p.qs, p.qe, p.nm, p.strand), (0, 150, 0, b'+'));
        check_spliced(&idx, p, &read);
        // same from the other side: 2 bases of exon2's end, then exon... (left end)
        let read = exons(&g, &[(50_118, 50_120), (52_000, 52_148)]);
        let mut rm = m.map(&read, &mut s);
        m.rescue(&read, &mut rm, &db, &mut s);
        let p = &rm.alns[0];
        assert_eq!((p.pos, introns(p)), (50_118, vec![(50_120, 52_000)]), "{:?}", p.cigar);
        check_spliced(&idx, p, &read);
    }

    /// A nanopore-like cDNA read (≈4 % errors) across three introns.
    #[test]
    fn spliced_long_read_with_errors() {
        let g = gene();
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("splice").unwrap());
        let mut s = Scratch::default();
        let fwd = exons(&g, &[(49_700, 50_120), (52_000, 52_200), (53_000, 53_014), (54_000, 54_300)]);
        let mut z = 7u64;
        let mut rnd = |n: u64| {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (z >> 33) % n
        };
        let mut r = Vec::new();
        for (i, &c) in fwd.iter().enumerate() {
            // keep 12 bases around each junction clean (read positions 420, 620, 634)
            let near = [420usize, 620, 634].iter().any(|&j| i + 6 >= j && i < j + 6);
            match if near { 99 } else { rnd(100) } {
                0 | 1 => r.push(b"ACGT"[rnd(4) as usize]),
                2 => {}
                3 => {
                    r.push(c);
                    r.push(b"ACGT"[rnd(4) as usize]);
                }
                _ => r.push(c),
            }
        }
        let res = m.map(&r, &mut s);
        let p = res.alns.iter().find(|a| a.kind == Kind::Primary).expect("mapped");
        assert_eq!(introns(p)[..2], [(50_120, 52_000), (52_200, 53_000)], "{:?}", p.cigar);
        assert_eq!(p.strand, b'+');
        check_spliced(&idx, p, &r);
    }

    #[test]
    fn readmap_encode_roundtrip() {
        let g = gene();
        let idx = MmIndex::build(vec![("c".into(), g.clone())], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("splice:sr").unwrap());
        let mut s = Scratch::default();
        let rm = m.map(&revcomp(&exons(&g, &[(50_040, 50_120), (52_000, 52_070)])), &mut s);
        let mut b = Vec::new();
        rm.encode(&mut b);
        let (back, used) = ReadMap::decode(&b).unwrap();
        assert_eq!(used, b.len());
        assert_eq!(back.qlen, rm.qlen);
        for (x, y) in rm.alns.iter().zip(&back.alns) {
            assert_eq!((x.contig, x.pos, x.rev, x.qs, x.qe, x.nm, x.score, x.mapq, x.kind, x.rlen, x.strand), (y.contig, y.pos, y.rev, y.qs, y.qe, y.nm, y.score, y.mapq, y.kind, y.rlen, y.strand));
            assert_eq!(x.cigar, y.cigar);
        }
        assert!(ReadMap::decode(&b[..b.len() - 1]).is_none());
    }

    #[test]
    fn junk_read_unmapped_fast() {
        let g = synth(100_000, 3);
        let idx = MmIndex::build(vec![("c".into(), g)], BuildOpts::default());
        let m = Mapper::new(&idx, MapOpts::preset("ont").unwrap());
        let mut s = Scratch::default();
        let junk = synth(20_000, 777);
        assert!(m.map(&junk, &mut s).alns.is_empty());
    }
}
