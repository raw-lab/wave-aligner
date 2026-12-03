//! Wave v2 compact minimizer index (`.wav2`).
//!
//! Layout (all arrays are flat, no hash tables):
//!
//! * **Reference** — 2-bit packed (4 bases/byte) with non-ACGT runs kept as
//!   exception intervals, so N-runs and IUPAC codes round-trip exactly.
//! * **Keys** — every distinct canonical minimizer hash. The hash is an
//!   *invertible* mix of the 2k-bit k-mer code, so for k = 15 a hash is 30 bits
//!   and two different k-mers never collide. Keys are sorted; the top `dbits`
//!   bits address a directory and only the low residual bits are stored (u8/u16/
//!   u32 chosen to minimise directory + residual bytes).
//! * **Occurrence counts** — one byte per key (255 = see overflow table) plus a
//!   u64 position offset every 32 keys; the offset of any key is the block offset
//!   plus a ≤31-byte prefix sum. This replaces a 4-byte-per-key offset array.
//! * **Positions** — u32 global reference coordinate of each occurrence (k-mer
//!   start) plus one strand bit per occurrence.
//!
//! At k=15, w=10 the resident index is ≈ 5.5 bytes per reference base sampled
//! (2/(w+1) of bases), i.e. ~0.25 byte/base + 0.25 byte/base of packed sequence:
//! ≈ 1.4 GB for chr1+21+22 scale × 10 … ~3.7 GB for a 3.1 Gb genome, versus ~7 GB
//! for a hash-table index of the same sampling.
//!
//! The build is partitioned over the hash space: each pass sketches the whole
//! reference but keeps only minimizers whose hash falls in the pass's slice, so
//! build memory is bounded by one slice's (hash,pos) pairs instead of all of them.
//! References are limited to 2^32 − 1 bases per index (T2T-CHM13 is 3.1 Gb); the
//! same limit as minimap2's default `-I 4G` index batch.

use rayon::prelude::*;
use std::io::{Read, Write};

/// Largest supported k (2k + 33 bits must fit the u64 build sort key).
pub const MAX_K: usize = 15;
const MAGIC: &[u8; 4] = b"WAV2";
const VERSION: u32 = 2;

/// ASCII → 2-bit code (A0 C1 G2 T3), everything else 4.
pub static NT4: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b'a' as usize] = 0;
    t[b'c' as usize] = 1;
    t[b'g' as usize] = 2;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t
};

/// Invertible integer hash restricted to `mask` (2k bits): a bijection on
/// `[0, 2^2k)`, so distinct k-mers have distinct hashes (Thomas Wang's mix).
#[inline(always)]
pub fn hash_kmer(mut key: u64, mask: u64) -> u64 {
    key = (!key).wrapping_add(key << 21) & mask;
    key ^= key >> 24;
    key = (key.wrapping_add(key << 3)).wrapping_add(key << 8) & mask;
    key ^= key >> 14;
    key = (key.wrapping_add(key << 2)).wrapping_add(key << 4) & mask;
    key ^= key >> 28;
    key = key.wrapping_add(key << 31) & mask;
    key
}

/// One minimizer: canonical hash, k-mer start, and whether the canonical k-mer
/// is the reverse complement of the sequence at `pos`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mini {
    pub h: u32,
    pub pos: u32,
    pub rev: bool,
}

/// Reusable scratch for [`sketch_into`].
#[derive(Default)]
pub struct SketchBuf {
    codes: Vec<u8>,
    fw: Vec<u32>,
    rc: Vec<u32>,
    keys: Vec<u64>,
    pre: Vec<u64>,
    suf: Vec<u64>,
    win: Vec<u64>,
}

/// (w,k)-minimizers of `seq` in position order. A k-mer containing a non-ACGT
/// base is never selected and resets the window. Ties keep the leftmost k-mer;
/// a minimizer is emitted once when it becomes the window minimum.
///
/// Block algorithm: each ACGT run is cut into tiles; per tile the canonical
/// k-mer hashes are computed in one branch-free pass, and the window minima
/// come from van Herk/Gil-Werman prefix/suffix minima over blocks of `w` keys,
/// where a key is `hash << 32 | index << 1 | strand`, so a plain integer
/// minimum is the leftmost minimal k-mer. The hot loops are compiled twice and
/// the AVX2 build is used when the CPU has it.
pub fn sketch_into(seq: &[u8], k: usize, w: usize, buf: &mut SketchBuf, out: &mut Vec<Mini>) {
    out.clear();
    sketch_core::<false, _>(seq, k, w, buf, |m| out.push(m));
}

/// As [`sketch_into`] but over 2-bit codes (0..3, ≥4 = ambiguous), e.g. from
/// [`PackedSeq::fetch_codes`] — skips the ASCII round-trip during index build.
pub fn sketch_codes_into(codes: &[u8], k: usize, w: usize, buf: &mut SketchBuf, out: &mut Vec<Mini>) {
    out.clear();
    sketch_core::<true, _>(codes, k, w, buf, |m| out.push(m));
}

/// As [`sketch_codes_into`] but hands each minimizer to `emit` instead of
/// collecting them.
pub fn sketch_codes_each<F: FnMut(Mini)>(codes: &[u8], k: usize, w: usize, buf: &mut SketchBuf, emit: F) {
    sketch_core::<true, _>(codes, k, w, buf, emit);
}

const SKETCH_TILE: usize = 1 << 12;

fn sketch_core<const CODES: bool, F: FnMut(Mini)>(seq: &[u8], k: usize, w: usize, buf: &mut SketchBuf, mut emit: F) {
    debug_assert!(k >= 3 && k <= MAX_K && w >= 1);
    let SketchBuf { codes: cbuf, fw, rc, keys, pre, suf, win } = buf;
    let codes: &[u8] = if CODES {
        seq
    } else {
        cbuf.clear();
        cbuf.extend(seq.iter().map(|&b| NT4[b as usize]));
        cbuf
    };
    let n = codes.len();
    let mut last = u64::MAX;
    let mut i = 0usize;
    let mut sc = TileScratch { fw, rc, keys, pre, suf, win };
    while i < n {
        while i < n && codes[i] >= 4 {
            i += 1;
        }
        let a = i;
        while i < n && codes[i] < 4 {
            i += 1;
        }
        if i - a + 1 >= k + w {
            let run = &codes[a..i];
            let nwin = run.len() + 2 - k - w; // full windows
            let mut j0 = 0usize;
            while j0 < nwin {
                let j1 = (j0 + SKETCH_TILE).min(nwin);
                let ne = tile_minima(run, j0, j1, k, w, &mut sc, &mut last);
                for &mn in &sc.win[..ne] {
                    emit(Mini { h: (mn >> 32) as u32, pos: (a as u64 + ((mn >> 1) & 0x7FFF_FFFF)) as u32, rev: mn & 1 == 1 });
                }
                j0 = j1;
            }
        }
    }
}

struct TileScratch<'a> {
    fw: &'a mut Vec<u32>,
    rc: &'a mut Vec<u32>,
    keys: &'a mut Vec<u64>,
    pre: &'a mut Vec<u64>,
    suf: &'a mut Vec<u64>,
    win: &'a mut Vec<u64>,
}

/// Window minima of windows `[j0, j1)` of one plain-ACGT run: writes the keys
/// to emit (deduplicated, in order) to `sc.win[..ret]`. `last` is the run-local
/// index of the last emitted minimizer. Written as plain loops over arrays so
/// the compiler vectorises the hashing (32-bit lanes) on any x86-64.
#[inline]
fn tile_minima(run: &[u8], j0: usize, j1: usize, k: usize, w: usize, sc: &mut TileScratch, last: &mut u64) -> usize {
    let mask: u32 = ((1u64 << (2 * k)) - 1) as u32;
    let shift = 2 * (k - 1);
    let nw = j1 - j0;
    let m = nw + w - 1; // k-mers [j0, j0 + m)
    sc.fw.resize(m, 0);
    sc.rc.resize(m, 0);
    sc.keys.resize(m, 0);
    sc.pre.resize(m, 0);
    sc.suf.resize(m, 0);
    sc.win.resize(nw, 0);
    // rolling forward / reverse-complement codes (serial, a few ops per base)
    let (mut f, mut r) = (0u32, 0u32);
    for &c in &run[j0..j0 + k - 1] {
        let c = c as u32;
        f = ((f << 2) | c) & mask;
        r = (r >> 2) | ((3 ^ c) << shift);
    }
    let src = &run[j0 + k - 1..j0 + k - 1 + m];
    for ((&c, fo), ro) in src.iter().zip(sc.fw.iter_mut()).zip(sc.rc.iter_mut()) {
        let c = c as u32;
        f = ((f << 2) | c) & mask;
        r = (r >> 2) | ((3 ^ c) << shift);
        *fo = f;
        *ro = r;
    }
    // canonical hash keys: independent per k-mer, vectorisable
    let base = (j0 as u64) << 1;
    for (t, ((&f, &r), ko)) in sc.fw.iter().zip(sc.rc.iter()).zip(sc.keys.iter_mut()).enumerate() {
        let rv = r < f;
        let h = if f == r { u32::MAX } else { hash32(if rv { r } else { f }, mask) };
        *ko = ((h as u64) << 32) | (base + ((t as u64) << 1)) | rv as u64;
    }
    // prefix / suffix minima over blocks of w
    for ((kb, pb), sb) in sc.keys.chunks(w).zip(sc.pre.chunks_mut(w)).zip(sc.suf.chunks_mut(w)) {
        let mut acc = u64::MAX;
        for (&x, p) in kb.iter().zip(pb.iter_mut()) {
            acc = acc.min(x);
            *p = acc;
        }
        acc = u64::MAX;
        for (&x, s) in kb.iter().zip(sb.iter_mut()).rev() {
            acc = acc.min(x);
            *s = acc;
        }
    }
    // window minima, then branch-free dedupe of consecutive equal minimizers
    for ((o, &s), &p) in sc.win.iter_mut().zip(sc.suf.iter()).zip(sc.pre[w - 1..].iter()) {
        *o = s.min(p);
    }
    let mut lastp = *last;
    let mut ne = 0usize;
    for j in 0..nw {
        let mn = sc.win[j];
        let p = (mn >> 1) & 0x7FFF_FFFF;
        let real = (mn >> 32) != u32::MAX as u64;
        sc.win[ne] = mn;
        let take = real & (p != lastp);
        ne += take as usize;
        lastp = if real { p } else { lastp };
    }
    *last = lastp;
    ne
}

/// [`hash_kmer`] in 32-bit arithmetic: identical for 2k ≤ 32 because every
/// masked step depends only on the low 2k bits.
#[inline(always)]
fn hash32(mut key: u32, mask: u32) -> u32 {
    key = (!key).wrapping_add(key << 21) & mask;
    key ^= key >> 24;
    key = (key.wrapping_add(key << 3)).wrapping_add(key << 8) & mask;
    key ^= key >> 14;
    key = (key.wrapping_add(key << 2)).wrapping_add(key << 4) & mask;
    key ^= key >> 28;
    key.wrapping_add(key << 31) & mask
}

/// Canonical hash and strand of the k-mer starting at global `g` of a 2-bit
/// packed array (base `g` in bits `2(g&3)` of byte `g>>2`). The k-mer must be
/// plain ACGT, as every minimizer is.
#[inline(always)]
fn canon_hash_at(packed: &[u8], g: u64, k: usize, mask: u64) -> (u32, bool) {
    let b = (g >> 2) as usize;
    let word = if b + 8 <= packed.len() {
        u64::from_le_bytes(packed[b..b + 8].try_into().unwrap())
    } else {
        let mut t = [0u8; 8];
        t[..packed.len() - b].copy_from_slice(&packed[b..]);
        u64::from_le_bytes(t)
    };
    let raw = (word >> ((g & 3) << 1)) & mask; // base i at bits 2i
    let rc = raw ^ mask; // reverse complement in sketch order
    // forward code (first base in the high bits): reverse the 2-bit groups
    let mut x = raw;
    x = ((x >> 2) & 0x3333_3333_3333_3333) | ((x & 0x3333_3333_3333_3333) << 2);
    x = ((x >> 4) & 0x0F0F_0F0F_0F0F_0F0F) | ((x & 0x0F0F_0F0F_0F0F_0F0F) << 4);
    let fwd = x.swap_bytes() >> (64 - 2 * k);
    let rv = rc < fwd;
    (hash_kmer(if rv { rc } else { fwd }, mask) as u32, rv)
}

/// Convenience wrapper allocating its own scratch.
pub fn sketch(seq: &[u8], k: usize, w: usize) -> Vec<Mini> {
    let mut b = SketchBuf::default();
    let mut v = Vec::new();
    sketch_into(seq, k, w, &mut b, &mut v);
    v
}

// ---------------------------------------------------------------------------
// Packed reference
// ---------------------------------------------------------------------------

/// 2-bit packed concatenated reference with exact non-ACGT restoration.
#[derive(Clone, Default)]
pub struct PackedSeq {
    packed: Vec<u8>,
    len: u64,
    /// Sorted, non-overlapping `(start, end, byte)` runs of non-ACGT bytes.
    exc: Vec<(u64, u64, u8)>,
}

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

/// ASCII → 2-bit code for the *reference*: ACGT/acgt only. U/u and every other
/// byte are kept verbatim as exceptions so the sequence round-trips exactly.
static PACK2: [u8; 256] = {
    let mut t = [4u8; 256];
    t[b'A' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b'a' as usize] = 0;
    t[b'c' as usize] = 1;
    t[b'g' as usize] = 2;
    t[b't' as usize] = 3;
    t
};

impl PackedSeq {
    pub fn len(&self) -> u64 {
        self.len
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    /// Append upper-cased bases; returns how many were plain ACGT.
    pub fn push(&mut self, seq: &[u8]) -> u64 {
        let start = self.len;
        let need = ((start + seq.len() as u64) as usize).div_ceil(4);
        if self.packed.len() < need {
            if self.packed.capacity() < need {
                // grow by 1/8 rather than doubling: a 3 Gb reference must not
                // reserve 1.5 GB for its 0.78 GB of packed bases
                let extra = (need - self.packed.len()).max(self.packed.capacity() / 8);
                self.packed.reserve_exact(extra);
            }
            self.packed.resize(need, 0);
        }
        let n = seq.len();
        let mut acgt = 0u64;
        let mut i = 0usize;
        while i < n {
            let g = start + i as u64;
            if g & 3 == 0 && i + 4 <= n {
                let (c0, c1, c2, c3) = (PACK2[seq[i] as usize], PACK2[seq[i + 1] as usize], PACK2[seq[i + 2] as usize], PACK2[seq[i + 3] as usize]);
                if (c0 | c1 | c2 | c3) < 4 {
                    // the byte is fresh (zero), so assign all four bases at once
                    self.packed[(g >> 2) as usize] = c0 | (c1 << 2) | (c2 << 4) | (c3 << 6);
                    i += 4;
                    acgt += 4;
                    continue;
                }
            }
            let c = PACK2[seq[i] as usize];
            if c < 4 {
                self.packed[(g >> 2) as usize] |= c << ((g & 3) << 1);
                i += 1;
                acgt += 1;
            } else {
                let b = seq[i].to_ascii_uppercase();
                let s = i;
                while i < n && seq[i].to_ascii_uppercase() == b {
                    i += 1;
                }
                // merge with a directly preceding identical run
                let gs = start + s as u64;
                let ge = start + i as u64;
                match self.exc.last_mut() {
                    Some(last) if last.1 == gs && last.2 == b => last.1 = ge,
                    _ => self.exc.push((gs, ge, b)),
                }
            }
        }
        self.len += n as u64;
        acgt
    }
    /// Unpack global `[g0, g1)` as upper-case ASCII into `buf` (cleared first).
    pub fn fetch(&self, g0: u64, g1: u64, buf: &mut Vec<u8>) {
        buf.clear();
        if g1 <= g0 {
            return;
        }
        buf.reserve((g1 - g0) as usize);
        for g in g0..g1 {
            let code = (self.packed[(g >> 2) as usize] >> ((g & 3) << 1)) & 3;
            buf.push(BASES[code as usize]);
        }
        let mut j = self.exc.partition_point(|&(_, e, _)| e <= g0);
        while j < self.exc.len() {
            let (xs, xe, byte) = self.exc[j];
            if xs >= g1 {
                break;
            }
            for p in xs.max(g0)..xe.min(g1) {
                buf[(p - g0) as usize] = byte;
            }
            j += 1;
        }
    }
    /// Unpack global `[g0, g1)` as 2-bit codes (non-ACGT → 4) into `buf`.
    pub fn fetch_codes(&self, g0: u64, g1: u64, buf: &mut Vec<u8>) {
        buf.clear();
        if g1 <= g0 {
            return;
        }
        buf.resize((g1 - g0) as usize, 0);
        let mut g = g0;
        let mut o = 0usize;
        while g < g1 && g & 3 != 0 {
            buf[o] = (self.packed[(g >> 2) as usize] >> ((g & 3) << 1)) & 3;
            g += 1;
            o += 1;
        }
        let nb = ((g1 - g) / 4) as usize;
        let b0 = (g >> 2) as usize;
        for (dst, &byte) in buf[o..o + 4 * nb].chunks_exact_mut(4).zip(&self.packed[b0..b0 + nb]) {
            dst[0] = byte & 3;
            dst[1] = (byte >> 2) & 3;
            dst[2] = (byte >> 4) & 3;
            dst[3] = byte >> 6;
        }
        g += 4 * nb as u64;
        o += 4 * nb;
        while g < g1 {
            buf[o] = (self.packed[(g >> 2) as usize] >> ((g & 3) << 1)) & 3;
            g += 1;
            o += 1;
        }
        let mut j = self.exc.partition_point(|&(_, e, _)| e <= g0);
        while j < self.exc.len() {
            let (xs, xe, _) = self.exc[j];
            if xs >= g1 {
                break;
            }
            for v in &mut buf[(xs.max(g0) - g0) as usize..(xe.min(g1) - g0) as usize] {
                *v = 4;
            }
            j += 1;
        }
    }
    pub fn heap_bytes(&self) -> usize {
        self.packed.capacity() + self.exc.capacity() * 24
    }
}

// ---------------------------------------------------------------------------
// Index
// ---------------------------------------------------------------------------

/// Residual key storage (low bits of each sorted hash).
#[derive(Clone)]
enum Keys {
    U8(Vec<u8>),
    U16(Vec<u16>),
    U32(Vec<u32>),
}

impl Keys {
    fn len(&self) -> usize {
        match self {
            Keys::U8(v) => v.len(),
            Keys::U16(v) => v.len(),
            Keys::U32(v) => v.len(),
        }
    }
    fn push(&mut self, x: u32) {
        match self {
            Keys::U8(v) => v.push(x as u8),
            Keys::U16(v) => v.push(x as u16),
            Keys::U32(v) => v.push(x),
        }
    }
    /// Index of `x` within sorted `[lo, hi)`, if present.
    #[inline]
    fn find(&self, lo: usize, hi: usize, x: u32) -> Option<usize> {
        match self {
            Keys::U8(v) => v[lo..hi].binary_search(&(x as u8)).ok().map(|i| lo + i),
            Keys::U16(v) => v[lo..hi].binary_search(&(x as u16)).ok().map(|i| lo + i),
            Keys::U32(v) => v[lo..hi].binary_search(&x).ok().map(|i| lo + i),
        }
    }
    fn width(&self) -> u8 {
        match self {
            Keys::U8(_) => 1,
            Keys::U16(_) => 2,
            Keys::U32(_) => 4,
        }
    }
    fn bytes(&self) -> usize {
        self.len() * self.width() as usize
    }
}

/// Reference contig.
#[derive(Clone, Debug)]
pub struct Contig {
    pub name: String,
    pub len: u64,
    /// Global offset of the contig in the concatenated reference.
    pub off: u64,
}

/// Build-time options.
#[derive(Clone, Copy, Debug)]
pub struct BuildOpts {
    pub k: usize,
    pub w: usize,
    /// Upper bound on (hash,pos) pairs held per build pass (bounds build RAM).
    pub max_pairs_per_pass: usize,
}

impl Default for BuildOpts {
    fn default() -> Self {
        BuildOpts { k: 15, w: 10, max_pairs_per_pass: 80 << 20 }
    }
}

/// The compact minimizer index plus packed reference.
pub struct MmIndex {
    pub k: usize,
    pub w: usize,
    pub contigs: Vec<Contig>,
    pub seq: PackedSeq,
    dbits: u32,
    rbits: u32,
    dir: Vec<u32>,
    keys: Keys,
    /// Per 24-key block: base position offset + saturating per-key counts, in
    /// one 32-byte-aligned record so an offset costs a single cache line.
    blocks: Vec<Blk>,
    ovf: Vec<(u32, u32)>,
    n_keys: usize,
    /// Positions; `(gpos << 1) | rev` when `packed`, else plain `gpos`, each
    /// stored in just the bits the reference length needs (27 for a 47 Mb
    /// chromosome instead of 32).
    pos: PosArr,
    packed: bool,
    /// Strand bits (only when `!packed`, i.e. references ≥ 2^31 bases).
    strand: Vec<u64>,
}

const BKEYS: usize = 24;

#[derive(Clone, Copy, Default)]
#[repr(C, align(32))]
struct Blk {
    base: u64,
    cnt: [u8; BKEYS],
}

/// One reference occurrence of a minimizer.
#[derive(Clone, Copy, Debug)]
pub struct Hit {
    /// Global reference coordinate of the k-mer start.
    pub gpos: u32,
    /// Canonical k-mer is the reverse complement of the reference at `gpos`.
    pub rev: bool,
}

/// Choose directory bits: the smallest directory + residual footprint whose
/// average bucket stays within ~16 residual bytes (one cache line per probe).
fn choose_dbits(two_k: u32, nkeys: usize) -> (u32, u32) {
    let n = nkeys.max(1) as f64;
    let mut best: Option<(f64, u32)> = None;
    for d in 4..=two_k.min(28) {
        let r = two_k - d;
        let rb = if r <= 8 { 1.0 } else if r <= 16 { 2.0 } else { 4.0 };
        let per_bucket = n / (1u64 << d) as f64 * rb;
        if per_bucket > 16.0 {
            continue;
        }
        let cost = 4.0 * (1u64 << d) as f64 + n * rb;
        if best.map_or(true, |(c, _)| cost < c) {
            best = Some((cost, d));
        }
    }
    let d = best.map(|x| x.1).unwrap_or(two_k.min(28));
    (d, two_k - d)
}

/// Minimizer-hash bins of the single-sketch build (one nibble per minimizer).
const NBIN: usize = 16;
/// HyperLogLog registers used to estimate the distinct-minimizer count.
const HLL_P: u32 = 12;

/// Bin boundaries at the quantiles of the minimizer-hash distribution. For a
/// random sequence the hash of a selected (w,k)-minimizer, scaled to x ∈ [0,1),
/// has CDF G(x) = 1 − (1−x)^w · (1 + (w−1)x/2): a k-mer is selected iff it is
/// the minimum of at least one of the w windows containing it. Real genomes
/// deviate (repeats); bins are only a partition, their exact sizes are counted.
fn bin_bounds(two_k: u32, w: usize) -> [u32; NBIN - 1] {
    let wf = w as f64;
    let g = |x: f64| 1.0 - (1.0 - x).powf(wf) * (1.0 + (wf - 1.0) * x / 2.0);
    let space = (1u64 << two_k) as f64;
    let mut t = [0u32; NBIN - 1];
    for (b, slot) in t.iter_mut().enumerate() {
        let q = (b + 1) as f64 / NBIN as f64;
        let (mut lo, mut hi) = (0.0f64, 1.0f64);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if g(mid) < q {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        *slot = (hi * space).min(space - 1.0) as u32;
    }
    t
}

#[inline(always)]
fn bin_of(h: u32, bounds: &[u32; NBIN - 1]) -> usize {
    bounds.iter().map(|&b| (h >= b) as usize).sum()
}

#[inline(always)]
fn hll_add(reg: &mut [u8], h: u32) {
    // minimizer hashes are skewed low, so re-mix before taking register/rank bits
    let mut x = h as u64 ^ 0x9E37_79B9_7F4A_7C15;
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^= x >> 31;
    let j = (x >> (64 - HLL_P)) as usize;
    let rank = ((x << HLL_P) | (1u64 << (HLL_P - 1))).leading_zeros() as u8 + 1;
    if rank > reg[j] {
        reg[j] = rank;
    }
}

fn hll_estimate(reg: &[u8]) -> f64 {
    let m = reg.len() as f64;
    let alpha = 0.7213 / (1.0 + 1.079 / m);
    let sum: f64 = reg.iter().map(|&r| 2f64.powi(-(r as i32))).sum();
    let e = alpha * m * m / sum;
    let zeros = reg.iter().filter(|&&r| r == 0).count();
    if e <= 2.5 * m && zeros > 0 {
        m * (m / zeros as f64).ln() // linear counting for small sets
    } else {
        e
    }
}

/// Per-chunk result of the sketch pass.
struct ChunkSketch {
    /// bytes used in the chunk's region of the minimizer log
    used: usize,
    bins: [u64; NBIN],
    hll: Vec<u8>,
}

/// Walk one chunk's combined minimizer log: `f(contig-local position, bin)`.
#[inline]
fn walk_log<F: FnMut(u64, usize)>(region: &[u8], start: u64, mut f: F) {
    let mut p = start;
    let mut q = 0usize;
    while q < region.len() {
        let byte = region[q];
        q += 1;
        let mut d = (byte & 15) as u64;
        if d == 15 {
            d = u32::from_le_bytes(region[q..q + 4].try_into().unwrap()) as u64;
            q += 4;
        }
        p += d;
        f(p, (byte >> 4) as usize);
    }
}

/// Stable LSD radix sort of `(hash << 33 | pos << 1 | strand)` pairs by hash,
/// hashes known to lie in `[lo, hi)`. Scratch is two `u32` arrays at least as
/// long as `v`: `ta` holds `hash << 1 | strand`, `tb` the position. Digits have
/// ≤ 11 bits; each digit is scattered by two threads, the first half of the
/// input before the second, so equal hashes keep their (position) order. Each
/// thread writes through its own disjoint sub-slices of the output — one per
/// bucket — so the scatter needs no shared mutable state.
fn radix_sort_hash(v: &mut [u64], ta: &mut [u32], tb: &mut [u32], lo: u32, hi: u32) {
    let n = v.len();
    if n < 2 {
        return;
    }
    let (ta, tb) = (&mut ta[..n], &mut tb[..n]);
    let span = (hi - lo).max(2) as u64;
    let bits = 64 - (span - 1).leading_zeros();
    let ndig = bits.div_ceil(11).max(1);
    let dbits = bits.div_ceil(ndig);
    let nbk = 1usize << dbits;
    let dmask = (nbk - 1) as u32;
    let half = n / 2;
    let key64 = move |x: u64| (x >> 33) as u32 - lo;
    let key32 = move |a: u32| (a >> 1) - lo;
    let mut in_v = true;
    for d in 0..ndig {
        let sh = dbits * d;
        let dig = move |k: u32| ((k >> sh) & dmask) as usize;
        // bucket sizes of each half in the current order
        let count = |keys: &mut dyn Iterator<Item = u32>| {
            let mut c = vec![0usize; nbk];
            for k in keys {
                c[dig(k)] += 1;
            }
            c
        };
        let (c0, c1) = if in_v {
            let (a, b) = v.split_at(half);
            rayon::join(|| count(&mut a.iter().map(|&x| key64(x))), || count(&mut b.iter().map(|&x| key64(x))))
        } else {
            let (a, b) = ta.split_at(half);
            rayon::join(|| count(&mut a.iter().map(|&x| key32(x))), || count(&mut b.iter().map(|&x| key32(x))))
        };
        if in_v {
            // v → (ta, tb)
            let (mut oa, mut ob) = (Vec::with_capacity(nbk), Vec::with_capacity(nbk));
            let (mut oa1, mut ob1) = (Vec::with_capacity(nbk), Vec::with_capacity(nbk));
            let (mut ra, mut rb) = (&mut ta[..], &mut tb[..]);
            for b in 0..nbk {
                let (x, y) = std::mem::take(&mut ra).split_at_mut(c0[b]);
                let (z, t) = y.split_at_mut(c1[b]);
                oa.push(x);
                oa1.push(z);
                ra = t;
                let (x, y) = std::mem::take(&mut rb).split_at_mut(c0[b]);
                let (z, t) = y.split_at_mut(c1[b]);
                ob.push(x);
                ob1.push(z);
                rb = t;
            }
            let scatter = |src: &[u64], oa: &mut [&mut [u32]], ob: &mut [&mut [u32]]| {
                let mut cur = vec![0usize; nbk];
                for &x in src {
                    let b = dig(key64(x));
                    let i = cur[b];
                    cur[b] += 1;
                    oa[b][i] = (((x >> 33) as u32) << 1) | (x & 1) as u32;
                    ob[b][i] = (x >> 1) as u32;
                }
            };
            let (s0, s1) = v.split_at(half);
            rayon::join(|| scatter(s0, &mut oa, &mut ob), || scatter(s1, &mut oa1, &mut ob1));
        } else {
            // (ta, tb) → v
            let (mut o0, mut o1) = (Vec::with_capacity(nbk), Vec::with_capacity(nbk));
            let mut rv = &mut v[..];
            for b in 0..nbk {
                let (x, y) = std::mem::take(&mut rv).split_at_mut(c0[b]);
                let (z, t) = y.split_at_mut(c1[b]);
                o0.push(x);
                o1.push(z);
                rv = t;
            }
            let scatter = |sa: &[u32], sb: &[u32], o: &mut [&mut [u64]]| {
                let mut cur = vec![0usize; nbk];
                for (&a, &p) in sa.iter().zip(sb) {
                    let b = dig(key32(a));
                    let i = cur[b];
                    cur[b] += 1;
                    o[b][i] = (((a >> 1) as u64) << 33) | ((p as u64) << 1) | (a & 1) as u64;
                }
            };
            let (a0, a1) = ta.split_at(half);
            let (b0, b1) = tb.split_at(half);
            rayon::join(|| scatter(a0, b0, &mut o0), || scatter(a1, b1, &mut o1));
        }
        in_v = !in_v;
    }
    if !in_v {
        for ((x, &a), &p) in v.iter_mut().zip(ta.iter()).zip(tb.iter()) {
            *x = (((a >> 1) as u64) << 33) | ((p as u64) << 1) | (a & 1) as u64;
        }
    }
}

impl MmIndex {
    /// Build from `(name, sequence)` records.
    pub fn build<I>(records: I, opts: BuildOpts) -> Self
    where
        I: IntoIterator<Item = (String, Vec<u8>)>,
    {
        Self::check_opts(&opts);
        let t_read = std::time::Instant::now();
        let mut seq = PackedSeq::default();
        let mut contigs = Vec::new();
        for (name, s) in records {
            let off = seq.len();
            seq.push(&s);
            contigs.push(Contig { name, len: s.len() as u64, off });
        }
        if std::env::var_os("WAVE_PROF").is_some() {
            eprintln!("[prof-build] read+pack {:.2}s", t_read.elapsed().as_secs_f64());
        }
        Self::build_from_packed(seq, contigs, opts)
    }

    /// Build from a FASTA stream (plain or already decompressed), packing the
    /// sequence as it is read: no per-contig copy of the text is ever held.
    /// `size_hint` (bases, e.g. the file size) only pre-sizes the packed array.
    /// Contig names are the header up to the first whitespace.
    pub fn build_fasta<R: std::io::BufRead>(mut r: R, size_hint: u64, opts: BuildOpts) -> std::io::Result<Self> {
        Self::check_opts(&opts);
        let t_read = std::time::Instant::now();
        let mut seq = PackedSeq::default();
        seq.packed.reserve_exact((size_hint as usize).div_ceil(4));
        let mut contigs: Vec<Contig> = Vec::new();
        let mut cur: Option<(String, u64)> = None;
        let mut line: Vec<u8> = Vec::with_capacity(1 << 16);
        loop {
            line.clear();
            if r.read_until(b'\n', &mut line)? == 0 {
                break;
            }
            let mut l = &line[..];
            while let Some((&c, rest)) = l.split_last() {
                if c.is_ascii_whitespace() {
                    l = rest;
                } else {
                    break;
                }
            }
            if l.first() == Some(&b'>') {
                if let Some((name, off)) = cur.take() {
                    contigs.push(Contig { name, len: seq.len() - off, off });
                }
                let name = l[1..].split(|c| c.is_ascii_whitespace()).next().unwrap_or(&[]);
                cur = Some((String::from_utf8_lossy(name).into_owned(), seq.len()));
            } else if cur.is_some() {
                seq.push(l);
            } else if !l.is_empty() {
                return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "expected a FASTA header ('>')"));
            }
        }
        if let Some((name, off)) = cur.take() {
            contigs.push(Contig { name, len: seq.len() - off, off });
        }
        if std::env::var_os("WAVE_PROF").is_some() {
            eprintln!("[prof-build] read+pack {:.2}s", t_read.elapsed().as_secs_f64());
        }
        Ok(Self::build_from_packed(seq, contigs, opts))
    }

    fn check_opts(opts: &BuildOpts) {
        assert!(opts.k >= 5 && opts.k <= MAX_K, "k must be in 5..={MAX_K}");
        assert!(opts.w >= 1 && opts.w < 256, "w must be in 1..256");
    }

    /// Single-sketch build.
    ///
    /// 1. The reference is sketched **once**, in parallel 4 Mb chunks. Each
    ///    minimizer is logged as one byte — hash bin (high nibble) and distance
    ///    to the previous minimizer (low nibble; 15 = a u32 distance follows) —
    ///    into the chunk's own region of a zero-initialised arena, so only the
    ///    bytes written are ever resident (≈ 2/(w+1) byte per base).
    /// 2. Bins are grouped into passes of at most `max_pairs_per_pass` pairs.
    ///    A pass replays the log, re-reads the k-mer of each minimizer in its
    ///    bins from the 2-bit reference, sorts the `(hash, pos)` pairs and
    ///    appends them to the index in hash order — the same layout a single
    ///    global sort would give, so the index does not depend on the passes.
    /// 3. The directory width comes from a HyperLogLog estimate of the distinct
    ///    minimizers, not from the occurrence count.
    fn build_from_packed(seq: PackedSeq, contigs: Vec<Contig>, opts: BuildOpts) -> Self {
        assert!(seq.len() < u32::MAX as u64, "reference exceeds 2^32-1 bases; split it into several indexes");
        let (k, w) = (opts.k, opts.w);
        let two_k = (2 * k) as u32;
        let mask: u64 = (1u64 << two_k) - 1;
        let prof = std::env::var_os("WAVE_PROF").is_some();
        let t_build = std::time::Instant::now();
        // chunks for parallel sketching (with w+k-1 overlap so windows are exact)
        const CHUNK: u64 = 4 << 20;
        let mut chunks: Vec<(usize, u64, u64)> = Vec::new(); // (contig, start, end) contig-local
        for (ci, c) in contigs.iter().enumerate() {
            let mut s = 0u64;
            while s < c.len {
                let e = (s + CHUNK).min(c.len);
                chunks.push((ci, s, e));
                s = e;
            }
        }
        // ---- 1. sketch once into the minimizer log ----------------------------
        // A chunk of L bases logs at most L bytes (a 5-byte escape needs a gap
        // of ≥ 15 bases), so region i is sized L_i + 8 and never overflows.
        let mut reg_off = Vec::with_capacity(chunks.len() + 1);
        reg_off.push(0usize);
        for &(_, s, e) in &chunks {
            reg_off.push(reg_off.last().unwrap() + (e - s) as usize + 8);
        }
        // zero-filled by the allocator (fresh pages): only bytes written are resident
        let mut log = vec![0u8; *reg_off.last().unwrap()];
        let bounds = bin_bounds(two_k, w);
        let stats: Vec<ChunkSketch> = {
            let mut regions: Vec<&mut [u8]> = Vec::with_capacity(chunks.len());
            let mut rest = &mut log[..];
            for i in 0..chunks.len() {
                let (a, b) = rest.split_at_mut(reg_off[i + 1] - reg_off[i]);
                regions.push(a);
                rest = b;
            }
            chunks
                .par_iter()
                .zip(regions.into_par_iter())
                .map_init(
                    || (Vec::<u8>::new(), SketchBuf::default()),
                    |(codes, sb), (&(ci, s, e), region)| {
                        let c = &contigs[ci];
                        let s0 = s.saturating_sub((w + k - 1) as u64);
                        seq.fetch_codes(c.off + s0, c.off + e, codes);
                        let mut bins = [0u64; NBIN];
                        let mut reg = vec![0u8; 1 << HLL_P];
                        let mut prev = s;
                        let mut o = 0usize;
                        sketch_codes_each(codes, k, w, sb, |m| {
                            let p = s0 + m.pos as u64;
                            if p < s {
                                return; // belongs to the previous chunk
                            }
                            let bin = bin_of(m.h, &bounds);
                            bins[bin] += 1;
                            hll_add(&mut reg, m.h);
                            let d = p - prev;
                            prev = p;
                            if d < 15 {
                                region[o] = ((bin as u8) << 4) | d as u8;
                                o += 1;
                            } else {
                                region[o] = ((bin as u8) << 4) | 15;
                                region[o + 1..o + 5].copy_from_slice(&(d as u32).to_le_bytes());
                                o += 5;
                            }
                        });
                        ChunkSketch { used: o, bins, hll: reg }
                    },
                )
                .collect()
        };
        let mut bins = [0u64; NBIN];
        let mut hll = vec![0u8; 1 << HLL_P];
        for st in &stats {
            for (a, b) in bins.iter_mut().zip(st.bins.iter()) {
                *a += b;
            }
            for (a, b) in hll.iter_mut().zip(st.hll.iter()) {
                *a = (*a).max(*b);
            }
        }
        let n_occ: usize = bins.iter().sum::<u64>() as usize;
        let distinct = hll_estimate(&hll);
        if prof {
            let used: usize = stats.iter().map(|s| s.used).sum();
            eprintln!(
                "[prof-build] sketch {:.2}s: {} minimizers, ~{:.0} distinct, log {:.1} MB, bins {:?}",
                t_build.elapsed().as_secs_f64(),
                n_occ,
                distinct,
                used as f64 / 1e6,
                bins
            );
        }
        // ---- 2. split the log by bin -------------------------------------------
        // Re-encode each chunk's log as one stream per bin (distance to the
        // previous minimizer of the same bin: one byte, 255 = a u32 follows), so
        // a pass reads only its own bins. Each bin is one allocation, released as
        // soon as its pass is done.
        let nch = chunks.len();
        let region = |i: usize| &log[reg_off[i]..reg_off[i] + stats[i].used];
        let sizes: Vec<[u32; NBIN]> = (0..nch)
            .into_par_iter()
            .map(|i| {
                let s = chunks[i].1;
                let mut last = [s; NBIN];
                let mut n = [0u32; NBIN];
                walk_log(region(i), s, |p, b| {
                    let d = p - last[b];
                    last[b] = p;
                    n[b] += if d < 255 { 1 } else { 5 };
                });
                n
            })
            .collect();
        let boff: Vec<Vec<usize>> = (0..NBIN)
            .map(|b| {
                let mut v = Vec::with_capacity(nch + 1);
                v.push(0usize);
                for sz in &sizes {
                    v.push(v.last().unwrap() + sz[b] as usize);
                }
                v
            })
            .collect();
        // Allocated last bin first: should the allocator place them on its heap
        // rather than in separate mappings, the bins freed first (low bins, by
        // the first passes) are then at the top of the heap, where freed memory
        // can be returned to the OS.
        let mut binlog: Vec<Vec<u8>> = boff.iter().rev().map(|o| vec![0u8; *o.last().unwrap()]).collect();
        binlog.reverse();
        {
            let mut per_chunk: Vec<Vec<&mut [u8]>> = (0..nch).map(|_| Vec::with_capacity(NBIN)).collect();
            for (b, bl) in binlog.iter_mut().enumerate() {
                let mut rest = &mut bl[..];
                for (i, pc) in per_chunk.iter_mut().enumerate() {
                    let (a, r) = rest.split_at_mut(boff[b][i + 1] - boff[b][i]);
                    pc.push(a);
                    rest = r;
                }
            }
            per_chunk.into_par_iter().enumerate().for_each(|(i, mut outs)| {
                let s = chunks[i].1;
                let mut last = [s; NBIN];
                let mut o = [0usize; NBIN];
                walk_log(region(i), s, |p, b| {
                    let d = p - last[b];
                    last[b] = p;
                    let dst = &mut outs[b];
                    if d < 255 {
                        dst[o[b]] = d as u8;
                        o[b] += 1;
                    } else {
                        dst[o[b]] = 255;
                        dst[o[b] + 1..o[b] + 5].copy_from_slice(&(d as u32).to_le_bytes());
                        o[b] += 5;
                    }
                });
            });
        }
        drop(log);
        if prof {
            let tot: usize = binlog.iter().map(|b| b.len()).sum();
            eprintln!("[prof-build] split log {:.2}s ({:.1} MB in {NBIN} bins)", t_build.elapsed().as_secs_f64(), tot as f64 / 1e6);
        }
        // ---- 3. passes over groups of bins -------------------------------------
        let cap = opts.max_pairs_per_pass.max(1) as u64;
        let mut passes: Vec<(usize, usize, u64)> = Vec::new();
        let mut b = 0usize;
        while b < NBIN {
            let b0 = b;
            let mut tot = bins[b];
            b += 1;
            while b < NBIN && tot + bins[b] <= cap {
                tot += bins[b];
                b += 1;
            }
            if tot > 0 {
                passes.push((b0, b, tot));
            }
        }
        let max_pass = passes.iter().map(|p| p.2).max().unwrap_or(0) as usize;
        let key_est = ((distinct * 1.05) as usize).clamp(1, n_occ.max(1));
        let (dbits, rbits) = choose_dbits(two_k, key_est);
        let nb = 1usize << dbits;
        let rmask = if rbits >= 32 { u32::MAX } else { (1u32 << rbits) - 1 };
        let packed_pos = seq.len() < (1u64 << 31);
        let key_cap = key_est + key_est / 16 + 64;
        let mut pos: Vec<u32> = Vec::with_capacity(n_occ);
        let mut strand_bits: Vec<u64> = if packed_pos { Vec::new() } else { Vec::with_capacity(n_occ / 64 + 1) };
        let mut keys = if rbits <= 8 {
            Keys::U8(Vec::with_capacity(key_cap))
        } else if rbits <= 16 {
            Keys::U16(Vec::with_capacity(key_cap))
        } else {
            Keys::U32(Vec::with_capacity(key_cap))
        };
        let mut dir = vec![0u32; nb + 1];
        let mut ovf = Vec::new();
        let mut blocks: Vec<Blk> = Vec::with_capacity(key_cap / BKEYS + 1);
        let mut acc: u64 = 0;
        let mut b_cur = 0usize;
        let mut nkeys = 0usize;
        let mut pairs: Vec<u64> = Vec::with_capacity(max_pass);
        let mut binlog: Vec<Option<Vec<u8>>> = binlog.into_iter().map(Some).collect();
        for (pi, &(b0, b1, tot)) in passes.iter().enumerate() {
            let t_pass = t_build.elapsed().as_secs_f64();
            // Each chunk writes its minimizers to its own slice, chunks in reference
            // order, so the buffer is sorted by position before the hash sort.
            let mut coff = Vec::with_capacity(nch + 1);
            coff.push(0usize);
            for st in &stats {
                coff.push(coff.last().unwrap() + st.bins[b0..b1].iter().sum::<u64>() as usize);
            }
            pairs.clear();
            pairs.resize(tot as usize, 0);
            {
                let mut outs: Vec<&mut [u64]> = Vec::with_capacity(nch);
                let mut rest = &mut pairs[..];
                for i in 0..nch {
                    let (a, r) = rest.split_at_mut(coff[i + 1] - coff[i]);
                    outs.push(a);
                    rest = r;
                }
                let logs: Vec<&[u8]> = (b0..b1).map(|b| binlog[b].as_deref().unwrap()).collect();
                let packed = &seq.packed;
                outs.into_par_iter().enumerate().for_each(|(i, out)| {
                    let (ci, s, _) = chunks[i];
                    let off = contigs[ci].off;
                    let mut j = 0usize;
                    for (bi, b) in (b0..b1).enumerate() {
                        let lg = &logs[bi][boff[b][i]..boff[b][i + 1]];
                        let mut p = s;
                        let mut q = 0usize;
                        while q < lg.len() {
                            let mut d = lg[q] as u64;
                            q += 1;
                            if d == 255 {
                                d = u32::from_le_bytes(lg[q..q + 4].try_into().unwrap()) as u64;
                                q += 4;
                            }
                            p += d;
                            let g = off + p;
                            let (h, rv) = canon_hash_at(packed, g, k, mask);
                            out[j] = ((h as u64) << 33) | (g << 1) | rv as u64;
                            j += 1;
                        }
                    }
                    debug_assert_eq!(j, out.len());
                });
            }
            for slot in &mut binlog[b0..b1] {
                *slot = None; // release this pass's bins
            }
            let t_replay = t_build.elapsed().as_secs_f64();
            // Stable radix sort on the hash (the buffer is already in position
            // order). Its scratch is the not-yet-written tail of `pos`, memory
            // the finished index uses anyway; when that tail is too short (the
            // last pass) a comparison sort runs in place instead.
            let lo_h = if b0 == 0 { 0 } else { bounds[b0 - 1] };
            let hi_h = if b1 == NBIN { (1u64 << two_k) as u32 } else { bounds[b1 - 1] };
            let base = pos.len();
            let np = pairs.len();
            let radix = pos.capacity() - base >= 2 * np;
            if radix {
                pos.resize(base + 2 * np, 0);
                let (ta, tb) = pos[base..].split_at_mut(np);
                radix_sort_hash(&mut pairs, ta, tb, lo_h, hi_h);
                pos.truncate(base);
            }
            if !radix {
                pairs.par_sort_unstable();
            }
            let t_sort = t_build.elapsed().as_secs_f64();
            // positions (and strand bits above 2^31 bases)
            if packed_pos {
                pos.extend(pairs.iter().map(|&x| (x & 0x1_FFFF_FFFF) as u32));
            } else {
                let mut idx = pos.len();
                pos.extend(pairs.iter().map(|&x| (x >> 1) as u32));
                for &x in pairs.iter() {
                    if idx % 64 == 0 {
                        strand_bits.push(0);
                    }
                    *strand_bits.last_mut().unwrap() |= (x & 1) << (idx % 64);
                    idx += 1;
                }
            }
            // keys, counts, directory
            let mut i = 0usize;
            while i < pairs.len() {
                let h = (pairs[i] >> 33) as u32;
                let mut j = i + 1;
                while j < pairs.len() && (pairs[j] >> 33) as u32 == h {
                    j += 1;
                }
                let c = (j - i) as u64;
                let bkt = (h >> rbits) as usize;
                while b_cur < bkt {
                    b_cur += 1;
                    dir[b_cur] = nkeys as u32;
                }
                keys.push(h & rmask);
                if nkeys % BKEYS == 0 {
                    blocks.push(Blk { base: acc, cnt: [0; BKEYS] });
                }
                let slot = &mut blocks.last_mut().unwrap().cnt[nkeys % BKEYS];
                if c >= 255 {
                    *slot = 255;
                    ovf.push((nkeys as u32, c as u32));
                } else {
                    *slot = c as u8;
                }
                acc += c;
                nkeys += 1;
                i = j;
            }
            if prof {
                let t_group = t_build.elapsed().as_secs_f64();
                eprintln!(
                    "[prof-build] pass {pi} (bins {b0}..{b1}): {} pairs; replay {:.2}s, {} sort {:.2}s, group {:.2}s",
                    pairs.len(),
                    t_replay - t_pass,
                    if radix { "radix" } else { "pdq" },
                    t_sort - t_replay,
                    t_group - t_sort
                );
            }
        }
        drop(pairs);
        while b_cur < nb {
            b_cur += 1;
            dir[b_cur] = nkeys as u32;
        }
        if prof {
            eprintln!("[prof-build] grouped {:.2}s: {} distinct (estimated {:.0})", t_build.elapsed().as_secs_f64(), nkeys, distinct);
        }
        match &mut keys {
            Keys::U8(v) => v.shrink_to_fit(),
            Keys::U16(v) => v.shrink_to_fit(),
            Keys::U32(v) => v.shrink_to_fit(),
        }
        blocks.shrink_to_fit();
        let width = pos_width(seq.len(), packed_pos);
        let pos = PosArr::pack(pos, width);
        MmIndex {
            k,
            w,
            contigs,
            seq,
            dbits,
            rbits,
            dir,
            keys,
            blocks,
            ovf,
            n_keys: nkeys,
            pos,
            packed: packed_pos,
            strand: strand_bits,
        }
    }

    /// Number of distinct minimizers.
    pub fn n_keys(&self) -> usize {
        self.n_keys
    }
    /// Number of stored occurrences.
    pub fn n_pos(&self) -> usize {
        self.pos.n
    }
    #[inline]
    fn ovf_count(&self, i: usize) -> u32 {
        let j = self.ovf.partition_point(|&(ki, _)| (ki as usize) < i);
        self.ovf[j].1
    }
    /// Key index of hash `h`, if present.
    #[inline]
    fn key_index(&self, h: u32) -> Option<usize> {
        let b = (h >> self.rbits) as usize;
        let lo = self.dir[b] as usize;
        let hi = self.dir[b + 1] as usize;
        if lo == hi {
            return None;
        }
        let r = if self.rbits >= 32 { h } else { h & ((1u32 << self.rbits) - 1) };
        self.keys.find(lo, hi, r)
    }
    /// `(first occurrence index, count)` of key index `i`.
    #[inline]
    fn span_of(&self, i: usize) -> (usize, usize) {
        let blk = &self.blocks[i / BKEYS];
        let within = i % BKEYS;
        let mut off = blk.base;
        for j in 0..within {
            let c = blk.cnt[j];
            off += if c < 255 { c as u64 } else { self.ovf_count(i - within + j) as u64 };
        }
        let c = blk.cnt[within];
        let n = if c < 255 { c as usize } else { self.ovf_count(i) as usize };
        (off as usize, n)
    }
    /// Look up a minimizer hash: `(first occurrence index, count)`.
    #[inline]
    pub fn lookup(&self, h: u32) -> Option<(usize, usize)> {
        self.key_index(h).map(|i| self.span_of(i))
    }
    /// Batched lookup: `out[i] = (offset, count)` for `hs[i]` (`count = 0` when
    /// absent). Each stage runs across the whole batch so the independent cache
    /// misses of different minimizers overlap (memory-level parallelism) instead
    /// of being paid one after another.
    pub fn lookup_many(&self, hs: &[u32], out: &mut Vec<(u32, u32)>) {
        out.clear();
        out.resize(hs.len(), (0, 0));
        const G: usize = 16;
        let mut rng = [(0u32, 0u32); G];
        let mut kix = [usize::MAX; G];
        let rmask = if self.rbits >= 32 { u32::MAX } else { (1u32 << self.rbits) - 1 };
        for (gi, chunk) in hs.chunks(G).enumerate() {
            // stage 1: directory buckets
            for (j, &h) in chunk.iter().enumerate() {
                let b = (h >> self.rbits) as usize;
                rng[j] = (self.dir[b], self.dir[b + 1]);
            }
            // stage 2: residual probe
            for (j, &h) in chunk.iter().enumerate() {
                let (lo, hi) = (rng[j].0 as usize, rng[j].1 as usize);
                kix[j] = if lo == hi { usize::MAX } else { self.keys.find(lo, hi, h & rmask).unwrap_or(usize::MAX) };
            }
            // stage 3: offsets
            for j in 0..chunk.len() {
                if kix[j] != usize::MAX {
                    let (o, n) = self.span_of(kix[j]);
                    out[gi * G + j] = (o as u32, n as u32);
                }
            }
        }
    }
    /// Occurrence `idx` (from [`lookup`]).
    #[inline]
    pub fn hit(&self, idx: usize) -> Hit {
        let p = self.pos.get(idx);
        if self.packed {
            Hit { gpos: p >> 1, rev: p & 1 == 1 }
        } else {
            Hit { gpos: p, rev: (self.strand[idx / 64] >> (idx % 64)) & 1 == 1 }
        }
    }
    /// Occurrence-count threshold above which a minimizer is treated as
    /// repetitive: the count at the top `frac` quantile of distinct minimizers
    /// (minimap2's `-f`), clamped to `[lo, hi]`.
    pub fn occ_threshold(&self, frac: f64, lo: u32, hi: u32) -> u32 {
        if self.n_keys == 0 {
            return hi;
        }
        let mut hist = vec![0u64; 256];
        for (bi, b) in self.blocks.iter().enumerate() {
            let n = (self.n_keys - bi * BKEYS).min(BKEYS);
            for &c in &b.cnt[..n] {
                hist[c as usize] += 1;
            }
        }
        let n = self.n_keys as u64;
        let target = ((n as f64) * frac).ceil() as u64; // keys allowed above threshold
        let mut big: Vec<u32> = self.ovf.iter().map(|&(_, c)| c).collect();
        big.sort_unstable_by(|a, b| b.cmp(a));
        let thr = if (big.len() as u64) > target {
            big[target as usize]
        } else {
            let mut above = big.len() as u64;
            let mut t = 1u32;
            for c in (1..255usize).rev() {
                above += hist[c];
                if above > target {
                    t = c as u32;
                    break;
                }
            }
            t
        };
        thr.clamp(lo, hi)
    }
    /// Contig index containing global coordinate `g` (binary search).
    #[inline]
    pub fn contig_of(&self, g: u64) -> usize {
        self.contigs.partition_point(|c| c.off <= g) - 1
    }
    /// Approximate resident bytes of the index.
    pub fn heap_bytes(&self) -> usize {
        self.seq.heap_bytes()
            + self.dir.len() * 4
            + self.keys.bytes()
            + self.blocks.len() * std::mem::size_of::<Blk>()
            + self.ovf.len() * 8
            + self.pos.bytes()
            + self.strand.len() * 8
    }

    // ---- serialization ----------------------------------------------------

    pub fn save(&self, path: &str) -> std::io::Result<()> {
        let f = std::fs::File::create(path)?;
        let mut w = std::io::BufWriter::with_capacity(1 << 20, f);
        self.write_to(&mut w)?;
        w.flush()
    }

    pub fn write_to<W: Write>(&self, w: &mut W) -> std::io::Result<()> {
        w.write_all(MAGIC)?;
        w.write_all(&VERSION.to_le_bytes())?;
        for v in [self.k as u64, self.w as u64, self.dbits as u64, self.rbits as u64, self.n_keys as u64, self.packed as u64] {
            w.write_all(&v.to_le_bytes())?;
        }
        w.write_all(&(self.contigs.len() as u64).to_le_bytes())?;
        for c in &self.contigs {
            w.write_all(&(c.name.len() as u64).to_le_bytes())?;
            w.write_all(c.name.as_bytes())?;
            w.write_all(&c.len.to_le_bytes())?;
            w.write_all(&c.off.to_le_bytes())?;
        }
        w.write_all(&self.seq.len.to_le_bytes())?;
        write_u8s(w, &self.seq.packed)?;
        w.write_all(&(self.seq.exc.len() as u64).to_le_bytes())?;
        for &(s, e, b) in &self.seq.exc {
            w.write_all(&s.to_le_bytes())?;
            w.write_all(&e.to_le_bytes())?;
            w.write_all(&[b])?;
        }
        write_u32s(w, &self.dir)?;
        w.write_all(&[self.keys.width()])?;
        match &self.keys {
            Keys::U8(v) => write_u8s(w, v)?,
            Keys::U16(v) => {
                w.write_all(&(v.len() as u64).to_le_bytes())?;
                let mut buf = Vec::with_capacity(1 << 16);
                for ch in v.chunks(1 << 15) {
                    buf.clear();
                    for &x in ch {
                        buf.extend_from_slice(&x.to_le_bytes());
                    }
                    w.write_all(&buf)?;
                }
            }
            Keys::U32(v) => write_u32s(w, v)?,
        }
        // blocks: base offsets, then the count bytes
        w.write_all(&(self.blocks.len() as u64).to_le_bytes())?;
        let mut buf = Vec::with_capacity(1 << 20);
        for ch in self.blocks.chunks(1 << 14) {
            buf.clear();
            for b in ch {
                buf.extend_from_slice(&b.base.to_le_bytes());
                buf.extend_from_slice(&b.cnt);
            }
            w.write_all(&buf)?;
        }
        w.write_all(&(self.ovf.len() as u64).to_le_bytes())?;
        for &(i, c) in &self.ovf {
            w.write_all(&i.to_le_bytes())?;
            w.write_all(&c.to_le_bytes())?;
        }
        self.pos.write_to(w)?;
        write_u64s(w, &self.strand)?;
        Ok(())
    }

    pub fn load(path: &str) -> std::io::Result<Self> {
        let f = std::fs::File::open(path)?;
        let mut r = std::io::BufReader::with_capacity(1 << 20, f);
        Self::read_from(&mut r)
    }

    pub fn read_from<R: Read>(r: &mut R) -> std::io::Result<Self> {
        use std::io::{Error, ErrorKind};
        let bad = |m: &str| Error::new(ErrorKind::InvalidData, m.to_string());
        let mut magic = [0u8; 4];
        r.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(bad("not a Wave v2 index (.wav2)"));
        }
        if rd_u32(r)? != VERSION {
            return Err(bad("unsupported .wav2 version (rebuild with `wave index`)"));
        }
        let k = rd_u64(r)? as usize;
        let w = rd_u64(r)? as usize;
        let dbits = rd_u64(r)? as u32;
        let rbits = rd_u64(r)? as u32;
        let n_keys = rd_u64(r)? as usize;
        let packed = rd_u64(r)? != 0;
        if k > MAX_K || dbits > 30 || rbits > 32 {
            return Err(bad("corrupt .wav2 header"));
        }
        let nc = rd_u64(r)? as usize;
        let mut contigs = Vec::with_capacity(nc);
        for _ in 0..nc {
            let nl = rd_u64(r)? as usize;
            let mut nb = vec![0u8; nl];
            r.read_exact(&mut nb)?;
            let len = rd_u64(r)?;
            let off = rd_u64(r)?;
            contigs.push(Contig { name: String::from_utf8_lossy(&nb).into_owned(), len, off });
        }
        let slen = rd_u64(r)?;
        let packed_seq = read_u8s(r)?;
        let ne = rd_u64(r)? as usize;
        let mut exc = Vec::with_capacity(ne);
        for _ in 0..ne {
            let s = rd_u64(r)?;
            let e = rd_u64(r)?;
            let mut b = [0u8; 1];
            r.read_exact(&mut b)?;
            exc.push((s, e, b[0]));
        }
        let dir = read_u32s(r)?;
        let mut kw = [0u8; 1];
        r.read_exact(&mut kw)?;
        let keys = match kw[0] {
            1 => Keys::U8(read_u8s(r)?),
            2 => {
                let n = rd_u64(r)? as usize;
                let mut v = Vec::with_capacity(n);
                let mut buf = vec![0u8; 1 << 16];
                let mut left = n;
                while left > 0 {
                    let take = left.min(1 << 15);
                    r.read_exact(&mut buf[..take * 2])?;
                    v.extend(buf[..take * 2].chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]])));
                    left -= take;
                }
                Keys::U16(v)
            }
            4 => Keys::U32(read_u32s(r)?),
            _ => return Err(bad("corrupt key width")),
        };
        let nblk = rd_u64(r)? as usize;
        let mut blocks = Vec::with_capacity(nblk);
        let rec = 8 + BKEYS;
        let mut buf = vec![0u8; rec * (1 << 14)];
        let mut left = nblk;
        while left > 0 {
            let take = left.min(1 << 14);
            r.read_exact(&mut buf[..take * rec])?;
            for c in buf[..take * rec].chunks_exact(rec) {
                let mut cnt = [0u8; BKEYS];
                cnt.copy_from_slice(&c[8..]);
                blocks.push(Blk { base: u64::from_le_bytes(c[..8].try_into().unwrap()), cnt });
            }
            left -= take;
        }
        let no = rd_u64(r)? as usize;
        let mut ovf = Vec::with_capacity(no);
        for _ in 0..no {
            let i = rd_u32(r)?;
            let c = rd_u32(r)?;
            ovf.push((i, c));
        }
        let pos = PosArr::read_from(r, pos_width(slen, packed))?;
        let strand = read_u64s(r)?;
        if dir.len() != (1usize << dbits) + 1 || keys.len() != n_keys || blocks.len() != n_keys.div_ceil(BKEYS) || (!packed && strand.len() * 64 < pos.n) {
            return Err(bad("inconsistent .wav2 arrays"));
        }
        Ok(MmIndex {
            k,
            w,
            contigs,
            seq: PackedSeq { packed: packed_seq, len: slen, exc },
            dbits,
            rbits,
            dir,
            keys,
            blocks,
            ovf,
            n_keys,
            pos,
            packed,
            strand,
        })
    }
}

/// Bits per stored occurrence: `(gpos << 1) | rev` needs one bit more than a
/// reference coordinate when `packed`, a plain coordinate otherwise.
fn pos_width(seq_len: u64, packed: bool) -> u32 {
    let vmax = if packed { seq_len.max(1) * 2 } else { seq_len.max(1) }; // exclusive bound
    (64 - (vmax - 1).leading_zeros()).clamp(1, 32)
}

/// Fixed-width bit-packed `u32` values in `u32` words (plus one padding word,
/// so a read always takes two whole words: no branch, no bounds surprise).
/// The on-disk form stays one `u32` per value, so packing is purely a
/// resident-memory choice and index files do not change.
struct PosArr {
    words: Vec<u32>,
    n: usize,
    width: u32,
    mask: u64,
}

impl PosArr {
    fn n_words(n: usize, width: u32) -> usize {
        ((n as u64 * width as u64).div_ceil(32)) as usize + 1
    }
    fn mask(width: u32) -> u64 {
        (1u64 << width) - 1
    }
    #[inline(always)]
    fn get(&self, i: usize) -> u32 {
        let b = i as u64 * self.width as u64;
        let wi = (b >> 5) as usize;
        let v = (self.words[wi] as u64) | ((self.words[wi + 1] as u64) << 32);
        ((v >> (b & 31)) & self.mask) as u32
    }
    /// Pack `v` in its own storage. Value `i` lands in words `≤ i` (its bits
    /// end before bit `32(i+1)` because `width ≤ 32`), and `v[i]` is read before
    /// they are written, so no unread value is ever overwritten.
    fn pack(mut v: Vec<u32>, width: u32) -> Self {
        let n = v.len();
        let nw = Self::n_words(n, width);
        if v.len() < nw {
            v.resize(nw, 0);
        }
        let mask = Self::mask(width);
        for i in 0..n {
            let x = v[i] as u64 & mask;
            let b = i as u64 * width as u64;
            let (wi, sh) = ((b >> 5) as usize, (b & 31) as u32);
            let lo_keep = (1u64 << sh) - 1; // bits of earlier values in word wi
            let cur = (v[wi] as u64) | ((v[wi + 1] as u64) << 32);
            let span = mask << sh;
            let new = (cur & lo_keep) | (x << sh) | (cur & !span & !lo_keep);
            v[wi] = new as u32;
            if sh + width > 32 {
                v[wi + 1] = (new >> 32) as u32;
            }
        }
        v.truncate(nw);
        v[nw - 1] = 0;
        v.shrink_to_fit();
        PosArr { words: v, n, width, mask }
    }
    /// Stream `u32` values from the index file straight into packed words.
    fn read_from<R: Read>(r: &mut R, width: u32) -> std::io::Result<Self> {
        let n = rd_u64(r)? as usize;
        let mut words = vec![0u32; Self::n_words(n, width)];
        let mask = Self::mask(width);
        let mut buf = vec![0u8; 1 << 18];
        let (mut i, mut left) = (0usize, n);
        while left > 0 {
            let take = left.min(1 << 16);
            r.read_exact(&mut buf[..take * 4])?;
            for c in buf[..take * 4].chunks_exact(4) {
                let x = u32::from_le_bytes([c[0], c[1], c[2], c[3]]) as u64;
                if x > mask {
                    return Err(std::io::Error::new(std::io::ErrorKind::InvalidData, "occurrence beyond the reference"));
                }
                let b = i as u64 * width as u64;
                let (wi, sh) = ((b >> 5) as usize, (b & 31) as u32);
                let y = x << sh;
                words[wi] |= y as u32;
                words[wi + 1] |= (y >> 32) as u32;
                i += 1;
            }
            left -= take;
        }
        Ok(PosArr { words, n, width, mask })
    }
    /// Write as one little-endian `u32` per value (the `.wav2` layout).
    fn write_to<W: Write>(&self, w: &mut W) -> std::io::Result<()> {
        w.write_all(&(self.n as u64).to_le_bytes())?;
        let mut buf = Vec::with_capacity(1 << 18);
        let mut i = 0usize;
        while i < self.n {
            buf.clear();
            let end = (i + (1 << 16)).min(self.n);
            for j in i..end {
                buf.extend_from_slice(&self.get(j).to_le_bytes());
            }
            w.write_all(&buf)?;
            i = end;
        }
        Ok(())
    }
    fn bytes(&self) -> usize {
        self.words.capacity() * 4
    }
}

fn rd_u64<R: Read>(r: &mut R) -> std::io::Result<u64> {
    let mut b = [0u8; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}
fn rd_u32<R: Read>(r: &mut R) -> std::io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}
fn write_u8s<W: Write>(w: &mut W, v: &[u8]) -> std::io::Result<()> {
    w.write_all(&(v.len() as u64).to_le_bytes())?;
    w.write_all(v)
}
fn write_u32s<W: Write>(w: &mut W, v: &[u32]) -> std::io::Result<()> {
    w.write_all(&(v.len() as u64).to_le_bytes())?;
    let mut buf = Vec::with_capacity(1 << 18);
    for ch in v.chunks(1 << 16) {
        buf.clear();
        for &x in ch {
            buf.extend_from_slice(&x.to_le_bytes());
        }
        w.write_all(&buf)?;
    }
    Ok(())
}
fn write_u64s<W: Write>(w: &mut W, v: &[u64]) -> std::io::Result<()> {
    w.write_all(&(v.len() as u64).to_le_bytes())?;
    let mut buf = Vec::with_capacity(1 << 19);
    for ch in v.chunks(1 << 16) {
        buf.clear();
        for &x in ch {
            buf.extend_from_slice(&x.to_le_bytes());
        }
        w.write_all(&buf)?;
    }
    Ok(())
}
fn read_u8s<R: Read>(r: &mut R) -> std::io::Result<Vec<u8>> {
    let n = rd_u64(r)? as usize;
    let mut v = vec![0u8; n];
    r.read_exact(&mut v)?;
    Ok(v)
}
fn read_u32s<R: Read>(r: &mut R) -> std::io::Result<Vec<u32>> {
    let n = rd_u64(r)? as usize;
    let mut v = Vec::with_capacity(n);
    let mut buf = vec![0u8; 1 << 18];
    let mut left = n;
    while left > 0 {
        let take = left.min(1 << 16);
        r.read_exact(&mut buf[..take * 4])?;
        v.extend(buf[..take * 4].chunks_exact(4).map(|c| u32::from_le_bytes([c[0], c[1], c[2], c[3]])));
        left -= take;
    }
    Ok(v)
}
fn read_u64s<R: Read>(r: &mut R) -> std::io::Result<Vec<u64>> {
    let n = rd_u64(r)? as usize;
    let mut v = Vec::with_capacity(n);
    let mut buf = vec![0u8; 1 << 19];
    let mut left = n;
    while left > 0 {
        let take = left.min(1 << 16);
        r.read_exact(&mut buf[..take * 8])?;
        v.extend(buf[..take * 8].chunks_exact(8).map(|c| {
            u64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]])
        }));
        left -= take;
    }
    Ok(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synth(len: usize, seed: u64) -> Vec<u8> {
        let mut z = seed;
        (0..len)
            .map(|_| {
                z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(z >> 33) as usize & 3]
            })
            .collect()
    }

    // The ring-buffer sketch of Wave 2.0's first cut, kept as an oracle.
    fn ring_reference<const CODES: bool>(seq: &[u8], k: usize, w: usize, out: &mut Vec<Mini>) {
        let mut ring: Vec<(u32, u32, bool)> = Vec::new();
        out.clear();
        debug_assert!(k >= 3 && k <= MAX_K && w >= 1);
        let mask: u64 = (1u64 << (2 * k)) - 1;
        let shift = 2 * (k - 1);
        let (mut fwd, mut rev) = (0u64, 0u64);
        let mut l = 0usize; // valid bases in current run
        ring.clear();
        ring.resize(w, (u32::MAX, 0, false));
        let mut slot = 0usize; // ring slot of the newest k-mer
        let mut j = 0usize; // k-mers in current run
        let mut min_slot = 0usize;
        let mut min_h = u32::MAX;
        let mut last_emit = u32::MAX;
        for (i, &b) in seq.iter().enumerate() {
            let c = if CODES { b } else { NT4[b as usize] };
            if c >= 4 {
                l = 0;
                j = 0;
                min_h = u32::MAX;
                fwd = 0;
                rev = 0;
                continue;
            }
            let c = c as u64;
            fwd = ((fwd << 2) | c) & mask;
            rev = (rev >> 2) | ((3 ^ c) << shift);
            l += 1;
            if l < k {
                continue;
            }
            let pos = (i + 1 - k) as u32;
            let (h, r) = if fwd < rev {
                (hash_kmer(fwd, mask) as u32, false)
            } else if fwd > rev {
                (hash_kmer(rev, mask) as u32, true)
            } else {
                (u32::MAX, false) // palindrome (even k): never selected
            };
            slot = if j == 0 { 0 } else if slot + 1 == w { 0 } else { slot + 1 };
            ring[slot] = (h, pos, r);
            j += 1;
            if j < w {
                if h < min_h {
                    min_h = h;
                    min_slot = slot;
                }
                continue;
            }
            if j == w {
                // first full window
                if h < min_h {
                    min_h = h;
                    min_slot = slot;
                }
            } else if h < min_h {
                min_h = h;
                min_slot = slot;
            } else if slot == min_slot {
                // the minimum just left the window: rescan oldest → newest
                min_h = u32::MAX;
                let mut s2 = slot;
                for _ in 0..w {
                    s2 = if s2 + 1 == w { 0 } else { s2 + 1 };
                    let hh = ring[s2].0;
                    if hh < min_h {
                        min_h = hh;
                        min_slot = s2;
                    }
                }
            } else {
                continue; // minimum unchanged
            }
            if min_h != u32::MAX {
                let (mh, mp, mr) = ring[min_slot];
                if mp != last_emit {
                    out.push(Mini { h: mh, pos: mp, rev: mr });
                    last_emit = mp;
                }
            }
        }
    }

    fn noisy(len: usize, seed: u64) -> Vec<u8> {
        let mut s = synth(len, seed);
        let mut z = seed ^ 0x9E37_79B9_7F4A_7C15;
        let mut i = 0usize;
        while i < s.len() {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let step = 50 + (z >> 40) as usize % 3000;
            i += step;
            if i >= s.len() {
                break;
            }
            let run = 1 + (z >> 20) as usize % 40;
            let b = [b'N', b'n', b'R', b'U'][(z >> 8) as usize & 3];
            for x in &mut s[i..(i + run).min(len)] {
                *x = b;
            }
            if (z >> 4) & 1 == 1 {
                s[i.saturating_sub(1)] = b'a'; // lowercase stays ACGT
            }
        }
        s
    }

    #[test]
    fn block_sketch_equals_ring_reference() {
        let mut buf = SketchBuf::default();
        let mut got = Vec::new();
        let mut want = Vec::new();
        for (case, &(k, w)) in [(15, 10), (15, 1), (15, 2), (14, 10), (5, 3), (11, 25), (12, 50), (9, 7)].iter().enumerate() {
            for rep in 0..6u64 {
                let len = [0usize, 7, 40, 999, 20_000, 70_001][rep as usize];
                let s = noisy(len, 31 * case as u64 + rep);
                sketch_into(&s, k, w, &mut buf, &mut got);
                ring_reference::<false>(&s, k, w, &mut want);
                assert_eq!(got, want, "ascii k={k} w={w} len={len}");
                let codes: Vec<u8> = s.iter().map(|&b| if b == b'U' { 4 } else { NT4[b as usize] }).collect();
                sketch_codes_into(&codes, k, w, &mut buf, &mut got);
                ring_reference::<true>(&codes, k, w, &mut want);
                assert_eq!(got, want, "codes k={k} w={w} len={len}");
            }
        }
    }

    /// Bit-packed occurrences: packing in place, streaming in from the file
    /// layout and writing it back all give the same values, at every width.
    #[test]
    fn pos_array_roundtrip_all_widths() {
        let mut z = 3u64;
        for width in 1..=32u32 {
            let mask = if width == 32 { u32::MAX } else { (1u32 << width) - 1 };
            let vals: Vec<u32> = (0..1000)
                .map(|_| {
                    z = z.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    (z >> 32) as u32 & mask
                })
                .collect();
            let a = PosArr::pack(vals.clone(), width);
            let mut file = Vec::new();
            a.write_to(&mut file).unwrap();
            let b = PosArr::read_from(&mut &file[..], width).unwrap();
            for (i, &v) in vals.iter().enumerate() {
                assert_eq!((a.get(i), b.get(i)), (v, v), "width {width} index {i}");
            }
            assert_eq!(&file[8..12], &vals[0].to_le_bytes());
        }
    }

    #[test]
    fn packed_kmer_hash_matches_sketch() {
        let s = noisy(50_000, 77);
        let mut p = PackedSeq::default();
        p.push(&s[..1234]);
        p.push(&s[1234..]);
        let mut codes = Vec::new();
        p.fetch_codes(0, p.len(), &mut codes); // the reference's own view: U is ambiguous
        let mut buf = SketchBuf::default();
        let mut mins = Vec::new();
        for &(k, w) in &[(15usize, 10usize), (12, 5), (7, 3)] {
            let mask = (1u64 << (2 * k)) - 1;
            sketch_codes_into(&codes, k, w, &mut buf, &mut mins);
            assert!(mins.len() > 1000);
            for &m in &mins {
                assert_eq!(canon_hash_at(&p.packed, m.pos as u64, k, mask), (m.h, m.rev), "k={k} pos={}", m.pos);
            }
        }
    }

    #[test]
    fn index_bytes_do_not_depend_on_passes() {
        let a = noisy(400_000, 11);
        let b = noisy(150_000, 12);
        let recs = || vec![("a".to_string(), a.clone()), ("b".to_string(), b.clone())];
        let ser = |mp: usize| {
            let idx = MmIndex::build(recs(), BuildOpts { k: 15, w: 10, max_pairs_per_pass: mp });
            let mut v = Vec::new();
            idx.write_to(&mut v).unwrap();
            v
        };
        let one = ser(1 << 30); // one pass, comparison sort
        for mp in [1usize, 3_000, 20_000] {
            assert!(ser(mp) == one, "index differs with max_pairs_per_pass={mp}");
        }
    }

    #[test]
    fn fasta_stream_build_matches_records() {
        let a = noisy(30_000, 21);
        let b = noisy(9_999, 22);
        let mut fa = Vec::new();
        fa.extend_from_slice(b"\n>chrA some description\r\n");
        for line in a.chunks(61) {
            fa.extend_from_slice(line);
            fa.extend_from_slice(b"\r\n");
        }
        fa.extend_from_slice(b"\n>chrB\n>empty\tx\n>chrC\n");
        for line in b.chunks(80) {
            fa.extend_from_slice(line);
            fa.extend_from_slice(b"  \n");
        }
        let opts = BuildOpts { k: 15, w: 10, max_pairs_per_pass: 2_000 };
        let streamed = MmIndex::build_fasta(std::io::Cursor::new(&fa), 0, opts).unwrap();
        let recs = vec![("chrA".to_string(), a.clone()), ("chrB".to_string(), Vec::new()), ("empty".to_string(), Vec::new()), ("chrC".to_string(), b.clone())];
        let direct = MmIndex::build(recs, opts);
        let (mut x, mut y) = (Vec::new(), Vec::new());
        streamed.write_to(&mut x).unwrap();
        direct.write_to(&mut y).unwrap();
        assert!(x == y, "streamed FASTA build differs");
        assert_eq!(streamed.contigs.iter().map(|c| c.name.as_str()).collect::<Vec<_>>(), ["chrA", "chrB", "empty", "chrC"]);
        assert!(MmIndex::build_fasta(std::io::Cursor::new(b"ACGT\n>x\nACGT\n"), 0, opts).is_err());
    }

    #[test]
    #[ignore]
    fn bench_sketch_speed() {
        let n = 32 << 20;
        let s = synth(n, 5);
        let codes: Vec<u8> = s.iter().map(|&b| NT4[b as usize]).collect();
        let mut buf = SketchBuf::default();
        let mut out = Vec::new();
        for _ in 0..2 {
            let t = std::time::Instant::now();
            ring_reference::<true>(&codes, 15, 10, &mut out);
            let a = t.elapsed().as_secs_f64();
            let t = std::time::Instant::now();
            sketch_codes_into(&codes, 15, 10, &mut buf, &mut out);
            let b = t.elapsed().as_secs_f64();
            eprintln!("ring {:.2} ns/base   block {:.2} ns/base   ({} minimizers)", a * 1e9 / n as f64, b * 1e9 / n as f64, out.len());
        }
    }

    #[test]
    fn hash_is_bijective_on_small_space() {
        let k = 6;
        let mask = (1u64 << (2 * k)) - 1;
        let mut seen = vec![false; 1 << (2 * k)];
        for x in 0..=mask {
            let h = hash_kmer(x, mask) as usize;
            assert!(!seen[h], "collision");
            seen[h] = true;
        }
    }

    #[test]
    fn sketch_matches_bruteforce() {
        let s = synth(5000, 3);
        let (k, w) = (15, 10);
        let got = sketch(&s, k, w);
        // brute force: for every full window take leftmost minimal hash
        let mask = (1u64 << (2 * k)) - 1;
        let mut hs = Vec::new();
        for i in 0..=s.len() - k {
            let (mut f, mut r) = (0u64, 0u64);
            for (j, &b) in s[i..i + k].iter().enumerate() {
                let c = NT4[b as usize] as u64;
                f = (f << 2) | c;
                r |= (3 ^ c) << (2 * j);
            }
            let (code, rv) = if f < r { (f, false) } else { (r, true) };
            hs.push((hash_kmer(code, mask) as u32, i as u32, rv));
        }
        let mut want: Vec<Mini> = Vec::new();
        for st in 0..=hs.len() - w {
            let m = hs[st..st + w].iter().min_by_key(|x| (x.0, x.1)).unwrap();
            let mi = Mini { h: m.0, pos: m.1, rev: m.2 };
            if want.last() != Some(&mi) {
                want.push(mi);
            }
        }
        assert_eq!(got, want);
    }

    #[test]
    fn sketch_resets_on_n() {
        let mut s = synth(400, 9);
        for b in &mut s[180..200] {
            *b = b'N';
        }
        for m in sketch(&s, 15, 10) {
            let e = m.pos as usize + 15;
            assert!(e <= 180 || m.pos as usize >= 200, "minimizer spans N");
        }
    }

    #[test]
    fn index_finds_every_minimizer_and_round_trips() {
        let a = synth(300_000, 1);
        let mut b = synth(200_000, 2);
        for x in &mut b[1000..1500] {
            *x = b'N';
        }
        b[7000] = b'R';
        let recs = vec![("a".to_string(), a.clone()), ("b".to_string(), b.clone())];
        // force several build passes to exercise partitioning
        let idx = MmIndex::build(recs, BuildOpts { k: 15, w: 10, max_pairs_per_pass: 20_000 });
        let mut bytes = Vec::new();
        idx.write_to(&mut bytes).unwrap();
        let idx2 = MmIndex::read_from(&mut std::io::Cursor::new(&bytes)).unwrap();
        for (ci, s) in [&a, &b].iter().enumerate() {
            let off = idx2.contigs[ci].off;
            for m in sketch(s, 15, 10) {
                let (st, n) = idx2.lookup(m.h).expect("minimizer present");
                let found = (st..st + n).any(|i| {
                    let h = idx2.hit(i);
                    h.gpos as u64 == off + m.pos as u64 && h.rev == m.rev
                });
                assert!(found, "occurrence present");
            }
        }
        let mut buf = Vec::new();
        idx2.seq.fetch(idx2.contigs[1].off + 990, idx2.contigs[1].off + 7010, &mut buf);
        assert_eq!(&buf[..], &b[990..7010]);
        assert!(idx2.lookup(0x3FFF_FFFF).map_or(true, |(_, n)| n > 0));
    }
}
