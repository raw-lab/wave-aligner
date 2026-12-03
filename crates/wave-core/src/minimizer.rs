//! Minimizer seeding.
//!
//! The aligner anchors reads to the reference with **(w, k) minimizers**: in
//! every window of `w` consecutive k-mers, the canonical k-mer with the smallest
//! hash is selected. Minimizers are the de-facto seeding primitive for modern
//! mappers (minimap2, Winnowmap) because:
//!
//! * they are *exact* matches, so a seed survives unless an error falls inside
//!   it — far more robust than embedding a whole window into one vector, where a
//!   few clustered errors or a block of foreign sequence drift the embedding and
//!   lose the locus entirely;
//! * a read minimizer and the reference minimizer it matches give a
//!   *base-resolution* diagonal directly, so the wavefront can be confined to a
//!   tight band without a separate refinement step; and
//! * the index is a flat sorted array plus a small hash table, which is compact
//!   and cache-friendly.
//!
//! Canonical hashing (min of the forward and reverse-complement k-mer) means a
//! single pass indexes both strands; the stored strand bit lets the mapper
//! recover read orientation at query time.

use crate::seq::CanonicalKmers;

/// Minimizer parameters.
#[derive(Clone, Copy, Debug)]
pub struct MinimizerParams {
    /// k-mer length.
    pub k: usize,
    /// Window length in k-mers (`w` consecutive k-mers per minimizer window).
    pub w: usize,
}

impl Default for MinimizerParams {
    fn default() -> Self {
        // k=15 matches the seed length used elsewhere; w=10 gives a dense
        // (~2/(w+1) ≈ 0.18) sampling so clustered read errors cannot knock out
        // every seed in a 150 bp read.
        MinimizerParams { k: 15, w: 10 }
    }
}

/// One selected minimizer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Minimizer {
    /// Hash of the canonical k-mer.
    pub hash: u64,
    /// 0-based start offset of the k-mer.
    pub pos: u32,
    /// True if the reverse-complement k-mer was the canonical (smaller) one.
    pub rc: bool,
}

#[inline]
fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Extract `(w, k)` minimizers from `seq` in ascending position order.
/// Consecutive duplicates (same hash *and* position) are collapsed.
pub fn minimizers(seq: &[u8], k: usize, w: usize) -> Vec<Minimizer> {
    let mut h = Vec::new();
    let mut dq = std::collections::VecDeque::new();
    let mut out = Vec::new();
    minimizers_into(seq, k, w, &mut h, &mut dq, &mut out);
    out
}

/// Fill `out` with the minimizers of `seq`, reusing the caller-owned scratch
/// buffers `h` and `dq` (all three are cleared first). This is the allocation-free
/// hot path used per read during alignment; [`minimizers`] is the owning wrapper.
pub fn minimizers_into(
    seq: &[u8],
    k: usize,
    w: usize,
    h: &mut Vec<Option<(u64, u32, bool)>>,
    dq: &mut std::collections::VecDeque<usize>,
    out: &mut Vec<Minimizer>,
) {
    out.clear();
    dq.clear();
    if k == 0 || w == 0 || seq.len() < k {
        return;
    }
    // Hashed canonical k-mer at each start (None where a base is ambiguous → the
    // k-mer is skipped, which naturally breaks seeds across `N` runs).
    let n_kmer = seq.len() - k + 1;
    h.clear();
    h.resize(n_kmer, None);
    for km in CanonicalKmers::new(seq, k) {
        h[km.pos] = Some((mix64(km.canon), km.pos as u32, km.rc));
    }

    // Monotonic deque sliding-window minimum over windows of `w` k-mers; ties
    // resolved by smallest position (deterministic).
    let mut last: Option<(u64, u32)> = None;
    let push = |dq: &mut std::collections::VecDeque<usize>, h: &[Option<(u64, u32, bool)>], i: usize| {
        if let Some((hi, _, _)) = h[i] {
            while let Some(&b) = dq.back() {
                match h[b] {
                    Some((hb, _, _)) if hb >= hi => {
                        dq.pop_back();
                    }
                    _ => break,
                }
            }
            dq.push_back(i);
        }
    };

    for i in 0..w.min(n_kmer) {
        push(dq, h, i);
    }
    for start in 0..n_kmer.saturating_sub(w).saturating_add(1) {
        // current window is [start, start + w)
        // pop indices that fell out of the left edge
        while let Some(&f) = dq.front() {
            if f < start {
                dq.pop_front();
            } else {
                break;
            }
        }
        if let Some(&f) = dq.front() {
            if let Some((hash, pos, rc)) = h[f] {
                if last != Some((hash, pos)) {
                    out.push(Minimizer { hash, pos, rc });
                    last = Some((hash, pos));
                }
            }
        }
        // extend window to include the next k-mer for the following iteration
        let next = start + w;
        if next < n_kmer {
            push(dq, h, next);
        }
    }
}

/// Compact reference minimizer index: a flat array of packed positions grouped
/// by minimizer hash, addressed by a sorted `keys`/`offs` pair (the position slice
/// for `keys[i]` is `positions[offs[i]..offs[i+1]]`). Replacing the former hash
/// map removes ~40 % of the index's resident bytes (no table load factor or
/// per-slot padding) and makes loading a bulk read rather than millions of hash
/// inserts; lookup is a binary search over `keys`.
#[derive(Clone)]
pub struct MinIndex {
    pub params: MinimizerParams,
    /// Sorted distinct minimizer hashes.
    keys: Vec<u64>,
    /// Prefix offsets into `positions`; length is `keys.len() + 1`.
    offs: Vec<u32>,
    /// Packed `(contig << 33) | (pos << 1) | rc`, grouped contiguously by hash.
    positions: Vec<u64>,
    /// Top-bits directory over `keys` (derived, not serialized): `dir[b]..dir[b+1]`
    /// is the sorted `keys` slice whose top `dir_bits` bits equal `b`. Because
    /// minimizer hashes are uniform this leaves ~4 keys per bucket, turning a
    /// lookup into one bucket load plus a short contiguous scan instead of a
    /// cache-missing binary search over the whole key array.
    dir: Vec<u32>,
    dir_shift: u32,
}

/// Build the top-bits directory for a sorted key array. Targets ~4 keys per
/// bucket, clamped so tiny and huge indexes both stay reasonable.
fn build_dir(keys: &[u64]) -> (Vec<u32>, u32) {
    let n = keys.len();
    let bits = ((n / 4).max(1) as f64).log2().ceil() as u32;
    let bits = bits.clamp(8, 22);
    let shift = 64 - bits;
    let nb = 1usize << bits;
    let mut dir = vec![0u32; nb + 1];
    let mut i = 0usize;
    for (b, slot) in dir.iter_mut().enumerate().take(nb) {
        let bb = b as u64;
        while i < n && (keys[i] >> shift) < bb {
            i += 1;
        }
        *slot = i as u32;
    }
    dir[nb] = n as u32;
    (dir, shift)
}

#[inline]
fn pack(contig: u32, pos: u32, rc: bool) -> u64 {
    ((contig as u64) << 33) | ((pos as u64) << 1) | (rc as u64)
}

/// A reference minimizer occurrence.
#[derive(Clone, Copy, Debug)]
pub struct RefHit {
    pub contig: u32,
    pub pos: u32,
    pub rc: bool,
}

#[inline]
fn unpack(v: u64) -> RefHit {
    RefHit {
        contig: (v >> 33) as u32,
        pos: ((v >> 1) & 0xFFFF_FFFF) as u32,
        rc: (v & 1) != 0,
    }
}

impl MinIndex {
    /// Build from per-contig minimizers: `entries` is `(contig, minimizer)`.
    pub fn build(params: MinimizerParams, mut entries: Vec<(u32, Minimizer)>) -> Self {
        // Sort by hash so equal-hash positions are contiguous.
        entries.sort_unstable_by_key(|(_, m)| m.hash);
        let mut keys: Vec<u64> = Vec::new();
        let mut offs: Vec<u32> = Vec::new();
        let mut positions: Vec<u64> = Vec::with_capacity(entries.len());
        let mut i = 0usize;
        while i < entries.len() {
            let hash = entries[i].1.hash;
            keys.push(hash);
            offs.push(positions.len() as u32);
            let mut j = i;
            while j < entries.len() && entries[j].1.hash == hash {
                let (c, m) = entries[j];
                positions.push(pack(c, m.pos, m.rc));
                j += 1;
            }
            i = j;
        }
        offs.push(positions.len() as u32); // trailing sentinel
        let (dir, dir_shift) = build_dir(&keys);
        MinIndex { params, keys, offs, positions, dir, dir_shift }
    }

    /// Number of distinct minimizer hashes.
    pub fn len(&self) -> usize {
        self.keys.len()
    }
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }
    /// Total stored occurrences.
    pub fn n_positions(&self) -> usize {
        self.positions.len()
    }

    /// Reference occurrences of a minimizer hash.
    #[inline]
    pub fn get(&self, hash: u64) -> &[u64] {
        let b = (hash >> self.dir_shift) as usize;
        let lo = self.dir[b] as usize;
        let hi = self.dir[b + 1] as usize;
        // Bucket holds ~4 sorted keys; scan and stop early once we pass `hash`.
        for i in lo..hi {
            let k = self.keys[i];
            if k == hash {
                return &self.positions[self.offs[i] as usize..self.offs[i + 1] as usize];
            }
            if k > hash {
                break;
            }
        }
        &[]
    }

    /// Iterate the occurrences of `hash` as decoded [`RefHit`]s.
    #[inline]
    pub fn hits(&self, hash: u64) -> impl Iterator<Item = RefHit> + '_ {
        self.get(hash).iter().map(|&v| unpack(v))
    }

    // ---- serialization ----
    /// Append the index to `b`. Layout: k, w, npos, positions[npos] (u64),
    /// nkeys, keys[nkeys] (u64), offs[nkeys+1] (u32) — all little-endian.
    pub fn write_into(&self, b: &mut Vec<u8>) {
        b.extend_from_slice(&(self.params.k as u64).to_le_bytes());
        b.extend_from_slice(&(self.params.w as u64).to_le_bytes());
        b.extend_from_slice(&(self.positions.len() as u64).to_le_bytes());
        for &p in &self.positions {
            b.extend_from_slice(&p.to_le_bytes());
        }
        b.extend_from_slice(&(self.keys.len() as u64).to_le_bytes());
        for &h in &self.keys {
            b.extend_from_slice(&h.to_le_bytes());
        }
        for &o in &self.offs {
            b.extend_from_slice(&o.to_le_bytes());
        }
    }

    /// Stream the index from a reader, allocating only the final structures (no
    /// whole-file buffer, no hash inserts). `BufReader` amortises the byte reads.
    pub fn read_from<R: std::io::Read>(r: &mut R) -> std::io::Result<Self> {
        use std::io::{Error, ErrorKind, Read};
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
        let err = || Error::new(ErrorKind::InvalidData, "corrupt minimizer index");
        let k = rd_u64(r)? as usize;
        let w = rd_u64(r)? as usize;
        let npos = rd_u64(r)? as usize;
        let mut positions = Vec::with_capacity(npos);
        for _ in 0..npos {
            positions.push(rd_u64(r)?);
        }
        let nkeys = rd_u64(r)? as usize;
        let mut keys = Vec::with_capacity(nkeys);
        for _ in 0..nkeys {
            keys.push(rd_u64(r)?);
        }
        let mut offs = Vec::with_capacity(nkeys + 1);
        for _ in 0..nkeys + 1 {
            offs.push(rd_u32(r)?);
        }
        // Cheap structural validation: offsets non-decreasing, end at npos.
        if offs.last().copied() != Some(npos as u32) {
            return Err(err());
        }
        for i in 1..offs.len() {
            if offs[i] < offs[i - 1] {
                return Err(err());
            }
        }
        let (dir, dir_shift) = build_dir(&keys);
        Ok(MinIndex { params: MinimizerParams { k, w }, keys, offs, positions, dir, dir_shift })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn minimizers_are_strand_consistent() {
        // A sequence and its reverse complement select the same canonical
        // minimizers (same hashes), which is what lets one pass index both
        // strands.
        let seq = b"ACGTACASDGTTGCATTGGACGATCGATCGGCTAGCTAGGCATCGATCGTAGCTAGCATCG";
        let clean: Vec<u8> = seq.iter().map(|&b| if b"ACGT".contains(&b) { b } else { b'A' }).collect();
        let fwd = minimizers(&clean, 15, 10);
        let rc: Vec<u8> = crate::seq::revcomp(&clean);
        let rev = minimizers(&rc, 15, 10);
        use std::collections::HashSet;
        let hf: HashSet<u64> = fwd.iter().map(|m| m.hash).collect();
        let hr: HashSet<u64> = rev.iter().map(|m| m.hash).collect();
        assert_eq!(hf, hr, "canonical minimizer hashes must match across strands");
        assert!(!fwd.is_empty());
    }

    #[test]
    fn index_roundtrip_and_lookup() {
        let seq: Vec<u8> = b"ACGTACGATCGATCGGCTAGCTAGGCATCGATCGTAGCTAGCATCGTTGCATTGGACGATC".to_vec();
        let mins = minimizers(&seq, 15, 8);
        let entries: Vec<(u32, Minimizer)> = mins.iter().map(|&m| (0u32, m)).collect();
        let idx = MinIndex::build(MinimizerParams { k: 15, w: 8 }, entries);
        // every selected minimizer is findable at its position
        for m in &mins {
            let hits: Vec<_> = idx.hits(m.hash).collect();
            assert!(hits.iter().any(|h| h.pos == m.pos && h.contig == 0));
        }
        let mut b = Vec::new();
        idx.write_into(&mut b);
        let idx2 = MinIndex::read_from(&mut std::io::Cursor::new(&b)).unwrap();
        assert_eq!(idx.len(), idx2.len());
        assert_eq!(idx.n_positions(), idx2.n_positions());
        for m in &mins {
            assert_eq!(idx.get(m.hash), idx2.get(m.hash));
        }
    }
}
