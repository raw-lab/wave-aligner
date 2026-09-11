//! Approximate nearest-neighbour search over binary hypervectors.
//!
//! The index is a classic **bit-sampling LSH** for Hamming space (Indyk–Motwani).
//! Each of `l` hash tables samples `h` fixed bit positions from the `dim`-bit
//! hypervector; two vectors collide in a table with probability `(1 - d/dim)^h`,
//! so near neighbours collide in *some* table with high probability while distant
//! ones rarely do. Candidates gathered from colliding buckets are then re-ranked
//! by the exact SIMD Hamming distance, so the returned ordering is precise — LSH
//! only decides *which* references to score, never the final ranking.
//!
//! Hypervector payloads are stored flattened (`n * words_per` `u64`s) so the whole
//! structure serialises to disk as plain little-endian words with no `serde`.

use crate::hdc::HyperVec;
use crate::simd::{hamming, words_for_dim};
use std::collections::HashMap;

/// LSH configuration.
#[derive(Clone, Copy, Debug)]
pub struct AnnParams {
    /// Hypervector dimensionality (bits).
    pub dim: usize,
    /// Number of hash tables (`l`). More tables → higher recall, more memory.
    pub tables: usize,
    /// Sampled bits per table (`h`, must be ≤ 64). More bits → fewer collisions.
    pub bits: usize,
    /// Multi-probe radius. `0` probes only the exact bucket; `1` additionally
    /// probes every single-bit-flipped signature (the standard, cheap recall
    /// booster — recovers neighbours that differ in one sampled bit per table).
    pub probe_radius: usize,
    /// PRNG seed selecting the sampled bit positions (kept in the file so a
    /// persisted index reproduces identical hashing).
    pub seed: u64,
}

impl Default for AnnParams {
    fn default() -> Self {
        AnnParams { dim: 1024, tables: 32, bits: 12, probe_radius: 1, seed: 0x5EED_A11A_C0DE_1234 }
    }
}

#[inline]
fn splitmix(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Generate `l * h` sampled bit positions in `[0, dim)`.
fn make_sample(p: &AnnParams) -> Vec<u32> {
    assert!(p.bits >= 1 && p.bits <= 64, "bits per table must be in 1..=64");
    assert!(p.dim >= 64 && p.dim % 64 == 0, "dim must be a positive multiple of 64");
    let mut st = p.seed;
    let mut s = Vec::with_capacity(p.tables * p.bits);
    for _ in 0..p.tables * p.bits {
        s.push((splitmix(&mut st) % p.dim as u64) as u32);
    }
    s
}

/// A built, queryable LSH index.
pub struct AnnIndex {
    pub params: AnnParams,
    words_per: usize,
    n: usize,
    data: Vec<u64>,       // n * words_per, the hypervector payloads
    sample: Vec<u32>,     // tables * bits sampled positions
    tables: Vec<HashMap<u64, Vec<u32>>>,
}

#[inline]
fn bit_at(words: &[u64], pos: u32) -> u64 {
    (words[pos as usize >> 6] >> (pos as usize & 63)) & 1
}

impl AnnIndex {
    /// Build an index over `vecs` (all must share `params.dim`).
    pub fn build(params: AnnParams, vecs: &[HyperVec]) -> Self {
        let words_per = words_for_dim(params.dim);
        let n = vecs.len();
        let mut data = vec![0u64; n * words_per];
        for (i, v) in vecs.iter().enumerate() {
            debug_assert_eq!(v.bits.len(), words_per);
            data[i * words_per..(i + 1) * words_per].copy_from_slice(&v.bits);
        }
        let sample = make_sample(&params);
        let mut idx = AnnIndex { params, words_per, n, data, sample, tables: Vec::new() };
        idx.rebuild_tables();
        idx
    }

    /// Rebuild the hash tables from `data` + `sample` (used after load).
    fn rebuild_tables(&mut self) {
        let (l, h) = (self.params.tables, self.params.bits);
        let mut tables: Vec<HashMap<u64, Vec<u32>>> = vec![HashMap::new(); l];
        for i in 0..self.n {
            let w = &self.data[i * self.words_per..(i + 1) * self.words_per];
            for t in 0..l {
                let sig = self.signature(w, t, h);
                tables[t].entry(sig).or_default().push(i as u32);
            }
        }
        self.tables = tables;
    }

    #[inline]
    fn signature(&self, words: &[u64], table: usize, h: usize) -> u64 {
        let base = table * h;
        let mut sig = 0u64;
        for j in 0..h {
            sig |= bit_at(words, self.sample[base + j]) << j;
        }
        sig
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.n
    }
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// Raw payload of stored vector `i`.
    #[inline]
    pub fn vec_bits(&self, i: usize) -> &[u64] {
        &self.data[i * self.words_per..(i + 1) * self.words_per]
    }

    /// Query the `k` nearest references to `q` by exact Hamming distance,
    /// restricted to LSH-colliding candidates. Returns `(id, distance)` sorted by
    /// increasing distance. Falls back to nothing if no bucket collides (caller
    /// may then widen the search or treat the read as unmapped).
    pub fn query(&self, q: &HyperVec, k: usize) -> Vec<(u32, u32)> {
        let h = self.params.bits;
        let radius = self.params.probe_radius;
        // Gather unique candidate ids across all tables (and probe buckets).
        let mut seen = vec![false; self.n];
        let mut cands: Vec<u32> = Vec::new();
        let gather = |sig: u64, table: usize, seen: &mut [bool], cands: &mut Vec<u32>| {
            if let Some(bucket) = self.tables[table].get(&sig) {
                for &id in bucket {
                    if !seen[id as usize] {
                        seen[id as usize] = true;
                        cands.push(id);
                    }
                }
            }
        };
        for t in 0..self.params.tables {
            let sig = self.signature(&q.bits, t, h);
            gather(sig, t, &mut seen, &mut cands);
            if radius >= 1 {
                for j in 0..h {
                    gather(sig ^ (1u64 << j), t, &mut seen, &mut cands);
                }
            }
        }
        // Exact refine.
        let mut scored: Vec<(u32, u32)> = cands
            .into_iter()
            .map(|id| (id, hamming(&q.bits, self.vec_bits(id as usize))))
            .collect();
        scored.sort_unstable_by_key(|&(_, d)| d);
        scored.truncate(k);
        scored
    }

    // ---- serialization (little-endian, no serde) -------------------------

    /// Serialize index payload (params + sample + data) into `buf`. Tables are
    /// not stored; they are rebuilt deterministically on load.
    pub fn write_into(&self, buf: &mut Vec<u8>) {
        buf.extend_from_slice(b"WANN");
        let p = &self.params;
        buf.extend_from_slice(&(p.dim as u64).to_le_bytes());
        buf.extend_from_slice(&(p.tables as u64).to_le_bytes());
        buf.extend_from_slice(&(p.bits as u64).to_le_bytes());
        buf.extend_from_slice(&(p.probe_radius as u64).to_le_bytes());
        buf.extend_from_slice(&p.seed.to_le_bytes());
        buf.extend_from_slice(&(self.n as u64).to_le_bytes());
        for &w in &self.data {
            buf.extend_from_slice(&w.to_le_bytes());
        }
    }

    /// Load an index previously written by [`AnnIndex::write_into`].
    pub fn read_from(bytes: &[u8]) -> std::io::Result<(Self, usize)> {
        use std::io::{Error, ErrorKind};
        let err = || Error::new(ErrorKind::InvalidData, "corrupt ANN block");
        if bytes.len() < 4 + 8 * 6 || &bytes[..4] != b"WANN" {
            return Err(err());
        }
        let mut o = 4;
        let rd = |o: &mut usize| -> u64 {
            let v = u64::from_le_bytes(bytes[*o..*o + 8].try_into().unwrap());
            *o += 8;
            v
        };
        let dim = rd(&mut o) as usize;
        let tables = rd(&mut o) as usize;
        let bits = rd(&mut o) as usize;
        let probe_radius = rd(&mut o) as usize;
        let seed = rd(&mut o);
        let n = rd(&mut o) as usize;
        let words_per = words_for_dim(dim);
        let need = n * words_per;
        if bytes.len() < o + need * 8 {
            return Err(err());
        }
        let mut data = vec![0u64; need];
        for w in data.iter_mut() {
            *w = u64::from_le_bytes(bytes[o..o + 8].try_into().unwrap());
            o += 8;
        }
        let params = AnnParams { dim, tables, bits, probe_radius, seed };
        let sample = make_sample(&params);
        let mut idx = AnnIndex { params, words_per, n, data, sample, tables: Vec::new() };
        idx.rebuild_tables();
        Ok((idx, o))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hdc::Embedder;

    // Build hypervectors from synthetic seed sets and confirm LSH retrieves the
    // true nearest neighbour the overwhelming majority of the time.
    #[test]
    fn lsh_recovers_nearest() {
        let emb = Embedder::new(1024, 42);
        let mut rng = 0x1234u64;
        let mut next = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            rng >> 33
        };
        // 200 reference windows, each a random set of 30 seed codes.
        let mut refs = Vec::new();
        let mut seedsets = Vec::new();
        for _ in 0..200 {
            let set: Vec<u64> = (0..30).map(|_| next()).collect();
            refs.push(emb.embed(&set));
            seedsets.push(set);
        }
        let idx = AnnIndex::build(AnnParams { dim: 1024, tables: 32, bits: 12, probe_radius: 1, seed: 7 }, &refs);

        // Query = a reference perturbed by replacing a few seeds; should still
        // retrieve its origin as the top hit.
        let mut hits = 0;
        for target in (0..200).step_by(7) {
            let mut q = seedsets[target].clone();
            for j in 0..5 {
                q[j] = next();
            }
            let qv = emb.embed(&q);
            let res = idx.query(&qv, 5);
            if res.iter().any(|&(id, _)| id as usize == target) {
                hits += 1;
            }
        }
        let total = (0..200).step_by(7).count();
        assert!(hits >= total * 9 / 10, "recall {hits}/{total} too low");
    }

    #[test]
    fn roundtrip_serialization() {
        let emb = Embedder::new(256, 9);
        let refs: Vec<HyperVec> = (0..50)
            .map(|i| emb.embed(&[i as u64, (i * 7 + 1) as u64, (i * 13 + 2) as u64]))
            .collect();
        let idx = AnnIndex::build(AnnParams { dim: 256, tables: 8, bits: 10, probe_radius: 1, seed: 3 }, &refs);
        let mut buf = Vec::new();
        idx.write_into(&mut buf);
        let (idx2, consumed) = AnnIndex::read_from(&buf).unwrap();
        assert_eq!(consumed, buf.len());
        assert_eq!(idx2.len(), 50);
        // Identical query results before/after round-trip.
        let q = emb.embed(&[3u64, 22, 41]);
        assert_eq!(idx.query(&q, 5), idx2.query(&q, 5));
    }
}
