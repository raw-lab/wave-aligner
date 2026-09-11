//! Hyperdimensional Computing (HDC) embedding.
//!
//! A set of informative seed k-mers is mapped to a single fixed-width binary
//! hypervector that behaves as a locality-sensitive sketch of the underlying
//! k-mer content: two sequences sharing many seeds produce hypervectors with a
//! small Hamming distance.
//!
//! Construction (random-indexing / random-projection HDC):
//!
//! 1. Each canonical seed k-mer deterministically generates a `dim`-bit bipolar
//!    *atom* via a `splitmix64`-seeded PRNG. Distinct k-mers yield (w.h.p.)
//!    near-orthogonal atoms; identical k-mers always yield the same atom.
//! 2. The seeds of a sequence are *bundled* by summing their bipolar atoms
//!    dimension-wise and taking the sign. Bundling is the HDC superposition
//!    operator and is similarity-preserving, unlike binding (XOR), which is not.
//! 3. The signed result is packed back to one bit per dimension.
//!
//! Because seed selection is sparse (see [`crate::seed`]), only a handful of
//! atoms are bundled per window, keeping the embedding cheap.

use crate::simd::words_for_dim;

const PHI: u64 = 0x9E37_79B9_7F4A_7C15;
const M1: u64 = 0xD1B5_4A32_D192_ED03;
const C1: u64 = 0xBF58_476D_1CE4_E5B9;
const C2: u64 = 0x94D0_49BB_1331_11EB;

/// Generate the `word_idx`-th 64-bit lane of the bipolar atom for `canon`.
/// Each bit is an independent fair coin; bit=1 means +1, bit=0 means -1.
#[inline]
fn atom_word(canon: u64, word_idx: u64, seed: u64) -> u64 {
    let mut z = canon
        .wrapping_mul(PHI)
        ^ word_idx.wrapping_mul(M1)
        ^ seed;
    z = (z ^ (z >> 30)).wrapping_mul(C1);
    z = (z ^ (z >> 27)).wrapping_mul(C2);
    z ^ (z >> 31)
}

/// Deterministic per-dimension tie-break bit (used when a bundled sum is 0).
#[inline]
fn tiebreak_word(word_idx: u64, seed: u64) -> u64 {
    atom_word(0xA5A5_5A5A_F0F0_0F0F, word_idx, seed ^ 0x1234_5678_9ABC_DEF0)
}

/// A packed binary hypervector (one bit per dimension).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HyperVec {
    pub bits: Vec<u64>,
}

impl HyperVec {
    pub fn zeros(dim: usize) -> Self {
        HyperVec {
            bits: vec![0u64; words_for_dim(dim)],
        }
    }
    /// Hamming distance to another hypervector (dispatched SIMD).
    #[inline]
    pub fn distance(&self, other: &HyperVec) -> u32 {
        crate::simd::hamming(&self.bits, &other.bits)
    }
}

/// Builds HDC embeddings under a fixed dimensionality and projection seed.
#[derive(Clone, Debug)]
pub struct Embedder {
    pub dim: usize,
    words: usize,
    pub seed: u64,
}

impl Embedder {
    pub fn new(dim: usize, seed: u64) -> Self {
        assert!(dim >= 64 && dim % 64 == 0, "dim must be a positive multiple of 64");
        Embedder {
            dim,
            words: words_for_dim(dim),
            seed,
        }
    }

    /// Bundle the given canonical seed k-mers into a binary hypervector.
    ///
    /// `acc` is a scratch counter buffer of length >= `dim`; it is cleared on
    /// entry. Reusing one buffer across calls avoids per-call allocation in the
    /// indexing hot loop.
    pub fn embed_into(&self, seeds: &[u64], acc: &mut Vec<i32>, out: &mut HyperVec) {
        acc.clear();
        acc.resize(self.dim, 0);
        out.bits.clear();
        out.bits.resize(self.words, 0);

        if seeds.is_empty() {
            // Empty content -> deterministic tie-break vector (stable, low-info).
            for w in 0..self.words {
                out.bits[w] = tiebreak_word(w as u64, self.seed);
            }
            return;
        }

        // Accumulate bipolar atoms dimension-wise.
        for &canon in seeds {
            for w in 0..self.words {
                let word = atom_word(canon, w as u64, self.seed);
                let base = w * 64;
                let mut bitmask = word;
                // unpack 64 bits into +/-1 contributions
                let mut d = base;
                // Process set bits as +1 and clear bits as -1 over this lane.
                // (Iterate all 64 positions; lanes are full except possibly the
                //  last, whose padding dimensions are ignored on threshold.)
                let lane_bits = (self.dim - base).min(64);
                for _ in 0..lane_bits {
                    if bitmask & 1 == 1 {
                        acc[d] += 1;
                    } else {
                        acc[d] -= 1;
                    }
                    bitmask >>= 1;
                    d += 1;
                }
            }
        }

        // Threshold (sign) and pack.
        for w in 0..self.words {
            let base = w * 64;
            let lane_bits = (self.dim - base).min(64);
            let mut lane = 0u64;
            let tb = tiebreak_word(w as u64, self.seed);
            for b in 0..lane_bits {
                let s = acc[base + b];
                let bit = if s > 0 {
                    1
                } else if s < 0 {
                    0
                } else {
                    (tb >> b) & 1
                };
                lane |= bit << b;
            }
            out.bits[w] = lane;
        }
    }

    /// Convenience wrapper allocating its own scratch.
    pub fn embed(&self, seeds: &[u64]) -> HyperVec {
        let mut acc = Vec::new();
        let mut out = HyperVec::zeros(self.dim);
        self.embed_into(seeds, &mut acc, &mut out);
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identical_seedsets_match_exactly() {
        let e = Embedder::new(2048, 42);
        let a = e.embed(&[10, 20, 30, 40, 50]);
        let b = e.embed(&[50, 40, 30, 20, 10]); // order-independent (bundling)
        assert_eq!(a, b);
        assert_eq!(a.distance(&b), 0);
    }

    #[test]
    fn shared_content_is_closer_than_random() {
        let e = Embedder::new(4096, 7);
        let base: Vec<u64> = (0..40).collect();
        let mut overlap = base.clone();
        overlap.truncate(36); // 90% shared
        overlap.extend([1001, 1002, 1003, 1004]);
        let disjoint: Vec<u64> = (5000..5040).collect();

        let hb = e.embed(&base);
        let ho = e.embed(&overlap);
        let hd = e.embed(&disjoint);

        let d_overlap = hb.distance(&ho);
        let d_disjoint = hb.distance(&hd);
        // disjoint sets should sit near the expected 50% (dim/2) Hamming radius,
        // while a 90%-overlap set should be markedly closer.
        assert!(
            d_overlap < d_disjoint,
            "overlap {d_overlap} should be < disjoint {d_disjoint}"
        );
        assert!(
            (d_disjoint as f32) > 0.30 * e.dim as f32,
            "random vectors should be far apart, got {d_disjoint}/{}",
            e.dim
        );
    }

    #[test]
    fn distance_to_self_is_zero() {
        let e = Embedder::new(1024, 99);
        let h = e.embed(&[7, 13, 21]);
        assert_eq!(h.distance(&h), 0);
    }

    #[test]
    fn scratch_reuse_is_consistent() {
        let e = Embedder::new(2048, 3);
        let mut acc = Vec::new();
        let mut out = HyperVec::zeros(2048);
        e.embed_into(&[1, 2, 3], &mut acc, &mut out);
        let direct = e.embed(&[1, 2, 3]);
        assert_eq!(out, direct);
        // reuse buffer for a different set
        e.embed_into(&[9, 8, 7, 6], &mut acc, &mut out);
        assert_eq!(out, e.embed(&[6, 7, 8, 9]));
    }
}
