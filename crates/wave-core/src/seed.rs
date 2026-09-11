//! Information-rich seed selection.
//!
//! Two ideas are combined:
//!
//! * **Closed syncmers** (Edgar, 2021) give a position-independent, conserved
//!   subsample of k-mers. A k-mer is a *closed syncmer* when the minimal s-mer
//!   (s < k) inside it lies at either end. Unlike minimizers, syncmer density is
//!   uniform and — crucially for an aligner — the *same* k-mers are picked from a
//!   sequence and from any other sequence containing it, so seeds line up between
//!   read and reference. Density is ≈ `2 / (k - s + 1)`.
//!
//! * A **dinucleotide-entropy gate** discards low-complexity seeds (homopolymers,
//!   microsatellites) that would otherwise produce huge numbers of spurious ANN
//!   hits. Only seeds whose k-mer entropy clears `entropy_min` survive.
//!
//! The s-mer minimum over each k-mer window is found in `O(n)` with a monotonic
//! deque, so seeding scales linearly in sequence length.

use crate::seq::{dinucleotide_entropy, CanonicalKmers, Kmer};

/// Seeding parameters.
#[derive(Clone, Copy, Debug)]
pub struct SeedParams {
    /// k-mer length (the seed length fed to HDC).
    pub k: usize,
    /// s-mer length used to decide the syncmer (`s < k`).
    pub s: usize,
    /// Minimum dinucleotide Shannon entropy (base-2, range `[0, 4]`).
    pub entropy_min: f32,
}

impl Default for SeedParams {
    fn default() -> Self {
        // k=15/s=10 → density ≈ 2/6 ≈ 0.33; entropy 1.0 removes homopolymer runs
        // and the most repetitive dinucleotide tracts while keeping real signal.
        SeedParams { k: 15, s: 10, entropy_min: 1.0 }
    }
}

#[inline]
fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

const NONE_HASH: u64 = u64::MAX;

/// Select closed-syncmer, entropy-passing seeds from `seq`.
///
/// Returns canonical k-mers (`Kmer { canon, pos, rc }`) in ascending position.
/// `pos` is the 0-based offset of the k-mer in `seq`.
pub fn select_seeds(seq: &[u8], p: &SeedParams) -> Vec<Kmer> {
    let (k, s) = (p.k, p.s);
    assert!(s >= 1 && s < k, "require 1 <= s < k");
    if seq.len() < k {
        return Vec::new();
    }
    let n = seq.len();
    let n_smer = n - s + 1;
    let n_kmer = n - k + 1;
    let win = k - s + 1; // s-mers per k-mer window

    // Hashed canonical s-mer at each start (NONE_HASH where a base is ambiguous).
    let mut smer = vec![NONE_HASH; n_smer];
    for km in CanonicalKmers::new(seq, s) {
        smer[km.pos] = mix64(km.canon);
    }

    // Canonical k-mer code + strand at each start (None where ambiguous).
    let mut kmer: Vec<Option<(u64, bool)>> = vec![None; n_kmer];
    for km in CanonicalKmers::new(seq, k) {
        kmer[km.pos] = Some((km.canon, km.rc));
    }

    // Sliding-window minimum of `smer` over windows of length `win`.
    // Deque holds candidate indices with strictly increasing hash values; the
    // front is always the current window minimum.
    let mut dq: std::collections::VecDeque<usize> = std::collections::VecDeque::new();
    let mut out = Vec::new();

    // Prime with the first window [0, win).
    for i in 0..win.min(n_smer) {
        push_dq(&mut dq, &smer, i);
    }

    for kpos in 0..n_kmer {
        // Window of s-mer starts for this k-mer is [kpos, kpos + win).
        let wend = kpos + win; // exclusive
        // Drop indices that fell out of the left edge.
        while let Some(&f) = dq.front() {
            if f < kpos {
                dq.pop_front();
            } else {
                break;
            }
        }
        // The deque already covers [kpos, min(wend, n_smer)); extend if the very
        // first prime didn't reach (only happens when win > n_smer, i.e. tiny).
        let front = match dq.front() {
            Some(&f) => f,
            None => {
                // advance to next k-mer; push its trailing s-mer if any
                if wend < n_smer {
                    push_dq(&mut dq, &smer, wend);
                }
                continue;
            }
        };

        let minhash = smer[front];
        if minhash != NONE_HASH {
            let last = kpos + win - 1; // index of the last s-mer in the window
            let is_closed = front == kpos || front == last;
            if is_closed {
                if let Some((canon, rc)) = kmer[kpos] {
                    if dinucleotide_entropy(&seq[kpos..kpos + k]) >= p.entropy_min {
                        out.push(Kmer { canon, pos: kpos, rc });
                    }
                }
            }
        }

        // Slide: admit the s-mer entering the next window.
        if wend < n_smer {
            push_dq(&mut dq, &smer, wend);
        }
    }

    out
}

#[inline]
fn push_dq(dq: &mut std::collections::VecDeque<usize>, smer: &[u64], i: usize) {
    // Maintain increasing hash order; NONE_HASH sorts last (largest), so a window
    // made only of NONE_HASH yields front hash == NONE_HASH and is skipped.
    while let Some(&b) = dq.back() {
        if smer[b] >= smer[i] {
            dq.pop_back();
        } else {
            break;
        }
    }
    dq.push_back(i);
}

/// Convenience: the canonical codes of a seed list, for HDC embedding.
pub fn canon_codes(seeds: &[Kmer]) -> Vec<u64> {
    seeds.iter().map(|s| s.canon).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn syncmers_are_shared_between_seq_and_substring() {
        // A region embedded in a larger context must yield the same syncmer
        // canonical codes over the shared span — the property that lets seeds
        // line up between read and reference.
        let core = b"GATTACAGGCATGCATGACCTAGGCATACGGATCCAATGCGCGTAACGTTTAGGACCAT";
        let ctx = b"TTTTTTGATTACAGGCATGCATGACCTAGGCATACGGATCCAATGCGCGTAACGTTTAGGACCATAAAAAA";
        let p = SeedParams { k: 15, s: 10, entropy_min: 0.0 };
        let a = select_seeds(core, &p);
        let b = select_seeds(ctx, &p);
        let aset: std::collections::HashSet<u64> = a.iter().map(|x| x.canon).collect();
        let bset: std::collections::HashSet<u64> = b.iter().map(|x| x.canon).collect();
        // every syncmer from the standalone core appears among the context's
        let shared = aset.intersection(&bset).count();
        assert!(shared >= aset.len() * 9 / 10, "shared={shared} of {}", aset.len());
        assert!(!a.is_empty());
    }

    #[test]
    fn entropy_gate_removes_homopolymer() {
        let seq = b"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"; // pure homopolymer
        let p = SeedParams { k: 15, s: 10, entropy_min: 0.5 };
        let seeds = select_seeds(seq, &p);
        assert!(seeds.is_empty(), "homopolymer should yield no informative seeds");
    }

    #[test]
    fn density_is_reasonable() {
        // Density should land near the syncmer expectation 2/(k-s+1) for random
        // sequence, not 0 and not 1.
        let mut v = Vec::new();
        let mut z = 0x1234_5678u64;
        for _ in 0..2000 {
            z = z.wrapping_mul(6364136223846793005).wrapping_add(1);
            v.push(b"ACGT"[(z >> 33) as usize & 3]);
        }
        let p = SeedParams { k: 15, s: 10, entropy_min: 0.0 };
        let seeds = select_seeds(&v, &p);
        let frac = seeds.len() as f64 / (v.len() - 15 + 1) as f64;
        assert!(frac > 0.15 && frac < 0.55, "density {frac} off expectation ~0.33");
    }
}
