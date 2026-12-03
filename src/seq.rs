//! Nucleotide encoding and k-mer machinery.
//!
//! Bases are packed 2 bits each (A=0, C=1, G=2, T=3). Ambiguous bases (N and
//! anything else) break k-mers — the rolling iterator restarts after them, which
//! is the standard behaviour for seed-based aligners.

/// 2-bit code for a nucleotide byte, or `None` for ambiguous/invalid bases.
#[inline]
pub fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Complement of a raw base byte (upper-cased). Non-ACGT maps to `N`.
#[inline]
pub fn complement(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'T' | b't' => b'A',
        _ => b'N',
    }
}

/// Reverse complement of a nucleotide slice.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement(b)).collect()
}

/// Complement of a 2-bit code (A<->T, C<->G) under a k-mer of width `k`.
#[inline]
pub fn revcomp_kmer(kmer: u64, k: usize) -> u64 {
    // complement each 2-bit symbol (xor with 0b11) then reverse symbol order
    let mut x = !kmer; // complements every 2-bit code
    let mut rc = 0u64;
    for _ in 0..k {
        rc = (rc << 2) | (x & 0b11);
        x >>= 2;
    }
    rc & kmer_mask(k)
}

/// Bitmask selecting the low `k` symbols (2k bits).
#[inline]
pub fn kmer_mask(k: usize) -> u64 {
    if k >= 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    }
}

/// A canonical k-mer with its 0-based position (start) on the forward strand
/// and a flag indicating whether the canonical form came from the reverse strand.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Kmer {
    pub canon: u64,
    pub pos: usize,
    pub rc: bool,
}

/// Streaming canonical k-mer iterator. Restarts cleanly across ambiguous bases.
pub struct CanonicalKmers<'a> {
    seq: &'a [u8],
    k: usize,
    mask: u64,
    fwd: u64,
    rev: u64,
    /// number of valid symbols currently loaded into fwd/rev
    filled: usize,
    /// index of the *next* base to consume
    i: usize,
}

impl<'a> CanonicalKmers<'a> {
    pub fn new(seq: &'a [u8], k: usize) -> Self {
        assert!((1..=31).contains(&k), "k must be in 1..=31");
        Self {
            seq,
            k,
            mask: kmer_mask(k),
            fwd: 0,
            rev: 0,
            filled: 0,
            i: 0,
        }
    }
}

impl<'a> Iterator for CanonicalKmers<'a> {
    type Item = Kmer;

    fn next(&mut self) -> Option<Kmer> {
        let shift = 2 * (self.k - 1);
        while self.i < self.seq.len() {
            let b = self.seq[self.i];
            self.i += 1;
            match code(b) {
                Some(c) => {
                    self.fwd = ((self.fwd << 2) | c) & self.mask;
                    // prepend complement to the high end for the reverse strand
                    self.rev = (self.rev >> 2) | ((3 - c) << shift);
                    self.filled += 1;
                    if self.filled >= self.k {
                        let pos = self.i - self.k;
                        let (canon, rc) = if self.fwd <= self.rev {
                            (self.fwd, false)
                        } else {
                            (self.rev, true)
                        };
                        return Some(Kmer { canon, pos, rc });
                    }
                }
                None => {
                    // ambiguous base: reset the rolling window
                    self.fwd = 0;
                    self.rev = 0;
                    self.filled = 0;
                }
            }
        }
        None
    }
}

/// Shannon entropy (in bits, base-2) of the symbol distribution over a window's
/// dinucleotides — a cheap, robust low-complexity detector. Returns a value in
/// `[0, 4]` (16 dinucleotide states). Homopolymers and simple repeats score low.
pub fn dinucleotide_entropy(seq: &[u8]) -> f32 {
    if seq.len() < 2 {
        return 0.0;
    }
    let mut counts = [0u32; 16];
    let mut total = 0u32;
    for w in seq.windows(2) {
        let (a, b) = (code(w[0]), code(w[1]));
        if let (Some(a), Some(b)) = (a, b) {
            counts[(a as usize) * 4 + b as usize] += 1;
            total += 1;
        }
    }
    if total == 0 {
        return 0.0;
    }
    let mut h = 0.0f32;
    let t = total as f32;
    for &c in counts.iter() {
        if c > 0 {
            let p = c as f32 / t;
            h -= p * p.log2();
        }
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp_bytes() {
        assert_eq!(revcomp(b"ACGTN"), b"NACGT");
        assert_eq!(revcomp(b"AAAA"), b"TTTT");
    }

    #[test]
    fn revcomp_kmer_matches_bytes() {
        let k = 11usize;
        let seq = b"ACGTTGCAACGGTAC";
        for w in seq.windows(k) {
            // encode forward
            let mut f = 0u64;
            for &b in w {
                f = (f << 2) | code(b).unwrap();
            }
            let rc_code = revcomp_kmer(f, k);
            // brute-force via byte revcomp
            let rcbytes = revcomp(w);
            let mut g = 0u64;
            for &b in &rcbytes {
                g = (g << 2) | code(b).unwrap();
            }
            assert_eq!(rc_code, g, "kmer {:b}", f);
        }
    }

    #[test]
    fn canonical_kmers_basic() {
        let seq = b"ACGT";
        let kms: Vec<_> = CanonicalKmers::new(seq, 3).collect();
        assert_eq!(kms.len(), 2);
        assert_eq!(kms[0].pos, 0);
        assert_eq!(kms[1].pos, 1);
        // ACG canonical vs CGT canonical — both well-defined
        for km in &kms {
            assert!(km.canon <= kmer_mask(3));
        }
    }

    #[test]
    fn ambiguous_breaks_kmers() {
        let seq = b"ACGTNACGT";
        let kms: Vec<_> = CanonicalKmers::new(seq, 4).collect();
        // first run "ACGT" -> 1 kmer; "NACGT" -> after N restart -> "ACGT" 1 kmer
        let positions: Vec<usize> = kms.iter().map(|k| k.pos).collect();
        assert_eq!(positions, vec![0, 5]);
    }

    #[test]
    fn entropy_low_for_homopolymer() {
        let hi = dinucleotide_entropy(b"ACGTACGTACGTACGT");
        let lo = dinucleotide_entropy(b"AAAAAAAAAAAAAAAA");
        assert!(lo < 0.01, "homopolymer entropy {lo}");
        assert!(hi > lo + 1.0, "complex {hi} vs homopolymer {lo}");
    }
}
