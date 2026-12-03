//! Vectorisable primitives over packed binary hypervectors.
//!
//! Hyperdimensional vectors are stored as `[u64]` lanes (one bit per dimension).
//! The dominant operation in the retained HDC/ANN stage is the popcount of
//! `a XOR b` (the Hamming distance). It is written as plain, unrolled safe Rust;
//! the compiler emits `popcnt` or a vectorised popcount where the target allows.
//! (Wave 1.x used a hand-written AVX2 intrinsics kernel here; 2.0 dropped it to
//! keep the workspace free of raw-pointer code — the HDC path is no longer used
//! for mapping.)

/// Number of 64-bit lanes required to store `dim` bits.
#[inline]
pub const fn words_for_dim(dim: usize) -> usize {
    (dim + 63) / 64
}

/// Portable, branch-free Hamming distance between two equal-length packed bit
/// vectors. Returns the number of differing bits.
#[inline]
pub fn hamming_scalar(a: &[u64], b: &[u64]) -> u32 {
    debug_assert_eq!(a.len(), b.len());
    let mut acc = [0u32; 4];
    let mut ca = a.chunks_exact(4);
    let mut cb = b.chunks_exact(4);
    for (x, y) in (&mut ca).zip(&mut cb) {
        acc[0] += (x[0] ^ y[0]).count_ones();
        acc[1] += (x[1] ^ y[1]).count_ones();
        acc[2] += (x[2] ^ y[2]).count_ones();
        acc[3] += (x[3] ^ y[3]).count_ones();
    }
    let tail: u32 = ca.remainder().iter().zip(cb.remainder()).map(|(x, y)| (x ^ y).count_ones()).sum();
    acc.iter().sum::<u32>() + tail
}

/// Hamming distance between two packed bit vectors.
#[inline]
pub fn hamming(a: &[u64], b: &[u64]) -> u32 {
    hamming_scalar(a, b)
}

/// Label of the Hamming backend.
pub fn backend() -> &'static str {
    "portable"
}

#[cfg(test)]
mod tests {
    use super::*;

    // Small deterministic PRNG so tests are reproducible without deps.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            // splitmix64
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
    }

    #[test]
    fn scalar_basic() {
        assert_eq!(hamming_scalar(&[0u64], &[0u64]), 0);
        assert_eq!(hamming_scalar(&[u64::MAX], &[0u64]), 64);
        assert_eq!(hamming_scalar(&[0b1011], &[0b0001]), 2);
    }

    #[test]
    fn dispatch_matches_scalar() {
        let mut rng = Lcg(0xDEAD_BEEF);
        // exercise every tail length 1..=40 lanes
        for len in 1..=40usize {
            for _ in 0..50 {
                let a: Vec<u64> = (0..len).map(|_| rng.next()).collect();
                let b: Vec<u64> = (0..len).map(|_| rng.next()).collect();
                let s = hamming_scalar(&a, &b);
                let d = hamming(&a, &b);
                assert_eq!(s, d, "len={len}");
                let naive: u32 = a.iter().zip(&b).map(|(x, y)| (x ^ y).count_ones()).sum();
                assert_eq!(s, naive, "len={len}");
            }
        }
    }

    #[test]
    fn words_for_dim_rounds_up() {
        assert_eq!(words_for_dim(1), 1);
        assert_eq!(words_for_dim(64), 1);
        assert_eq!(words_for_dim(65), 2);
        assert_eq!(words_for_dim(8192), 128);
    }
}
