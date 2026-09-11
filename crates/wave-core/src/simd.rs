//! TurboVec-style vectorized primitives over packed binary hypervectors.
//!
//! Hyperdimensional vectors are stored as `[u64]` lanes (one bit per dimension).
//! The dominant operation in the ANN stage is the popcount of `a XOR b`
//! (the Hamming distance), evaluated millions of times. This module provides:
//!
//! * a portable scalar implementation (`hamming_scalar`), and
//! * a hand-vectorized AVX2 implementation (`hamming_avx2`) using the
//!   byte-shuffle nibble-popcount kernel accumulated with `psadbw`.
//!
//! [`hamming`] dispatches once at first call via `is_x86_feature_detected!`
//! and caches the resolved function pointer, so the per-call cost is a single
//! indirect jump. On non-x86 targets the scalar path is used.
//!
//! Correctness of the AVX2 path is asserted against the scalar path over
//! randomized inputs in the unit tests below.

use std::sync::atomic::{AtomicPtr, Ordering};

/// Number of 64-bit lanes required to store `dim` bits.
#[inline]
pub const fn words_for_dim(dim: usize) -> usize {
    (dim + 63) / 64
}

/// Portable, branch-free scalar Hamming distance between two equal-length
/// packed bit vectors. Returns the number of differing bits.
#[inline]
pub fn hamming_scalar(a: &[u64], b: &[u64]) -> u32 {
    debug_assert_eq!(a.len(), b.len());
    let mut acc: u32 = 0;
    // Manual 4-wide unroll helps the autovectorizer on the scalar fallback.
    let chunks = a.len() / 4 * 4;
    let mut i = 0;
    while i < chunks {
        acc += (a[i] ^ b[i]).count_ones();
        acc += (a[i + 1] ^ b[i + 1]).count_ones();
        acc += (a[i + 2] ^ b[i + 2]).count_ones();
        acc += (a[i + 3] ^ b[i + 3]).count_ones();
        i += 4;
    }
    while i < a.len() {
        acc += (a[i] ^ b[i]).count_ones();
        i += 1;
    }
    acc
}

/// AVX2 Hamming distance using the Mula nibble-shuffle popcount.
///
/// # Safety
/// Caller must ensure the AVX2 feature is available on the running CPU.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn hamming_avx2(a: &[u64], b: &[u64]) -> u32 {
    use std::arch::x86_64::*;
    debug_assert_eq!(a.len(), b.len());

    // Low-nibble popcount lookup table, broadcast to both 128-bit halves.
    let lookup = _mm256_setr_epi8(
        0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, // low lane
        0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, // high lane
    );
    let low_mask = _mm256_set1_epi8(0x0f);

    let n = a.len();
    let simd_words = n / 4 * 4; // 4 u64 = 256 bits per AVX2 register
    let mut acc = _mm256_setzero_si256();

    let pa = a.as_ptr() as *const __m256i;
    let pb = b.as_ptr() as *const __m256i;

    let mut w = 0usize;
    let mut blk = 0usize;
    while w < simd_words {
        let va = _mm256_loadu_si256(pa.add(blk));
        let vb = _mm256_loadu_si256(pb.add(blk));
        let x = _mm256_xor_si256(va, vb);

        // popcount of each byte via two nibble lookups
        let lo = _mm256_and_si256(x, low_mask);
        let hi = _mm256_and_si256(_mm256_srli_epi16(x, 4), low_mask);
        let pc_lo = _mm256_shuffle_epi8(lookup, lo);
        let pc_hi = _mm256_shuffle_epi8(lookup, hi);
        let pc = _mm256_add_epi8(pc_lo, pc_hi); // per-byte popcounts

        // horizontal sum of bytes within each 64-bit lane -> 4 partial sums
        let sad = _mm256_sad_epu8(pc, _mm256_setzero_si256());
        acc = _mm256_add_epi64(acc, sad);

        w += 4;
        blk += 1;
    }

    // reduce the four 64-bit partial sums
    let mut tmp = [0u64; 4];
    _mm256_storeu_si256(tmp.as_mut_ptr() as *mut __m256i, acc);
    let mut total = tmp[0] + tmp[1] + tmp[2] + tmp[3];

    // scalar tail for the remaining (< 4) lanes
    while w < n {
        total += (a[w] ^ b[w]).count_ones() as u64;
        w += 1;
    }
    total as u32
}

type HammingFn = fn(&[u64], &[u64]) -> u32;

#[cfg(target_arch = "x86_64")]
fn hamming_avx2_shim(a: &[u64], b: &[u64]) -> u32 {
    // SAFETY: only installed as the resolved fn pointer when AVX2 was detected.
    unsafe { hamming_avx2(a, b) }
}

static RESOLVED: AtomicPtr<()> = AtomicPtr::new(std::ptr::null_mut());

fn resolve() -> HammingFn {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            return hamming_avx2_shim;
        }
    }
    hamming_scalar
}

/// Hamming distance between two packed bit vectors, dispatched to the fastest
/// available implementation for the current CPU. The resolution happens once.
#[inline]
pub fn hamming(a: &[u64], b: &[u64]) -> u32 {
    let p = RESOLVED.load(Ordering::Relaxed);
    let f: HammingFn = if p.is_null() {
        let f = resolve();
        RESOLVED.store(f as *mut (), Ordering::Relaxed);
        f
    } else {
        // SAFETY: the pointer was produced from a valid HammingFn in resolve().
        unsafe { std::mem::transmute::<*mut (), HammingFn>(p) }
    };
    f(a, b)
}

/// Returns a human-readable label for the active SIMD backend.
pub fn backend() -> &'static str {
    #[cfg(target_arch = "x86_64")]
    {
        if is_x86_feature_detected!("avx2") {
            return "avx2";
        }
    }
    "scalar"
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
                #[cfg(target_arch = "x86_64")]
                if is_x86_feature_detected!("avx2") {
                    let v = unsafe { hamming_avx2(&a, &b) };
                    assert_eq!(s, v, "avx2 mismatch len={len}");
                }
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
