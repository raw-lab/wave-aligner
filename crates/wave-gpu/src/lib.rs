//! # wave-gpu — batch-Hamming backend
//!
//! The public entry point is [`batch_hamming`]: one query hypervector against
//! many candidate rows, the refine step of the retained HDC/ANN search. It runs
//! on the CPU with the portable popcount in `wave-core`.
//!
//! Wave 1.x also offered an NVRTC/CUDA kernel behind a `cuda` feature. Launching
//! a CUDA kernel is a foreign-function call that Rust cannot check, so 2.0
//! removed that path to keep every crate in the workspace `forbid(unsafe_code)`;
//! it was never tested on hardware and is not on the mapping path.
#![forbid(unsafe_code)]

use wave_core::simd;

/// Hamming distance from `query` to each reference row. `refs` is row-major with
/// `words` `u64` lanes per row; the result has `refs.len() / words` entries.
pub fn batch_hamming_cpu(query: &[u64], refs: &[u64], words: usize) -> Vec<u32> {
    assert_eq!(query.len(), words, "query length must equal words");
    if words == 0 {
        return Vec::new();
    }
    refs.chunks_exact(words).map(|row| simd::hamming(query, row)).collect()
}

/// Batch Hamming over the available backend (the CPU).
pub fn batch_hamming(query: &[u64], refs: &[u64], words: usize) -> Vec<u32> {
    batch_hamming_cpu(query, refs, words)
}

/// Name of the backend [`batch_hamming`] uses.
pub fn backend() -> &'static str {
    "cpu"
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cpu_batch_matches_manual() {
        let words = 4;
        let query = vec![0u64, u64::MAX, 0x0f0f_0f0f_0f0f_0f0f, 1];
        let refs: Vec<u64> = vec![
            // row 0: identical to query -> distance 0
            0,
            u64::MAX,
            0x0f0f_0f0f_0f0f_0f0f,
            1,
            // row 1: each lane differs by a known popcount
            u64::MAX,
            0,
            !0x0f0f_0f0f_0f0f_0f0fu64,
            0,
        ];
        let d = batch_hamming_cpu(&query, &refs, words);
        assert_eq!(d.len(), 2);
        assert_eq!(d[0], 0);
        // 64 + 64 + 64 + 1
        assert_eq!(d[1], 193);
    }

    #[test]
    fn dispatch_equals_cpu() {
        // With no `cuda` feature (or no GPU) the dispatcher must match the CPU path.
        let words = 2;
        let query = vec![0xffu64, 0x00];
        let refs = vec![0x00u64, 0xff, 0xffu64, 0x00];
        let d = batch_hamming(&query, &refs, words);
        let c = batch_hamming_cpu(&query, &refs, words);
        assert_eq!(d, c);
        assert_eq!(d[0], 16); // 8 + 8
        assert_eq!(d[1], 0);
    }

    #[test]
    fn empty_words_is_empty() {
        assert!(batch_hamming_cpu(&[], &[], 0).is_empty());
    }
}
