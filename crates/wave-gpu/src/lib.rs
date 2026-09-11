//! # wave-gpu — optional CUDA batch-Hamming backend
//!
//! The public entry point is [`batch_hamming`]. Without the `cuda` feature (the
//! default) it computes Hamming distances on the CPU via the AVX2/scalar
//! popcount path in `wave-core`. With `--features cuda` it additionally exposes
//! [`GpuHammer`], which JIT-compiles a `__popcll`-XOR kernel with NVRTC and
//! offloads the batch to an NVIDIA GPU; construction returns an error (so
//! callers transparently fall back to the CPU) when no driver/device is present.
//!
//! The batch-Hamming primitive is exactly the refine step of Wave's ANN search:
//! one query hypervector against many candidate reference-window hypervectors.
//!
//! NOTE: the CUDA path is feature-gated and type-checks against `cudarc`, but it
//! is **untested on hardware** in this build environment (no GPU available).
//! The CPU path is fully tested.

use wave_core::simd;

/// Hamming distance from `query` to each reference row. `refs` is row-major with
/// `words` `u64` lanes per row; the result has `refs.len() / words` entries.
///
/// This is the always-available CPU implementation (AVX2 when present).
pub fn batch_hamming_cpu(query: &[u64], refs: &[u64], words: usize) -> Vec<u32> {
    assert_eq!(query.len(), words, "query length must equal words");
    if words == 0 {
        return Vec::new();
    }
    refs.chunks_exact(words)
        .map(|row| simd::hamming(query, row))
        .collect()
}

/// Batch Hamming over the best available backend. Uses the CPU path unless the
/// `cuda` feature is enabled *and* a GPU is available at runtime, in which case
/// the work is offloaded and any failure falls back to the CPU.
pub fn batch_hamming(query: &[u64], refs: &[u64], words: usize) -> Vec<u32> {
    #[cfg(feature = "cuda")]
    {
        if let Ok(g) = cuda::GpuHammer::new() {
            if let Ok(d) = g.batch(query, refs, words) {
                return d;
            }
        }
        // Any device/compile/launch error: fall through to the CPU path.
    }
    batch_hamming_cpu(query, refs, words)
}

/// Name of the backend [`batch_hamming`] would prefer in this build.
pub fn backend() -> &'static str {
    #[cfg(feature = "cuda")]
    {
        "cuda(+cpu-fallback)"
    }
    #[cfg(not(feature = "cuda"))]
    {
        "cpu"
    }
}

#[cfg(feature = "cuda")]
pub use cuda::GpuHammer;

#[cfg(feature = "cuda")]
mod cuda {
    use cudarc::driver::{CudaDevice, LaunchAsync, LaunchConfig};
    use cudarc::nvrtc::compile_ptx;
    use std::sync::Arc;

    const KERNEL: &str = r#"
extern "C" __global__ void batch_hamming(
    const unsigned long long* query,
    const unsigned long long* refs,
    unsigned int* out,
    const int n,
    const int words)
{
    int row = blockIdx.x * blockDim.x + threadIdx.x;
    if (row >= n) return;
    unsigned int dist = 0;
    const unsigned long long* r = refs + (size_t)row * (size_t)words;
    for (int j = 0; j < words; ++j) {
        dist += __popcll(query[j] ^ r[j]);
    }
    out[row] = dist;
}
"#;

    /// A loaded CUDA context plus the compiled batch-Hamming kernel.
    pub struct GpuHammer {
        dev: Arc<CudaDevice>,
    }

    impl GpuHammer {
        /// Initialise device 0 and JIT-compile the kernel. Errors if no CUDA
        /// driver/device is available.
        pub fn new() -> Result<Self, Box<dyn std::error::Error>> {
            let dev = CudaDevice::new(0)?;
            let ptx = compile_ptx(KERNEL)?;
            dev.load_ptx(ptx, "wave_hamming", &["batch_hamming"])?;
            Ok(Self { dev })
        }

        /// Offload one batch. `refs` is row-major (`words` u64 per row); the
        /// result has `refs.len() / words` entries.
        pub fn batch(
            &self,
            query: &[u64],
            refs: &[u64],
            words: usize,
        ) -> Result<Vec<u32>, Box<dyn std::error::Error>> {
            assert_eq!(query.len(), words);
            if words == 0 {
                return Ok(Vec::new());
            }
            let n = refs.len() / words;
            let q_dev = self.dev.htod_sync_copy(query)?;
            let r_dev = self.dev.htod_sync_copy(refs)?;
            let mut out_dev = self.dev.alloc_zeros::<u32>(n)?;
            let f = self
                .dev
                .get_func("wave_hamming", "batch_hamming")
                .ok_or("batch_hamming kernel not found after load")?;
            let cfg = LaunchConfig::for_num_elems(n as u32);
            unsafe {
                f.launch(cfg, (&q_dev, &r_dev, &mut out_dev, n as i32, words as i32))?;
            }
            let out = self.dev.dtoh_sync_copy(&out_dev)?;
            Ok(out)
        }
    }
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
