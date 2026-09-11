//! Parallel execution backend.
//!
//! Read mapping is embarrassingly parallel across reads, so the orchestrator is
//! written against a small [`Executor`] trait rather than a concrete pool. The
//! default [`RayonExecutor`] uses work-stealing threads and is what the tests and
//! CLI exercise. A distributed [`HydraExecutor`] is provided behind the `hydra`
//! Cargo feature for multi-node runs on Rick's `HydraMPP` library; it is compiled
//! only when that feature (and the corresponding dependency) are enabled, so the
//! default build never needs the external crate.

/// A backend that applies `f` to every item, possibly in parallel / distributed.
pub trait Executor: Sync {
    fn map<T, R, F>(&self, items: Vec<T>, f: F) -> Vec<R>
    where
        T: Send,
        R: Send,
        F: Fn(T) -> R + Sync + Send;
}

/// Shared-memory work-stealing backend (default).
#[derive(Clone, Copy, Debug, Default)]
pub struct RayonExecutor;

impl Executor for RayonExecutor {
    fn map<T, R, F>(&self, items: Vec<T>, f: F) -> Vec<R>
    where
        T: Send,
        R: Send,
        F: Fn(T) -> R + Sync + Send,
    {
        use rayon::prelude::*;
        items.into_par_iter().map(f).collect()
    }
}

/// Single-threaded backend, useful for deterministic debugging and tiny inputs.
#[derive(Clone, Copy, Debug, Default)]
pub struct SerialExecutor;

impl Executor for SerialExecutor {
    fn map<T, R, F>(&self, items: Vec<T>, f: F) -> Vec<R>
    where
        T: Send,
        R: Send,
        F: Fn(T) -> R + Sync + Send,
    {
        items.into_iter().map(f).collect()
    }
}

// ---------------------------------------------------------------------------
// Distributed backend (feature = "hydra").
//
// Enable with:  --features hydra   and add to wave-core/Cargo.toml:
//     [dependencies.hydra-mpp]
//     git = "https://github.com/raw-lab/hydra-mpp"   # or path = "../hydra-mpp"
//     version = "1.0"
//
// HydraMPP fans the closure out across MPI-style ranks (and optional SLURM/GPU
// allocation). The adapter below maps `Executor::map` onto HydraMPP's owned-data
// parallel map. The exact symbol names track the raw-lab `hydra-mpp` 1.0 crate;
// adjust the single call site if the upstream signature differs.
// ---------------------------------------------------------------------------
#[cfg(feature = "hydra")]
pub use hydra_backend::HydraExecutor;

#[cfg(feature = "hydra")]
mod hydra_backend {
    use super::Executor;

    /// Distributed executor backed by HydraMPP.
    pub struct HydraExecutor {
        pool: hydra_mpp::Pool,
    }

    impl HydraExecutor {
        /// Initialise the HydraMPP runtime (ranks discovered from the launch
        /// environment, e.g. SLURM or `hydra` launcher).
        pub fn init() -> Self {
            HydraExecutor { pool: hydra_mpp::Pool::from_env() }
        }

        /// Wrap an existing pool.
        pub fn with_pool(pool: hydra_mpp::Pool) -> Self {
            HydraExecutor { pool }
        }
    }

    impl Executor for HydraExecutor {
        fn map<T, R, F>(&self, items: Vec<T>, f: F) -> Vec<R>
        where
            T: Send,
            R: Send,
            F: Fn(T) -> R + Sync + Send,
        {
            // `map_owned` distributes `items` by rank, applies `f`, and gathers
            // results back in input order.
            self.pool.map_owned(items, f)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rayon_and_serial_agree() {
        let input: Vec<u32> = (0..1000).collect();
        let a = RayonExecutor.map(input.clone(), |x| x * x + 1);
        let b = SerialExecutor.map(input, |x| x * x + 1);
        assert_eq!(a, b);
        assert_eq!(a[10], 101);
        assert_eq!(a.len(), 1000);
    }
}
