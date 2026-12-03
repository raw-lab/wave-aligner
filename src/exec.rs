//! Parallel execution backend.
//!
//! Read mapping is embarrassingly parallel across reads, so the orchestrator is
//! written against a small [`Executor`] trait rather than a concrete pool. The
//! default [`RayonExecutor`] uses work-stealing threads. Multi-node execution is
//! done one level up, in the `wave` binary, with the `hydra-mpp` crate: HydraMPP ships
//! whole read *batches* (by registered task name) to nodes, and each node maps
//! its batch with rayon — closures cannot cross a network, so the distributed
//! layer works on named tasks rather than through this trait.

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
