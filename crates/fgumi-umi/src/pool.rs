//! A shared, lazily built thread pool for UMI assignment.
//!
//! One [`AssignerPool`] handle is shared (by cloning) for a whole run. The underlying
//! pool is built on first parallel use, never for `threads <= 1`, and a failed build
//! falls back to sequential execution. Assignment output is identical with or without
//! the pool; only speed changes.

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

/// Handle to a per-run, lazily built rayon pool used to speed up UMI assignment.
///
/// Cloning is cheap and clones share one pool. The pool is built on the first call
/// that needs it; with `threads <= 1` it is never built. Results never depend on
/// whether the pool exists. Dropping the last clone tears the pool down: the dropping
/// thread does not block, and the pool's threads exit once their work in flight ends.
#[derive(Clone, Debug)]
pub struct AssignerPool {
    inner: Arc<Inner>,
}

#[derive(Debug)]
struct Inner {
    threads: usize,
    /// `None` inside the cell means the build was attempted and failed.
    pool: OnceLock<Option<rayon::ThreadPool>>,
    /// At most one position retains neighbour lists across every clone of this run's handle.
    retaining_neighbours: AtomicBool,
    #[cfg(test)]
    fail_build: bool,
    /// Build attempts, for tests that check a failed build is not retried.
    #[cfg(test)]
    builds: std::sync::atomic::AtomicUsize,
}

impl AssignerPool {
    /// Creates a handle for a pool of `threads` threads. Nothing is built yet.
    #[must_use]
    pub fn new(threads: usize) -> Self {
        Self {
            inner: Arc::new(Inner {
                threads,
                pool: OnceLock::new(),
                retaining_neighbours: AtomicBool::new(false),
                #[cfg(test)]
                fail_build: false,
                #[cfg(test)]
                builds: std::sync::atomic::AtomicUsize::new(0),
            }),
        }
    }

    /// Test-only handle whose pool build always fails.
    #[cfg(test)]
    pub(crate) fn failing(threads: usize) -> Self {
        Self {
            inner: Arc::new(Inner {
                threads,
                pool: OnceLock::new(),
                retaining_neighbours: AtomicBool::new(false),
                fail_build: true,
                builds: std::sync::atomic::AtomicUsize::new(0),
            }),
        }
    }

    /// The configured thread count. For tests and benchmarks.
    #[doc(hidden)]
    #[must_use]
    pub fn threads(&self) -> usize {
        self.inner.threads
    }

    /// Whether a build has been attempted (true even if it failed). For tests and
    /// benchmarks.
    #[doc(hidden)]
    #[must_use]
    pub fn is_built(&self) -> bool {
        self.inner.pool.get().is_some()
    }

    /// Admits one position to retain bounded neighbour lists until the returned permit drops.
    /// Never waits or builds the pool: a busy caller can use on-demand lookup instead, so
    /// concurrent positions do not multiply the retained-list memory bound.
    pub(crate) fn try_retain_neighbours(&self) -> Option<NeighbourRetention> {
        self.inner
            .retaining_neighbours
            .compare_exchange(false, true, Ordering::Acquire, Ordering::Relaxed)
            .ok()
            .map(|_| NeighbourRetention { inner: Arc::clone(&self.inner) })
    }

    /// Returns the pool, building it on first call. `None` when `threads <= 1`
    /// (never builds) or when the build failed (logged once).
    pub(crate) fn get(&self) -> Option<&rayon::ThreadPool> {
        if self.inner.threads <= 1 {
            return None;
        }
        self.inner
            .pool
            .get_or_init(|| match self.build() {
                Ok(pool) => Some(pool),
                Err(e) => {
                    log::warn!(
                        "failed to build the {}-thread UMI assignment pool, \
                         falling back to sequential assignment: {e}",
                        self.inner.threads
                    );
                    None
                }
            })
            .as_ref()
    }

    fn build(&self) -> Result<rayon::ThreadPool, rayon::ThreadPoolBuildError> {
        let builder = rayon::ThreadPoolBuilder::new()
            .num_threads(self.inner.threads)
            .thread_name(|i| format!("fgumi-umi-assign-{i}"));
        #[cfg(test)]
        self.inner.builds.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        #[cfg(test)]
        if self.inner.fail_build {
            return builder
                .spawn_handler(|_| Err(std::io::Error::other("simulated spawn failure")))
                .build();
        }
        builder.build()
    }
}

/// Exclusive admission for one position's retained neighbours, shared by every pool clone.
/// Keep this after the lists it protects so their allocation is freed before admission returns.
pub(crate) struct NeighbourRetention {
    inner: Arc<Inner>,
}

impl Drop for NeighbourRetention {
    fn drop(&mut self) {
        self.inner.retaining_neighbours.store(false, Ordering::Release);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    #[rstest]
    fn test_single_thread_never_builds(#[values(0, 1)] threads: usize) {
        let pool = AssignerPool::new(threads);
        assert!(pool.get().is_none());
        assert!(!pool.is_built());
    }

    #[rstest]
    fn test_builds_lazily_once() {
        let pool = AssignerPool::new(4);
        assert_eq!(pool.threads(), 4);
        assert!(!pool.is_built());
        let first = pool.get().expect("pool builds");
        assert!(pool.is_built());
        assert_eq!(first.current_num_threads(), 4);
        let clone = pool.clone();
        assert!(clone.is_built());
        assert!(std::ptr::eq(first, clone.get().unwrap()));
    }

    #[rstest]
    fn test_concurrent_first_use_builds_one_pool() {
        const THREADS: usize = 8;
        let pool = AssignerPool::new(4);
        // Release every thread at once so their first `get` calls overlap.
        let barrier = std::sync::Barrier::new(THREADS);
        let ptrs: Vec<usize> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..THREADS)
                .map(|_| {
                    let p = pool.clone();
                    let barrier = &barrier;
                    s.spawn(move || {
                        barrier.wait();
                        std::ptr::from_ref(p.get().unwrap()) as usize
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        assert!(ptrs.windows(2).all(|w| w[0] == w[1]));
    }

    #[rstest]
    fn test_failed_build_falls_back() {
        let pool = AssignerPool::failing(4);
        assert!(pool.get().is_none());
        assert!(pool.is_built());
        // The failure is cached: a second call does not retry the build.
        assert!(pool.get().is_none());
        assert!(pool.is_built());
        assert_eq!(pool.inner.builds.load(std::sync::atomic::Ordering::Relaxed), 1);
    }
}
