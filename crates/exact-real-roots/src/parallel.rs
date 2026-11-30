//! Optional thread-level parallelism for the multimodular Sturm--Habicht count.
//!
//! The per-prime images of the multimodular route are independent, so with the cargo
//! feature `parallel` (off by default; never on wasm32) they are computed on a private,
//! lazily built rayon pool and then combined in prime order by the unchanged sequential
//! fold. Results are therefore identical for every thread count and schedule.
//!
//! # Thread count
//!
//! The runtime default is one thread, so every region runs inline. In order of
//! precedence the count is set by [`set_thread_count`], by the environment variable
//! `POLYTOOL_THREADS=N|auto` (read once, at first use; an invalid value means one
//! thread), and otherwise it is one. The Polytool facade `polytool::parallel` forwards
//! its own `set_thread_count` here, so one setting controls both. The pool is built by
//! the first region that needs it and is never the global rayon pool; its size is fixed
//! from then on. Regions entered from a rayon worker thread run inline, so this pool is
//! never nested inside another one.
//!
//! A region also runs inline when its estimated total work is below
//! [`INLINE_WORK_THRESHOLD_MICROSECONDS`].

use std::fmt;

/// Largest accepted thread count.
pub const MAXIMUM_THREAD_COUNT: usize = 1024;

/// Regions whose estimated total work is below this many microseconds run inline.
pub const INLINE_WORK_THRESHOLD_MICROSECONDS: u64 = 200;

/// Environment variable selecting the thread count (`N` or `auto`) when
/// [`set_thread_count`] has not been called.
pub const THREADS_ENVIRONMENT_VARIABLE: &str = "POLYTOOL_THREADS";

/// Whether this build can run regions on several threads: the `parallel` feature is
/// enabled and the target is not wasm32.
pub const fn parallel_execution_available() -> bool {
    cfg!(all(feature = "parallel", not(target_arch = "wasm32")))
}

/// Why [`set_thread_count`] refused a thread count.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ThreadCountError {
    /// The count is zero or above [`MAXIMUM_THREAD_COUNT`].
    OutOfRange {
        /// The rejected count.
        requested_threads: usize,
    },
    /// The pool already exists with a different size.
    PoolAlreadyBuilt {
        /// The size of the existing pool.
        pool_threads: usize,
        /// The rejected count.
        requested_threads: usize,
    },
}

impl fmt::Display for ThreadCountError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutOfRange { requested_threads } => write!(
                f,
                "cannot use {requested_threads} threads: the range is 1..={MAXIMUM_THREAD_COUNT}"
            ),
            Self::PoolAlreadyBuilt {
                pool_threads,
                requested_threads,
            } => write!(
                f,
                "cannot use {requested_threads} threads: the pool already runs {pool_threads}"
            ),
        }
    }
}

impl std::error::Error for ThreadCountError {}

/// Set the number of threads of the pool (highest precedence, above `POLYTOOL_THREADS`).
///
/// Call it before the first parallel region: once the pool exists, a different size is
/// refused (the same size is accepted). Without parallel support the request is
/// validated and ignored.
pub fn set_thread_count(threads: usize) -> Result<(), ThreadCountError> {
    if !(1..=MAXIMUM_THREAD_COUNT).contains(&threads) {
        return Err(ThreadCountError::OutOfRange {
            requested_threads: threads,
        });
    }
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        backend::store_requested_thread_count(threads)
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    {
        Ok(())
    }
}

/// The number of threads that parallel regions use: the configured count, or one without
/// parallel support.
pub fn thread_count() -> usize {
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        backend::configured_thread_count()
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    {
        1
    }
}

/// Apply `map` to every item and return the results in input order.
///
/// `init` builds a scratch state, once for the whole region when it runs inline and once
/// per task chunk otherwise; the result must not depend on the state's history.
/// `total_work_microseconds` is the caller's estimate of the whole region, used only to
/// keep small regions inline.
pub(crate) fn ordered_map_with_state<T, R, S>(
    items: &[T],
    total_work_microseconds: u64,
    init: impl Fn() -> S + Sync + Send,
    map: impl Fn(&mut S, &T) -> R + Sync + Send,
) -> Vec<R>
where
    T: Sync,
    R: Send,
{
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        if items.len() >= 2 {
            if let Some(result) = backend::ordered_map(items, total_work_microseconds, &init, &map)
            {
                return result;
            }
        }
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    let _ = total_work_microseconds;
    let mut state = init();
    items.iter().map(|item| map(&mut state, item)).collect()
}

#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
mod backend {
    use super::{
        ThreadCountError, INLINE_WORK_THRESHOLD_MICROSECONDS, MAXIMUM_THREAD_COUNT,
        THREADS_ENVIRONMENT_VARIABLE,
    };
    use rayon::prelude::*;
    use rayon::ThreadPool;
    use std::cell::Cell;
    #[cfg(any(test, feature = "test-hooks"))]
    use std::collections::HashMap;
    use std::sync::atomic::{AtomicUsize, Ordering};
    #[cfg(any(test, feature = "test-hooks"))]
    use std::sync::Mutex;
    use std::sync::OnceLock;

    /// Stack size of the pool's workers: the per-prime work is shallow, but the default
    /// of the main thread is not guaranteed.
    const WORKER_STACK_BYTES: usize = 8 << 20;

    /// Thread count set by `set_thread_count`; zero means "not set".
    static REQUESTED_THREADS: AtomicUsize = AtomicUsize::new(0);
    static ENVIRONMENT_THREADS: OnceLock<usize> = OnceLock::new();
    static POOL: OnceLock<Option<&'static ThreadPool>> = OnceLock::new();
    /// Pools of the scoped test hook, one per size.
    #[cfg(any(test, feature = "test-hooks"))]
    static SCOPED_POOLS: Mutex<Option<HashMap<usize, Option<&'static ThreadPool>>>> =
        Mutex::new(None);

    thread_local! {
        pub(super) static SCOPED_THREADS: Cell<Option<usize>> = const { Cell::new(None) };
        pub(super) static STRESS_SEED: Cell<Option<u64>> = const { Cell::new(None) };
    }

    fn environment_thread_count() -> usize {
        let Ok(text) = std::env::var(THREADS_ENVIRONMENT_VARIABLE) else {
            return 1;
        };
        let text = text.trim();
        if text == "auto" {
            return std::thread::available_parallelism()
                .map_or(1, std::num::NonZeroUsize::get)
                .min(MAXIMUM_THREAD_COUNT);
        }
        text.parse::<usize>()
            .ok()
            .filter(|threads| (1..=MAXIMUM_THREAD_COUNT).contains(threads))
            .unwrap_or(1)
    }

    pub(super) fn configured_thread_count() -> usize {
        match REQUESTED_THREADS.load(Ordering::Acquire) {
            0 => *ENVIRONMENT_THREADS.get_or_init(environment_thread_count),
            threads => threads,
        }
    }

    fn build_pool(threads: usize) -> Option<&'static ThreadPool> {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .stack_size(WORKER_STACK_BYTES)
            .thread_name(|index| format!("exact-real-roots-{index}"))
            .build()
            .ok()
            .map(|pool| &*Box::leak(Box::new(pool)))
    }

    pub(super) fn store_requested_thread_count(threads: usize) -> Result<(), ThreadCountError> {
        if let Some(Some(pool)) = POOL.get() {
            let pool_threads = pool.current_num_threads();
            if pool_threads != threads {
                return Err(ThreadCountError::PoolAlreadyBuilt {
                    pool_threads,
                    requested_threads: threads,
                });
            }
        }
        REQUESTED_THREADS.store(threads, Ordering::Release);
        Ok(())
    }

    /// The pool a region entered here would use, with its size, or `None` to run inline.
    fn region_pool() -> Option<&'static ThreadPool> {
        if rayon::current_thread_index().is_some() {
            return None;
        }
        #[cfg(any(test, feature = "test-hooks"))]
        if let Some(threads) = SCOPED_THREADS.with(Cell::get) {
            if threads == 1 {
                return None;
            }
            let mut guard = SCOPED_POOLS.lock().unwrap_or_else(|e| e.into_inner());
            return *guard
                .get_or_insert_with(HashMap::new)
                .entry(threads)
                .or_insert_with(|| build_pool(threads));
        }
        let threads = configured_thread_count();
        if threads == 1 {
            return None;
        }
        *POOL.get_or_init(|| build_pool(threads))
    }

    fn stress_delay(seed: u64, item_index: usize) {
        let mut x = seed ^ (item_index as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        x ^= x >> 30;
        x = x.wrapping_mul(0xbf58_476d_1ce4_e5b9);
        x ^= x >> 27;
        std::thread::sleep(std::time::Duration::from_micros(x % 1500));
    }

    pub(super) fn ordered_map<T, R, S>(
        items: &[T],
        total_work_microseconds: u64,
        init: &(impl Fn() -> S + Sync + Send),
        map: &(impl Fn(&mut S, &T) -> R + Sync + Send),
    ) -> Option<Vec<R>>
    where
        T: Sync,
        R: Send,
    {
        let stress_seed = STRESS_SEED.with(Cell::get);
        if stress_seed.is_none() && total_work_microseconds < INLINE_WORK_THRESHOLD_MICROSECONDS {
            return None;
        }
        let pool = region_pool()?;
        Some(pool.install(|| {
            items
                .par_iter()
                .enumerate()
                .with_min_len(1)
                .map_init(init, |state, (index, item)| {
                    if let Some(seed) = stress_seed {
                        stress_delay(seed, index);
                    }
                    map(state, item)
                })
                .collect()
        }))
    }
}

/// Thread-local controls for determinism gates (feature `test-hooks`).
#[cfg(any(test, feature = "test-hooks"))]
pub mod test_hooks {
    /// Run `operation` with regions entered on this thread using `threads` threads (one
    /// runs them inline), on a pool cached per size, whatever the configured count.
    ///
    /// # Panics
    ///
    /// Panics unless `1 <= threads <= MAXIMUM_THREAD_COUNT`.
    pub fn with_thread_count<R>(threads: usize, operation: impl FnOnce() -> R) -> R {
        assert!(
            (1..=super::MAXIMUM_THREAD_COUNT).contains(&threads),
            "thread count {threads} out of range"
        );
        #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
        {
            struct Restore(Option<usize>);
            impl Drop for Restore {
                fn drop(&mut self) {
                    super::backend::SCOPED_THREADS.with(|cell| cell.set(self.0));
                }
            }
            let _restore =
                Restore(super::backend::SCOPED_THREADS.with(|cell| cell.replace(Some(threads))));
            operation()
        }
        #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
        {
            operation()
        }
    }

    /// Run `operation` with every task of a region entered on this thread delayed by a
    /// pseudo-random time (up to 1.5 ms) determined by `seed` and the item index, forcing
    /// out-of-order completion. Also dispatches regions below the inline threshold.
    pub fn with_stress_schedule<R>(seed: u64, operation: impl FnOnce() -> R) -> R {
        #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
        {
            struct Restore(Option<u64>);
            impl Drop for Restore {
                fn drop(&mut self) {
                    super::backend::STRESS_SEED.with(|cell| cell.set(self.0));
                }
            }
            let _restore =
                Restore(super::backend::STRESS_SEED.with(|cell| cell.replace(Some(seed))));
            operation()
        }
        #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
        {
            let _ = seed;
            operation()
        }
    }
}
