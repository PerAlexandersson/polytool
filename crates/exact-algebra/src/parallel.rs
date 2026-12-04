//! Deterministic thread-level parallelism: the single entry point for parallel regions.
//!
//! Every parallel region of the exact kernels and of their consumers goes through the two
//! primitives of this module, and both are deterministic by construction: their result is
//! the result of the plain sequential loop, for every thread count, including the first
//! panic in input order.
//!
//! - [`ordered_map`] applies a function to every item of a slice and returns the results
//!   in input order.
//! - [`ordered_first_success`] evaluates items of an iterator speculatively in windows and
//!   returns the records of the items up to and including the first success in input
//!   order; items after a known success see a [`Cancellation`] watermark and may stop
//!   early, and their records are discarded without trace.
//!
//! Rules for closures run in a region: do not read clocks, thread identifiers or completion
//! order, and fold any budget or counter into the returned record so that the caller can
//! commit it in input order. Thread-local state of the calling thread (recorders, test
//! hooks, verbose output) does not reach the worker threads; wrap such work in
//! [`sequential`]. The one exception is the interruption flag of
//! [`with_interruption_flag`], which every task of a region inherits from the thread that
//! entered it (see [`interruption_requested`]).
//!
//! # Thread count
//!
//! The runtime default is one thread, so that every region runs inline. The thread count is
//! chosen, from highest to lowest precedence, by [`set_thread_count`] (the CLI's global
//! `--threads N|auto` calls it), by the environment variable `POLYTOOL_THREADS=N|auto`
//! ([`THREADS_ENVIRONMENT_VARIABLE`], read once, at first use), and otherwise it is one.
//! Regions run on one dedicated pool, built lazily by the first region that needs it and
//! never the global rayon pool; its size is fixed from then on, so set the thread count
//! before the first parallel region. A process that forks (for example a Python
//! `multiprocessing` parent) must not let forked children use a pool built before the
//! fork: configure the thread count in the child instead.
//!
//! A region runs inline (a plain loop on the calling thread) when the thread count is one,
//! when it has fewer than two items, when its [`WorkEstimate`] is below
//! [`INLINE_WORK_THRESHOLD_MICROSECONDS`], inside [`sequential`], while a thread-local
//! arithmetic test hook is engaged or reduction profiling is enabled on the calling thread
//! (the recorders are thread-local), without the `parallel` cargo
//! feature, and always on wasm32. Regions nested inside a worker use the same pool.
//! [`region_thread_count`] reports the threads a region entered on the calling thread may
//! use (one whenever it would run inline), for callers that keep a sequential loop at one
//! thread or size speculative windows.
//!
//! # Test hooks
//!
//! With the `test-hooks` feature, `test_hooks` runs a closure under a scoped thread
//! count (one cached pool per size, for determinism gates) and a seeded stress schedule
//! that delays every task of a parallel region by a pseudo-random amount, forcing
//! out-of-order completion.
//!
//! ```
//! use exact_algebra::parallel::{ordered_first_success, ordered_map, ItemOutcome, WorkEstimate};
//!
//! let squares = ordered_map(&[1u64, 2, 3, 4], WorkEstimate::heavy(), |x| x * x);
//! assert_eq!(squares, vec![1, 4, 9, 16]);
//!
//! // The first item divisible by 7, with the records of the items before it.
//! let search = ordered_first_success(10u64..100, 8, WorkEstimate::heavy(), |x, _| {
//!     if x % 7 == 0 {
//!         ItemOutcome::Success(x)
//!     } else {
//!         ItemOutcome::Failure(x)
//!     }
//! });
//! assert_eq!(search.success_index, Some(4));
//! assert_eq!(search.records, vec![10, 11, 12, 13, 14]);
//! ```

use std::cell::Cell;
use std::fmt;
use std::num::NonZeroUsize;
use std::str::FromStr;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;

/// Environment variable selecting the thread count (`N` or `auto`) when
/// [`set_thread_count`] has not been called.
pub const THREADS_ENVIRONMENT_VARIABLE: &str = "POLYTOOL_THREADS";

/// Largest accepted thread count.
pub const MAXIMUM_THREAD_COUNT: usize = 1024;

/// Regions whose estimated total work (per-item estimate times the number of items, or
/// times the window of [`ordered_first_success`]) is below this many microseconds run
/// inline: dispatching a task costs a few microseconds.
pub const INLINE_WORK_THRESHOLD_MICROSECONDS: u64 = 200;

/// Whether this build can run regions on several threads: the `parallel` feature is
/// enabled and the target is not wasm32.
pub const fn parallel_execution_available() -> bool {
    cfg!(all(feature = "parallel", not(target_arch = "wasm32")))
}

// ---------------------------------------------------------------------------
// Thread count.

/// A requested number of threads.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ThreadCount {
    /// Exactly this many threads (at most [`MAXIMUM_THREAD_COUNT`]).
    Fixed(NonZeroUsize),
    /// One thread per available core (`std::thread::available_parallelism`, one if
    /// unknown), capped at [`MAXIMUM_THREAD_COUNT`].
    Automatic,
}

impl ThreadCount {
    /// The number of threads this request stands for.
    pub fn resolve(self) -> usize {
        match self {
            Self::Fixed(threads) => threads.get(),
            Self::Automatic => std::thread::available_parallelism()
                .map_or(1, NonZeroUsize::get)
                .min(MAXIMUM_THREAD_COUNT),
        }
    }
}

impl From<NonZeroUsize> for ThreadCount {
    fn from(threads: NonZeroUsize) -> Self {
        Self::Fixed(threads)
    }
}

impl fmt::Display for ThreadCount {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Fixed(threads) => write!(f, "{threads}"),
            Self::Automatic => f.write_str("auto"),
        }
    }
}

impl FromStr for ThreadCount {
    type Err = ThreadCountParseError;

    /// Parse `auto` or a decimal count between 1 and [`MAXIMUM_THREAD_COUNT`].
    fn from_str(text: &str) -> Result<Self, Self::Err> {
        let trimmed = text.trim();
        if trimmed == "auto" {
            return Ok(Self::Automatic);
        }
        trimmed
            .parse::<usize>()
            .ok()
            .filter(|threads| (1..=MAXIMUM_THREAD_COUNT).contains(threads))
            .and_then(NonZeroUsize::new)
            .map(Self::Fixed)
            .ok_or_else(|| ThreadCountParseError {
                text: text.to_string(),
            })
    }
}

/// A thread count that is neither `auto` nor a number between 1 and
/// [`MAXIMUM_THREAD_COUNT`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ThreadCountParseError {
    /// The rejected text.
    pub text: String,
}

impl fmt::Display for ThreadCountParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "invalid thread count `{}`: expected `auto` or a number between 1 and {}",
            self.text, MAXIMUM_THREAD_COUNT
        )
    }
}

impl std::error::Error for ThreadCountParseError {}

/// Why [`set_thread_count`] refused a thread count.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ThreadCountError {
    /// The pool already exists with a different number of threads; its size cannot change.
    PoolAlreadyBuilt {
        /// Threads of the existing pool.
        pool_threads: usize,
        /// The refused request.
        requested_threads: usize,
    },
    /// More than [`MAXIMUM_THREAD_COUNT`] threads were requested.
    TooManyThreads {
        /// The refused request.
        requested_threads: usize,
    },
}

impl fmt::Display for ThreadCountError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::PoolAlreadyBuilt {
                pool_threads,
                requested_threads,
            } => write!(
                f,
                "cannot use {requested_threads} threads: the thread pool already runs \
                 {pool_threads} threads (set the thread count before the first parallel region)"
            ),
            Self::TooManyThreads { requested_threads } => write!(
                f,
                "cannot use {requested_threads} threads: the maximum is {MAXIMUM_THREAD_COUNT}"
            ),
        }
    }
}

impl std::error::Error for ThreadCountError {}

/// Thread count set through [`set_thread_count`]; zero means "not set".
static REQUESTED_THREADS: AtomicUsize = AtomicUsize::new(0);
/// The thread count of [`THREADS_ENVIRONMENT_VARIABLE`], read once.
static ENVIRONMENT_THREADS: OnceLock<usize> = OnceLock::new();

/// Read [`THREADS_ENVIRONMENT_VARIABLE`] now: `Ok(None)` when it is unset or empty.
///
/// The facade itself reads the variable once, at the first use of the thread count, and
/// treats an invalid value as one thread; adapters call this function to report it.
pub fn environment_thread_count() -> Result<Option<ThreadCount>, ThreadCountParseError> {
    match std::env::var(THREADS_ENVIRONMENT_VARIABLE) {
        Ok(text) if text.trim().is_empty() => Ok(None),
        Ok(text) => text.parse().map(Some),
        Err(std::env::VarError::NotPresent) => Ok(None),
        Err(std::env::VarError::NotUnicode(_)) => Err(ThreadCountParseError {
            text: "<non-UTF-8 value>".to_string(),
        }),
    }
}

/// The configured thread count, whether or not this build can use it.
fn configured_thread_count() -> usize {
    match REQUESTED_THREADS.load(Ordering::Acquire) {
        0 => *ENVIRONMENT_THREADS.get_or_init(|| {
            environment_thread_count()
                .ok()
                .flatten()
                .map_or(1, ThreadCount::resolve)
        }),
        threads => threads,
    }
}

/// The number of threads that parallel regions entered outside a worker use: the
/// configured count (see the module documentation), or one when
/// [`parallel_execution_available`] is false.
pub fn thread_count() -> usize {
    if parallel_execution_available() {
        configured_thread_count()
    } else {
        1
    }
}

/// The number of threads a parallel region entered on the calling thread may use now.
///
/// One when such a region runs inline whatever its size and estimate: one configured thread,
/// inside [`sequential`], while a thread-local arithmetic test hook is engaged, without
/// parallel support. Otherwise the size of the pool the region would run on: the pool of the
/// worker the caller runs on, a scoped test-hook count, or the configured count. Callers use
/// it to keep their sequential loop when it is one and to size speculative windows; it never
/// builds the pool, and a region may still run inline (below the work threshold, or when the
/// pool cannot be built), so the result must not change any output.
pub fn region_thread_count() -> usize {
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        if regions_forced_inline() {
            1
        } else {
            backend::region_threads()
        }
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    {
        1
    }
}

/// Set the number of threads of the parallel pool (highest precedence, above
/// `POLYTOOL_THREADS`).
///
/// Call it before the first parallel region: once the pool exists, a different size is
/// refused with [`ThreadCountError::PoolAlreadyBuilt`] (the same size is accepted).
/// Without parallel support the request is recorded and [`thread_count`] stays one.
pub fn set_thread_count(threads: ThreadCount) -> Result<(), ThreadCountError> {
    let requested_threads = threads.resolve();
    if requested_threads > MAXIMUM_THREAD_COUNT {
        return Err(ThreadCountError::TooManyThreads { requested_threads });
    }
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        backend::store_requested_thread_count(requested_threads)
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    {
        REQUESTED_THREADS.store(requested_threads, Ordering::Release);
        Ok(())
    }
}

mod interruption;
pub use interruption::{interruption_requested, with_interruption_flag, InterruptionFlag};

// ---------------------------------------------------------------------------
// Scoped sequential execution.

thread_local! {
    /// Number of live [`sequential`] scopes on this thread.
    static SEQUENTIAL_DEPTH: Cell<usize> = const { Cell::new(0) };
}

/// Restores the sequential depth when a [`sequential`] scope ends, also on unwinding.
struct SequentialScope;

impl SequentialScope {
    fn enter() -> Self {
        SEQUENTIAL_DEPTH.with(|depth| depth.set(depth.get().saturating_add(1)));
        Self
    }
}

impl Drop for SequentialScope {
    fn drop(&mut self) {
        SEQUENTIAL_DEPTH.with(|depth| depth.set(depth.get().saturating_sub(1)));
    }
}

/// Run `operation` with every parallel region entered on this thread running inline.
///
/// Use it around work whose thread-local state (verbose output, recorders, test hooks)
/// must stay on the calling thread. Scopes nest.
pub fn sequential<R>(operation: impl FnOnce() -> R) -> R {
    let _scope = SequentialScope::enter();
    operation()
}

/// Whether regions entered on this thread must run inline regardless of the thread count.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn regions_forced_inline() -> bool {
    SEQUENTIAL_DEPTH.with(Cell::get) > 0
        || crate::integer_elimination::multimodular_route_disabled()
        || crate::multimodular_elimination::reduction_profiling_enabled()
}

// ---------------------------------------------------------------------------
// Work estimates and outcomes.

/// The caller's estimate of the cost of one item of a region, used only to decide
/// whether the region is worth dispatching to the pool (never to change a result).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct WorkEstimate {
    microseconds_per_item: u64,
}

impl WorkEstimate {
    /// About `microseconds` of work per item.
    pub const fn per_item_microseconds(microseconds: u64) -> Self {
        Self {
            microseconds_per_item: microseconds,
        }
    }

    /// Work large enough to dispatch any region of at least two items.
    pub const fn heavy() -> Self {
        Self::per_item_microseconds(u64::MAX)
    }

    /// The per-item estimate in microseconds.
    pub const fn microseconds_per_item(self) -> u64 {
        self.microseconds_per_item
    }

    /// Whether `items` such items justify a parallel region.
    #[cfg_attr(
        not(all(feature = "parallel", not(target_arch = "wasm32"))),
        allow(dead_code)
    )]
    fn justifies_parallel_region(self, items: usize) -> bool {
        let items = u64::try_from(items).unwrap_or(u64::MAX);
        items >= 2
            && self.microseconds_per_item.saturating_mul(items)
                >= INLINE_WORK_THRESHOLD_MICROSECONDS
    }
}

/// The result of evaluating one item in [`ordered_first_success`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ItemOutcome<R> {
    /// The item succeeded; the search stops at the first success in input order.
    Success(R),
    /// The item failed; the search continues.
    Failure(R),
}

impl<R> ItemOutcome<R> {
    /// Whether this is a [`ItemOutcome::Success`].
    pub fn is_success(&self) -> bool {
        matches!(self, Self::Success(_))
    }

    /// The record of the item.
    pub fn into_record(self) -> R {
        match self {
            Self::Success(record) | Self::Failure(record) => record,
        }
    }
}

/// The committed part of an [`ordered_first_success`] search.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FirstSuccess<R> {
    /// Records of the items in input order, up to and including the first success (all
    /// items when none succeeded): exactly the records of the sequential loop.
    pub records: Vec<R>,
    /// Zero-based input index of the first success (the last record), if any.
    pub success_index: Option<usize>,
}

/// The view an item of [`ordered_first_success`] has of the search.
#[derive(Debug)]
pub struct Cancellation<'a> {
    item_index: usize,
    watermark: Option<&'a AtomicUsize>,
}

impl Cancellation<'_> {
    /// Zero-based input index of the item.
    pub fn item_index(&self) -> usize {
        self.item_index
    }

    /// Whether an item with a smaller index has already succeeded, so that this item's
    /// record will be discarded and its evaluation may stop early. Never true for an
    /// item whose record is committed, and never true in a sequential search.
    pub fn is_cancelled(&self) -> bool {
        self.watermark
            .is_some_and(|watermark| watermark.load(Ordering::Acquire) < self.item_index)
    }
}

// ---------------------------------------------------------------------------
// The primitives.

/// Apply `map` to every item and return the results in input order.
///
/// Runs on the pool when parallel execution is enabled and worthwhile (see the module
/// documentation), otherwise as a plain loop; the result is the same either way.
///
/// # Panics
///
/// If `map` panics, the panic of the smallest-index item that panicked is propagated
/// (in parallel execution after all items have run).
pub fn ordered_map<T, R, F>(items: &[T], estimate: WorkEstimate, map: F) -> Vec<R>
where
    T: Sync,
    R: Send,
    F: Fn(&T) -> R + Sync,
{
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        if region_justified(items.len(), estimate) {
            if let Some(executor) = backend::Executor::for_region() {
                return backend::ordered_map(executor, items, &map);
            }
        }
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    let _ = estimate;
    items.iter().map(map).collect()
}

/// [`ordered_map`] with a scratch state: `init` builds the state once for the whole region
/// when it runs inline and once per task chunk otherwise, and `map` may reuse it. The
/// result must not depend on the state's history, so it is the same either way.
///
/// # Panics
///
/// As [`ordered_map`].
pub fn ordered_map_with_state<T, R, S, I, F>(
    items: &[T],
    estimate: WorkEstimate,
    init: I,
    map: F,
) -> Vec<R>
where
    T: Sync,
    R: Send,
    I: Fn() -> S + Sync + Send,
    F: Fn(&mut S, &T) -> R + Sync + Send,
{
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        if region_justified(items.len(), estimate) {
            if let Some(executor) = backend::Executor::for_region() {
                return backend::ordered_map_with_state(executor, items, &init, &map);
            }
        }
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    let _ = estimate;
    let mut state = init();
    items.iter().map(|item| map(&mut state, item)).collect()
}

/// Evaluate items in input order until the first success, speculatively `window` items at
/// a time, and return the records up to and including the first success.
///
/// Items are pulled from `items` on the calling thread, in order, one window at a time;
/// `window == 0` selects four items per thread. In parallel execution up to `window - 1`
/// items after the first success are pulled and evaluated speculatively: they see
/// [`Cancellation::is_cancelled`] once a smaller index has succeeded, and their records
/// and panics are discarded. The returned records are exactly those of the sequential
/// loop (which stops at the first success), so the iterator must not have side effects
/// that the caller relies on.
///
/// # Panics
///
/// A panic of an item before the first success is propagated (the one with the smallest
/// index); panics of speculative items after it are discarded.
pub fn ordered_first_success<I, T, R, F>(
    items: I,
    window: usize,
    estimate: WorkEstimate,
    evaluate: F,
) -> FirstSuccess<R>
where
    I: IntoIterator<Item = T>,
    T: Send,
    R: Send,
    F: Fn(T, &Cancellation<'_>) -> ItemOutcome<R> + Sync,
{
    let items = items.into_iter();
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        if window != 1 && !regions_forced_inline() {
            if let Some(executor) = backend::Executor::for_region() {
                let window = if window == 0 {
                    executor.threads().saturating_mul(4)
                } else {
                    window
                };
                if region_justified(window, estimate) {
                    return backend::ordered_first_success(executor, items, window, &evaluate);
                }
            }
        }
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    let _ = (window, estimate);
    sequential_first_success(items, &evaluate)
}

/// The sequential loop of [`ordered_first_success`].
fn sequential_first_success<T, R>(
    items: impl Iterator<Item = T>,
    evaluate: &impl Fn(T, &Cancellation<'_>) -> ItemOutcome<R>,
) -> FirstSuccess<R> {
    let mut records = Vec::new();
    for (item_index, item) in items.enumerate() {
        let cancellation = Cancellation {
            item_index,
            watermark: None,
        };
        match evaluate(item, &cancellation) {
            ItemOutcome::Success(record) => {
                records.push(record);
                return FirstSuccess {
                    records,
                    success_index: Some(item_index),
                };
            }
            ItemOutcome::Failure(record) => records.push(record),
        }
    }
    FirstSuccess {
        records,
        success_index: None,
    }
}

/// Whether a region of `items` items with this estimate may leave the calling thread.
/// The seeded stress schedule of the test hooks disables the work threshold.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn region_justified(items: usize, estimate: WorkEstimate) -> bool {
    if items < 2 || regions_forced_inline() {
        return false;
    }
    hooks::stress_seed().is_some() || estimate.justifies_parallel_region(items)
}

// ---------------------------------------------------------------------------
// The rayon backend.

#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
mod backend {
    use super::interruption::{current_interruption_flag, with_optional_interruption_flag};
    use super::{
        configured_thread_count, hooks, Cancellation, FirstSuccess, InterruptionFlag, ItemOutcome,
        ThreadCountError, REQUESTED_THREADS,
    };
    use rayon::prelude::*;
    use rayon::ThreadPool;
    use std::cell::Cell;
    use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Mutex, OnceLock, PoisonError};

    /// Stack size of a worker thread (the usual main-thread size, since exact
    /// algorithms may recurse deeply).
    const WORKER_STACK_BYTES: usize = 8 * 1024 * 1024;

    thread_local! {
        /// Set on the worker threads of the facade's pools.
        static FACADE_WORKER: Cell<bool> = const { Cell::new(false) };
    }

    /// The process-wide pool, once built.
    static GLOBAL_POOL: OnceLock<&'static ThreadPool> = OnceLock::new();
    /// Serializes building the pool with changes of the requested thread count.
    static POOL_CONFIGURATION: Mutex<PoolConfiguration> = Mutex::new(PoolConfiguration {
        build_failed: false,
    });

    struct PoolConfiguration {
        /// A failed build is not retried; regions then run inline.
        build_failed: bool,
    }

    pub(super) fn build_pool(threads: usize) -> Option<&'static ThreadPool> {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .thread_name(|index| format!("polytool-parallel-{index}"))
            .stack_size(WORKER_STACK_BYTES)
            .start_handler(|_| FACADE_WORKER.with(|worker| worker.set(true)))
            .build()
            .ok()
            .map(|pool| &*Box::leak(Box::new(pool)))
    }

    pub(super) fn store_requested_thread_count(threads: usize) -> Result<(), ThreadCountError> {
        let _configuration = POOL_CONFIGURATION
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        if let Some(pool) = GLOBAL_POOL.get() {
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

    fn global_pool() -> Option<&'static ThreadPool> {
        if let Some(pool) = GLOBAL_POOL.get() {
            return Some(pool);
        }
        let mut configuration = POOL_CONFIGURATION
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        if let Some(pool) = GLOBAL_POOL.get() {
            return Some(pool);
        }
        if configuration.build_failed {
            return None;
        }
        let threads = configured_thread_count();
        if threads <= 1 {
            return None;
        }
        match build_pool(threads) {
            Some(pool) => Some(*GLOBAL_POOL.get_or_init(|| pool)),
            None => {
                configuration.build_failed = true;
                None
            }
        }
    }

    /// The threads of the pool a region entered on this thread would use (see
    /// [`super::region_thread_count`]), without building the pool.
    pub(super) fn region_threads() -> usize {
        let threads = if FACADE_WORKER.with(Cell::get) {
            rayon::current_num_threads()
        } else if let Some(threads) = hooks::scoped_thread_count() {
            threads
        } else {
            configured_thread_count()
        };
        threads.max(1)
    }

    /// Where the tasks of a region run.
    #[derive(Clone, Copy)]
    pub(super) enum Executor {
        /// The region is nested in a worker task: use that worker's pool.
        CurrentWorkerPool,
        /// Install the region in this pool.
        Pool(&'static ThreadPool),
    }

    impl Executor {
        /// The executor of a region entered on this thread, or `None` to run inline.
        pub(super) fn for_region() -> Option<Self> {
            if FACADE_WORKER.with(Cell::get) {
                return (rayon::current_num_threads() > 1).then_some(Self::CurrentWorkerPool);
            }
            if let Some(threads) = hooks::scoped_thread_count() {
                return if threads > 1 {
                    hooks::scoped_pool(threads).map(Self::Pool)
                } else {
                    None
                };
            }
            if configured_thread_count() <= 1 {
                return None;
            }
            global_pool().map(Self::Pool)
        }

        pub(super) fn threads(self) -> usize {
            match self {
                Self::CurrentWorkerPool => rayon::current_num_threads(),
                Self::Pool(pool) => pool.current_num_threads(),
            }
        }

        fn run<R: Send>(self, operation: impl FnOnce() -> R + Send) -> R {
            match self {
                Self::CurrentWorkerPool => operation(),
                Self::Pool(pool) => pool.install(operation),
            }
        }
    }

    /// Run one task on a worker: the stress delay, then the task with its panic caught,
    /// under the interruption flag of the thread that entered the region.
    fn run_task<R>(
        stress_seed: Option<u64>,
        interruption: Option<&InterruptionFlag>,
        item_index: usize,
        task: impl FnOnce() -> R,
    ) -> std::thread::Result<R> {
        hooks::delay_task(stress_seed, item_index);
        hooks::with_task_stress_seed(stress_seed, || {
            with_optional_interruption_flag(interruption, || catch_unwind(AssertUnwindSafe(task)))
        })
    }

    pub(super) fn ordered_map<T, R, F>(executor: Executor, items: &[T], map: &F) -> Vec<R>
    where
        T: Sync,
        R: Send,
        F: Fn(&T) -> R + Sync,
    {
        let stress_seed = hooks::stress_seed();
        let interruption = current_interruption_flag();
        let interruption = interruption.as_ref();
        let outcomes: Vec<std::thread::Result<R>> = executor.run(|| {
            items
                .par_iter()
                .enumerate()
                .map(|(item_index, item)| {
                    run_task(stress_seed, interruption, item_index, || map(item))
                })
                .collect()
        });
        outcomes
            .into_iter()
            .map(|outcome| outcome.unwrap_or_else(|payload| resume_unwind(payload)))
            .collect()
    }

    pub(super) fn ordered_map_with_state<T, R, S, I, F>(
        executor: Executor,
        items: &[T],
        init: &I,
        map: &F,
    ) -> Vec<R>
    where
        T: Sync,
        R: Send,
        I: Fn() -> S + Sync + Send,
        F: Fn(&mut S, &T) -> R + Sync + Send,
    {
        let stress_seed = hooks::stress_seed();
        let interruption = current_interruption_flag();
        let interruption = interruption.as_ref();
        let outcomes: Vec<std::thread::Result<R>> = executor.run(|| {
            items
                .par_iter()
                .enumerate()
                .map_init(init, |state, (item_index, item)| {
                    run_task(stress_seed, interruption, item_index, || map(state, item))
                })
                .collect()
        });
        outcomes
            .into_iter()
            .map(|outcome| outcome.unwrap_or_else(|payload| resume_unwind(payload)))
            .collect()
    }

    pub(super) fn ordered_first_success<T, R, F>(
        executor: Executor,
        mut items: impl Iterator<Item = T>,
        window: usize,
        evaluate: &F,
    ) -> FirstSuccess<R>
    where
        T: Send,
        R: Send,
        F: Fn(T, &Cancellation<'_>) -> ItemOutcome<R> + Sync,
    {
        let stress_seed = hooks::stress_seed();
        let interruption = current_interruption_flag();
        let interruption = interruption.as_ref();
        // The smallest index known to have succeeded (`usize::MAX`: none yet).
        let watermark = AtomicUsize::new(usize::MAX);
        let mut records = Vec::new();
        let mut next_index = 0usize;
        loop {
            let batch: Vec<(usize, T)> = items
                .by_ref()
                .take(window)
                .enumerate()
                .map(|(offset, item)| (next_index + offset, item))
                .collect();
            if batch.is_empty() {
                return FirstSuccess {
                    records,
                    success_index: None,
                };
            }
            next_index += batch.len();
            let watermark = &watermark;
            let outcomes: Vec<std::thread::Result<ItemOutcome<R>>> = executor.run(|| {
                batch
                    .into_par_iter()
                    .map(|(item_index, item)| {
                        run_task(stress_seed, interruption, item_index, || {
                            let cancellation = Cancellation {
                                item_index,
                                watermark: Some(watermark),
                            };
                            let outcome = evaluate(item, &cancellation);
                            if outcome.is_success() {
                                watermark.fetch_min(item_index, Ordering::AcqRel);
                            }
                            outcome
                        })
                    })
                    .collect()
            });
            // Commit in input order; everything after the first success is discarded.
            for outcome in outcomes {
                match outcome {
                    Err(payload) => resume_unwind(payload),
                    Ok(ItemOutcome::Success(record)) => {
                        records.push(record);
                        return FirstSuccess {
                            success_index: Some(records.len() - 1),
                            records,
                        };
                    }
                    Ok(ItemOutcome::Failure(record)) => records.push(record),
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Test hooks.

#[cfg(all(
    feature = "parallel",
    not(target_arch = "wasm32"),
    any(test, feature = "test-hooks")
))]
mod hooks {
    use std::cell::Cell;
    use std::sync::{Mutex, OnceLock, PoisonError};

    /// Largest stress delay of one task, in microseconds.
    const MAXIMUM_STRESS_DELAY_MICROSECONDS: u64 = 1500;

    thread_local! {
        pub(super) static SCOPED_THREADS: Cell<Option<usize>> = const { Cell::new(None) };
        pub(super) static STRESS_SEED: Cell<Option<u64>> = const { Cell::new(None) };
    }

    static ENVIRONMENT_STRESS_SEED: OnceLock<Option<u64>> = OnceLock::new();
    static SCOPED_POOLS: Mutex<Vec<(usize, &'static rayon::ThreadPool)>> = Mutex::new(Vec::new());

    pub(super) fn scoped_thread_count() -> Option<usize> {
        SCOPED_THREADS.with(Cell::get)
    }

    /// The cached pool of a scoped thread count.
    pub(super) fn scoped_pool(threads: usize) -> Option<&'static rayon::ThreadPool> {
        let mut pools = SCOPED_POOLS.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some((_, pool)) = pools.iter().find(|(size, _)| *size == threads) {
            return Some(pool);
        }
        let pool = super::backend::build_pool(threads)?;
        pools.push((threads, pool));
        Some(pool)
    }

    pub(super) fn stress_seed() -> Option<u64> {
        STRESS_SEED.with(Cell::get).or_else(|| {
            *ENVIRONMENT_STRESS_SEED.get_or_init(|| {
                std::env::var(super::test_hooks::STRESS_SEED_ENVIRONMENT_VARIABLE)
                    .ok()
                    .and_then(|text| text.trim().parse().ok())
            })
        })
    }

    fn splitmix64(mut state: u64) -> u64 {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        state = (state ^ (state >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        state = (state ^ (state >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        state ^ (state >> 31)
    }

    /// Sleep a pseudo-random time determined by the seed and the item index.
    pub(super) fn delay_task(seed: Option<u64>, item_index: usize) {
        if let Some(seed) = seed {
            let mixed = splitmix64(seed ^ splitmix64(item_index as u64));
            let microseconds = mixed % (MAXIMUM_STRESS_DELAY_MICROSECONDS + 1);
            std::thread::sleep(std::time::Duration::from_micros(microseconds));
        }
    }

    /// Run a task with the region's stress seed visible to regions nested in it.
    pub(super) fn with_task_stress_seed<R>(seed: Option<u64>, task: impl FnOnce() -> R) -> R {
        struct Restore(Option<u64>);
        impl Drop for Restore {
            fn drop(&mut self) {
                STRESS_SEED.with(|cell| cell.set(self.0));
            }
        }
        let _restore = Restore(STRESS_SEED.with(|cell| cell.replace(seed)));
        task()
    }
}

#[cfg(all(
    feature = "parallel",
    not(target_arch = "wasm32"),
    not(any(test, feature = "test-hooks"))
))]
mod hooks {
    pub(super) fn scoped_thread_count() -> Option<usize> {
        None
    }

    pub(super) fn scoped_pool(_threads: usize) -> Option<&'static rayon::ThreadPool> {
        None
    }

    pub(super) fn stress_seed() -> Option<u64> {
        None
    }

    pub(super) fn delay_task(_seed: Option<u64>, _item_index: usize) {}

    pub(super) fn with_task_stress_seed<R>(_seed: Option<u64>, task: impl FnOnce() -> R) -> R {
        task()
    }
}

/// Thread-local controls for determinism gates (feature `test-hooks`).
///
/// Both controls apply to regions entered on the calling thread and to regions nested in
/// their tasks; without parallel support they only run the closure.
#[cfg(any(test, feature = "test-hooks"))]
pub mod test_hooks {
    /// Environment variable with a stress seed (a decimal `u64`) for every region of the
    /// process, read once; for end-to-end gates of executables built with `test-hooks`.
    pub const STRESS_SEED_ENVIRONMENT_VARIABLE: &str = "POLYTOOL_TEST_PARALLEL_STRESS_SEED";

    /// Run `operation` with regions entered on this thread using `threads` threads (one
    /// runs them inline), on a pool cached per size, whatever the configured thread count.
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
                    super::hooks::SCOPED_THREADS.with(|cell| cell.set(self.0));
                }
            }
            let _restore =
                Restore(super::hooks::SCOPED_THREADS.with(|cell| cell.replace(Some(threads))));
            operation()
        }
        #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
        {
            operation()
        }
    }

    /// Run `operation` with every task of a parallel region entered on this thread
    /// delayed by a pseudo-random time (up to 1.5 ms) determined by `seed` and the item
    /// index, forcing out-of-order completion. The schedule also dispatches regions below
    /// the inline work threshold.
    pub fn with_stress_schedule<R>(seed: u64, operation: impl FnOnce() -> R) -> R {
        #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
        {
            super::hooks::with_task_stress_seed(Some(seed), operation)
        }
        #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
        {
            let _ = seed;
            operation()
        }
    }
}

#[cfg(test)]
mod tests;
