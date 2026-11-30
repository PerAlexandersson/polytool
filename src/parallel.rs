//! Deterministic thread-level parallelism: the `exact-algebra` facade, plus the matching
//! control of the multimodular real-root count.
//!
//! Everything of [`exact_algebra::parallel`] is re-exported unchanged, except that
//! [`set_thread_count`] also configures the private pool of
//! [`exact_real_roots::parallel`], so that one setting controls every parallel region of
//! the library. The environment variable `POLYTOOL_THREADS` is read by both.

pub use exact_algebra::parallel::*;

/// Set the number of threads of the parallel pools (highest precedence, above
/// `POLYTOOL_THREADS`).
///
/// Forwards to [`exact_algebra::parallel::set_thread_count`] and to the pool of the
/// multimodular real-root count. Call it before the first parallel region. Only the
/// facade's refusal is reported: the real-root pool cannot change a result, only its speed.
pub fn set_thread_count(threads: ThreadCount) -> Result<(), ThreadCountError> {
    let result = exact_algebra::parallel::set_thread_count(threads);
    if result.is_ok() {
        let _ = exact_real_roots::parallel::set_thread_count(threads.resolve());
    }
    result
}

// The scoped test hooks of both pools are separate (`exact_algebra::parallel::test_hooks` and
// `exact_real_roots::parallel::test_hooks`, each behind its `test-hooks` feature); a
// determinism gate enters both.
