//! Deterministic thread-level parallelism: the `exact-algebra` facade, re-exported.
//!
//! Every parallel region of the library, including the multimodular real-root count of
//! `exact-real-roots`, runs on the one pool of [`exact_algebra::parallel`], so
//! [`set_thread_count`] (or the environment variable `POLYTOOL_THREADS`) controls them all.
//! The scoped test hooks are `exact_algebra::parallel::test_hooks` (feature `test-hooks`).

pub use exact_algebra::parallel::*;
