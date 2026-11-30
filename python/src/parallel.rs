//! Thread control: `polytool.set_thread_count` and `polytool.thread_count`.
//!
//! The library runs independent exact computations (for example the candidates of a
//! recurrence search) on one pool of worker threads. The pool has one thread unless the
//! count is raised; results never depend on it. The bindings release the GIL around the
//! kernels, so the workers run in parallel with other Python threads.

use crate::errors::PolytoolError;
use polytool::parallel::{self, ThreadCount};
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;

/// Convert the argument of `set_thread_count`: a positive `int` or `"auto"`.
fn parse_thread_count(threads: &Bound<'_, PyAny>) -> PyResult<ThreadCount> {
    if let Ok(text) = threads.extract::<String>() {
        return text
            .parse::<ThreadCount>()
            .map_err(|error| PolytoolError::new_err(error.to_string()));
    }
    if threads.is_instance_of::<pyo3::types::PyBool>() {
        return Err(PyTypeError::new_err(
            "threads must be a positive int or 'auto', not a bool",
        ));
    }
    match threads.extract::<i64>() {
        Ok(count) => count
            .to_string()
            .parse::<ThreadCount>()
            .map_err(|error| PolytoolError::new_err(error.to_string())),
        Err(_) => Err(PyTypeError::new_err(
            "threads must be a positive int or 'auto'",
        )),
    }
}

/// Set the number of threads that parallel regions of the library use.
///
/// ``threads`` is a positive ``int`` (at most 1024) or ``"auto"`` (the number of
/// available cores). The default is one thread, which runs everything on the calling
/// thread. Results, counters and budget outcomes are identical for every thread count;
/// only the running time changes.
///
/// The worker pool is built at the first parallel computation and keeps its size from
/// then on: call this function before the first heavy computation. Afterwards it raises
/// :class:`PolytoolError` unless it asks for the size the pool already has. The
/// environment variable ``POLYTOOL_THREADS`` (``N`` or ``auto``) sets the count when
/// this function is not called.
///
/// A process that forks (for example a ``multiprocessing`` parent with the ``fork``
/// start method) must not let the children reuse a pool built before the fork: a
/// forked child does not inherit the worker threads. Set the thread count in each
/// child before its first computation (or start children with ``spawn``).
///
/// >>> import polytool
/// >>> polytool.set_thread_count(1)
/// >>> polytool.thread_count()
/// 1
#[pyfunction]
pub fn set_thread_count(threads: &Bound<'_, PyAny>) -> PyResult<()> {
    let threads = parse_thread_count(threads)?;
    parallel::set_thread_count(threads).map_err(|error| PolytoolError::new_err(error.to_string()))
}

/// The number of threads that parallel regions use (1 unless raised with
/// :func:`set_thread_count` or ``POLYTOOL_THREADS``).
#[pyfunction]
pub fn thread_count() -> usize {
    parallel::thread_count()
}
