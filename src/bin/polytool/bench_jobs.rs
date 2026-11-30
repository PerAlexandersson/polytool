//! Shared `--jobs` handling of the benchmark harnesses (`bench kernels`,
//! `bench recurrence-fixtures`, `bench real-rootedness`).
//!
//! `--jobs N` runs independent cases through `polytool::parallel::ordered_map` on a pool of
//! `N` threads. Output order, verdicts and digests do not depend on it. Concurrent cases
//! distort each other's timings, so a timing run with more than one job needs
//! `--concurrent-timing`. `--jobs` is the outer level: it sizes the one pool of the
//! process, and regions nested inside a case (for example the candidate search of a
//! recurrence fixture) share that pool instead of adding threads, so a run never uses
//! more than `N` threads. It cannot be combined with a different `--threads` value.

use polytool::parallel::{ThreadCount, MAXIMUM_THREAD_COUNT};

/// Parse the value of `--jobs`.
pub(crate) fn parse_jobs(text: &str) -> Result<usize, String> {
    text.parse::<usize>()
        .ok()
        .filter(|jobs| (1..=MAXIMUM_THREAD_COUNT).contains(jobs))
        .ok_or_else(|| {
            format!("--jobs expects an integer between 1 and {MAXIMUM_THREAD_COUNT}, got '{text}'")
        })
}

/// Refuse option combinations that `--jobs` makes meaningless or misleading.
///
/// `timing_run` is true when the command reports wall-clock timings.
pub(crate) fn validate_jobs(
    jobs: usize,
    timing_run: bool,
    concurrent_timing: bool,
) -> Result<(), String> {
    if jobs <= 1 {
        return Ok(());
    }
    if timing_run && !concurrent_timing {
        return Err(format!(
            "--jobs {jobs} times cases concurrently, which distorts their timings; add \
             --concurrent-timing to accept that, or use --jobs with --emit-cases or \
             --check-results where available"
        ));
    }
    if let Some(threads) = crate::cli::explicit_thread_count() {
        if threads.resolve() != jobs {
            return Err(format!(
                "--jobs {jobs} runs on {jobs} threads and conflicts with --threads {threads}"
            ));
        }
    }
    Ok(())
}

/// Use `jobs` threads for the cases (overriding `POLYTOOL_THREADS`).
pub(crate) fn configure_jobs(jobs: usize) -> Result<(), String> {
    match std::num::NonZeroUsize::new(jobs) {
        Some(jobs) if jobs.get() > 1 => {
            polytool::parallel::set_thread_count(ThreadCount::Fixed(jobs))
                .map_err(|error| format!("--jobs: {error}"))
        }
        _ => Ok(()),
    }
}
