//! Cooperative interruption of a running computation.
//!
//! A front end that runs a long computation for a client (the MCP server, for a cancelled
//! request) creates an [`InterruptionFlag`], runs the computation inside
//! [`with_interruption_flag`], and calls [`InterruptionFlag::request_interruption`] from
//! another thread. Long searches check [`interruption_requested`] at their budget points
//! (candidate, node and work-unit limits) and, once it is true, stop there as if that budget
//! were exhausted. The result of an interrupted computation is therefore incomplete and is
//! meant to be discarded. Without a request, or outside [`with_interruption_flag`], the
//! checks are false and every result is unchanged.
//!
//! The current flag is thread-local state of the calling thread; the parallel regions of
//! this module carry it to their tasks, so checks inside a region see it too.

use std::cell::RefCell;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

/// A shared request to stop a computation at its next budget point.
///
/// Clones share the request: interrupting one clone interrupts them all.
#[derive(Clone, Debug, Default)]
pub struct InterruptionFlag(Arc<AtomicBool>);

impl InterruptionFlag {
    /// A flag without a request.
    pub fn new() -> Self {
        Self::default()
    }

    /// Ask the computations running under this flag to stop. Cannot be undone.
    pub fn request_interruption(&self) {
        self.0.store(true, Ordering::Release);
    }

    /// Whether [`Self::request_interruption`] has been called on this flag or a clone.
    pub fn is_interruption_requested(&self) -> bool {
        self.0.load(Ordering::Acquire)
    }
}

thread_local! {
    /// The flag of the computation running on this thread, if any.
    static CURRENT_FLAG: RefCell<Option<InterruptionFlag>> = const { RefCell::new(None) };
}

/// Restores the previous flag of this thread when a scope ends, also on unwinding.
struct FlagScope(Option<InterruptionFlag>);

impl Drop for FlagScope {
    fn drop(&mut self) {
        let previous = self.0.take();
        CURRENT_FLAG.with(|flag| *flag.borrow_mut() = previous);
    }
}

/// Run `operation` with `flag` as the interruption flag of this thread and of the tasks of
/// the parallel regions it enters. Scopes nest; the innermost flag applies.
pub fn with_interruption_flag<R>(flag: &InterruptionFlag, operation: impl FnOnce() -> R) -> R {
    with_optional_interruption_flag(Some(flag), operation)
}

/// Whether the computation running on this thread has been asked to stop: true only inside
/// [`with_interruption_flag`] after [`InterruptionFlag::request_interruption`].
///
/// Budget points of long searches call it and stop as if their budget were exhausted, so an
/// interrupted result reports an exhausted budget and is meant to be discarded.
pub fn interruption_requested() -> bool {
    CURRENT_FLAG.with(|flag| {
        flag.borrow()
            .as_ref()
            .is_some_and(InterruptionFlag::is_interruption_requested)
    })
}

/// The flag of this thread, for a parallel region to hand to its tasks.
#[cfg_attr(
    not(all(feature = "parallel", not(target_arch = "wasm32"))),
    allow(dead_code)
)]
pub(super) fn current_interruption_flag() -> Option<InterruptionFlag> {
    CURRENT_FLAG.with(|flag| flag.borrow().clone())
}

/// Run `operation` with exactly `flag` (possibly none) as this thread's flag. A task of a
/// region always installs its region's flag, so that a worker that runs a task of another
/// region while it waits never lets that task see the wrong flag.
pub(super) fn with_optional_interruption_flag<R>(
    flag: Option<&InterruptionFlag>,
    operation: impl FnOnce() -> R,
) -> R {
    let previous = CURRENT_FLAG.with(|current| current.replace(flag.cloned()));
    let _scope = FlagScope(previous);
    operation()
}
