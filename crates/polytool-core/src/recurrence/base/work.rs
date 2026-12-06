//! Deterministic work accounting for the exact solves of the recurrence search.
//!
//! A [`WorkMeter`] counts abstract work units, never time, so a search that
//! stops when its limit is reached stops at the same step on every machine.
//! The units are a fixed model of the arithmetic of each stage, computed from
//! the dimensions of the system and not from the data:
//!
//! * a linear solve of an `r x c` system (modular or exact) costs
//!   [`elimination_work`]`(r, c) = r * c * (min(r, c) + 1)`, the field
//!   operations of dense Gaussian elimination plus the assembly of the matrix;
//! * checking a candidate against `r` equations in `c` unknowns costs `r * c`;
//! * precomputing the derivative rows and the modular images costs one unit
//!   per coefficient and derivative order (and prime);
//! * every candidate costs one unit of bookkeeping.
//!
//! A stage is charged *before* it runs and runs only when its whole cost
//! fits in the remaining limit, so the units used never exceed the limit.
//! The first stage that does not fit marks the meter exhausted; the callers
//! stop as soon as they see it.
//!
//! # Speculative evaluation
//!
//! The parallel candidate search (`fit::adaptive`) evaluates candidates ahead
//! of the committed one, each on a private meter ([`WorkMeter::speculative`])
//! and commits them in candidate order. This is exact because of one
//! invariant, which every user of the meter keeps: *the evaluation of a
//! candidate depends on its meter only through the results of
//! [`WorkMeter::try_charge`] and [`WorkMeter::is_exhausted`]* (never through
//! [`WorkMeter::used`], which only fills the reported counters), and its
//! charges depend only on the candidate and the search input. Charges are
//! nonnegative, so a sequence of charges all fit in a remaining budget
//! exactly when their sum does. Hence a candidate evaluated on a private
//! meter whose limit is at least the budget remaining when it is committed
//!
//! * either never fails a charge, and then it took exactly the steps of the
//!   sequential evaluation and charged the same total, which the committing
//!   search adds with [`WorkMeter::charge_if_fits`] (no other charge happens
//!   between the candidate's charges in the sequential search);
//! * or its total does not fit (its private meter ran out, or the sum exceeds
//!   the committed remainder), and then the sequential evaluation would have
//!   failed a charge too: the record is discarded and the candidate re-run on
//!   the real meter, which reproduces the exact exhaustion point.
//!
//! A private meter also refuses every charge once a shared
//! [`CancellationWatermark`] is below its candidate's index (an earlier
//! candidate ended the search), so a cancelled evaluation leaves through the
//! same exits as an exhausted one; its record is never committed.
//!
//! Every meter also refuses every charge once the computation is interrupted
//! ([`crate::parallel::interruption_requested`]): the search then stops as if
//! its limit were reached, and its caller discards the result.
//!
//! Computations without a meter (the complete-space and implicit-relation
//! searches, the implicit transport, the interlacing refinements, the BKW
//! certification and the Veronese lifts) call [`check_interruption`] at their
//! loop boundaries and before they return, so an interrupted run ends with a
//! [`RecurrenceError::BudgetExhausted`](crate::recurrence::RecurrenceError::BudgetExhausted)
//! error, never with a report.

use std::cell::Cell;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

/// A shared counter of deterministic work units with an optional limit.
#[derive(Debug)]
#[doc(hidden)]
pub struct WorkMeter {
    used: Cell<u64>,
    limit: Option<u64>,
    exhausted: Cell<bool>,
    /// For a speculative meter: the shared watermark and this candidate's
    /// index in its window.
    cancellation: Option<(CancellationWatermark, usize)>,
    /// Whether a charge was refused because of the watermark.
    cancelled: Cell<bool>,
}

impl WorkMeter {
    /// A meter that stops charging once `limit` units would be exceeded
    /// (`None`: only count).
    #[doc(hidden)]
    pub fn new(limit: Option<u64>) -> Self {
        Self {
            used: Cell::new(0),
            limit,
            exhausted: Cell::new(false),
            cancellation: None,
            cancelled: Cell::new(false),
        }
    }

    /// The private meter of a speculatively evaluated candidate (module
    /// documentation): it counts from zero up to `limit` and refuses every
    /// charge once `watermark` is below `index`.
    #[doc(hidden)]
    pub fn speculative(limit: Option<u64>, watermark: CancellationWatermark, index: usize) -> Self {
        Self {
            cancellation: Some((watermark, index)),
            ..Self::new(limit)
        }
    }

    /// Charge `units`.  Returns `false`, without charging, when they do not
    /// fit in the remaining limit (and from then on for every charge).  A
    /// speculative meter also refuses once its candidate is cancelled, and
    /// every meter once the computation is interrupted.
    #[doc(hidden)]
    pub fn try_charge(&self, units: u64) -> bool {
        if self.exhausted.get() {
            return false;
        }
        if crate::parallel::interruption_requested() {
            self.exhausted.set(true);
            return false;
        }
        if let Some((watermark, index)) = &self.cancellation {
            if watermark.cancels(*index) {
                self.cancelled.set(true);
                self.exhausted.set(true);
                return false;
            }
        }
        let total = self.used.get().saturating_add(units);
        if self.limit.is_some_and(|limit| total > limit) {
            self.exhausted.set(true);
            return false;
        }
        self.used.set(total);
        true
    }

    /// Charge the whole total of a speculatively evaluated candidate when it
    /// fits in the remaining limit.  Unlike [`Self::try_charge`], a total that
    /// does not fit leaves the meter unchanged (not exhausted), so that the
    /// candidate can be re-run on it.
    #[doc(hidden)]
    pub fn charge_if_fits(&self, units: u64) -> bool {
        if self.exhausted.get() || self.remaining().is_some_and(|remaining| units > remaining) {
            return false;
        }
        self.try_charge(units)
    }

    /// Units that still fit (`None`: unlimited).
    #[doc(hidden)]
    pub fn remaining(&self) -> Option<u64> {
        self.limit
            .map(|limit| limit.saturating_sub(self.used.get()))
    }

    /// Units charged so far.  Only for the reported counters: the evaluation
    /// of a candidate must not depend on it (module documentation).
    #[doc(hidden)]
    pub fn used(&self) -> u64 {
        self.used.get()
    }

    /// True once a charge did not fit (or, for a speculative meter, was
    /// refused after cancellation).
    #[doc(hidden)]
    pub fn is_exhausted(&self) -> bool {
        self.exhausted.get()
    }

    /// Whether a charge was refused because the candidate was cancelled.
    #[doc(hidden)]
    pub fn was_cancelled(&self) -> bool {
        self.cancelled.get()
    }
}

/// The smallest window index of a speculatively evaluated candidate that ends
/// the search (shared by the private meters of one window; `usize::MAX`: none
/// yet).  Candidates with a larger index are cancelled: their records would be
/// discarded.
#[derive(Debug, Clone)]
#[doc(hidden)]
pub struct CancellationWatermark(Arc<AtomicUsize>);

impl CancellationWatermark {
    /// A watermark that cancels nothing yet.
    #[doc(hidden)]
    pub fn new() -> Self {
        Self(Arc::new(AtomicUsize::new(usize::MAX)))
    }

    /// Record that the candidate at `index` ends the search.
    #[doc(hidden)]
    pub fn lower_to(&self, index: usize) {
        self.0.fetch_min(index, Ordering::AcqRel);
    }

    /// Whether the candidate at `index` is cancelled.
    #[doc(hidden)]
    pub fn cancels(&self, index: usize) -> bool {
        self.0.load(Ordering::Acquire) < index
    }
}

/// Stop an interrupted computation: an error
/// ([`RecurrenceError::BudgetExhausted`](crate::recurrence::RecurrenceError::BudgetExhausted),
/// message `the computation was interrupted`) once
/// [`crate::parallel::interruption_requested`] is true, and `Ok(())` otherwise, in
/// particular always outside [`crate::parallel::with_interruption_flag`].
///
/// A search without a [`WorkMeter`] calls it at its candidate, shape, row or stage
/// boundaries and once more before it returns its report, so an interrupted run never
/// returns a report (module documentation).
#[doc(hidden)]
pub fn check_interruption() -> Result<(), crate::recurrence::RecurrenceError> {
    if crate::parallel::interruption_requested() {
        Err(crate::recurrence::RecurrenceError::BudgetExhausted(
            "the computation was interrupted".into(),
        ))
    } else {
        Ok(())
    }
}

/// Work units of one dense linear solve of `rows x columns` (see the module
/// documentation).
#[doc(hidden)]
pub fn elimination_work(rows: usize, columns: usize) -> u64 {
    let rows = rows as u64;
    let columns = columns as u64;
    rows.saturating_mul(columns)
        .saturating_mul(rows.min(columns).saturating_add(1))
}

/// Work units of evaluating `rows` equations in `columns` unknowns.
#[doc(hidden)]
pub fn evaluation_work(rows: usize, columns: usize) -> u64 {
    (rows as u64).saturating_mul(columns as u64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_charge_that_does_not_fit_is_refused_and_sticky() {
        let meter = WorkMeter::new(Some(10));
        assert!(meter.try_charge(6));
        assert!(!meter.try_charge(5));
        assert!(meter.is_exhausted());
        assert!(!meter.try_charge(1));
        assert_eq!(meter.used(), 6);
        let counting = WorkMeter::new(None);
        assert!(counting.try_charge(u64::MAX));
        assert!(counting.try_charge(1));
        assert!(!counting.is_exhausted());
    }

    #[test]
    fn a_whole_total_is_charged_only_when_it_fits_and_never_exhausts() {
        let meter = WorkMeter::new(Some(10));
        assert_eq!(meter.remaining(), Some(10));
        assert!(meter.charge_if_fits(4));
        assert!(!meter.charge_if_fits(7));
        assert!(!meter.is_exhausted());
        assert_eq!(meter.used(), 4);
        assert!(meter.try_charge(6));
        assert_eq!(meter.remaining(), Some(0));
        assert!(!meter.try_charge(1));
        assert!(!meter.charge_if_fits(0));
        assert_eq!(WorkMeter::new(None).remaining(), None);
    }

    #[test]
    fn a_speculative_meter_stops_once_an_earlier_candidate_ends_the_search() {
        let watermark = CancellationWatermark::new();
        let early = WorkMeter::speculative(None, watermark.clone(), 2);
        let late = WorkMeter::speculative(Some(100), watermark.clone(), 5);
        assert!(early.try_charge(3) && late.try_charge(3));
        watermark.lower_to(4);
        watermark.lower_to(7);
        assert!(early.try_charge(1));
        assert!(!late.try_charge(1));
        assert!(late.is_exhausted() && late.was_cancelled());
        assert!(!early.was_cancelled());
        assert_eq!((early.used(), late.used()), (4, 3));
        // The candidate at the watermark itself is never cancelled.
        assert!(!watermark.cancels(4));
    }

    #[test]
    fn an_interrupted_computation_charges_nothing() {
        use crate::parallel::{with_interruption_flag, InterruptionFlag};
        let flag = InterruptionFlag::new();
        let meter = WorkMeter::new(None);
        with_interruption_flag(&flag, || {
            assert!(meter.try_charge(3));
            flag.request_interruption();
            assert!(!meter.try_charge(1));
        });
        assert!(meter.is_exhausted() && !meter.was_cancelled());
        assert_eq!(meter.used(), 3);
    }

    #[test]
    fn an_interruption_check_fails_only_after_a_request() {
        use crate::parallel::{with_interruption_flag, InterruptionFlag};
        use crate::recurrence::RecurrenceError;
        let flag = InterruptionFlag::new();
        assert_eq!(check_interruption(), Ok(()));
        with_interruption_flag(&flag, || assert_eq!(check_interruption(), Ok(())));
        flag.request_interruption();
        assert_eq!(check_interruption(), Ok(()));
        let interrupted = with_interruption_flag(&flag, check_interruption);
        assert!(
            matches!(&interrupted, Err(RecurrenceError::BudgetExhausted(message))
                if message.contains("interrupted")),
            "{interrupted:?}"
        );
    }

    #[test]
    fn solve_cost_is_dimension_based() {
        assert_eq!(elimination_work(4, 3), 4 * 3 * 4);
        assert_eq!(evaluation_work(4, 3), 12);
    }
}
