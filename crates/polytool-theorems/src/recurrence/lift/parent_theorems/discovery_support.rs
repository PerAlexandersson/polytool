//! The parts of proof discovery that the theorem layer owns: the direct
//! theorem stage ([`run_theorems`], every route of the registry in order),
//! the tail of a family whose first rows are not all real-rooted
//! ([`tail_start`], [`tail_record`]) and the affine-coordinate stage
//! (`affine_coordinates`).  The discovery driver
//! (`discover_recurrence_proofs` and its report) is in `polytool-proofs`,
//! since its later stages run the lifts.

use super::*;

mod affine_coordinates;
#[doc(hidden)]
pub use affine_coordinates::affine_coordinate_search;
pub(super) use affine_coordinates::rational_roots_of_index_free_factor;
pub use affine_coordinates::{
    AffineCoordinate, AffineCoordinateAttempt, AffineCoordinateConclusion, AffineCoordinateOptions,
    AffineCoordinateSearch, AffineCoordinateTail, AffineInterlacingOrientation,
};

/// Every direct theorem route of the registry on the record, in the
/// registry order (module documentation of the discovery driver, step 1).
#[doc(hidden)]
pub fn run_theorems(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Result<Vec<RealRootednessTheoremReport>, RecurrenceError> {
    let direct = |policy: &RoutePolicy| policy.phase == DiscoveryPhase::Direct;
    run_selected_theorems(direct, rule, first_index, seeds, options)
}

/// Every selected theorem route on the record, in the registry order.
fn run_selected_theorems(
    selected: impl Fn(&RoutePolicy) -> bool,
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Result<Vec<RealRootednessTheoremReport>, RecurrenceError> {
    // Every route in the registry order; a route recorded only where the
    // rule has its form leaves the reports of other rules unchanged.
    let mut attempts = Vec::new();
    for route in ROUTES.iter().filter(|route| selected(&route.policy)) {
        if !route.policy.discovery.runs_after(&attempts) {
            continue;
        }
        let attempt =
            check_with_first_proving_start(route.theorem, rule, first_index, seeds, options)?;
        if route.policy.discovery.records_after(&attempt, &attempts) {
            attempts.push(attempt);
        }
    }
    Ok(attempts)
}

// ---------------------------------------------------------------------------
// Tails
// ---------------------------------------------------------------------------

/// The first index of the tail (module documentation, step 2) and the
/// reason: the index after the last row among the seeds and the next
/// `maximum_start_delay` rows that is zero or not real-rooted, when every
/// later row up to `GENERATED_ROWS` rows past the seeds is nonzero and
/// real-rooted.  `None` when there is no such row, or the rows cannot be
/// generated.
#[doc(hidden)]
pub fn tail_start(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Option<(usize, String)> {
    let count = seeds.len() + GENERATED_ROWS;
    let rows = rule
        .generate_rows_rational(seeds, first_index, count)
        .ok()?;
    let bad = |row: &Vec<Q>| {
        let row = vec_poly::trim(row);
        vec_poly::is_zero(&row) || !is_real_rooted_rational(&row)
    };
    let window = (seeds.len() + options.maximum_start_delay).min(rows.len());
    let last_bad = (0..window).rev().find(|&offset| bad(&rows[offset]))?;
    if rows[last_bad + 1..].iter().any(bad) || last_bad + 1 >= rows.len() {
        return None;
    }
    let index = first_index + last_bad;
    let what = if vec_poly::is_zero(&vec_poly::trim(&rows[last_bad])) {
        "zero"
    } else {
        "not real-rooted"
    };
    Some((
        index + 1,
        format!(
            "P_{index} is {what} (exact), so no theorem applies from the first index; every \
             row P_n with {} <= n <= {} is nonzero and real-rooted (exact)",
            index + 1,
            first_index + rows.len() - 1
        ),
    ))
}

/// The tail record starting at `tail_first`: the rule, and as seeds the
/// family's rows from `tail_first` up to the rule start of the supplied
/// record and at least one row per lag (generated exactly).
#[doc(hidden)]
pub fn tail_record(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    tail_first: usize,
) -> Result<RecurrenceJson, RecurrenceError> {
    let rule_start = first_index + seeds.len();
    let count = rule_start
        .saturating_sub(tail_first)
        .max(rule.max_offset())
        .max(1);
    let last = tail_first + count;
    let rows = rule
        .generate_rows_rational(seeds, first_index, (last - first_index).max(seeds.len()))
        .map_err(|error| {
            RecurrenceError::InvalidInput(format!("the tail rows cannot be generated: {error}"))
        })?;
    let tail_seeds: Vec<Vec<Q>> = rows[tail_first - first_index..last - first_index].to_vec();
    Ok(RecurrenceJson::from_recurrence_rational(
        rule,
        tail_first,
        &normalized_seed_rows(rule, tail_first, &tail_seeds)?,
        None,
    ))
}

#[doc(hidden)]
pub fn validate_discovery_input(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Result<(), RecurrenceError> {
    first_index
        .checked_add(seeds.len())
        .and_then(|n| n.checked_add(options.maximum_start_delay))
        .and_then(|n| n.checked_add(GENERATED_ROWS))
        .filter(|n| *n <= i64::MAX as usize)
        .ok_or_else(|| {
            RecurrenceError::InvalidInput("proof-search index range overflows".into())
        })?;
    if seeds.is_empty()
        || rule
            .terms
            .iter()
            .any(|t| t.offset == 0 || t.offset > seeds.len())
    {
        return Err(RecurrenceError::InvalidInput(
            "proof discovery needs seeds for every positive recurrence lag".into(),
        ));
    }
    Ok(())
}

/// Replay a list of recorded attempts on `record` against `reference`, the
/// attempts of the current search on the same record and options: the
/// recorded attempts must be of the same theorems in the same order, refer
/// to `record` and the recorded options, and each must equal its reference
/// attempt, or replay on its own (a report of an earlier version of a
/// check), or prove nothing where the current check proves the theorem
/// (superseded).
#[doc(hidden)]
pub fn verify_attempts(
    attempts: &[RealRootednessTheoremReport],
    reference: &[RealRootednessTheoremReport],
    record: &RecurrenceJson,
    options: &RealRootednessTheoremOptions,
) -> Result<(), RecurrenceError> {
    let failed = |what: &str| Err(RecurrenceError::VerificationFailed(what.to_string()));
    // Older v1 reports can omit these subsequently added routes, which are
    // recorded only as proofs.  Their recorded conclusions are still recomputed
    // from their own attempts below; omitting the only proof cannot preserve a
    // `proved` verdict.
    let reference: Vec<_> = reference
        .iter()
        .filter(|current| {
            !matches!(
                current.theorem,
                RealRootednessTheorem::EffectiveBkw | RealRootednessTheorem::DegreePattern
            ) || attempts.iter().any(|a| a.theorem == current.theorem)
        })
        .collect();
    let recorded = attempts.iter().map(|attempt| attempt.theorem);
    if !recorded.eq(reference.iter().map(|attempt| attempt.theorem)) {
        return failed("the theorem attempts differ from those of the search");
    }
    let (expected_rule, expected_first, expected_seeds) = record.to_recurrence_parts()?;
    let expected_data =
        RecurrenceJson::from_recurrence_rational(&expected_rule, 0, &[], None).recurrence;
    for (attempt, current) in attempts.iter().zip(reference) {
        if attempt.start_delay > options.maximum_start_delay {
            return failed("an attempt moves its start further than the recorded bound");
        }
        if attempt.requested_root_region != options.root_region.as_ref().map(open_root_interval) {
            return failed("an attempt has another requested root region");
        }
        let (rule, first_index, seeds) = attempt.recurrence.to_recurrence_parts()?;
        if first_index != expected_first
            || seeds != expected_seeds
            || RecurrenceJson::from_recurrence_rational(&rule, 0, &[], None).recurrence
                != expected_data
        {
            return failed("an attempt refers to another rule or other seeds");
        }
        if attempt == current {
            continue;
        }
        if let Err(error) = attempt.verify() {
            // A recorded attempt that proves nothing and that the current
            // check proves is superseded, not wrong; a proved attempt always
            // replays.
            if attempt.is_proved() || !current.is_proved() {
                return Err(error);
            }
        }
    }
    Ok(())
}
