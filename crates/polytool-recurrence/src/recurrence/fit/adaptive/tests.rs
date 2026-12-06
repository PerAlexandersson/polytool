//! Tests for the enclosing module.

use super::*;

#[test]
fn heldout_slots_include_denominators_derivatives_and_forcing() {
    let record: crate::recurrence::RecurrenceJson = serde_json::from_value(serde_json::json!({
        "schema": "polytool.recurrence.v1", "first_index": 1,
        "initial_polynomials": [["1"]],
        "recurrence": {
            "denominator": {"coeffs": [["0", "0", "1"]]},
            "inhomogeneous": {"coeffs": [["0", "0", "0", "0", "0", "0", "1"]]},
            "terms": [
                {"offset": 1, "deriv_order": 1, "sign": "none",
                 "coeff": {"coeffs": [["0", "0", "0", "0", "1"]]}},
                {"offset": 1, "deriv_order": 0, "sign": "none",
                 "coeff": {"coeffs": [["0", "0", "0", "0", "0", "0", "0", "-3"],
                                       ["0", "0", "0", "0", "0", "0", "0", "1"]]}}
            ]
        }
    }))
    .unwrap();
    let (mut rule, _, _) = record.to_recurrence_parts().unwrap();
    let rows = i64_polys_to_rational(&[vec![1], vec![0, 0], vec![1, 0], vec![1]]);
    // At n=3 both right-hand products vanish; forcing has degree 6.
    // At n=4 the (n-3)t^7 term survives, giving eight slots.
    assert_eq!(heldout_equation_count(&rows, &rule, 2), 7 + 8);
    rule.inhomogeneous = None;
    rule.terms.truncate(1);
    let rows = i64_polys_to_rational(&[vec![0, 0], vec![1], vec![0, 0, 1], vec![0]]);
    // Degrees: t^2*1; t^2*t^2; t^4*D(t^2).
    assert_eq!(heldout_equation_count(&rows, &rule, 1), 3 + 5 + 6);
    let zeros = i64_polys_to_rational(&[vec![0], vec![], vec![0, 0]]);
    assert_eq!(heldout_equation_count(&zeros, &rule, 1), 2);
    assert_eq!(heldout_equation_count(&zeros, &rule, zeros.len()), 0);
}

#[test]
fn adaptive_geometric() {
    let polys: Vec<Vec<i64>> = vec![vec![1], vec![2], vec![4], vec![8], vec![16], vec![32]];
    let result = find_recurrence_adaptive(&polys, &AdaptiveSearchOptions::default()).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = 2 P(n-1)");
    assert!(result.verification_polynomials >= 1);
    assert!(result.fit_polynomials < polys.len());
}

#[test]
fn homogeneous_degree_bound_rejects_impossible_rhs_degree() {
    let polys = i64_polys_to_rational(&[vec![1], vec![1, 1], vec![1, 2, 1]]);
    let derivs = rational_derivatives_up_to(&polys, 0);
    let too_low = RecurrenceOptions {
        rec_len: 1,
        var_deg: 0,
        idx_deg: 0,
        diff_deg: 0,
        homogeneous: true,
        ..Default::default()
    };
    let enough_t_degree = RecurrenceOptions {
        var_deg: 1,
        ..too_low.clone()
    };

    assert!(homogeneous_degree_bound_rejects(
        &polys, &derivs, &too_low, 3
    ));
    assert!(!homogeneous_degree_bound_rejects(
        &polys,
        &derivs,
        &enough_t_degree,
        3
    ));
}

#[test]
fn structural_zero_row_rejects_impossible_support_gap() {
    let polys = i64_polys_to_rational(&[vec![1, 0, 1], vec![0, 1]]);
    let derivs = rational_derivatives_up_to(&polys, 0);
    let prefix_max_degrees = prefix_max_degrees_rational(&polys);
    let no_t_shift = RecurrenceOptions {
        rec_len: 1,
        var_deg: 0,
        idx_deg: 0,
        diff_deg: 0,
        homogeneous: true,
        ..Default::default()
    };
    let with_t_shift = RecurrenceOptions {
        var_deg: 1,
        ..no_t_shift.clone()
    };

    assert!(!homogeneous_degree_bound_rejects(
        &polys,
        &derivs,
        &no_t_shift,
        2
    ));
    assert!(structural_zero_row_rejects(
        &polys,
        &derivs,
        &no_t_shift,
        2,
        &prefix_max_degrees
    ));
    assert!(!structural_zero_row_rejects(
        &polys,
        &derivs,
        &with_t_shift,
        2,
        &prefix_max_degrees
    ));
}

#[test]
fn adaptive_no_verify_uses_all_rows() {
    let polys: Vec<Vec<i64>> = vec![vec![1], vec![2], vec![4], vec![8], vec![16], vec![32]];
    let search = AdaptiveSearchOptions {
        no_verify: true,
        ..Default::default()
    };
    let result = find_recurrence_adaptive(&polys, &search).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = 2 P(n-1)");
    assert_eq!(result.fit_polynomials, polys.len());
    assert_eq!(result.verification_polynomials, 0);
}

#[test]
fn adaptive_extreme_margin_and_extra_rows_do_not_overflow() {
    let polys: Vec<Vec<i64>> = vec![vec![1], vec![2], vec![4], vec![8], vec![16], vec![32]];
    // So many extra rows fit on every row but the held-out last one.
    let many_extra_rows = AdaptiveSearchOptions {
        fit_extra_rows: usize::MAX,
        ..Default::default()
    };
    let result = find_recurrence_adaptive(&polys, &many_extra_rows).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = 2 P(n-1)");
    assert_eq!(result.fit_polynomials, polys.len() - 1);
    // A margin that no prefix can meet finds nothing, with or without held-out rows.
    for no_verify in [false, true] {
        let unreachable_margin = AdaptiveSearchOptions {
            min_margin: usize::MAX,
            no_verify,
            ..Default::default()
        };
        assert!(find_recurrence_adaptive(&polys, &unreachable_margin).is_none());
    }
}

#[test]
fn adaptive_rejects_false_prefix_fit_on_heldout_row() {
    let polys: Vec<Vec<i64>> = vec![vec![1], vec![2], vec![4], vec![8], vec![17]];
    let search = AdaptiveSearchOptions {
        max_rec_len: 1,
        max_var_deg: 0,
        max_idx_deg: 0,
        max_diff_deg: 0,
        ..Default::default()
    };
    assert!(find_recurrence_adaptive(&polys, &search).is_none());
}

#[test]
fn weighted_complexity_delays_alternating_terms() {
    let ordinary = RecurrenceOptions {
        rec_len: 2,
        var_deg: 0,
        idx_deg: 0,
        diff_deg: 0,
        homogeneous: true,
        ..Default::default()
    };
    let alternating = RecurrenceOptions {
        rec_len: 1,
        var_deg: 0,
        idx_deg: 0,
        diff_deg: 0,
        homogeneous: true,
        alternating_sign: true,
        ..Default::default()
    };
    assert_eq!(count_unknowns(&ordinary), count_unknowns(&alternating));
    assert!(count_weighted_unknowns(&ordinary) < count_weighted_unknowns(&alternating));
}

#[test]
fn adaptive_respects_min_bounds() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1],
        vec![2],
        vec![3],
        vec![5],
        vec![8],
        vec![13],
    ];
    let search = AdaptiveSearchOptions {
        min_rec_len: 2,
        max_rec_len: 2,
        min_var_deg: 0,
        max_var_deg: 0,
        min_idx_deg: 0,
        max_idx_deg: 0,
        min_diff_deg: 0,
        max_diff_deg: 0,
        ..Default::default()
    };
    let result = find_recurrence_adaptive(&polys, &search).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = P(n-1) + P(n-2)");
    assert_eq!(result.opts.rec_len, 2);
}

#[test]
fn adaptive_can_skip_prefix() {
    let polys: Vec<Vec<i64>> = vec![
        vec![9],
        vec![1],
        vec![2],
        vec![4],
        vec![8],
        vec![16],
        vec![32],
    ];
    let search = AdaptiveSearchOptions {
        skip_prefix: 1,
        ..Default::default()
    };
    let result = find_recurrence_adaptive(&polys, &search).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = 2 P(n-1)");
}

// --- Adaptive search tests ---

#[test]
fn adaptive_fibonacci() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1],
        vec![2],
        vec![3],
        vec![5],
        vec![8],
        vec![13],
    ];
    let result = find_recurrence_adaptive(&polys, &AdaptiveSearchOptions::default()).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = P(n-1) + P(n-2)");
    assert_eq!(result.opts.rec_len, 2);
    assert_eq!(result.opts.diff_deg, 0);
}

#[test]
fn adaptive_modular_prefilter_finds_fibonacci() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1],
        vec![2],
        vec![3],
        vec![5],
        vec![8],
        vec![13],
    ];
    let search = AdaptiveSearchOptions {
        modular_prefilter: true,
        ..Default::default()
    };
    let result = find_recurrence_adaptive(&polys, &search).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = P(n-1) + P(n-2)");
    assert!(result.opts.modular_prefilter);
}

#[test]
fn adaptive_modular_lift_skips_exact_solve_for_integer_solution() {
    let polys: Vec<Vec<i64>> = vec![vec![1], vec![2], vec![4], vec![8], vec![16], vec![32]];
    let search = AdaptiveSearchOptions {
        min_rec_len: 1,
        max_rec_len: 1,
        min_var_deg: 0,
        max_var_deg: 0,
        min_idx_deg: 0,
        max_idx_deg: 0,
        min_diff_deg: 0,
        max_diff_deg: 0,
        modular_prefilter: true,
        ..Default::default()
    };
    let result = find_recurrence_adaptive(&polys, &search).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = 2 P(n-1)");
    assert_eq!(result.diagnostics.modular_lift_attempts, 1);
    assert_eq!(result.diagnostics.modular_lift_successes, 1);
    assert_eq!(result.diagnostics.exact_solve_attempts, 0);
}

#[test]
fn adaptive_rank_deficient_modular_lift_can_skip_exact_solve() {
    let mut polys = Vec::new();
    let mut value = 1_i64;
    for _ in 0..32 {
        polys.push(vec![value]);
        value *= 2;
    }
    let search = AdaptiveSearchOptions {
        min_rec_len: 5,
        max_rec_len: 5,
        min_var_deg: 3,
        max_var_deg: 3,
        min_idx_deg: 3,
        max_idx_deg: 3,
        min_diff_deg: 0,
        max_diff_deg: 0,
        modular_prefilter: true,
        ..Default::default()
    };
    let result = find_recurrence_adaptive(&polys, &search).unwrap();
    assert!(recurrence_holds_rational(
        &i64_polys_to_rational(&polys),
        &result.recurrence,
        result.opts.rec_len
    ));
    assert_eq!(result.diagnostics.modular_lift_attempts, 1);
    assert_eq!(result.diagnostics.modular_lift_successes, 1);
    assert_eq!(result.diagnostics.exact_solve_attempts, 0);
}

#[test]
fn adaptive_factorial() {
    let polys: Vec<Vec<i64>> = vec![vec![1], vec![2], vec![6], vec![24], vec![120]];
    let result = find_recurrence_adaptive(&polys, &AdaptiveSearchOptions::default()).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = n P(n-1)");
    assert_eq!(result.opts.rec_len, 1);
    assert_eq!(result.opts.idx_deg, 1);
}

#[test]
fn adaptive_binomial() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1, 1],
        vec![1, 2, 1],
        vec![1, 3, 3, 1],
        vec![1, 4, 6, 4, 1],
    ];
    let result = find_recurrence_adaptive(&polys, &AdaptiveSearchOptions::default()).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = (1 + t) P(n-1)");
    assert_eq!(result.opts.rec_len, 1);
}

#[test]
fn adaptive_chebyshev() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![0, 1],
        vec![-1, 0, 2],
        vec![0, -3, 0, 4],
        vec![1, 0, -8, 0, 8],
    ];
    let result = find_recurrence_adaptive(&polys, &AdaptiveSearchOptions::default()).unwrap();
    assert_eq!(
        format!("{}", result.recurrence),
        "P(n) = 2t P(n-1) - P(n-2)"
    );
}

#[test]
fn adaptive_eulerian() {
    // With held-out verification, prefix-only non-derivative fits are
    // rejected, and the standard derivative recurrence is found.
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1],
        vec![1, 1],
        vec![1, 4, 1],
        vec![1, 11, 11, 1],
        vec![1, 26, 66, 26, 1],
    ];
    let result = find_recurrence_adaptive(&polys, &AdaptiveSearchOptions::default()).unwrap();
    assert_eq!(
        format!("{}", result.recurrence),
        "P(n) = (1 - 2t + nt) P(n-1) + (t - t^2) P'(n-1)"
    );
    assert_eq!(result.opts.diff_deg, 1);
    assert_eq!(result.opts.rec_len, 1);

    // With max_rec_len=1, the same derivative recurrence is still found.
    let search = AdaptiveSearchOptions {
        max_rec_len: 1,
        max_diff_deg: 2,
        ..Default::default()
    };
    let result = find_recurrence_adaptive(&polys, &search).unwrap();
    assert_eq!(
        format!("{}", result.recurrence),
        "P(n) = (1 - 2t + nt) P(n-1) + (t - t^2) P'(n-1)"
    );
    assert_eq!(result.opts.diff_deg, 1);
}

#[test]
fn adaptive_with_alternating_sign_builder_toggles_the_search_space() {
    let polys: Vec<Vec<i64>> = [1, 1, -1, -1, 1, 1, -1, -1]
        .iter()
        .map(|&c| vec![c])
        .collect();
    let base = AdaptiveSearchOptions {
        max_rec_len: 1,
        max_var_deg: 0,
        max_idx_deg: 0,
        max_diff_deg: 0,
        ..Default::default()
    };
    assert!(!base.try_alternating_sign);
    assert!(find_recurrence_adaptive(&polys, &base).is_none());
    let enabled = base.clone().with_alternating_sign(true);
    assert!(enabled.try_alternating_sign);
    let result = find_recurrence_adaptive(&polys, &enabled).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = (-1)^n P(n-1)");
    assert!(!enabled.with_alternating_sign(false).try_alternating_sign);
}

#[test]
fn adaptive_alternating_sign() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1],
        vec![-1],
        vec![-1],
        vec![1],
        vec![1],
        vec![-1],
        vec![-1],
    ];
    let search = AdaptiveSearchOptions {
        try_alternating_sign: true,
        max_rec_len: 1,
        max_var_deg: 0,
        max_idx_deg: 0,
        max_diff_deg: 0,
        ..Default::default()
    };
    let result = find_recurrence_adaptive(&polys, &search).unwrap();
    assert_eq!(format!("{}", result.recurrence), "P(n) = (-1)^n P(n-1)");
    assert!(result.opts.alternating_sign);
}

#[test]
fn adaptive_short_sequence() {
    // m=3 with constant polys: too few equations for any 2-term recurrence.
    let polys: Vec<Vec<i64>> = vec![vec![1], vec![1], vec![2]];
    let result = find_recurrence_adaptive(&polys, &AdaptiveSearchOptions::default());
    assert!(result.is_none());
}

fn fixed_adaptive_search(max_rec_len: usize) -> AdaptiveSearchOptions {
    AdaptiveSearchOptions {
        min_rec_len: 1,
        max_rec_len,
        min_var_deg: 0,
        max_var_deg: 0,
        min_idx_deg: 0,
        max_idx_deg: 0,
        min_diff_deg: 0,
        max_diff_deg: 0,
        try_denominator: false,
        try_inhomogeneous: false,
        try_alternating_sign: false,
        // A fixed space of `max_rec_len` candidates: no left-hand variants.
        try_laurent: false,
        ..Default::default()
    }
}

#[test]
fn adaptive_budget_zero_stops_before_the_first_candidate() {
    let polys = vec![vec![1], vec![2], vec![4], vec![8], vec![16]];
    let outcome = find_recurrence_adaptive_with_budget(
        &polys,
        &fixed_adaptive_search(2),
        AdaptiveSearchBudget::limited(0),
    );

    let AdaptiveSearchOutcome::BudgetExhausted(summary) = outcome else {
        panic!("zero budget must stop a nonempty search");
    };
    assert_eq!(summary.diagnostics.considered_candidates, 0);
    assert_eq!(summary.candidates_tried, 0);
}

#[test]
fn adaptive_budget_allows_success_on_the_exact_boundary() {
    let polys = vec![vec![1], vec![2], vec![4], vec![8], vec![16]];
    let outcome = find_recurrence_adaptive_with_budget(
        &polys,
        &fixed_adaptive_search(2),
        AdaptiveSearchBudget::limited(1),
    );

    let AdaptiveSearchOutcome::Found(result) = outcome else {
        panic!("the first candidate should be allowed to succeed");
    };
    assert_eq!(result.recurrence.to_string(), "P(n) = 2 P(n-1)");
    assert_eq!(result.diagnostics.considered_candidates, 1);
    assert_eq!(result.candidates_tried, 1);
}

#[test]
fn adaptive_budget_distinguishes_exhaustion_from_complete_failure() {
    let polys = vec![vec![1], vec![1], vec![2], vec![3], vec![5]];

    let complete = find_recurrence_adaptive_with_budget(
        &polys,
        &fixed_adaptive_search(1),
        AdaptiveSearchBudget::limited(1),
    );
    let AdaptiveSearchOutcome::NoRecurrence(summary) = complete else {
        panic!("one allowed candidate should exhaust a one-candidate search space");
    };
    assert_eq!(summary.diagnostics.considered_candidates, 1);

    let truncated = find_recurrence_adaptive_with_budget(
        &polys,
        &fixed_adaptive_search(2),
        AdaptiveSearchBudget::limited(1),
    );
    let AdaptiveSearchOutcome::BudgetExhausted(summary) = truncated else {
        panic!("a second uninspected candidate must produce budget exhaustion");
    };
    assert_eq!(summary.diagnostics.considered_candidates, 1);
}

#[test]
fn unbounded_budget_preserves_the_existing_search_result() {
    let polys = vec![vec![1], vec![2], vec![4], vec![8], vec![16]];
    let search = fixed_adaptive_search(2);
    let legacy = find_recurrence_adaptive(&polys, &search).unwrap();
    let outcome =
        find_recurrence_adaptive_with_budget(&polys, &search, AdaptiveSearchBudget::unbounded());
    let AdaptiveSearchOutcome::Found(unbounded) = outcome else {
        panic!("unbounded outcome API must find the legacy recurrence");
    };

    assert_eq!(
        unbounded.recurrence.to_string(),
        legacy.recurrence.to_string()
    );
    assert_eq!(unbounded.candidates_tried, legacy.candidates_tried);
    assert_eq!(
        unbounded.diagnostics.considered_candidates,
        legacy.diagnostics.considered_candidates
    );
}

// ---------------------------------------------------------------------------
// Ordered speculative evaluation against the sequential loop (the oracle).

use exact_algebra::parallel::parallel_execution_available;
use exact_algebra::parallel::test_hooks::{with_stress_schedule, with_thread_count};

fn without_timings(diagnostics: &AdaptiveSearchDiagnostics) -> AdaptiveSearchDiagnostics {
    AdaptiveSearchDiagnostics {
        derivative_precompute_ms: 0.0,
        modular_cache_build_ms: 0.0,
        candidate_generation_ms: 0.0,
        fit_selection_ms: 0.0,
        equation_count_ms: 0.0,
        degree_bound_ms: 0.0,
        structural_zero_ms: 0.0,
        modular_prefilter_ms: 0.0,
        modular_lift_ms: 0.0,
        exact_solve_ms: 0.0,
        heldout_verify_ms: 0.0,
        ..diagnostics.clone()
    }
}

/// The complete outcome (variant, recurrence, counters, work units) as text,
/// without its timing fields.
fn outcome_signature(outcome: &AdaptiveSearchOutcome) -> String {
    let mut outcome = outcome.clone();
    match &mut outcome {
        AdaptiveSearchOutcome::Found(result) => {
            result.diagnostics = without_timings(&result.diagnostics);
        }
        AdaptiveSearchOutcome::NoRecurrence(summary)
        | AdaptiveSearchOutcome::BudgetExhausted(summary) => {
            summary.diagnostics = without_timings(&summary.diagnostics);
        }
    }
    format!("{outcome:?}")
}

fn outcome_diagnostics(outcome: &AdaptiveSearchOutcome) -> &AdaptiveSearchDiagnostics {
    match outcome {
        AdaptiveSearchOutcome::Found(result) => &result.diagnostics,
        AdaptiveSearchOutcome::NoRecurrence(summary)
        | AdaptiveSearchOutcome::BudgetExhausted(summary) => &summary.diagnostics,
    }
}

fn speculative_windows() -> usize {
    SPECULATIVE_WINDOWS.with(std::cell::Cell::get)
}

/// Run `run` on one thread (the sequential loop) and speculatively on 2 and 4
/// threads, plain and under a stress schedule; assert identical outcomes and,
/// when a candidate was considered, that windows were dispatched.
fn assert_speculation_matches_sequential(
    label: &str,
    run: impl Fn() -> AdaptiveSearchOutcome,
) -> AdaptiveSearchOutcome {
    let windows_before = speculative_windows();
    let reference = with_thread_count(1, &run);
    assert_eq!(speculative_windows(), windows_before, "{label}: one thread");
    let expected = outcome_signature(&reference);
    for threads in [2, 4] {
        for seed in [None, Some(0x5eed)] {
            let windows_before = speculative_windows();
            let outcome = with_thread_count(threads, || match seed {
                Some(seed) => with_stress_schedule(seed, &run),
                None => run(),
            });
            assert_eq!(
                outcome_signature(&outcome),
                expected,
                "{label}: {threads} threads, stress seed {seed:?}"
            );
            if parallel_execution_available()
                && outcome_diagnostics(&reference).considered_candidates > 0
            {
                assert!(
                    speculative_windows() > windows_before,
                    "{label}: parallel path"
                );
            }
        }
    }
    reference
}

/// Work-unit totals of the unbounded search after its precomputation and
/// after each candidate (from the candidate profiles of a sequential run).
fn candidate_work_boundaries(
    polys: &[Vec<BigRational>],
    search: &AdaptiveSearchOptions,
) -> Vec<u64> {
    set_candidate_profiling(true);
    let outcome = find_recurrence_adaptive_rational_with_budget(
        polys,
        search,
        AdaptiveSearchBudget::unbounded(),
    );
    set_candidate_profiling(false);
    let profiles = take_candidate_profiles();
    let total = outcome_diagnostics(&outcome).work_units;
    let mut boundary = total - profiles.iter().map(|p| p.work_units).sum::<u64>();
    let mut boundaries = vec![boundary];
    for profile in &profiles {
        boundary += profile.work_units;
        boundaries.push(boundary);
    }
    assert_eq!(boundary, total);
    boundaries
}

/// At most `count` items of `items`, evenly spread, always with the last.
fn spread<T: Copy>(items: &[T], count: usize) -> Vec<T> {
    let step = items.len().div_ceil(count).max(1);
    let mut picked: Vec<T> = items.iter().copied().step_by(step).collect();
    if let Some(&last) = items.last() {
        picked.push(last);
    }
    picked
}

/// The unbounded search, a work ladder around candidate boundaries and a
/// candidate-limit ladder, each speculative and sequential.
fn assert_budget_ladders_match(
    label: &str,
    polys: &[Vec<BigRational>],
    search: &AdaptiveSearchOptions,
) {
    let run = |budget: AdaptiveSearchBudget| {
        let run = || find_recurrence_adaptive_rational_with_budget(polys, search, budget);
        assert_speculation_matches_sequential(&format!("{label} {budget:?}"), run)
    };
    let unbounded = run(AdaptiveSearchBudget::unbounded());
    let considered = outcome_diagnostics(&unbounded).considered_candidates;
    let boundaries = candidate_work_boundaries(polys, search);
    assert_eq!(boundaries.len(), considered + 1, "{label}");
    let mut exhausted = 0;
    for boundary in spread(&boundaries, 12) {
        for limit in [boundary.saturating_sub(1), boundary, boundary + 1] {
            let outcome = run(AdaptiveSearchBudget::unbounded().with_max_work(limit));
            exhausted += usize::from(matches!(outcome, AdaptiveSearchOutcome::BudgetExhausted(_)));
        }
    }
    assert!(exhausted > 0, "{label}: the work ladder reaches exhaustion");
    let limits: Vec<usize> = (0..=considered + 1).collect();
    for limit in spread(&limits, 10) {
        run(AdaptiveSearchBudget::limited(limit));
        if let Some(&middle) = boundaries.get(boundaries.len() / 2) {
            run(AdaptiveSearchBudget::limited(limit).with_max_work(middle));
        }
    }
}

fn rational_rows(rows: &[Vec<i64>]) -> Vec<Vec<BigRational>> {
    i64_polys_to_rational(rows)
}

/// The budget ladders of the Eulerian and Chebyshev searches, and the unbounded escalation,
/// left-hand and failing searches. The budget ladders of the last three (and their
/// comparison at 8 threads) are in the determinism gate,
/// `tests/integration/parallel_determinism.rs` of the facade; here they check the parallel
/// path through those passes.
#[test]
fn speculative_search_matches_the_sequential_loop_on_every_pass() {
    let eulerian = rational_rows(&crate::sequences::eulerian_polynomials(8));
    assert_budget_ladders_match("eulerian", &eulerian, &AdaptiveSearchOptions::default());

    let chebyshev = rational_rows(&[
        vec![1],
        vec![0, 1],
        vec![-1, 0, 2],
        vec![0, -3, 0, 4],
        vec![1, 0, -8, 0, 8],
        vec![0, 5, 0, -20, 0, 16],
    ]);
    let alternating = AdaptiveSearchOptions {
        try_alternating_sign: true,
        try_inhomogeneous: true,
        ..AdaptiveSearchOptions::default()
    };
    assert_budget_ladders_match("chebyshev", &chebyshev, &alternating);

    // Catalan numbers need a left-hand denominator: the escalation pass.
    let catalan = rational_rows(&[1, 1, 2, 5, 14, 42, 132, 429, 1430, 4862].map(|c| vec![c]));
    let outcome = assert_speculation_matches_sequential("catalan", || {
        find_recurrence_adaptive_rational_with_budget(
            &catalan,
            &AdaptiveSearchOptions::default(),
            AdaptiveSearchBudget::unbounded(),
        )
    });
    assert!(outcome_diagnostics(&outcome).denominator_escalation_entered);

    // The left-hand stage: shifted Legendre polynomials need the `n` chart.
    let legendre: Vec<Vec<BigRational>> = crate::sequences::shifted_legendre_polynomials_bigint(14)
        [1..]
        .iter()
        .map(|row| row.iter().cloned().map(BigRational::from_integer).collect())
        .collect();
    let laurent = AdaptiveSearchOptions {
        max_rec_len: 2,
        max_var_deg: 2,
        max_idx_deg: 1,
        max_diff_deg: 0,
        ..AdaptiveSearchOptions::default()
    }
    .with_laurent(true);
    let found = assert_speculation_matches_sequential("legendre", || {
        find_recurrence_adaptive_rational_with_budget(
            &legendre,
            &laurent,
            AdaptiveSearchBudget::unbounded(),
        )
    });
    assert!(matches!(found, AdaptiveSearchOutcome::Found(_)));

    // A search without a recurrence runs every pass to the end.
    let primes = rational_rows(&[2, 3, 5, 7, 11, 13, 17, 19, 23].map(|c| vec![c]));
    let small = AdaptiveSearchOptions {
        max_rec_len: 2,
        max_var_deg: 1,
        max_idx_deg: 1,
        max_diff_deg: 0,
        ..AdaptiveSearchOptions::default()
    }
    .with_laurent(true);
    let none = assert_speculation_matches_sequential("primes", || {
        find_recurrence_adaptive_rational_with_budget(
            &primes,
            &small,
            AdaptiveSearchBudget::unbounded(),
        )
    });
    assert!(matches!(none, AdaptiveSearchOutcome::NoRecurrence(_)));
}

#[test]
fn profiled_reductions_are_recorded_in_full_with_threads() {
    let polys = rational_rows(&crate::sequences::eulerian_polynomials(7));
    let record = |threads: usize| {
        with_thread_count(threads, || {
            set_candidate_profiling(true);
            let _ = find_recurrence_adaptive_rational_with_budget(
                &polys,
                &AdaptiveSearchOptions::default(),
                AdaptiveSearchBudget::unbounded(),
            );
            set_candidate_profiling(false);
            take_candidate_profiles()
                .iter()
                .map(|profile| {
                    profile
                        .reductions
                        .iter()
                        .map(|call| (call.primes_used, call.outcome))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        })
    };
    let sequential = record(1);
    assert!(sequential.iter().any(|calls| !calls.is_empty()));
    assert_eq!(record(4), sequential);
}

#[test]
fn verbose_and_profiled_searches_keep_the_sequential_loop() {
    let polys = rational_rows(&crate::sequences::eulerian_polynomials(6));
    let windows_before = speculative_windows();
    with_thread_count(4, || {
        set_candidate_profiling(true);
        assert_eq!(
            speculative_thread_count(&AdaptiveSearchOptions::default()),
            1
        );
        let profiled = find_recurrence_adaptive_rational_with_budget(
            &polys,
            &AdaptiveSearchOptions::default(),
            AdaptiveSearchBudget::unbounded(),
        );
        set_candidate_profiling(false);
        let profiles = take_candidate_profiles();
        assert_eq!(
            profiles.len(),
            outcome_diagnostics(&profiled).considered_candidates
        );
        let expected = if parallel_execution_available() { 4 } else { 1 };
        assert_eq!(
            speculative_thread_count(&AdaptiveSearchOptions::default()),
            expected
        );
    });
    assert_eq!(speculative_windows(), windows_before);
    let verbose = AdaptiveSearchOptions {
        verbose: true,
        ..AdaptiveSearchOptions::default()
    };
    with_thread_count(4, || assert_eq!(speculative_thread_count(&verbose), 1));
}

#[test]
fn speculative_representation_search_matches_the_sequential_loop() {
    let rows = rational_rows(&crate::sequences::eulerian_polynomials(9));
    let search = AdaptiveSearchOptions {
        max_rec_len: 2,
        max_diff_deg: 2,
        max_var_deg: 2,
        max_idx_deg: 1,
        try_denominator: true,
        max_denom_idx_deg: 1,
        max_denom_var_deg: 0,
        ..AdaptiveSearchOptions::default()
    };
    let run = |budget: AdaptiveSearchBudget| {
        let menu = find_recurrence_representations_rational(&rows, &search, budget).unwrap();
        serde_json::to_string(&menu).unwrap()
    };
    let unbounded = with_thread_count(1, || run(AdaptiveSearchBudget::unbounded()));
    let considered: usize = serde_json::from_str::<serde_json::Value>(&unbounded).unwrap()
        ["configurations_considered"]
        .as_u64()
        .unwrap() as usize;
    assert!(considered > 4);
    let limits: Vec<usize> = (0..=considered + 1).collect();
    let mut budgets: Vec<AdaptiveSearchBudget> = spread(&limits, 12)
        .into_iter()
        .map(AdaptiveSearchBudget::limited)
        .collect();
    budgets.push(AdaptiveSearchBudget::unbounded());
    for budget in budgets {
        let expected = with_thread_count(1, || run(budget));
        for threads in [2, 4] {
            for seed in [None, Some(3)] {
                let windows_before = speculative_windows();
                let menu = with_thread_count(threads, || match seed {
                    Some(seed) => with_stress_schedule(seed, || run(budget)),
                    None => run(budget),
                });
                assert_eq!(
                    menu, expected,
                    "{budget:?}: {threads} threads, seed {seed:?}"
                );
                if parallel_execution_available() && budget.max_candidates != Some(0) {
                    assert!(speculative_windows() > windows_before);
                }
            }
        }
    }
}

#[test]
fn an_interrupted_search_stops_before_its_next_candidate() {
    use exact_algebra::parallel::{with_interruption_flag, InterruptionFlag};
    let polys = rational_rows(&crate::sequences::eulerian_polynomials(7));
    let search = AdaptiveSearchOptions::default();
    let representation_search = AdaptiveSearchOptions {
        max_rec_len: 2,
        max_diff_deg: 1,
        ..AdaptiveSearchOptions::default()
    };
    let find = || {
        find_recurrence_adaptive_rational_with_budget(
            &polys,
            &search,
            AdaptiveSearchBudget::unbounded(),
        )
    };
    let menu = || {
        find_recurrence_representations_rational(
            &polys,
            &representation_search,
            AdaptiveSearchBudget::unbounded(),
        )
        .unwrap()
    };
    let AdaptiveSearchOutcome::Found(reference) = find() else {
        panic!("the Eulerian rows have a recurrence");
    };
    let reference_menu = serde_json::to_string(&menu()).unwrap();
    for threads in [1, 4] {
        with_thread_count(threads, || {
            // A flag without a request changes nothing.
            let flag = InterruptionFlag::new();
            let AdaptiveSearchOutcome::Found(found) = with_interruption_flag(&flag, find) else {
                panic!("{threads} threads: an idle flag must not stop the search");
            };
            assert_eq!(
                found.recurrence.to_string(),
                reference.recurrence.to_string()
            );
            assert_eq!(found.candidates_tried, reference.candidates_tried);
            let idle_menu = with_interruption_flag(&flag, menu);
            assert_eq!(serde_json::to_string(&idle_menu).unwrap(), reference_menu);

            flag.request_interruption();
            let AdaptiveSearchOutcome::BudgetExhausted(summary) =
                with_interruption_flag(&flag, find)
            else {
                panic!("{threads} threads: an interrupted search reports exhaustion");
            };
            assert_eq!(summary.diagnostics.considered_candidates, 0);
            assert_eq!(summary.candidates_tried, 0);
            let interrupted_menu = with_interruption_flag(&flag, menu);
            assert_eq!(
                interrupted_menu.status,
                RepresentationSearchStatus::BudgetExhausted
            );
            assert_eq!(interrupted_menu.configurations_considered, 0);
        });
    }
}
