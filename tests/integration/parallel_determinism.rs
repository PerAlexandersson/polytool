//! Determinism gate of the parallel facade: outputs are byte-identical for every thread
//! count, also under a seeded stress schedule that completes tasks out of order.
//!
//! [`assert_deterministic_across_thread_counts`] runs a closure under 1, 2 and 8 threads
//! (scoped thread counts of the facade's test hooks; 2 and 8 also with one stress seed each)
//! and compares the serialized outputs after removing the documented timing fields
//! (keys ending in `_ms` or `_seconds`). It is applied in process to the adaptive
//! recurrence search on fixture rows and to a work-budget ladder around each fixture's
//! exhaustion point, and through the CLI to `bench kernels --jobs` (every quick case),
//! `--threads` and the recurrence fixtures. New parallel regions add their workloads here.
//!
//! The adaptive search evaluates its candidates speculatively with more than one thread
//! (issue #91), so the in-process workloads also cover: a work ladder around the
//! boundaries between candidates (where a speculative total stops fitting and the
//! candidate is replayed), candidate limits, both alone and with a work limit, the
//! denominator escalation and left-hand variation passes, a search without a recurrence,
//! and the representation search.

use crate::common::polytool_command;
use exact_algebra::parallel::test_hooks::STRESS_SEED_ENVIRONMENT_VARIABLE;
use exact_algebra::parallel::{ordered_first_success, ordered_map, ItemOutcome, WorkEstimate};
use polytool::parallel::THREADS_ENVIRONMENT_VARIABLE;
use polytool::recurrence::{
    find_recurrence_adaptive_rational_with_budget, find_recurrence_representations_rational,
    parse_rational_coeff, set_candidate_profiling, take_candidate_profiles, AdaptiveSearchBudget,
    AdaptiveSearchDiagnostics, AdaptiveSearchOptions, AdaptiveSearchOutcome, BigRational,
};
use serde_json::Value;
use std::fs;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::process::Output;

/// Run `operation` under a scoped thread count for the facade and for the real-root pool.
fn with_thread_count<R>(threads: usize, operation: impl FnOnce() -> R) -> R {
    exact_algebra::parallel::test_hooks::with_thread_count(threads, || {
        exact_real_roots::parallel::test_hooks::with_thread_count(threads, operation)
    })
}

/// Run `operation` under a seeded stress schedule for the facade and the real-root pool.
fn with_stress_schedule<R>(seed: u64, operation: impl FnOnce() -> R) -> R {
    exact_algebra::parallel::test_hooks::with_stress_schedule(seed, || {
        exact_real_roots::parallel::test_hooks::with_stress_schedule(seed, operation)
    })
}

/// Thread counts of the gate (one thread is the reference).
const GATE_THREAD_COUNTS: [usize; 2] = [2, 8];
/// Seeds of the stress schedule, paired with the gate thread counts in order (each
/// seed under one thread count keeps both seeds and both counts covered at half
/// the cost of the full product).
const GATE_STRESS_SEEDS: [u64; 2] = [11, 0xdead_beef];

/// Run `serialize` on one thread, under every gate thread count, and under each stress
/// seed with its paired thread count, and assert that every output equals the one-thread
/// output byte for byte. Returns it.
fn assert_deterministic_across_thread_counts(
    label: &str,
    serialize: impl Fn() -> String,
) -> String {
    let reference = with_thread_count(1, &serialize);
    for (threads, seed) in GATE_THREAD_COUNTS.into_iter().zip(GATE_STRESS_SEEDS) {
        let plain = with_thread_count(threads, &serialize);
        assert!(
            plain == reference,
            "{label}: {threads} threads differ from one thread:\n{plain}\n---\n{reference}"
        );
        {
            let stressed = with_thread_count(threads, || with_stress_schedule(seed, &serialize));
            assert!(
                stressed == reference,
                "{label}: {threads} threads, stress seed {seed} differ from one thread:\n\
                 {stressed}\n---\n{reference}"
            );
        }
    }
    reference
}

/// Whether a JSON key names a documented timing field.
fn is_timing_field(key: &str) -> bool {
    key.ends_with("_ms") || key.ends_with("_seconds")
}

/// A JSON value with every timing field removed (recursively).
fn without_timing_fields(value: &Value) -> Value {
    match value {
        Value::Object(map) => Value::Object(
            map.iter()
                .filter(|(key, _)| !is_timing_field(key))
                .map(|(key, value)| (key.clone(), without_timing_fields(value)))
                .collect(),
        ),
        Value::Array(items) => Value::Array(items.iter().map(without_timing_fields).collect()),
        other => other.clone(),
    }
}

/// `Debug` text with the values of timing fields (`name_ms: 1.25`) replaced by `_`.
fn without_debug_timing_fields(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(position) = rest.find("_ms: ") {
        let (head, tail) = rest.split_at(position + "_ms: ".len());
        out.push_str(head);
        let end = tail
            .find(|c: char| !(c.is_ascii_alphanumeric() || matches!(c, '.' | '-' | '+')))
            .unwrap_or(tail.len());
        out.push('_');
        rest = &tail[end..];
    }
    out.push_str(rest);
    out
}

#[test]
fn timing_fields_are_removed() {
    let value: Value = serde_json::from_str(
        r#"{"a_ms": 1.5, "b": [{"min_seconds": 2, "digest": "x"}], "candidates": 3}"#,
    )
    .unwrap();
    assert_eq!(
        without_timing_fields(&value).to_string(),
        r#"{"b":[{"digest":"x"}],"candidates":3}"#
    );
    assert_eq!(
        without_debug_timing_fields("X { exact_solve_ms: 1.25e-3, tried: 4, fit_ms: 7 }"),
        "X { exact_solve_ms: _, tried: 4, fit_ms: _ }"
    );
}

// ---------------------------------------------------------------------------
// The gate itself.

#[test]
fn the_gate_accepts_facade_regions_and_rejects_schedule_dependent_output() {
    let deterministic = || {
        let squares = ordered_map(
            &(0u64..300).collect::<Vec<_>>(),
            WorkEstimate::heavy(),
            |x| x * x % 1009,
        );
        let search = ordered_first_success(0u64..500, 0, WorkEstimate::heavy(), |x, _| {
            if x > 40 && squares[x as usize % 300] == 1 {
                ItemOutcome::Success(x)
            } else {
                ItemOutcome::Failure(x)
            }
        });
        format!(
            "{squares:?} {:?} {:?}",
            search.success_index, search.records
        )
    };
    assert_deterministic_across_thread_counts("facade regions", deterministic);

    // Output that records which thread ran an item must fail the gate.
    let schedule_dependent = || {
        let names = ordered_map(&[0u8; 16], WorkEstimate::heavy(), |_| {
            std::thread::current().name().map(str::to_string)
        });
        format!("{names:?}")
    };
    let caught = catch_unwind(AssertUnwindSafe(|| {
        assert_deterministic_across_thread_counts("thread names", schedule_dependent)
    }));
    if polytool::parallel::parallel_execution_available() {
        assert!(
            caught.is_err(),
            "the gate must detect thread-dependent output"
        );
    } else {
        assert!(caught.is_ok());
    }
}

// ---------------------------------------------------------------------------
// The adaptive recurrence search on fixture rows (in process).

const FIXTURE_BASE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/fixtures/recurrence-benchmarks"
);

/// Small fixtures covering scalar, t-dependent, inhomogeneous, alternating-sign,
/// denominator, derivative and long-recurrence searches.
const GATE_FIXTURES: &[&str] = &[
    "01_scalar_geometric",
    "02_scalar_fibonacci",
    "04_chebyshev_t",
    "07_hermite_indexed_second_order",
    "08_inhomogeneous_linear",
    "11_alternating_fibonacci",
    "12_eulerian_derivative",
    "16_denominator_linear_index",
    "18_denominator_with_t_rhs",
    "29_oeis_a101920_three_lag_denominator_derivative",
    "30_oeis_a177970_order8_closed_form",
];

/// Fixtures of the work-budget ladder.
const LADDER_FIXTURES: &[&str] = &[
    "02_scalar_fibonacci",
    "08_inhomogeneous_linear",
    "12_eulerian_derivative",
    "18_denominator_with_t_rhs",
];

struct Fixture {
    rows: Vec<Vec<BigRational>>,
    search: AdaptiveSearchOptions,
}

fn usize_argument(flag: &str, value: Option<&str>) -> usize {
    value
        .and_then(|text| text.parse().ok())
        .unwrap_or_else(|| panic!("{flag} expects a number"))
}

/// The search options of a manifest entry (the options used by the fixtures).
fn fixture_search(arguments: &str) -> AdaptiveSearchOptions {
    let mut search = AdaptiveSearchOptions {
        modular_prefilter: true,
        ..AdaptiveSearchOptions::default()
    };
    let mut args = arguments.split_whitespace();
    while let Some(flag) = args.next() {
        let mut number = || usize_argument(flag, args.next());
        match flag {
            "--skip-prefix" => search.skip_prefix = number(),
            "--min-rec-len" => search.min_rec_len = number(),
            "--max-rec-len" => search.max_rec_len = number(),
            "--min-var-deg" => search.min_var_deg = number(),
            "--max-var-deg" => search.max_var_deg = number(),
            "--max-idx-deg" => search.max_idx_deg = number(),
            "--max-diff-deg" => search.max_diff_deg = number(),
            "--inhomogeneous" => search.try_inhomogeneous = true,
            "--max-inhomo-var-deg" => search.max_inhomo_var_deg = number(),
            "--max-inhomo-idx-deg" => search.max_inhomo_idx_deg = number(),
            "--denominator" => search.try_denominator = true,
            "--max-denom-var-deg" => {
                search.try_denominator = true;
                search.max_denom_var_deg = number();
            }
            "--max-denom-idx-deg" => {
                search.try_denominator = true;
                search.max_denom_idx_deg = number();
            }
            "--alternating-sign" => search.try_alternating_sign = true,
            "--fit-extra-rows" => search.fit_extra_rows = number(),
            other => panic!("fixture option {other} is not handled by the gate"),
        }
    }
    search
}

fn load_fixture(slug: &str) -> Fixture {
    let base = Path::new(FIXTURE_BASE);
    let manifest = fs::read_to_string(base.join("manifest.tsv")).expect("read fixture manifest");
    let columns: Vec<&str> = manifest
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .find(|columns| columns[0] == slug)
        .unwrap_or_else(|| panic!("fixture {slug} is in the manifest"));
    let rows = fs::read_to_string(base.join(columns[5]))
        .expect("read fixture rows")
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(|line| {
            line.split(',')
                .map(|coefficient| parse_rational_coeff(coefficient.trim()).expect("rational"))
                .collect()
        })
        .collect();
    Fixture {
        rows,
        search: fixture_search(columns[3]),
    }
}

fn work_units(outcome: &AdaptiveSearchOutcome) -> u64 {
    match outcome {
        AdaptiveSearchOutcome::Found(result) => result.diagnostics.work_units,
        AdaptiveSearchOutcome::NoRecurrence(summary)
        | AdaptiveSearchOutcome::BudgetExhausted(summary) => summary.diagnostics.work_units,
    }
}

/// The complete outcome (recurrence, counters, work units and termination kind) without
/// its timing buckets.
fn serialize_outcome(outcome: &AdaptiveSearchOutcome) -> String {
    let text = match outcome {
        AdaptiveSearchOutcome::Found(result) => format!("found {} {result:?}", result.recurrence),
        other => format!("{other:?}"),
    };
    without_debug_timing_fields(&text)
}

#[test]
fn adaptive_search_on_fixture_rows_is_identical_for_every_thread_count() {
    for slug in GATE_FIXTURES {
        let fixture = load_fixture(slug);
        let output = assert_deterministic_across_thread_counts(slug, || {
            serialize_outcome(&find_recurrence_adaptive_rational_with_budget(
                &fixture.rows,
                &fixture.search,
                AdaptiveSearchBudget::unbounded(),
            ))
        });
        assert!(output.starts_with("found "), "{slug}: {output}");
    }
}

#[test]
fn work_budget_ladder_is_identical_for_every_thread_count() {
    for slug in LADDER_FIXTURES {
        let fixture = load_fixture(slug);
        let run = |budget: AdaptiveSearchBudget| {
            find_recurrence_adaptive_rational_with_budget(&fixture.rows, &fixture.search, budget)
        };
        let total = work_units(&run(AdaptiveSearchBudget::unbounded()));
        assert!(total > 4, "{slug}");
        // Five limits around the exhaustion point, and a candidate limit.
        let mut budgets: Vec<AdaptiveSearchBudget> =
            [total / 2, total - 2, total - 1, total, total + 1]
                .into_iter()
                .map(|limit| AdaptiveSearchBudget::unbounded().with_max_work(limit))
                .collect();
        budgets.push(AdaptiveSearchBudget::limited(2));
        let mut exhausted = 0;
        for budget in budgets {
            let output = assert_deterministic_across_thread_counts(
                &format!("{slug} with {budget:?}"),
                || serialize_outcome(&run(budget)),
            );
            exhausted += usize::from(output.starts_with("BudgetExhausted"));
        }
        assert!(
            exhausted >= 3,
            "{slug}: the ladder reaches the exhaustion point"
        );
    }
}

fn diagnostics(outcome: &AdaptiveSearchOutcome) -> &AdaptiveSearchDiagnostics {
    match outcome {
        AdaptiveSearchOutcome::Found(result) => &result.diagnostics,
        AdaptiveSearchOutcome::NoRecurrence(summary)
        | AdaptiveSearchOutcome::BudgetExhausted(summary) => &summary.diagnostics,
    }
}

/// Work units of the unbounded search after its precomputation and after each candidate,
/// from the candidate profiles of a (sequential) profiled run.
fn candidate_work_boundaries(
    rows: &[Vec<BigRational>],
    search: &AdaptiveSearchOptions,
) -> Vec<u64> {
    set_candidate_profiling(true);
    let outcome = find_recurrence_adaptive_rational_with_budget(
        rows,
        search,
        AdaptiveSearchBudget::unbounded(),
    );
    set_candidate_profiling(false);
    let profiles = take_candidate_profiles();
    assert_eq!(profiles.len(), diagnostics(&outcome).considered_candidates);
    let total = work_units(&outcome);
    let mut boundary = total
        - profiles
            .iter()
            .map(|profile| profile.work_units)
            .sum::<u64>();
    let mut boundaries = vec![boundary];
    for profile in &profiles {
        boundary += profile.work_units;
        boundaries.push(boundary);
    }
    boundaries
}

/// At most about `count` items of `items`, evenly spread, always with the last one.
fn spread<T: Copy>(items: &[T], count: usize) -> Vec<T> {
    let step = items.len().div_ceil(count).max(1);
    let mut picked: Vec<T> = items.iter().copied().step_by(step).collect();
    picked.extend(items.last().copied());
    picked
}

/// The search under work limits one below, at and one above the work used after each of
/// (a spread of) its candidates, and under a ladder of candidate limits, alone and with a
/// work limit; every outcome must be identical for every thread count. Returns how many
/// of the runs exhausted their budget.
fn assert_budget_ladders_are_deterministic(
    label: &str,
    rows: &[Vec<BigRational>],
    search: &AdaptiveSearchOptions,
) -> usize {
    let run = |budget: AdaptiveSearchBudget| {
        let output =
            assert_deterministic_across_thread_counts(&format!("{label} {budget:?}"), || {
                serialize_outcome(&find_recurrence_adaptive_rational_with_budget(
                    rows, search, budget,
                ))
            });
        usize::from(output.starts_with("BudgetExhausted"))
    };
    let boundaries = candidate_work_boundaries(rows, search);
    let considered = boundaries.len() - 1;
    let mut exhausted = 0;
    for boundary in spread(&boundaries, 8) {
        for limit in [boundary.saturating_sub(1), boundary, boundary + 1] {
            exhausted += run(AdaptiveSearchBudget::unbounded().with_max_work(limit));
        }
    }
    let middle = boundaries[boundaries.len() / 2];
    let limits: Vec<usize> = (0..=considered + 1).collect();
    for limit in spread(&limits, 6) {
        exhausted += run(AdaptiveSearchBudget::limited(limit));
        exhausted += run(AdaptiveSearchBudget::limited(limit).with_max_work(middle));
    }
    exhausted
}

#[test]
fn budget_ladders_around_candidate_boundaries_are_identical_for_every_thread_count() {
    for slug in LADDER_FIXTURES {
        let fixture = load_fixture(slug);
        let exhausted =
            assert_budget_ladders_are_deterministic(slug, &fixture.rows, &fixture.search);
        assert!(exhausted >= 8, "{slug}: the ladders reach exhaustion");
    }
}

fn integer_rows(rows: &[Vec<i64>]) -> Vec<Vec<BigRational>> {
    rows.iter()
        .map(|row| {
            row.iter()
                .map(|&c| BigRational::from_integer(c.into()))
                .collect()
        })
        .collect()
}

#[test]
fn escalation_left_hand_and_failing_searches_are_identical_for_every_thread_count() {
    // Catalan numbers: found in the denominator escalation pass.
    let catalan = integer_rows(&[1, 1, 2, 5, 14, 42, 132, 429, 1430, 4862].map(|c| vec![c]));
    let defaults = AdaptiveSearchOptions::default();
    let outcome = find_recurrence_adaptive_rational_with_budget(
        &catalan,
        &defaults,
        AdaptiveSearchBudget::unbounded(),
    );
    assert!(diagnostics(&outcome).denominator_escalation_entered);
    assert!(assert_budget_ladders_are_deterministic("catalan", &catalan, &defaults) > 0);

    // Shifted Legendre polynomials: found in the left-hand variation stage (`n` chart).
    let legendre: Vec<Vec<BigRational>> =
        polytool::sequences::shifted_legendre_polynomials_bigint(14)[1..]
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
    assert!(matches!(
        find_recurrence_adaptive_rational_with_budget(
            &legendre,
            &laurent,
            AdaptiveSearchBudget::unbounded()
        ),
        AdaptiveSearchOutcome::Found(_)
    ));
    assert!(assert_budget_ladders_are_deterministic("legendre", &legendre, &laurent) > 0);

    // Primes: no recurrence in the space, every pass runs to its end.
    let primes = integer_rows(&[2, 3, 5, 7, 11, 13, 17, 19, 23, 29].map(|c| vec![c]));
    let small = AdaptiveSearchOptions {
        max_rec_len: 2,
        max_var_deg: 1,
        max_idx_deg: 1,
        max_diff_deg: 0,
        ..AdaptiveSearchOptions::default()
    }
    .with_laurent(true);
    let output = assert_deterministic_across_thread_counts("primes", || {
        serialize_outcome(&find_recurrence_adaptive_rational_with_budget(
            &primes,
            &small,
            AdaptiveSearchBudget::unbounded(),
        ))
    });
    assert!(output.starts_with("NoRecurrence"), "{output}");
}

#[test]
fn representation_search_is_identical_for_every_thread_count() {
    let rows = integer_rows(&polytool::sequences::eulerian_polynomials(10));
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
        let menu = find_recurrence_representations_rational(&rows, &search, budget).expect("menu");
        serde_json::to_string(&menu).expect("JSON")
    };
    let unbounded = assert_deterministic_across_thread_counts("representations", || {
        run(AdaptiveSearchBudget::unbounded())
    });
    let considered = serde_json::from_str::<Value>(&unbounded).expect("JSON")
        ["configurations_considered"]
        .as_u64()
        .expect("count") as usize;
    let limits: Vec<usize> = (0..=considered + 1).collect();
    for limit in spread(&limits, 8) {
        let budget = AdaptiveSearchBudget::limited(limit);
        assert_deterministic_across_thread_counts(&format!("representations {budget:?}"), || {
            run(budget)
        });
    }
}

// ---------------------------------------------------------------------------
// The CLI: `--threads`, `POLYTOOL_THREADS` and `bench kernels --jobs`.

/// Run the CLI with a clean thread environment and optional extra variables.
fn run_cli(args: &[&str], environment: &[(&str, &str)]) -> Output {
    let mut command = polytool_command();
    command
        .args(args)
        .env_remove(THREADS_ENVIRONMENT_VARIABLE)
        .env_remove(STRESS_SEED_ENVIRONMENT_VARIABLE);
    for (name, value) in environment {
        command.env(name, value);
    }
    command.output().expect("run polytool")
}

fn successful_json(output: &Output) -> Value {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("JSON output")
}

/// A benchmark report without timings and without the run-configuration fields
/// `jobs` and `threads`.
fn report_payload(report: &Value) -> Value {
    let mut payload = without_timing_fields(report);
    let object = payload.as_object_mut().expect("report object");
    object.remove("jobs");
    object.remove("threads");
    payload
}

#[test]
fn bench_kernels_digests_are_identical_for_every_job_count() {
    let run = |jobs: &str, environment: &[(&str, &str)]| {
        successful_json(&run_cli(
            &[
                "bench",
                "kernels",
                "--quick",
                "--json",
                "--jobs",
                jobs,
                "--concurrent-timing",
            ],
            environment,
        ))
    };
    let reference = run("1", &[]);
    assert_eq!(reference["jobs"], 1);
    assert_eq!(reference["threads"], 1);
    assert!(reference["cases"].as_array().expect("cases").len() >= 20);
    {
        let jobs = "4";
        for environment in [vec![], vec![(STRESS_SEED_ENVIRONMENT_VARIABLE, "7")]] {
            let report = run(jobs, &environment);
            assert_eq!(report["jobs"].to_string(), jobs);
            assert_eq!(report["threads"].to_string(), jobs);
            assert_eq!(
                report_payload(&report),
                report_payload(&reference),
                "--jobs {jobs} {environment:?}"
            );
        }
    }
}

struct TemporaryDirectory(PathBuf);

impl Drop for TemporaryDirectory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn bench_kernels_emit_and_check_accept_jobs() {
    let directory = TemporaryDirectory(std::env::temp_dir().join(format!(
        "polytool-parallel-determinism-{}",
        std::process::id()
    )));
    let path = directory.0.to_str().expect("UTF-8 path");
    let emit = |jobs: &str| {
        let output = run_cli(
            &[
                "bench",
                "kernels",
                "--quick",
                "--emit-cases",
                path,
                "--jobs",
                jobs,
            ],
            &[],
        );
        assert!(output.status.success(), "{output:?}");
        (
            output.stdout,
            fs::read_to_string(directory.0.join("manifest.json")).expect("manifest"),
        )
    };
    let reference = emit("1");
    assert_eq!(emit("8"), reference);
    let check = run_cli(
        &[
            "bench",
            "kernels",
            "--quick",
            "--check-results",
            path,
            "--jobs",
            "8",
        ],
        &[],
    );
    assert!(check.status.success(), "{check:?}");
    assert!(!String::from_utf8_lossy(&check.stdout).contains("MISMATCH"));
}

#[test]
fn bench_kernels_refuses_concurrent_timing_unless_requested() {
    let refused = run_cli(&["bench", "kernels", "--quick", "--jobs", "2"], &[]);
    assert_eq!(refused.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&refused.stderr).contains("--concurrent-timing"));
    let conflict = run_cli(
        &[
            "--threads",
            "3",
            "bench",
            "kernels",
            "--quick",
            "--jobs",
            "2",
            "--concurrent-timing",
        ],
        &[],
    );
    assert_eq!(conflict.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&conflict.stderr).contains("conflicts with --threads 3"));
    for bad in ["0", "x", "1025"] {
        let output = run_cli(&["bench", "kernels", "--quick", "--jobs", bad], &[]);
        assert_eq!(output.status.code(), Some(2), "--jobs {bad}");
    }
}

#[test]
fn threads_option_and_environment_are_validated_and_reported() {
    let kernels = [
        "bench", "kernels", "--quick", "--only", "poly_mul", "--json",
    ];
    let threads_of = |output: &Output| successful_json(output)["threads"].clone();
    assert_eq!(threads_of(&run_cli(&kernels, &[])), 1);
    // The option goes before or after the command and wins over the environment.
    let mut before = vec!["--threads", "3"];
    before.extend(kernels);
    assert_eq!(threads_of(&run_cli(&before, &[])), 3);
    let mut after = kernels.to_vec();
    after.extend(["--threads=4"]);
    assert_eq!(
        threads_of(&run_cli(&after, &[(THREADS_ENVIRONMENT_VARIABLE, "2")])),
        4
    );
    assert_eq!(
        threads_of(&run_cli(&kernels, &[(THREADS_ENVIRONMENT_VARIABLE, "2")])),
        2
    );
    let automatic = threads_of(&run_cli(
        &kernels,
        &[(THREADS_ENVIRONMENT_VARIABLE, "auto")],
    ));
    assert!(automatic.as_u64().is_some_and(|threads| threads >= 1));
    // Invalid values are usage errors; a valid option overrides an invalid environment.
    for bad in ["0", "-1", "lots", "1025"] {
        let mut args = vec!["--threads", bad];
        args.extend(kernels);
        assert_eq!(
            run_cli(&args, &[]).status.code(),
            Some(2),
            "--threads {bad}"
        );
        let output = run_cli(&kernels, &[(THREADS_ENVIRONMENT_VARIABLE, bad)]);
        assert_eq!(output.status.code(), Some(2), "POLYTOOL_THREADS={bad}");
        assert!(String::from_utf8_lossy(&output.stderr).contains(THREADS_ENVIRONMENT_VARIABLE));
    }
    assert_eq!(
        threads_of(&run_cli(&before, &[(THREADS_ENVIRONMENT_VARIABLE, "lots")])),
        3
    );
}

#[test]
fn recurrence_fixture_bench_output_is_identical_for_every_thread_count() {
    let only = "denominator_linear_index";
    let run = |threads: &str| {
        let output = run_cli(
            &[
                "--threads",
                threads,
                "bench",
                "recurrence-fixtures",
                "--base",
                FIXTURE_BASE,
                "--only",
                only,
                "--repeat",
                "2",
                "--json",
            ],
            &[(STRESS_SEED_ENVIRONMENT_VARIABLE, "5")],
        );
        let report = successful_json(&output);
        assert_eq!(report["schema"], "polytool.bench.recurrence-fixtures.v2");
        assert_eq!(report["threads"].to_string(), threads);
        report_payload(&report)
    };
    let reference = run("1");
    assert_eq!(reference["runs"].as_array().expect("runs").len(), 2);
    {
        let threads = "4";
        assert_eq!(run(threads), reference, "--threads {threads}");
    }
}

/// Substring of the fixture slugs selecting several quick fixtures.
const SEVERAL_FIXTURES: &str = "denominator";

fn recurrence_fixture_report(args: &[&str], environment: &[(&str, &str)]) -> Output {
    let mut full = vec![
        "bench",
        "recurrence-fixtures",
        "--base",
        FIXTURE_BASE,
        "--only",
        SEVERAL_FIXTURES,
        "--repeat",
        "2",
    ];
    full.extend(args);
    run_cli(&full, environment)
}

#[test]
fn recurrence_fixture_bench_is_identical_for_every_job_count() {
    let tsv_without_timing = |output: &Output| {
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8_lossy(&output.stdout)
            .lines()
            .map(|line| {
                // Column 4 is `elapsed_ms`.
                let mut columns: Vec<&str> = line.split('\t').collect();
                if columns.len() > 3 {
                    columns.remove(3);
                }
                columns.join("\t")
            })
            .collect::<Vec<_>>()
    };
    let reference_tsv = tsv_without_timing(&recurrence_fixture_report(&[], &[]));
    assert!(reference_tsv.len() > 3, "{reference_tsv:?}");
    let run = |jobs: &str, environment: &[(&str, &str)]| {
        successful_json(&recurrence_fixture_report(
            &["--json", "--jobs", jobs, "--concurrent-timing"],
            environment,
        ))
    };
    let reference = run("1", &[]);
    assert_eq!(reference["jobs"], 1);
    assert_eq!(reference["threads"], 1);
    assert!(reference["runs"].as_array().expect("runs").len() >= 4);
    {
        let jobs = "4";
        for environment in [vec![], vec![(STRESS_SEED_ENVIRONMENT_VARIABLE, "7")]] {
            let report = run(jobs, &environment);
            assert_eq!(report["jobs"].to_string(), jobs);
            assert_eq!(report["threads"].to_string(), jobs);
            assert_eq!(
                report_payload(&report),
                report_payload(&reference),
                "--jobs {jobs} {environment:?}"
            );
        }
        let tsv = tsv_without_timing(&recurrence_fixture_report(
            &["--jobs", jobs, "--concurrent-timing"],
            &[],
        ));
        assert_eq!(tsv, reference_tsv, "--jobs {jobs} TSV");
    }
}

#[test]
fn real_rootedness_bench_verdicts_are_identical_for_every_job_count() {
    let run = |jobs: &str| {
        successful_json(&run_cli(
            &[
                "bench",
                "real-rootedness",
                "--quick",
                "--json",
                "--jobs",
                jobs,
                "--concurrent-timing",
            ],
            &[(STRESS_SEED_ENVIRONMENT_VARIABLE, "3")],
        ))
    };
    let payload = |report: &Value| {
        let mut payload = report.clone();
        for record in payload["records"].as_array_mut().expect("records") {
            let record = record.as_object_mut().expect("record object");
            record.remove("min_us");
            record.remove("median_us");
        }
        report_payload(&payload)
    };
    let reference = run("1");
    assert_eq!(reference["jobs"], 1);
    assert_eq!(reference["threads"], 1);
    assert_eq!(reference["failures"], 0);
    {
        let jobs = "4";
        let report = run(jobs);
        assert_eq!(report["threads"].to_string(), jobs);
        assert_eq!(payload(&report), payload(&reference), "--jobs {jobs}");
    }
}

#[test]
fn recurrence_and_real_rootedness_benchmarks_apply_the_jobs_rules() {
    for command in ["recurrence-fixtures", "real-rootedness"] {
        let refused = run_cli(&["bench", command, "--jobs", "2"], &[]);
        assert_eq!(refused.status.code(), Some(2), "{command}");
        assert!(String::from_utf8_lossy(&refused.stderr).contains("--concurrent-timing"));
        let conflict = run_cli(
            &[
                "--threads",
                "3",
                "bench",
                command,
                "--jobs",
                "2",
                "--concurrent-timing",
            ],
            &[],
        );
        assert_eq!(conflict.status.code(), Some(2), "{command}");
        assert!(String::from_utf8_lossy(&conflict.stderr).contains("conflicts with --threads 3"));
    }
}

#[test]
fn benchmark_comparison_refuses_runs_with_different_parallelism() {
    let directory = TemporaryDirectory(
        std::env::temp_dir().join(format!("polytool-parallel-compare-{}", std::process::id())),
    );
    fs::create_dir_all(&directory.0).expect("temporary directory");
    let save = |name: &str, args: &[&str]| {
        let output = recurrence_fixture_report(args, &[]);
        assert!(output.status.success(), "{output:?}");
        let path = directory.0.join(name);
        fs::write(&path, output.stdout).expect("write report");
        path.to_str().expect("UTF-8 path").to_string()
    };
    let one = save("one.json", &["--json"]);
    let again = save("again.json", &["--json"]);
    let two = save(
        "two.json",
        &["--json", "--jobs", "2", "--concurrent-timing"],
    );
    let same = run_cli(&["bench", "compare", &one, &again], &[]);
    assert!(same.status.success(), "{same:?}");
    let different = run_cli(&["bench", "compare", &one, &two], &[]);
    assert_eq!(different.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&different.stderr).contains("different parallelism"));
}

// ---------------------------------------------------------------------------
// Per-prime parallelism of the multimodular routes (issue #92).

/// A deterministic integer matrix of order `n` with entries of about `bits` bits.
fn gate_matrix(n: usize, bits: u32, seed: u64) -> Vec<Vec<num_bigint::BigInt>> {
    let mut state = seed | 1;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    (0..n)
        .map(|_| {
            (0..n)
                .map(|_| {
                    let mut value = num_bigint::BigInt::from(0);
                    for _ in 0..bits.div_ceil(64) {
                        value = (value << 64u32) + num_bigint::BigInt::from(next());
                    }
                    value >>= (bits.div_ceil(64) * 64).saturating_sub(bits);
                    if next() % 2 == 0 {
                        -value
                    } else {
                        value
                    }
                })
                .collect()
        })
        .collect()
}

#[test]
fn multimodular_determinants_are_identical_for_every_thread_count() {
    use exact_algebra::dense_modular::{
        modular_determinant_bigint, modular_leading_principal_minors_bigint,
    };
    for (n, bits) in [(20usize, 40u32), (40, 100), (60, 30), (80, 64)] {
        let matrix = gate_matrix(n, bits, 0x9e37_79b9 + n as u64);
        let reference = format!(
            "{:?}",
            with_thread_count(1, || modular_determinant_bigint(&matrix))
        );
        assert_deterministic_across_thread_counts(&format!("determinant n={n}"), || {
            format!("{:?}", modular_determinant_bigint(&matrix))
        });
        assert!(reference.starts_with("Some("));
    }
    for (n, bits) in [(20usize, 40u32), (36, 20)] {
        let matrix = gate_matrix(n, bits, 77 + n as u64);
        assert_deterministic_across_thread_counts(&format!("leading minors n={n}"), || {
            format!("{:?}", modular_leading_principal_minors_bigint(&matrix))
        });
    }
}

#[test]
fn multimodular_real_root_counts_are_identical_for_every_thread_count() {
    use exact_real_roots::{count_real_roots_prs_bigint_coeffs, squarefree_degree_bigint_coeffs};
    for degree in [16usize, 24, 40, 80, 120, 200] {
        let mut coefficients = gate_matrix(degree + 1, 60, degree as u64).remove(0);
        *coefficients.last_mut().unwrap() = num_bigint::BigInt::from(3);
        assert_deterministic_across_thread_counts(&format!("root count degree {degree}"), || {
            format!(
                "{} {}",
                count_real_roots_prs_bigint_coeffs(&coefficients),
                squarefree_degree_bigint_coeffs(&coefficients)
            )
        });
    }
}
