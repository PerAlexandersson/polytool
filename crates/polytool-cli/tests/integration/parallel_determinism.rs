//! Determinism gate of the CLI: `bench kernels --jobs` (every quick case), `--threads`,
//! `POLYTOOL_THREADS` and the recurrence fixtures give byte-identical outputs for every
//! thread and job count, also under a seeded stress schedule that completes tasks out of
//! order (the library half of the gate is in the facade's integration tests).

use crate::common::{polytool_command, polytool_directory};
use exact_algebra::parallel::test_hooks::STRESS_SEED_ENVIRONMENT_VARIABLE;
use polytool::parallel::THREADS_ENVIRONMENT_VARIABLE;
use serde_json::Value;
use std::fs;
use std::path::PathBuf;
use std::process::Output;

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

/// The recurrence benchmark fixtures of the Polytool directory.
fn fixture_base() -> String {
    polytool_directory()
        .join("fixtures/recurrence-benchmarks")
        .to_str()
        .expect("UTF-8 path")
        .to_owned()
}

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
    let base = fixture_base();
    let run = |threads: &str| {
        let output = run_cli(
            &[
                "--threads",
                threads,
                "bench",
                "recurrence-fixtures",
                "--base",
                &base,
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

/// Substring of the fixture slugs selecting three quick denominator fixtures (six runs
/// with `--repeat 2`).
const SEVERAL_FIXTURES: &str = "denominator_second";

fn recurrence_fixture_report(args: &[&str], environment: &[(&str, &str)]) -> Output {
    let base = fixture_base();
    let mut full = vec![
        "bench",
        "recurrence-fixtures",
        "--base",
        &base,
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

#[test]
fn first_failure_scans_commit_the_same_prefix_at_one_and_four_threads() {
    // The recurrence first fails at 11, and the exponential family at 6.
    let record = serde_json::json!({
        "schema": "polytool.recurrence.v1", "first_index": 0,
        "initial_polynomials": [["1"], ["0","1"], ["0","0","1"], ["0","0","0","1"]],
        "recurrence": {"terms": [
            {"offset":3,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["0","0","0","1"]]}},
            {"offset":4,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["0","0","0","-1"]]}}
        ]}
    })
    .to_string();
    // Rank 0 has a valid reference. An invalid reference at rank 7 is
    // outside the committed prefix even if its worker finishes first.
    let exponential = serde_json::json!({
        "family": {
            "unmarked": {"kind": "sizes", "sizes": [1]},
            "marked": {"kind": "finite", "weights": ["0", "2", "0", "0", "0", "720"]}
        },
        "rows": (0..=18).collect::<Vec<_>>(),
        "check": "first_failure",
        "finite_rank": [{"index": 0, "reference": ["1"]}, {"index": 7, "reference": []}]
    })
    .to_string();
    for (args, input, failure_pointer, expected) in [
        (
            vec![
                "recurrence",
                "prove",
                "--max-start-delay",
                "0",
                "--max-lift-candidates",
                "0",
                "--max-representation-candidates",
                "0",
                "--max-affine-coordinates",
                "0",
                "--json",
            ],
            record.as_str(),
            "/bkw_refutation/first_failing_row/index",
            11,
        ),
        (
            vec!["exp-rows", "--input", "-", "--json"],
            exponential.as_str(),
            "/first_failure/index",
            6,
        ),
    ] {
        let run = |threads| {
            let mut invocation = vec!["--threads", threads];
            invocation.extend_from_slice(&args);
            crate::common::run_polytool(&invocation, input)
        };
        let serial = run("1");
        assert_eq!(serial.status.code(), Some(1), "{serial:?}");
        let report: Value = serde_json::from_slice(&serial.stdout).unwrap();
        assert_eq!(report.pointer(failure_pointer).unwrap(), expected);
        if let Some(rows) = report["rows"].as_array() {
            assert_eq!(rows.last().unwrap()["index"], expected);
            assert_eq!(report["finite_rank"].as_array().unwrap().len(), 1);
        }
        let parallel = run("4");
        assert_eq!(parallel.status.code(), Some(1), "{parallel:?}");
        assert_eq!(serial.stdout, parallel.stdout);
    }
}
