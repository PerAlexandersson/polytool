//! CLI round trips of exact BKW certificates and of the late BKW refutation in
//! proof discovery.

use polytool::recurrence::RecurrenceJson;
use serde_json::json;

fn record(terms: &[(usize, &[i64])], seeds: &[&[i64]]) -> RecurrenceJson {
    serde_json::from_value(json!({"schema":"polytool.recurrence.v1","first_index":0,
        "initial_polynomials":seeds.iter().map(|r|r.iter().map(ToString::to_string).collect::<Vec<_>>()).collect::<Vec<_>>(),
        "recurrence":{"terms":terms.iter().map(|(offset,c)|json!({"offset":offset,"deriv_order":0,"sign":"none","coeff":{"coeffs":[c.iter().map(ToString::to_string).collect::<Vec<_>>()]}})).collect::<Vec<_>>()}
    })).unwrap()
}

#[test]
fn cli_round_trip_and_invalid_radius() {
    let r = record(&[(1, &[0, 1]), (2, &[-1])], &[&[1], &[0, 1]]);
    let input = serde_json::to_string(&r).unwrap();
    let output = crate::common::run_polytool(&["bkw", "certify", "--json"], &input);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    assert_eq!(
        serde_json::from_str::<serde_json::Value>(&text).unwrap()["result"],
        "proved"
    );
    assert!(
        crate::common::run_polytool(&["bkw", "certify", "--verify", "--json"], &text)
            .status
            .success()
    );
    assert_eq!(
        crate::common::run_polytool(&["bkw", "certify", "--radius", "0"], &input)
            .status
            .code(),
        Some(2)
    );
}

#[test]
fn cli_discovery_refutation_is_late_and_replayable() {
    let bad = record(
        &[(3, &[0, 0, 0, 1]), (4, &[0, 0, 0, -1])],
        &[&[1], &[0, 1], &[0, 0, 1], &[0, 0, 0, 1]],
    );
    let input = serde_json::to_string(&bad).unwrap();
    let output = crate::common::run_polytool(
        &[
            "recurrence",
            "prove",
            "--max-start-delay",
            "0",
            "--max-representation-candidates",
            "0",
            "--max-lift-candidates",
            "0",
            "--max-affine-coordinates",
            "0",
            "--json",
        ],
        &input,
    );
    assert_eq!(output.status.code(), Some(1));
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["status"], "refuted");
    assert_eq!(report["bkw_refutation"]["first_failing_row"]["index"], 11);
    let output = crate::common::run_polytool(
        &["recurrence", "prove", "--verify", "--json"],
        &String::from_utf8(output.stdout).unwrap(),
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn cli_certify_exit_status_follows_the_verdict() {
    // Exit 0 for proved is covered above; a row with nonreal zeros refutes (exit 1).
    let bad = record(
        &[(3, &[0, 0, 0, 1]), (4, &[0, 0, 0, -1])],
        &[&[1], &[0, 1], &[0, 0, 1], &[0, 0, 0, 1]],
    );
    let input = serde_json::to_string(&bad).unwrap();
    let output = crate::common::run_polytool(&["bkw", "certify", "--json"], &input);
    assert_eq!(
        output.status.code(),
        Some(1),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["result"], "refuted");
    let replay = crate::common::run_polytool(
        &["bkw", "certify", "--verify", "--json"],
        &String::from_utf8(output.stdout).unwrap(),
    );
    assert!(replay.status.success(), "a verified replay exits 0");
}
