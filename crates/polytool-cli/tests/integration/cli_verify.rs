//! `polytool verify`: the one replay entry point, dispatching on the report's
//! `schema` (`polytool_json::replay`), and the `--verify` aliases.

use crate::common::{run_polytool, snapshot_inputs, stderr, stdout};
use serde_json::{json, Value};

const TRANSFORM_REQUEST: &str = r#"{"oeis_id":"A008292","row_count":5,
  "transformation":{"kind":"f_polynomial","schedule":{"first_index":1,"first_degree":0,"step":1}}}"#;

fn json_of(output: &std::process::Output) -> Value {
    serde_json::from_str(&stdout(output)).unwrap()
}

#[test]
fn verify_replays_reports_by_schema_and_rejects_tampering() {
    let report = run_polytool(&["recurrence", "transform"], TRANSFORM_REQUEST);
    assert!(report.status.success(), "{}", stderr(&report));
    let report = stdout(&report);
    let checked = run_polytool(&["verify"], &report);
    assert_eq!(checked.status.code(), Some(0), "{}", stderr(&checked));
    let summary = json_of(&checked);
    assert_eq!(summary["schema"], "polytool.recurrence-transform.v1");
    assert_eq!(summary["verified"], true);
    // The command's --verify switch is an alias with the same summary.
    let alias = run_polytool(&["recurrence", "transform", "--verify"], &report);
    assert_eq!(json_of(&alias), summary);
    let compact = run_polytool(&["verify", "--compact"], &report);
    assert_eq!(stdout(&compact).lines().count(), 1);

    let mut tampered: Value = serde_json::from_str(&report).unwrap();
    tampered["row_origin"] = json!(0);
    let failed = run_polytool(&["verify"], &tampered.to_string());
    assert_eq!(failed.status.code(), Some(2));
    assert!(stdout(&failed).is_empty());

    // An alias requires its own schema; `polytool verify` takes any.
    let wrong = run_polytool(&["matrix-orbit", "--verify"], &report);
    assert_eq!(wrong.status.code(), Some(2));
    assert!(stderr(&wrong).contains("expected a report with schema"));

    for unknown in [
        r#"{"schema":"polytool.oeis-rows.v1"}"#,
        r#"{"items":[]}"#,
        "[",
    ] {
        assert_eq!(
            run_polytool(&["verify"], unknown).status.code(),
            Some(2),
            "{unknown}"
        );
    }
}

#[test]
fn verify_binds_a_spaces_report_to_an_expected_request() {
    let request_path = snapshot_inputs().join("spaces-request.json");
    let request = std::fs::read_to_string(&request_path).unwrap();
    let report = stdout(&run_polytool(&["recurrence", "spaces"], &request));
    let path = request_path.to_str().unwrap();
    let checked = run_polytool(&["verify", "--expected-request", path], &report);
    assert!(checked.status.success(), "{}", stderr(&checked));
    assert_eq!(json_of(&checked)["verified_completed_claims"], true);

    let mut other: Value = serde_json::from_str(&request).unwrap();
    other["domain_start"] = json!(1);
    let other_path = std::env::temp_dir().join(format!(
        "polytool-verify-expected-{}.json",
        std::process::id()
    ));
    std::fs::write(&other_path, other.to_string()).unwrap();
    let mismatch = run_polytool(
        &["verify", "--expected-request", other_path.to_str().unwrap()],
        &report,
    );
    std::fs::remove_file(&other_path).unwrap();
    assert_eq!(mismatch.status.code(), Some(2));
}
