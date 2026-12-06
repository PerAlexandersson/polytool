//! CLI replay of exact Toeplitz-region certificates and inconclusive all-row claims.

use polytool::recurrence::RecurrenceJson;
use serde_json::json;

/// The full test tier: `cargo test -- --ignored full_tests` runs these.
mod full_tests {
    use super::*;

    #[test]
    #[ignore = "full test tier: expensive BKW regression"]
    fn cli_real_limit_spectrum_is_inconclusive_and_stale_reports_are_rejected() {
        use crate::common::run_polytool;

        let input = json!({"schema":"polytool.recurrence.v1","first_index":0,
        "initial_polynomials":[["1"],["0","1"],["-1","0","1"],["0","-2","0","1"]],
        "recurrence":{"terms":[
            {"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["0","1"]]}},
            {"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-1"]]}},
            {"offset":4,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["1/12"]]}}
        ]}})
        .to_string();
        let arguments = ["bkw", "certify", "--max-index", "8", "--json"];
        let output = run_polytool(&arguments, &input);
        assert_eq!(output.status.code(), Some(3), "{:?}", output);
        let mut report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(report["result"], "inconclusive");
        assert_eq!(report["limit_set_status"], "real_limit_set");
        assert_eq!(report["conditional_on"], json!([]));
        let verify = ["bkw", "certify", "--verify", "--json"];
        let output = run_polytool(&verify, &report.to_string());
        assert!(output.status.success());
        assert_eq!(
            serde_json::from_slice::<serde_json::Value>(&output.stdout).unwrap(),
            json!({
                "schema": "polytool.bkw-certification.v1",
                "verified": true,
                "result": "inconclusive"
            })
        );
        let output = run_polytool(&arguments[..4], &input);
        assert_eq!(output.status.code(), Some(3));
        let text = String::from_utf8(output.stdout).unwrap();
        assert!(text.starts_with("inconclusive; limit set: RealLimitSet\n"));
        assert!(text.contains("does not imply real-rootedness of every row"));
        report["result"] = json!("conditional");
        let output = run_polytool(&verify, &report.to_string());
        assert_eq!(output.status.code(), Some(2));
        assert!(String::from_utf8(output.stderr)
            .unwrap()
            .contains("BKW certificate does not replay"));
        report["result"] = json!("inconclusive");
        report["conditional_on"] = json!(["obsolete all-row assumption"]);
        let output = run_polytool(&verify, &report.to_string());
        assert_eq!(output.status.code(), Some(2));
    }
}

// The repeated factor makes the sparse tie pencil small at every parameter.
// It certifies a real limit set without supplying an all-row theorem.
fn small_real_limit_recurrence() -> RecurrenceJson {
    serde_json::from_value(json!({
        "schema": "polytool.recurrence.v1", "first_index": 0,
        "initial_polynomials": [["1"], ["0", "1"], ["0", "0", "1"]],
        "recurrence": {"terms": [
            {"offset": 1, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["0", "1"]]}},
            {"offset": 3, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["0", "0", "-1"]]}}
        ]}
    }))
    .unwrap()
}

#[test]
fn cli_small_real_limit_certificate_replays_and_rejects_stale_claims() {
    use crate::common::run_polytool;

    let input = serde_json::to_string(&small_real_limit_recurrence()).unwrap();
    let arguments = ["bkw", "certify", "--max-index", "3", "--json"];
    let output = run_polytool(&arguments, &input);
    assert_eq!(output.status.code(), Some(3), "{:?}", output);
    let mut report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["result"], "inconclusive");
    assert_eq!(report["limit_set_status"], "real_limit_set");
    assert_eq!(report["conditional_on"], json!([]));
    let verify = ["bkw", "certify", "--verify", "--json"];
    let output = run_polytool(&verify, &report.to_string());
    assert!(output.status.success());
    assert_eq!(
        serde_json::from_slice::<serde_json::Value>(&output.stdout).unwrap(),
        json!({
            "schema": "polytool.bkw-certification.v1",
            "verified": true,
            "result": "inconclusive"
        })
    );
    let output = run_polytool(&arguments[..4], &input);
    assert_eq!(output.status.code(), Some(3));
    assert!(String::from_utf8(output.stdout)
        .unwrap()
        .starts_with("inconclusive; limit set: RealLimitSet\n"));
    report["result"] = json!("conditional");
    assert_eq!(
        run_polytool(&verify, &report.to_string()).status.code(),
        Some(2)
    );
    report["result"] = json!("inconclusive");
    report["conditional_on"] = json!(["obsolete all-row assumption"]);
    assert_eq!(
        run_polytool(&verify, &report.to_string()).status.code(),
        Some(2)
    );
}
