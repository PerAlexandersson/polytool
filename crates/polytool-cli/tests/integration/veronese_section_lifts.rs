//! End-to-end tests of the `polytool recurrence-veronese-lifts` command
//! (`recurrence::find_veronese_section_lifts`).

use crate::common::run_polytool_bytes as run;

const WORKED_JSON: &str = r#"{"schema":"polytool.recurrence.v1","first_index":0,
"initial_polynomials":[["1"],["1"]],"recurrence":{"terms":[
{"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["2"]]}},
{"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-1","1"]]}}]}}"#;

#[test]
fn cli_help_and_input_errors() {
    let help = run(&["recurrence", "veronese-lifts", "--help"], b"");
    assert!(help.status.success());
    let text = String::from_utf8(help.stdout).unwrap();
    assert!(text.contains("V_(r,j)(P)(y)"));
    assert!(text.contains("proved_product_parent"));
    let tree = run(&["help", "recurrence"], b"");
    assert!(String::from_utf8(tree.stdout)
        .unwrap()
        .contains("veronese-lifts"));

    let alternating = WORKED_JSON.replacen("\"none\"", "\"alternating_n\"", 1);
    let output = run(&["recurrence", "veronese-lifts"], alternating.as_bytes());
    assert_eq!(output.status.code(), Some(2));
    assert!(String::from_utf8(output.stderr)
        .unwrap()
        .contains("alternating"));
    let output = run(
        &["recurrence", "veronese-lifts", "--max-modulus", "7"],
        WORKED_JSON.as_bytes(),
    );
    assert_eq!(output.status.code(), Some(2));
    let output = run(
        &["recurrence", "veronese-lifts", "--bogus"],
        WORKED_JSON.as_bytes(),
    );
    assert_eq!(output.status.code(), Some(2));
}

#[test]
fn cli_finds_the_worked_example() {
    let output = run(
        &[
            "recurrence",
            "veronese-lifts",
            "--recurrence",
            "-",
            "--json",
        ],
        WORKED_JSON.as_bytes(),
    );
    assert!(output.status.success());
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["schema"], "polytool.recurrence-veronese-lifts.v1");
    assert_eq!(report["lifts"][0]["status"], "proved_product_parent");
    assert_eq!(
        report["lifts"][0]["parent_characteristic_polynomial_text"],
        "L - 1 - x"
    );
    assert_eq!(
        report["lifts"][0]["parent_recurrence"]["initial_polynomials"],
        serde_json::json!([["1"]])
    );
    let text = run(
        &["recurrence", "veronese-lifts", "--max-modulus", "2"],
        WORKED_JSON.as_bytes(),
    );
    assert!(text.status.success());
    let text = String::from_utf8(text.stdout).unwrap();
    assert!(text.contains("Lift 1: modulus 2, residue 0 [proved_product_parent]"));
    assert!(text.contains("parent G(L, x) = L - 1 - x"));
}
