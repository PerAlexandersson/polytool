//! CLI proof and replay of a terminating 3F2 catalog family
//! (`recurrence::check_hypergeometric_row_theorem` through `recurrence-prove`).

use polytool::oeis;

#[test]
fn terminating_three_f_two_cli_proof_and_tampered_replay() {
    use crate::common::run_polytool;
    let family = oeis::by_id("A087727").unwrap();
    let (rule, seeds) = family.recurrence_parts().unwrap();
    let record = polytool::recurrence::RecurrenceJson::from_recurrence_rational(
        &rule,
        family.recurrence_first_index,
        &seeds,
        None,
    );
    let result = run_polytool(
        &["recurrence", "prove", "--json"],
        &serde_json::to_string(&record).unwrap(),
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let mut report: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(report["status"], "proved");
    let replay = run_polytool(
        &["recurrence", "prove", "--verify", "--json"],
        &report.to_string(),
    );
    assert!(
        replay.status.success(),
        "{}",
        String::from_utf8_lossy(&replay.stderr)
    );
    let attempt = report["attempts"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|a| a["theorem"] == "hypergeometric_row")
        .unwrap();
    attempt["certificate"]["hypergeometric_row"]["upper_parameters"][0] = "0".into();
    let replay = run_polytool(&["recurrence", "prove", "--verify"], &report.to_string());
    assert_eq!(replay.status.code(), Some(2));
}
