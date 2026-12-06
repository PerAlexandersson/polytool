//! CLI discovery and replay of the lag-two Euler theorem on its catalog rule.

use polytool::recurrence::{RealRootednessTheorem, RecurrenceJson, RecurrenceProofDiscoveryReport};

#[test]
fn cli_discovers_and_replays_the_catalog_rule() {
    use std::io::Write;
    use std::process::Stdio;
    let run = |arguments: &[&str], input: &[u8]| {
        let mut child = crate::common::polytool_command()
            .args(arguments)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.take().unwrap().write_all(input).unwrap();
        child.wait_with_output().unwrap()
    };
    let entry = polytool::oeis::by_id("A157637").unwrap();
    let (rule, seeds) = entry.recurrence_parts().unwrap();
    let record = RecurrenceJson::from_recurrence_rational(&rule, 0, &seeds, None);
    let result = run(
        &["recurrence", "prove", "--json"],
        &serde_json::to_vec(&record).unwrap(),
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: RecurrenceProofDiscoveryReport = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(report.status, "proved");
    assert!(report
        .attempts
        .iter()
        .any(|a| a.theorem == RealRootednessTheorem::LagTwoEuler && a.is_proved()));
    let replay = run(&["recurrence", "prove", "--verify"], &result.stdout);
    assert!(
        replay.status.success(),
        "{}",
        String::from_utf8_lossy(&replay.stderr)
    );
}
