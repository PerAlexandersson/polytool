//! CLI discovery and replay of the binomial-perturbed Euler orbit theorem
//! (`recurrence-prove`) on the catalog families of RealRooted issue 2513.

use polytool::recurrence::{RealRootednessTheorem, RecurrenceJson, RecurrenceProofDiscoveryReport};

const TARGETS: [(&str, i64, i64); 5] = [
    ("A141689", 1, 5),
    ("A141690", 1, 8),
    ("A141696", 1, 10),
    ("A141697", 1, 18),
    ("A147565", 2, 6),
];

#[test]
#[cfg_attr(
    not(feature = "full-tests"),
    ignore = "full test tier: cargo test -p polytool-cli --features full-tests"
)]
fn cli_proves_and_replays_the_catalog_rules() {
    for (id, _, _) in TARGETS {
        let entry = polytool::oeis::by_id(id).unwrap();
        let (rule, seeds) = entry.recurrence_parts().unwrap();
        let first = entry.recurrence_first_index;
        let record = RecurrenceJson::from_recurrence_rational(&rule, first, &seeds, None);
        let output = crate::common::run_polytool(
            &["recurrence-prove", "--json"],
            &serde_json::to_string(&record).unwrap(),
        );
        assert!(
            output.status.success(),
            "{id}: {}",
            crate::common::stderr(&output)
        );
        let discovery: RecurrenceProofDiscoveryReport =
            serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(discovery.status, "proved");
        assert!(discovery.attempts.iter().any(|r| r.theorem
            == RealRootednessTheorem::BinomialPerturbedEulerOrbit
            && r.is_proved()));
        discovery.verify().unwrap();
        let replay = crate::common::run_polytool(
            &["recurrence-prove", "--verify", "--json"],
            &crate::common::stdout(&output),
        );
        assert!(
            replay.status.success(),
            "{id}: {}",
            crate::common::stderr(&replay)
        );
    }
}
