//! All-index residue certificates through the direct and discovery APIs.
use crate::common::q;
use polytool::recurrence::*;

type Rows = Vec<Vec<BigRational>>;

fn term(lag: usize, order: usize, rows: &[&[i64]]) -> RecurrenceTerm {
    RecurrenceTerm::new(
        lag,
        order,
        BivarPoly::from_coefficients_normalized(
            rows.iter()
                .map(|r| r.iter().copied().map(q).collect())
                .collect(),
        ),
    )
}

// Relative input degree m, absolute output n=m+1. Clear the denominator 4.
fn family() -> (Recurrence, Rows) {
    (
        Recurrence {
            terms: vec![
                term(1, 0, &[&[3], &[0, 4]]),
                term(1, 1, &[&[0, 4, -4]]),
                term(3, 0, &[&[1, 4]]),
            ],
            denominator: Some(BivarPoly::from_coefficients_normalized(vec![vec![q(4)]])),
            inhomogeneous: None,
        },
        vec![vec![q(1)], vec![q(1), q(1)], vec![q(1), q(4), q(1)]],
    )
}

fn check(rule: &Recurrence, seeds: &Rows) -> RealRootednessTheoremReport {
    check_residue_cone_theorem(rule, 0, seeds, &Default::default()).unwrap()
}

#[test]
fn discovery_and_replay() {
    let (rule, seeds) = family();
    let report = check(&rule, &seeds);
    assert!(report.is_proved(), "{report:?}");
    let cert = report.residue_cone_certificate().unwrap();
    assert_eq!(cert.positive_roots, 2);
    assert_eq!(cert.polynomial, ["-1", "32", "-64"]);
    report.verify().unwrap();
    let mut json = serde_json::to_value(&report).unwrap();
    fn forge(v: &mut serde_json::Value) {
        if let Some(obj) = v.as_object_mut() {
            if let Some(p) = obj.get_mut("positive_roots") {
                *p = 1.into();
            } else {
                for item in obj.values_mut() {
                    forge(item);
                }
            }
        }
    }
    forge(&mut json);
    assert!(serde_json::from_value::<RealRootednessTheoremReport>(json)
        .unwrap()
        .verify()
        .is_err());
    let record = RecurrenceJson::from_recurrence_rational(&rule, 0, &seeds, None);
    let discovery = discover_recurrence_proofs(&record, &Default::default()).unwrap();
    assert!(discovery
        .attempts
        .iter()
        .any(|a| a.theorem == RealRootednessTheorem::ResidueCone && a.is_proved()));
    discovery.verify().unwrap();
    let parent = prove_parent_real_rootedness(
        &ParentRecurrenceRecord {
            rule: &rule,
            seeds: &seeds,
            first_index: 0,
        },
        0,
        &[],
        true,
    )
    .unwrap();
    assert_eq!(parent.route, Some(VeroneseParentProofRoute::ResidueCone));
}

#[test]
fn double_root_and_infeasible_neighbor() {
    let (mut rule, mut seeds) = family();
    seeds[2][1] = q(3);
    rule.terms = vec![
        term(1, 0, &[&[2, 4]]),
        term(1, 1, &[&[0, 4]]),
        term(3, 0, &[&[2]]),
    ];
    let report = check(&rule, &seeds);
    assert!(report.is_proved());
    assert_eq!(report.residue_cone_certificate().unwrap().positive_roots, 1);
    report.verify().unwrap();
    rule.terms[0] = term(1, 0, &[&[1, 4]]);
    rule.terms[2] = term(3, 0, &[&[3]]);
    let report = check(&rule, &seeds);
    assert!(!report.is_proved());
    assert_eq!(report.residue_cone_certificate().unwrap().positive_roots, 0);
    report.verify().unwrap();
}

#[test]
fn reject_invalid_seeds_and_unmatched_operators() {
    let (mut rule, mut seeds) = family();
    seeds[2][1] = q(5);
    assert!(!check(&rule, &seeds).is_proved());
    seeds[2][1] = q(4);
    rule.terms.push(term(3, 1, &[&[0, 1]]));
    assert!(!check(&rule, &seeds).is_proved());
    rule.terms.pop();
    rule.terms[0] = term(1, 0, &[&[3, 8], &[0, 3]]);
    assert!(!check(&rule, &seeds).is_proved());
}

#[test]
fn third_delay_with_variable_slope_and_shifted_origin() {
    // At output index 9 the slope is 1. Later it increases by 1.
    let rule = Recurrence {
        terms: vec![
            term(1, 0, &[&[0, -8], &[0, 1]]),
            term(1, 1, &[&[0, 3]]),
            term(2, 0, &[&[0, 1]]),
            term(4, 0, &[&[1, 1]]),
        ],
        denominator: None,
        inhomogeneous: None,
    };
    let seeds = vec![
        vec![q(1)],
        vec![q(1), q(1)],
        vec![q(1), q(6), q(1)],
        vec![q(1), q(26), q(14), q(1)],
    ];
    let report = check_residue_cone_theorem(&rule, 5, &seeds, &Default::default()).unwrap();
    assert!(report.is_proved());
    let cert = report.residue_cone_certificate().unwrap();
    assert_eq!(cert.polynomial, ["-1", "-2", "24", "-12"]);
    report.verify().unwrap();
    assert!(!check(&rule, &seeds).is_proved());
}
