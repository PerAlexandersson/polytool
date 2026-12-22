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
    let ResidueConeCertificate::Growing {
        polynomial,
        positive_roots,
        ..
    } = report.residue_cone_certificate().unwrap()
    else {
        panic!("expected a growing certificate")
    };
    assert_eq!(*positive_roots, 2);
    assert_eq!(*polynomial, ["-1", "32", "-64"]);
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
    assert!(matches!(
        report.residue_cone_certificate(),
        Some(ResidueConeCertificate::Growing {
            positive_roots: 1,
            ..
        })
    ));
    report.verify().unwrap();
    rule.terms[0] = term(1, 0, &[&[1, 4]]);
    rule.terms[2] = term(3, 0, &[&[3]]);
    let report = check(&rule, &seeds);
    assert!(!report.is_proved());
    assert!(matches!(
        report.residue_cone_certificate(),
        Some(ResidueConeCertificate::Split {
            admissible_roots: 0,
            ..
        })
    ));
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
    // A slope 3/4 below k=1 now works. After nine rises, every
    // fourth step is a plateau. A slope 1/4 fails the degree guard.
    rule.terms[0] = term(1, 0, &[&[3, 8], &[0, 3]]);
    let report = check(&rule, &seeds);
    assert!(report.is_proved());
    report.verify().unwrap();
    let rows = rule.generate_rows_rational(&seeds, 0, 22).unwrap();
    for n in 3..22 {
        assert_eq!(
            rows[n].len() - rows[n - 1].len(),
            usize::from(n < 12 || n % 4 != 0)
        );
    }
    rule.terms[0] = term(1, 0, &[&[3, 8], &[0, 1]]);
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
    let ResidueConeCertificate::Growing { polynomial, .. } =
        report.residue_cone_certificate().unwrap()
    else {
        panic!("expected a growing certificate")
    };
    assert_eq!(*polynomial, ["-1", "-2", "24", "-12"]);
    report.verify().unwrap();
    assert!(!check(&rule, &seeds).is_proved());
}

#[test]
fn short_bushes_replay_and_zero_seed_scope() {
    let entry = polytool::oeis::by_id("A108263").unwrap();
    let (mut rule, seeds) = entry.recurrence_parts().unwrap();
    let first = entry.recurrence_first_index;
    let report = check_residue_cone_theorem(&rule, first, &seeds, &Default::default()).unwrap();
    let conclusion = report.conclusion.as_ref().unwrap();
    assert_eq!(conclusion.first_index, 2);
    assert_eq!(conclusion.interlacing_from, Some(3));
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Weak));
    assert!(conclusion.simple_roots);
    assert!(
        conclusion
            .root_region
            .as_ref()
            .unwrap()
            .at(2)
            .unwrap()
            .upper_closed
    );
    report.verify().unwrap();
    let record = RecurrenceJson::from_recurrence_rational(&rule, first, &seeds, None);
    let discovery = discover_recurrence_proofs(&record, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    assert_eq!(discovery.real_rooted_from_index, Some(2));
    discovery.verify().unwrap();
    // Changing the phase breaks the leading coefficient identity.
    assert!(!check(&rule, &seeds).is_proved());
    // A negative lag multiplier eventually breaks the sign certificate.
    rule.terms[2] = term(2, 0, &[&[0, 100], &[0, -1]]);
    assert!(
        !check_residue_cone_theorem(&rule, first, &seeds, &Default::default())
            .unwrap()
            .is_proved()
    );
}

#[test]
fn split_bounds_on_plateaus() {
    // At output n >= 3, L=n-1, k=2, with D=floor((n-1)/2).
    // First rule step has zero residual and the previous step grew.
    let mut rule = Recurrence {
        terms: vec![
            term(1, 0, &[&[3, -4], &[0, 4]]),
            term(1, 1, &[&[0, 4, -8]]),
            term(3, 0, &[&[1, 4]]),
        ],
        denominator: Some(BivarPoly::from_coefficients_normalized(vec![vec![q(4)]])),
        inhomogeneous: None,
    };
    let seeds = vec![vec![q(1)], vec![q(1)], vec![q(1), q(1)]];
    let report = check(&rule, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(
        report.residue_cone_certificate(),
        Some(ResidueConeCertificate::Split {
            admissible_roots: 1,
            ..
        })
    ));
    report.verify().unwrap();
    let rows = rule.generate_rows_rational(&seeds, 0, 16).unwrap();
    for (n, row) in rows.iter().enumerate() {
        assert_eq!(row.len(), 1 + n / 2);
    }
    rule.terms[2] = term(3, 0, &[&[1, 400]]);
    assert!(!check(&rule, &seeds).is_proved());
    rule.terms[0] = term(1, 0, &[&[3, -3], &[0, 4]]);
    assert_eq!(
        check(&rule, &seeds).status,
        RealRootednessTheoremStatus::NotApplicable
    );
}
