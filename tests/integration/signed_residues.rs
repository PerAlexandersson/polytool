//! Recovery of a second polynomial from a lag-two rule, including signed
//! row scales, redundant seeds, index shifts and certificate replay.

use crate::common::{catalog, hypothesis, q, rows, rule, tampered};
use polytool::recurrence::*;

fn check(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    let options = RealRootednessTheoremOptions {
        maximum_start_delay: 0,
        ..Default::default()
    };
    check_residue_cone_theorem(rule, first, seeds, &options).unwrap()
}

#[test]
fn signed_residues_prove_the_general_eulerian_recurrence() {
    let (rule, first, seeds) = catalog("A157012");
    let report = check(&rule, first, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(
        report.residue_cone_certificate(),
        Some(ResidueConeCertificate::SignedResidues { mass_product, prefix: 0, .. }) if mass_product=="7/8"
    ));
    assert!(hypothesis(&report, "signed_residue_bound")
        .evidence
        .contains("-33/16"));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(conclusion.simple_roots);
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
    assert_eq!(conclusion.interlacing_from, Some(first + 1));
    report.verify().unwrap();
    assert!(tampered(&report, |value| {
        value["certificate"]["residue_cone"]["mass_product"] = "8/7".into();
    }));
    let record = RecurrenceJson::from_recurrence_rational(&rule, first, &seeds, None);
    let discovery = discover_recurrence_proofs(&record, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    assert!(discovery
        .attempts
        .iter()
        .any(|a| a.theorem == RealRootednessTheorem::ResidueCone && a.is_proved()));
    discovery.verify().unwrap();
}

#[test]
fn nonzero_constant_prefix_is_outside_strict_interlacing() {
    let (rule, first, mut seeds) = catalog("A157012");
    let shifted = rule.shift_index(-1);
    seeds.insert(0, vec![q(1)]);
    let report = check(&shifted, first, &seeds);
    assert!(report.is_proved());
    let conclusion = report.conclusion.as_ref().unwrap();
    assert_eq!(conclusion.first_index, first);
    assert_eq!(conclusion.interlacing_from, Some(first + 2));
    report.verify().unwrap();
    // Adaptive search gives only the two constants. The supplied rule
    // already holds at their successor and determines its linear term.
    let fitted = check(&shifted, first, &seeds[..2]);
    assert!(fitted.is_proved());
    assert_eq!(
        fitted.residue_cone_certificate(),
        report.residue_cone_certificate()
    );
    fitted.verify().unwrap();
    seeds[0][0] = q(0);
    assert!(!check(&shifted, first, &seeds).is_proved());
}

#[test]
fn geometric_row_scales_and_polynomial_denominator() {
    // At first=4 use h=c=s=2, d=3, L=-5, r=-2, clearing n+1.
    let mut operator = rule(
        &[
            (1, 0, &[&[-8, 14], &[-8, 10], &[0, -4]]),
            (1, 1, &[&[0, -4, 4], &[0, -4, 4]]),
            (2, 0, &[&[-12, 36], &[-12, 28], &[0, -8]]),
            (2, 1, &[&[0, -8, 8], &[0, -8, 8]]),
        ],
        Some(&[&[1], &[1]]),
    );
    let mut seeds = rows(&[&[-5], &[10, 30], &[-20, -400, -180]]);
    let report = check(&operator, 4, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(hypothesis(&report, "signed_residues")
        .evidence
        .contains("r=-2"));
    report.verify().unwrap();
    seeds[2][1] += q(1);
    assert!(!check(&operator, 4, &seeds).is_proved());
    seeds[2][1] -= q(1);
    operator.terms.push(RecurrenceTerm::new(
        2,
        1,
        BivarPoly::from_integer_rows(&[&[0, 7], &[0, -1]]),
    ));
    assert!(!check(&operator, 4, &seeds).is_proved());
}

#[test]
fn a_failed_mass_bound_is_not_a_proof() {
    // At h=d=c=1, s=1/3 the minimum of D is strictly positive.
    let operator = rule(
        &[
            (1, 0, &[&[9], &[0, 3]]),
            (1, 1, &[&[0, 1, -3]]),
            (2, 0, &[&[-6, 3], &[0, -3]]),
            (2, 1, &[&[0, -1, 3]]),
        ],
        Some(&[&[3]]),
    );
    let report = check(&operator, 0, &rows(&[&[1], &[1, 1]]));
    assert!(!report.is_proved());
    assert!(matches!(
        hypothesis(&report, "signed_residue_bound").status,
        LiftHypothesisStatus::Failed { .. }
    ));
    report.verify().unwrap();
}

#[test]
fn a_common_factor_with_a_late_zero_breaks_uniqueness() {
    // Multiply the whole Eulerian rule by n-100.
    let operator = rule(
        &[
            (1, 0, &[&[-300], &[3, -100], &[0, 1]]),
            (1, 1, &[&[0, -100, 100], &[0, 1, -1]]),
            (2, 0, &[&[200, -100], &[-2, 101], &[0, -1]]),
            (2, 1, &[&[0, 100, -100], &[0, -1, 1]]),
        ],
        Some(&[&[-100], &[1]]),
    );
    let report = check(&operator, 0, &rows(&[&[1], &[1, 1]]));
    assert!(!report.is_proved());
    assert!(matches!(
        hypothesis(&report, "left_factor_nonzero").status,
        LiftHypothesisStatus::Failed { .. }
    ));
    report.verify().unwrap();
}

#[test]
fn the_auxiliary_polynomial_can_change_sign_in_the_update() {
    // lambda=-1, h=2, s=1/2, c=d=1. Here B_2=2P_1-B_1=1+2x.
    // The third row is the first affected by its nonconstant term.
    let operator = rule(
        &[
            (1, 0, &[&[4], &[0, 2]]),
            (1, 1, &[&[0, 1, -2]]),
            (2, 0, &[&[-2, -2], &[0, 2]]),
            (2, 1, &[&[0, 1, -2]]),
        ],
        Some(&[&[2]]),
    );
    let mut seeds = rows(&[&[1], &[1, 1]]);
    seeds.push(vec![q(1), q(11) / q(2), q(1)]);
    seeds.push(vec![q(1), q(73) / q(4), q(15), q(1)]);
    let report = check(&operator, 0, &seeds);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert!(matches!(report.residue_cone_certificate(),
        Some(ResidueConeCertificate::SignedResidues {lambda,h,..}) if lambda=="-1" && h=="2"));
    report.verify().unwrap();
    seeds[3][1] += q(4);
    assert!(!check(&operator, 0, &seeds).is_proved());
}

#[test]
fn positive_auxiliary_term_is_allowed() {
    // h=-1, s=4 and lambda=c=d=1.
    let operator = rule(
        &[
            (1, 0, &[&[1], &[0, 1]]),
            (1, 1, &[&[0, 4, -1]]),
            (2, 0, &[&[0, 1], &[0, -1]]),
            (2, 1, &[&[0, -4, 1]]),
        ],
        None,
    );
    let report = check(&operator, 0, &rows(&[&[1], &[1, 1]]));
    assert!(report.is_proved());
    report.verify().unwrap();
}
