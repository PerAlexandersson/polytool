//! Diagonal Stirling rows with a variable starting factor.

use crate::common::{catalog, q, rows, rule, tampered};
use polytool::recurrence::*;

fn check(
    rec: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_auxiliary_interlacing_theorem(rec, first, seeds, &Default::default()).unwrap()
}

#[test]
fn signed_stirling_diagonals_and_replay() {
    let (rec, first, seeds) = catalog("A104416");
    let report = check(&rec, first, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::DiagonalStirling{
            first_degree:2,parameter,scale,row_ratio,argument_scale
        }) if parameter=="1" && scale=="1" && row_ratio=="1" && argument_scale=="1"
    ));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(!conclusion.simple_roots);
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Weak));
    assert!(
        conclusion
            .root_region
            .as_ref()
            .unwrap()
            .at(first)
            .unwrap()
            .lower_closed
    );
    report.verify().unwrap();
    assert!(tampered(&report, |v| v["certificate"]
        ["auxiliary_interlacing"]["parameter"] =
        "2".into()));
    let input = RecurrenceJson::from_recurrence_rational(&rec, first, &seeds, None);
    let discovery = discover_recurrence_proofs(&input, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    discovery.verify().unwrap();
}

#[test]
fn fractional_start_and_scaled_tail() {
    // b=1/2, L=2, r=-2, c=3, giving cr=-6 and -cr²=-12.
    let rec = rule(
        &[
            (1, 0, &[&[0, -6]]),
            (2, 0, &[&[0, -18]]),
            (2, 1, &[&[0, 0, -12]]),
        ],
        None,
    );
    let seeds = rows(&[&[2], &[2, -12]]);
    let mut supplied = rec.generate_rows_rational(&seeds, 0, 9).unwrap();
    let report = check(&rec, 0, &supplied);
    assert!(report.is_proved(), "{report:?}");
    report.verify().unwrap();
    let tail = check(&rec, 12, &supplied[3..]);
    assert!(tail.is_proved(), "{tail:?}");
    assert!(matches!(tail.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::DiagonalStirling{
            first_degree:3,parameter,scale,row_ratio,argument_scale
        }) if parameter=="1/2" && scale=="-16" && row_ratio=="-2" && argument_scale=="3"
    ));
    tail.verify().unwrap();
    supplied[8][0] += q(1);
    assert!(!check(&rec, 12, &supplied[3..]).is_proved());
}

#[test]
fn later_index_change_is_rejected() {
    let (mut rec, first, seeds) = catalog("A104416");
    rec.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&[&[0, 12], &[0, -7], &[0, 1]]),
    ));
    assert!(!check(&rec, first, &seeds).is_proved());
}
