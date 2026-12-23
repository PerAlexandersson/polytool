//! Two Fibonacci rows with a common Jacobi multiplier.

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
fn rna_coefficients_interlace_and_replay() {
    let (rec, first, seeds) = catalog("A110319");
    let report = check(&rec, first, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::Rna {
            first_order:1, scale, row_ratio, argument_scale
        }) if scale=="1" && row_ratio=="1" && argument_scale=="1"
    ));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(!conclusion.simple_roots);
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Weak));
    assert_eq!(conclusion.interlacing_from, Some(first + 1));
    assert!(
        conclusion
            .root_region
            .as_ref()
            .unwrap()
            .at(first)
            .unwrap()
            .upper_closed
    );
    report.verify().unwrap();
    assert!(tampered(&report, |v| v["certificate"]
        ["auxiliary_interlacing"]["argument_scale"] =
        "9".into()));
    let input = RecurrenceJson::from_recurrence_rational(&rec, first, &seeds, None);
    let discovery = discover_recurrence_proofs(&input, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    discovery.verify().unwrap();
}

#[test]
fn shifted_rna_tail_with_alternating_row_scales() {
    // L=3, c=2, r=-3. The first seed is the empty structure.
    let rec = rule(
        &[
            (1, 0, &[&[0, -6], &[0, -18]]),
            (1, 1, &[&[0, 0, 12]]),
            (2, 0, &[&[0, 198], &[0, -54]]),
            (2, 1, &[&[0, 0, 144]]),
        ],
        Some(&[&[3], &[1]]),
    );
    let seeds = rows(&[&[3], &[0, -18]]);
    let mut supplied = rec.generate_rows_rational(&seeds, 0, 10).unwrap();
    let report = check(&rec, 0, &supplied);
    assert!(report.is_proved(), "{report:?}");
    report.verify().unwrap();
    // N=i-4 and the first order is five.
    let shifted = rec.shift_index(-4);
    let report = check(&shifted, 9, &supplied[5..]);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::Rna {
            first_order:5, scale, row_ratio, argument_scale
        }) if scale=="-729" && row_ratio=="-3" && argument_scale=="2"
    ));
    report.verify().unwrap();
    supplied[9][1] = q(1);
    assert!(!check(&shifted, 9, &supplied[5..]).is_proved());
}

#[test]
fn a_late_change_to_a_lag_weight_invalidates_the_identity() {
    let (mut rec, first, seeds) = catalog("A110319");
    // The change x (n-3)(n-4) vanishes at the first two computed rows.
    rec.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&[&[0, 12], &[0, -7], &[0, 1]]),
    ));
    assert!(!check(&rec, first, &seeds).is_proved());
}
