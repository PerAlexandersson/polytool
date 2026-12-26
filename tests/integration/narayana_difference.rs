//! Narayana differences with positive parameters.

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
fn stack_sorting_rows_are_strict_and_replayable() {
    let (rec, first, seeds) = catalog("A319251");
    let report = check(&rec, first, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::NarayanaDifference {
            first_degree:0,multiplier,scale,row_ratio,argument_scale
        }) if multiplier=="2" && scale=="1" && row_ratio=="1" && argument_scale=="1"
    ));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(conclusion.simple_roots);
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
    assert_eq!(conclusion.interlacing_from, Some(first + 1));
    report.verify().unwrap();
    assert!(tampered(&report, |v| v["certificate"]
        ["auxiliary_interlacing"]["multiplier"] =
        "1".into()));
    let input = RecurrenceJson::from_recurrence_rational(&rec, first, &seeds, None);
    let discovery = discover_recurrence_proofs(&input, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    discovery.verify().unwrap();
}

// A different operator, with no row derivatives, for a=3.
fn example() -> Recurrence {
    rule(
        &[
            (1, 0, &[&[3, 3], &[8, 8]]),
            (2, 0, &[&[9, 6, 9], &[-7, -2, -7]]),
            (3, 0, &[&[-6, 6, 6, -6], &[2, -2, -2, 2]]),
        ],
        Some(&[&[6], &[3]]),
    )
}

#[test]
fn a_different_operator_scaled_and_shifted() {
    let mut rec = example();
    let seeds = rows(&[&[1], &[1, 1], &[1, 5, 1]]);
    let mut supplied = rec.generate_rows_rational(&seeds, 0, 9).unwrap();
    let report = check(&rec, 0, &supplied);
    assert!(report.is_proved(), "{report:?}");
    report.verify().unwrap();
    let c = q(2) / q(3);
    let r = q(-2);
    for term in &mut rec.terms {
        let mut coeff = term.coeff.normalized_coefficients();
        for p in &mut coeff {
            for (j, t) in p.iter_mut().enumerate() {
                *t *= r.clone().pow(term.offset as i32) * c.clone().pow(j as i32);
            }
        }
        term.coeff = BivarPoly::from_coefficients_normalized(coeff);
    }
    for (i, p) in supplied.iter_mut().enumerate() {
        for (j, t) in p.iter_mut().enumerate() {
            *t *= q(-3) * r.clone().pow(i as i32) * c.clone().pow(j as i32);
        }
    }
    let shifted = rec.shift_index(-5);
    let report = check(&shifted, 8, &supplied[3..]);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::NarayanaDifference {
            first_degree:3,multiplier,scale,row_ratio,argument_scale
        }) if multiplier=="3" && scale=="24" && row_ratio=="-2" && argument_scale=="2/3"
    ));
    report.verify().unwrap();
    supplied[8][3] += q(1);
    assert!(!check(&shifted, 8, &supplied[3..]).is_proved());
}

#[test]
fn an_operator_disagreeing_later_is_rejected() {
    let mut rec = example();
    let seeds = rows(&[&[1], &[1, 1], &[1, 5, 1]]);
    rec.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&[&[12], &[-7], &[1]]),
    ));
    assert!(!check(&rec, 0, &seeds).is_proved());
}
