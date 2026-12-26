//! Recover parity-dependent Eulerian steps from an ordinary lag-two operator.

use crate::common::{catalog, q, rule, tampered};
use polytool::recurrence::*;

fn check(
    rec: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_auxiliary_interlacing_theorem(rec, first, seeds, &Default::default()).unwrap()
}

#[test]
fn odd_letters_excedances_and_replay() {
    let (rec, first, seeds) = catalog("A136716");
    let report = check(&rec, first, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::ParityEuler {
            first_order:1, parameter, scale, row_ratio, argument_scale
        }) if parameter=="1" && scale=="1" && row_ratio=="1" && argument_scale=="1"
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
    assert!(tampered(&report, |v| {
        v["certificate"]["auxiliary_interlacing"]["parameter"] = "1/2".into();
    }));
    let input = RecurrenceJson::from_recurrence_rational(&rec, first, &seeds, None);
    let discovery = discover_recurrence_proofs(&input, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    discovery.verify().unwrap();
}

// a = m/2, 4 A_n = -n²+(m+5)n-m-2.
fn example(m: i64) -> (Recurrence, Vec<Vec<BigRational>>) {
    let rec = rule(
        &[
            (1, 0, &[&[0, 2]]),
            (
                2,
                0,
                &[&[0, -m - 2, m + 4], &[0, m + 5, -m - 11], &[0, -1, 5]],
            ),
            (2, 1, &[&[0, 0, -2, 2], &[0, 0, 4, -4]]),
        ],
        Some(&[&[4]]),
    );
    let a = q(m) / q(2);
    let seeds = vec![vec![q(1)], vec![a.clone(), q(1) - a]];
    (rec, seeds)
}

#[test]
fn interior_parameter_and_scaled_shifted_tail() {
    let (mut rec, seeds) = example(1);
    let mut rows = rec.generate_rows_rational(&seeds, 0, 10).unwrap();
    let report = check(&rec, 0, &rows);
    assert!(report.is_proved(), "{report:?}");
    assert_eq!(rows[3], vec![q(0), q(3) / q(4), q(9) / q(2), q(3) / q(4)]);
    report.verify().unwrap();

    let c = q(4) / q(3);
    let r = -q(2);
    for term in &mut rec.terms {
        let mut coeff = term.coeff.normalized_coefficients();
        for p in &mut coeff {
            for (j, t) in p.iter_mut().enumerate() {
                *t *= r.clone().pow(term.offset as i32)
                    * c.clone().pow(j as i32 - term.deriv_order as i32);
            }
        }
        term.coeff = BivarPoly::from_coefficients_normalized(coeff);
    }
    for (i, p) in rows.iter_mut().enumerate() {
        for (j, t) in p.iter_mut().enumerate() {
            *t *= q(-7) * r.clone().pow(i as i32) * c.clone().pow(j as i32);
        }
    }
    let rec = rec.shift_index(-3);
    let report = check(&rec, 7, &rows[4..]);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::ParityEuler {
            first_order:4, parameter, scale, row_ratio, argument_scale
        }) if parameter=="1/2" && scale=="-112" && row_ratio=="-2" && argument_scale=="4/3"
    ));
    report.verify().unwrap();
    rows[9][6] += q(1);
    assert!(!check(&rec, 7, &rows[4..]).is_proved());
}

#[test]
fn invalid_parameter_and_perturbed_operator_are_rejected() {
    let (rec, seeds) = example(3);
    assert!(!check(&rec, 0, &seeds).is_proved());
    let (mut rec, seeds) = example(1);
    // Matches at n=2 and n=3 only.
    rec.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&[&[6], &[-5], &[1]]),
    ));
    assert!(!check(&rec, 0, &seeds).is_proved());
}
