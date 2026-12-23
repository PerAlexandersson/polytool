//! Recovery of a geometric perturbation of an even binomial section.

use crate::common::{catalog, q, tampered};
use polytool::numeric::binomial_bigrational as choose;
use polytool::recurrence::*;

fn check(
    rec: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_auxiliary_interlacing_theorem(rec, first, seeds, &Default::default()).unwrap()
}

#[test]
fn even_antidiagonals_and_replay() {
    let (rec, first, seeds) = catalog("A177970");
    let report = check(&rec, first, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::PerturbedCosine{
            first_degree:2,intercept,slope,scale,row_ratio,argument_scale
        }) if intercept=="0" && slope=="2" && scale=="1" && row_ratio=="1" && argument_scale=="1"
    ));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(conclusion.simple_roots);
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
    assert_eq!(conclusion.interlacing_from, Some(first + 1));
    report.verify().unwrap();
    assert!(tampered(&report, |v| v["certificate"]
        ["auxiliary_interlacing"]["slope"] =
        "1".into()));
    let input = RecurrenceJson::from_recurrence_rational(&rec, first, &seeds, None);
    let discovery = discover_recurrence_proofs(&input, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    discovery.verify().unwrap();
}

fn example(slope: BigRational) -> Vec<Vec<BigRational>> {
    (0..10)
        .map(|n| {
            let weight = q(1) + q(n as i64) * &slope;
            (0..=n)
                .map(|k| (q(1) + &weight) * choose(2 * n, 2 * k) - &weight)
                .collect()
        })
        .collect()
}

#[test]
fn affine_weights_and_rescaling() {
    let (mut rec, _, _) = catalog("A177970");
    let mut seeds = example(q(1) / q(2));
    let c = q(3) / q(2);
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
    for (i, p) in seeds.iter_mut().enumerate() {
        for (j, t) in p.iter_mut().enumerate() {
            *t *= q(-3) * r.clone().pow(i as i32) * c.clone().pow(j as i32);
        }
    }
    let report = check(&rec, 7, &seeds);
    assert_eq!(
        report.conclusion.as_ref().unwrap().interlacing_from,
        Some(8)
    );
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::PerturbedCosine{
            first_degree:0,intercept,slope,scale,row_ratio,argument_scale
        }) if intercept=="1" && slope=="1/2" && scale=="-3" && row_ratio=="-2" && argument_scale=="3/2"
    ));
    report.verify().unwrap();
    seeds[9][3] += q(1);
    assert!(!check(&rec, 7, &seeds).is_proved());
}

#[test]
fn eventual_negative_weight_or_wrong_last_lag_is_rejected() {
    let (mut rec, first, seeds) = catalog("A177970");
    let negative = example(q(-1) / q(100));
    assert!(!check(&rec, first, &negative).is_proved());
    rec.terms.push(RecurrenceTerm::new(
        8,
        0,
        BivarPoly::from_integer_rows(&[&[1]]),
    ));
    assert!(!check(&rec, first, &seeds).is_proved());
}
