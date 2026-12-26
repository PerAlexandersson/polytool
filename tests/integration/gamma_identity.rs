//! Product gamma rows, including a different Pascal shift, rational scalings,
//! misleading initial segments and tampering with the recovered parameters.

use crate::common::{q, row, rule, tampered};
use polytool::recurrence::*;

fn check(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_auxiliary_interlacing_theorem(rule, first, seeds, &Default::default()).unwrap()
}

#[test]
fn gamma_identity_replays_from_the_catalog_rule_and_a_scaled_tail() {
    let entry = polytool::oeis::by_id("A119307").unwrap();
    let (mut rec, seeds) = entry.recurrence_parts().unwrap();
    let first = entry.recurrence_first_index;
    let record = RecurrenceJson::from_recurrence_rational(&rec, first, &seeds, None);
    let discovery = discover_recurrence_proofs(&record, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    assert_eq!(discovery.real_rooted_from_index, Some(first));
    discovery.verify().unwrap();
    let proof = check(&rec, first, &seeds);
    assert!(proof.is_proved(), "{}", proof.normal_form);
    let conclusion = proof.conclusion.as_ref().unwrap();
    assert!(conclusion.simple_roots);
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
    assert_eq!(conclusion.interlacing_from, Some(first + 1));
    assert!(tampered(&proof, |v| v["certificate"]
        ["auxiliary_interlacing"]["shift"] =
        2.into()));

    let mut rows = rec.generate_rows_rational(&seeds, first, 9).unwrap();
    let c = q(5) / q(3);
    for term in &mut rec.terms {
        let mut coeff = term.coeff.normalized_coefficients();
        for p in &mut coeff {
            for (j, t) in p.iter_mut().enumerate() {
                *t *= c.clone().pow(j as i32 - term.deriv_order as i32);
            }
        }
        term.coeff = BivarPoly::from_coefficients_normalized(coeff);
    }
    for p in &mut rows {
        for (j, t) in p.iter_mut().enumerate() {
            *t *= q(-7) * c.clone().pow(j as i32);
        }
    }
    let report = check(&rec, first + 3, &rows[3..6]);
    assert!(report.is_proved());
    report.verify().unwrap();
    assert_eq!(
        report.auxiliary_interlacing_certificate(),
        Some(&AuxiliaryInterlacingCertificate::GammaIdentity {
            argument_scale: "5/3".into(),
            scale: "-7".into(),
            shift: 1,
            first_degree: 5,
        })
    );
    rows[5][2] += q(1);
    assert!(!check(&rec, first + 3, &rows[3..6]).is_proved());
}

#[test]
fn second_pascal_shift_and_a_false_fit() {
    // Lag-two recurrence from adaptive search, N=n and a=2.
    let mut rec = rule(
        &[
            (1, 0, &[&[-1, 15], &[-8, -24]]),
            (1, 1, &[&[1, 6, 33], &[-1, -17, -12]]),
            (1, 2, &[&[0, 0, 9, 9]]),
            (2, 0, &[&[0, -12], &[-3, -27]]),
            (2, 1, &[&[-2, -8, 10], &[1, 2, -15]]),
            (2, 2, &[&[0, -1, -4, 5]]),
        ],
        Some(&[&[0], &[-6], &[-3]]),
    );
    let seeds = [row(&[1]), row(&[1, 1])];
    let report = check(&rec, 0, &seeds);
    assert!(report.is_proved(), "{}", report.normal_form);
    assert!(matches!(
        report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::GammaIdentity { shift: 2, .. })
    ));
    report.verify().unwrap();
    let valid = rec.generate_rows_rational(&seeds, 0, 5).unwrap();
    assert_eq!(valid[4], row(&[1, 22, 57, 22, 1]));
    // This perturbation vanishes for n=2 and n=3, so fitting the parameters
    // and checking one more row cannot reveal the error.
    rec.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&[&[6], &[-5], &[1]]),
    ));
    let altered = rec.generate_rows_rational(&seeds, 0, 5).unwrap();
    assert_eq!(valid[..4], altered[..4]);
    assert_ne!(valid[4], altered[4]);
    assert!(!check(&rec, 0, &seeds).is_proved());
}

#[test]
fn signed_binomial_catalog_boundary_and_late_error() {
    let entry = polytool::oeis::by_id("A176331").unwrap();
    let (mut rec, seeds) = entry.recurrence_parts().unwrap();
    let first = entry.recurrence_first_index;
    let proof = check(&rec, first, &seeds);
    assert!(proof.is_proved(), "{}", proof.normal_form);
    let Some(AuxiliaryInterlacingCertificate::SignedBinomial { weight, .. }) =
        proof.auxiliary_interlacing_certificate()
    else {
        panic!("{}", proof.normal_form)
    };
    assert_eq!(weight, "1");
    assert!(proof.conclusion.as_ref().unwrap().simple_roots);
    assert_eq!(proof.conclusion.as_ref().unwrap().interlacing, None);
    proof.verify().unwrap();
    assert!(tampered(&proof, |v| v["certificate"]
        ["auxiliary_interlacing"]["weight"] =
        "1/2".into()));
    let rows = rec.generate_rows_rational(&seeds, first, 8).unwrap();
    assert!(check(&rec, first + 2, &rows[2..6]).is_proved());
    rec.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&[&[20], &[-9], &[1]]),
    ));
    assert_eq!(
        rec.generate_rows_rational(&seeds, first, 6).unwrap(),
        rows[..6]
    );
    assert!(!check(&rec, first, &seeds).is_proved());
}

#[test]
fn signed_binomial_rational_weight_and_five_lags() {
    // At d=1/2, differentiate the generating function after multiplying
    // by 2(1+d-d(1+x)z+d^2 x z^2), then clear scalar denominators.
    let rec = rule(
        &[
            (1, 0, &[&[-168, -168], &[304, 304]]),
            (2, 0, &[&[296, 112, 296], &[-256, -52, -256]]),
            (3, 0, &[&[-152, -36, -36, -152], &[80, 28, 28, 80]]),
            (4, 0, &[&[24, 40, -48, 40, 24], &[-8, -28, 40, -28, -8]]),
            (5, 0, &[&[0, -12, 12, 12, -12], &[0, 4, -4, -4, 4]]),
        ],
        Some(&[&[0], &[120]]),
    );
    let seeds = [
        row(&[1]),
        row(&[1, 1]),
        vec![q(1), q(7) / q(2), q(1)],
        row(&[1, 8, 8, 1]),
        vec![q(1), q(29) / q(2), q(127) / q(4), q(29) / q(2), q(1)],
    ];
    let proof = check(&rec, 0, &seeds);
    assert!(proof.is_proved(), "{}", proof.normal_form);
    let Some(AuxiliaryInterlacingCertificate::SignedBinomial { weight, .. }) =
        proof.auxiliary_interlacing_certificate()
    else {
        panic!("{}", proof.normal_form)
    };
    assert_eq!(weight, "1/2");
    proof.verify().unwrap();
}
