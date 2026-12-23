//! Two combinations of adjacent Chebyshev polynomials on alternating rows.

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
fn signed_binomial_rows_need_different_corrections() {
    let (rec, first, seeds) = catalog("A187660");
    let report = check(&rec, first, &seeds);
    assert!(report.is_proved(), "{report:?}");
    assert!(matches!(report.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::PeriodicChebyshev {
            first_degree:0, origin, beta, scale, correction, row_ratio
        }) if origin=="0" && beta=="1" && scale==&["1","-1"]
            && correction==&["1","-1"] && row_ratio=="-1"
    ));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(conclusion.simple_roots);
    // The zero of P_1 is larger than both zeros of P_2.
    assert_eq!(conclusion.interlacing, None);
    assert_eq!(conclusion.interlacing_from, None);
    report.verify().unwrap();
    assert!(tampered(&report, |v| {
        v["certificate"]["auxiliary_interlacing"]["correction"][0] = "-1".into();
    }));
    let input = RecurrenceJson::from_recurrence_rational(&rec, first, &seeds, None);
    let discovery = discover_recurrence_proofs(&input, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    discovery.verify().unwrap();

    let mut more = rec.generate_rows_rational(&seeds, first, 12).unwrap();
    let tail = check(&rec, 0, &more[3..]);
    assert!(matches!(tail.auxiliary_interlacing_certificate(),
        Some(AuxiliaryInterlacingCertificate::PeriodicChebyshev {
            first_degree:3, correction, ..
        }) if correction==&["-1","1"]
    ));
    assert!(tail.is_proved());
    more[11][3] += q(1);
    assert!(!check(&rec, 0, &more[3..]).is_proved());
}

#[test]
fn a_common_correction_gives_strict_interlacing() {
    // u=2, beta=2, d_0=d_1=4, scales [-2,5], two-step ratio 3.
    let mut rec = rule(&[(2, 0, &[&[0, -12, 3]]), (4, 0, &[&[-36]])], None);
    let seeds = rows(&[&[-2], &[10, 5], &[36, 0, -6], &[120, -120, -30, 15]]);
    let report = check(&rec, 8, &seeds);
    assert!(report.is_proved(), "{report:?}");
    let conclusion = report.conclusion.as_ref().unwrap();
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
    assert_eq!(conclusion.interlacing_from, Some(9));
    report.verify().unwrap();
    rec.terms[1].coeff = BivarPoly::from_integer_rows(&[&[-35]]);
    assert!(!check(&rec, 8, &seeds).is_proved());
}

#[test]
fn negative_beta_is_rejected_even_when_the_operator_matches() {
    // U_n=x U_(n-1)+U_(n-2) has nonreal roots already in degree two.
    let rec = rule(&[(2, 0, &[&[2, 0, 1]]), (4, 0, &[&[-1]])], None);
    let seeds = rows(&[&[1], &[0, 1], &[1, 0, 1], &[0, 2, 0, 1]]);
    assert!(!check(&rec, 0, &seeds).is_proved());
}
