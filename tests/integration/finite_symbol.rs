use crate::common::{catalog, q, tampered};
use polytool::recurrence::*;

#[test]
fn laguerre_rows_and_scalar_exception() {
    for (id, constant, skipped) in [("A132014", false, 0), ("A184366", true, 3)] {
        let (rule, first, seeds) = catalog(id);
        let report =
            check_auxiliary_interlacing_theorem(&rule, first, &seeds, &Default::default()).unwrap();
        assert!(report.is_proved(), "{id} {report:?}");
        assert!(matches!(report.auxiliary_interlacing_certificate(),
            Some(AuxiliaryInterlacingCertificate::FiniteSymbol {scalar,..}) if *scalar==constant));
        let conclusion = report.conclusion.as_ref().unwrap();
        assert_eq!(conclusion.first_index, first + skipped);
        assert_eq!(
            conclusion.interlacing,
            (!constant).then_some(RowInterlacing::Weak)
        );
        report.verify().unwrap();
        assert!(tampered(&report, |j| j["certificate"]
            ["auxiliary_interlacing"]["coefficients"][0] =
            "0".into()));
        let mut bad = rule.clone();
        bad.terms[0].coeff.coeffs[0][0] += q(1);
        assert!(
            !check_auxiliary_interlacing_theorem(&bad, first, &seeds, &Default::default())
                .unwrap()
                .is_proved()
        );
    }
}

#[test]
fn repeated_root_rule_checks_future_integer_zeros() {
    let (rule, first, _) = catalog("A184366");
    // g(j) = j(j-1000) vanishes both in the prefix and much later.
    let seeds = (0..4)
        .map(|j| vec![q(j * (j - 1000) * if j % 2 == 0 { 1 } else { -1 })])
        .collect::<Vec<_>>();
    let report =
        check_auxiliary_interlacing_theorem(&rule, first, &seeds, &Default::default()).unwrap();
    assert!(!report.is_proved());
}
