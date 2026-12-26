//! Three transforms of Narayana polynomials.
use crate::common::{catalog, q, tampered};
use polytool::recurrence::*;

#[test]
fn three_narayana_transforms_and_replay() {
    for (id, name, n) in [
        ("A101919", "P", 0),
        ("A101920", "Q", 1),
        ("A257142", "G", 3),
    ] {
        let (rule, first, seeds) = catalog(id);
        let report =
            check_auxiliary_interlacing_theorem(&rule, first, &seeds, &Default::default()).unwrap();
        assert!(report.is_proved(), "{id} {report:?}");
        assert!(matches!(report.auxiliary_interlacing_certificate(),
            Some(AuxiliaryInterlacingCertificate::SchroederNarayana {family,first_order,..}) if family==name && *first_order==n
        ));
        assert!(report.conclusion.as_ref().unwrap().simple_roots);
        assert_eq!(
            report.conclusion.as_ref().unwrap().interlacing,
            (name == "G").then_some(RowInterlacing::Strict)
        );
        report.verify().unwrap();
        assert!(tampered(&report, |j| j["certificate"]
            ["auxiliary_interlacing"]["alpha"] =
            "8".into()));
        let mut bad = seeds.clone();
        bad[1][0] += q(1);
        assert!(
            !check_auxiliary_interlacing_theorem(&rule, first, &bad, &Default::default())
                .unwrap()
                .is_proved()
        );
    }
}

#[test]
fn initial_schroeder_rows_have_distinct_negative_zeros() {
    use polytool::root_count::count_real_roots_prs_bigint_coeffs;
    for (id, start) in [("A101919", 0), ("A101920", 1)] {
        let (rule, first, seeds) = catalog(id);
        let rows = rule
            .generate_rows_rational(&seeds, first, 37 - start)
            .unwrap();
        for (i, p) in rows.iter().enumerate() {
            assert_eq!(p.len(), i + 1);
            assert!(p.iter().all(|c| c > &q(0)));
            let z = polytool::vec_poly::clear_denominators(p);
            assert_eq!(count_real_roots_prs_bigint_coeffs(&z), i, "{id} {i}");
        }
    }
}

#[test]
fn recover_a_nonintegral_level_from_a_differenced_rule() {
    let (mut rule, first, seeds) = catalog("A101920");
    let mut rows = rule.generate_rows_rational(&seeds, first, 5).unwrap();
    // Applied to a constant row, the original operator has residual -4.
    // Difference two successive equations so any constant shift is allowed.
    let prev = rule.shift_index(-1);
    rule.terms
        .push(RecurrenceTerm::new(1, 0, prev.denominator.unwrap()));
    for mut term in prev.terms {
        term.offset += 1;
        let mut coeff = term.coeff.normalized_coefficients();
        for x in coeff.iter_mut().flatten() {
            *x *= q(-1);
        }
        term.coeff = BivarPoly::from_coefficients_normalized(coeff);
        rule.terms.push(term);
    }
    for p in &mut rows {
        p[0] -= q(1) / q(2);
    }
    let report =
        check_auxiliary_interlacing_theorem(&rule, first, &rows, &Default::default()).unwrap();
    assert!(
        matches!(report.auxiliary_interlacing_certificate(),
            Some(AuxiliaryInterlacingCertificate::SchroederNarayana{family, alpha, ..}) if family=="Q" && alpha=="1/2"
        ),
        "{report:?}"
    );
    report.verify().unwrap();
    // This changes only the operator, leaving every supplied row intact.
    rule.terms.push(RecurrenceTerm::new(
        4,
        0,
        BivarPoly::from_integer_rows(&[&[1]]),
    ));
    assert!(
        !check_auxiliary_interlacing_theorem(&rule, first, &rows, &Default::default())
            .unwrap()
            .is_proved()
    );
}
