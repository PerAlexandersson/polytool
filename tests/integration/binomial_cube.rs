//! Tests for the two weights on binomial cubes.
use crate::common::{catalog, q, tampered};
use polytool::recurrence::*;

#[test]
fn two_weighted_binomial_cubes() {
    for (id, end) in [("A173882", true), ("A174148", false)] {
        let (rule, first, seeds) = catalog(id);
        let report =
            check_auxiliary_interlacing_theorem(&rule, first, &seeds, &Default::default()).unwrap();
        assert!(report.is_proved(), "{id} {report:?}");
        assert!(matches!(report.auxiliary_interlacing_certificate(),
            Some(AuxiliaryInterlacingCertificate::BinomialCube {endpoints,beta,..}) if *endpoints==end && beta=="1"
        ));
        assert_eq!(
            report.conclusion.as_ref().unwrap().interlacing,
            end.then_some(RowInterlacing::Weak)
        );
        report.verify().unwrap();
        assert!(tampered(&report, |j| j["certificate"]
            ["auxiliary_interlacing"]["endpoints"] =
            (!end).into()));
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
fn endpoint_weight_boundary_with_shifted_seeds() {
    let (rule, first, seeds) = catalog("A173882");
    let rows = rule.generate_rows_rational(&seeds, first, 7).unwrap();
    // At positive orders the endpoint series and the interior separately
    // satisfy the scalar rule. Drop order zero to vary their relative scale.
    for (weight, accepted) in [(q(2) / q(3), true), (q(1) / q(2), false)] {
        let mut shifted = rows[1..7].to_vec();
        for row in &mut shifted {
            let degree = row.len() - 1;
            for x in &mut row[1..degree] {
                *x *= &weight;
            }
        }
        let report =
            check_auxiliary_interlacing_theorem(&rule, first + 1, &shifted, &Default::default())
                .unwrap();
        assert_eq!(report.is_proved(), accepted, "{report:?}");
        if accepted {
            assert!(matches!(report.auxiliary_interlacing_certificate(),
                Some(AuxiliaryInterlacingCertificate::BinomialCube {endpoints:true, beta, first_degree:1, ..}) if beta=="2/3"));
            report.verify().unwrap();
        }
    }
}

#[test]
fn padded_adaptive_fits_have_the_same_proof() {
    // The rectangular coefficient arrays returned by the adaptive finder
    // have a common width, even when the first lag has much lower degree.
    for (id, width) in [("A173882", 4), ("A174148", 4), ("A177970", 7)] {
        let (mut rule, first, seeds) = catalog(id);
        for term in &mut rule.terms {
            for row in &mut term.coeff.coeffs {
                assert!(row.len() <= width);
                row.resize(width, q(0));
            }
        }
        let report =
            check_auxiliary_interlacing_theorem(&rule, first, &seeds, &Default::default()).unwrap();
        assert!(report.is_proved(), "{id} {report:?}");
        report.verify().unwrap();
        rule.terms
            .iter_mut()
            .find(|t| t.offset == 1 && t.deriv_order == 0)
            .unwrap()
            .coeff
            .coeffs[0]
            .push(q(1));
        assert!(
            !check_auxiliary_interlacing_theorem(&rule, first, &seeds, &Default::default())
                .unwrap()
                .is_proved()
        );
    }
}
