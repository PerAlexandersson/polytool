//! Exact structural checks and source generation for reverse-Hermite replay.

use super::common::q;
use polytool::recurrence::*;
use polytool::{vec_poly, BigRational};

fn catalog(id: &str) -> RecurrenceJson {
    let entry = polytool::oeis::by_id(id).unwrap();
    let (rule, seeds) = entry.recurrence_parts().unwrap();
    RecurrenceJson::from_recurrence_rational(&rule, entry.recurrence_first_index, &seeds, None)
}

fn sample() -> ReverseHermiteReplayExport {
    export_reverse_hermite_replay(&catalog("A261139"), &catalog("A261318")).unwrap()
}

#[test]
fn catalog_export_matches_exact_wire_and_lean_fixtures() {
    let export = sample();
    export.verify().unwrap();
    let recorded: ReverseHermiteReplayExport =
        serde_json::from_str(include_str!("../fixtures/lean-replay/a261318.json")).unwrap();
    assert_eq!(export, recorded);
    assert_eq!(export.lean_replay, "not_attempted");
    assert_eq!(
        export
            .to_lean("RealRooted.Tactic.Examples.TransformReplayGenerated")
            .unwrap(),
        include_str!("../fixtures/lean-replay/a261318.lean")
    );
    let lean = export
        .to_lean("RealRooted.Tactic.Examples.TransformReplayGenerated")
        .unwrap();
    assert!(lean.contains("def source : ℕ → ℝ[X]"));
    assert!(lean.contains("def target : ℕ → ℝ[X]"));
    assert!(lean.contains("eq_reverseHermiteTransform_of_lag_two"));
    for name in [
        "lagOneMultiplication",
        "lagOneConstant",
        "lagTwoMultiplication",
        "lagTwoConstant",
    ] {
        assert!(lean.contains(&format!("\ndef {name} :")));
    }
    assert!(!lean.contains("private def"));
    assert!(!lean.contains("sorry"));
}

#[test]
fn seed_and_operator_tampering_is_rejected() {
    let original = sample();
    for mutation in 0..6 {
        let mut changed = original.clone();
        match mutation {
            0 => changed.target.initial_polynomials[2][1] = "2".into(),
            1 => changed.target.recurrence.terms[1].coeff.coeffs[0][1] = "3".into(),
            2 => changed.lag_coefficients[0].constant[0] = "-3".into(),
            3 => changed.lean_replay = "verified".into(),
            4 => changed.schema.push('!'),
            _ => changed.source.initial_polynomials[0][0] = "2".into(),
        }
        assert!(changed.verify().is_err(), "mutation {mutation}");
        assert!(changed.to_lean("Rejected").is_err(), "mutation {mutation}");
    }
    for namespace in ["bad..name", "X", "sorry", "N\naxiom forged : False"] {
        assert!(original.to_lean(namespace).is_err());
    }
}

#[test]
fn shape_check_rejects_a_rule_that_agrees_on_the_checked_prefix() {
    let source = catalog("A261139");
    let target = catalog("A261318");
    let mut changed = target.clone();
    let mut perturbation = vec![q(1)];
    for n in 3..=10 {
        perturbation = vec_poly::mul(&perturbation, &[q(-n), q(1)]);
    }
    let coefficients = &mut changed.recurrence.terms[1].coeff.coeffs;
    coefficients.resize(perturbation.len(), vec!["0".into(), "0".into()]);
    for (row, value) in coefficients.iter_mut().zip(perturbation) {
        let current = parse_rational_coeff(&row[1]).unwrap();
        row[1] = format_rational_coeff(&(current + value));
    }
    let generated = |record: &RecurrenceJson| {
        let (rule, first, seeds) = record.to_recurrence_parts().unwrap();
        rule.generate_rows_rational(&seeds, first, 12).unwrap()
    };
    let correct_rows = generated(&target);
    let changed_rows = generated(&changed);
    assert_eq!(correct_rows[..11], changed_rows[..11]);
    assert_ne!(correct_rows[11], changed_rows[11]);
    assert!(export_reverse_hermite_replay(&source, &changed).is_err());
}

#[test]
fn rational_index_polynomials_and_split_terms_are_supported() {
    let mut source = catalog("A261139");
    let mut target = catalog("A261318");
    for (record, derivative_scale) in [(&mut source, 1), (&mut target, 2)] {
        record.recurrence.terms[0].coeff.coeffs = vec![
            vec!["-2/3".into(), "1/2".into()],
            vec!["0".into(), "1/3".into()],
        ];
        record.recurrence.terms[1].coeff.coeffs = vec![
            vec![
                "0".into(),
                format_rational_coeff(&(q(derivative_scale) / q(2))),
            ],
            vec![
                "0".into(),
                format_rational_coeff(&(q(derivative_scale) / q(3))),
            ],
        ];
        let mut split = record.recurrence.terms[0].clone();
        for row in &mut record.recurrence.terms[0].coeff.coeffs {
            for value in row {
                *value = format_rational_coeff(&(parse_rational_coeff(value).unwrap() / q(2)));
            }
        }
        split.coeff = record.recurrence.terms[0].coeff.clone();
        record.recurrence.terms.push(split);
    }
    let export = export_reverse_hermite_replay(&source, &target).unwrap();
    assert_eq!(export.lag_coefficients[0].multiplication, ["1/2", "1/3"]);
    assert_eq!(export.lag_coefficients[0].constant, ["-2/3"]);
    export.verify().unwrap();
    let image_rows = |record: &RecurrenceJson| {
        let (rule, first, seeds) = record.to_recurrence_parts().unwrap();
        rule.generate_rows_rational(&seeds, first, 10).unwrap()
    };
    let basis = BasisMap::even_derivative(&EvenDerivativeCoefficients::RationalRatio {
        numerator: vec!["1".into()],
        denominator: vec!["2".into(), "2".into()],
    })
    .unwrap();
    let transformed: Vec<Vec<BigRational>> = image_rows(&source)
        .iter()
        .map(|row| basis.apply(row).unwrap())
        .collect();
    assert_eq!(transformed, image_rows(&target));
}

#[test]
fn unsupported_shapes_and_index_ranges_are_rejected() {
    let source = catalog("A261139");
    let target = catalog("A261318");
    for mutation in 0..8 {
        let mut changed = source.clone();
        match mutation {
            0 => changed.first_index = 1,
            1 => {
                changed.initial_polynomials.pop();
            }
            2 => changed.recurrence.terms[0].offset = 3,
            3 => changed.recurrence.terms[1].deriv_order = 2,
            4 => changed.recurrence.terms[0].sign = "alternating_n".into(),
            5 => {
                changed.recurrence.denominator = Some(BivarPolyJson {
                    coeffs: vec![vec!["2".into()]],
                })
            }
            6 => {
                changed.recurrence.inhomogeneous = Some(BivarPolyJson {
                    coeffs: vec![vec!["1".into()]],
                })
            }
            _ => changed.recurrence.terms[0].coeff.coeffs[0].push("1".into()),
        }
        assert!(
            export_reverse_hermite_replay(&changed, &target).is_err(),
            "mutation {mutation}"
        );
    }
}
