//! Exact Touchard factors, complete prefix images and conditional Lean transport.

use super::common::q;
use polytool::numeric::binomial_bigrational;
use polytool::recurrence::*;
use polytool::{vec_poly, BigRational};

fn record(coefficients: Vec<Vec<Vec<BigRational>>>) -> RecurrenceJson {
    RecurrenceJson::from_recurrence_rational(
        &Recurrence {
            terms: coefficients
                .into_iter()
                .enumerate()
                .map(|(j, coeffs)| RecurrenceTerm::new(1, j, BivarPoly { coeffs }))
                .collect(),
            denominator: None,
            inhomogeneous: None,
        },
        0,
        &[vec![q(1)]],
        None,
    )
}

fn target_from_factor(factor: &[Vec<BigRational>]) -> RecurrenceJson {
    let degree = factor.iter().map(Vec::len).max().unwrap_or(1) - 1;
    record(
        (0..=degree)
            .map(|j| {
                factor
                    .iter()
                    .map(|row| {
                        row.iter()
                            .enumerate()
                            .map(|(k, value)| value * binomial_bigrational(k, j))
                            .collect()
                    })
                    .collect()
            })
            .collect(),
    )
}

fn cubic_pair() -> (RecurrenceJson, RecurrenceJson) {
    (
        record(vec![vec![vec![
            q(9) / q(8),
            q(9) / q(4),
            q(1) / q(2),
            q(1),
        ]]]),
        record(vec![
            vec![vec![q(9) / q(8), q(15) / q(4), q(7) / q(2), q(1)]],
            vec![vec![q(0), q(15) / q(4), q(7), q(3)]],
            vec![vec![q(0), q(0), q(7) / q(2), q(3)]],
            vec![vec![q(0), q(0), q(0), q(1)]],
        ]),
    )
}

#[test]
fn complex_source_cubic_matches_exact_wire_and_lean_fixtures() {
    let (source, target) = cubic_pair();
    let export = export_touchard_replay(&source, &target).unwrap();
    export.verify().unwrap();
    let recorded: TouchardReplayExport =
        serde_json::from_str(include_str!("../fixtures/lean-replay/touchard_cubic.json")).unwrap();
    assert_eq!(export, recorded);
    assert_eq!(export.schema, TOUCHARD_REPLAY_SCHEMA);
    assert_eq!(export.basis, "touchard");
    assert_eq!(export.target.parameter, "1");
    assert_eq!(export.source_factor.coeffs[0], ["9/8", "9/4", "1/2", "1"]);
    assert_eq!(
        export.target.poisson_factor.coeffs[0],
        ["9/8", "15/4", "7/2", "1"]
    );
    assert_eq!(
        export.unresolved_obligations,
        export.target.unresolved_obligations
    );
    assert_eq!(export.lean_replay, "not_attempted");
    let lean = export
        .to_lean("RealRooted.Tactic.Examples.TouchardReplayGenerated")
        .unwrap();
    assert_eq!(
        lean,
        include_str!("../fixtures/lean-replay/touchard_cubic.lean")
    );
    for expected in [
        "def source : ℕ → ℝ[X]",
        "def rows : ℕ → ℝ[X]",
        "theorem factor_eq_touchard",
        "theorem seed_identity",
        "theorem target_eq_touchard",
        "eq_basisTransform_touchard_of_factor_recurrence",
    ] {
        assert!(lean.contains(expected), "{expected}");
    }
    assert!(!lean.contains("sorry"));
    assert!(!lean.contains("axiom"));
    assert!(!lean.contains("UNPINNED"));
    assert!(lean.lines().all(|line| line.chars().count() <= 100));
}

#[test]
fn symbolic_index_and_every_exceptional_seed_are_preserved() {
    // S(X^2 + (n-1)X + 2) = X^2 + nX + 2.
    let mut source = record(vec![vec![vec![q(2), q(-1), q(1)], vec![q(0), q(1)]]]);
    let mut target = target_from_factor(&[vec![q(2), q(0), q(1)], vec![q(0), q(1)]]);
    source.initial_polynomials = vec![
        vec!["1".into()],
        vec!["0".into(), "-1".into(), "1".into()],
        vec!["0".into(), "2".into(), "-3".into(), "1".into()],
    ];
    target.initial_polynomials = vec![
        vec!["1".into()],
        vec!["0".into(), "0".into(), "1".into()],
        vec!["0".into(), "0".into(), "0".into(), "1".into()],
    ];
    let expected = export_touchard_replay(&source, &target).unwrap();
    assert_eq!(
        expected.source.initial_polynomials,
        source.initial_polynomials
    );
    assert_eq!(
        expected.target.recurrence.initial_polynomials,
        target.initial_polynomials
    );
    assert_eq!(expected.source_factor.coeffs[1][1], "1");
    let mut split = source.clone();
    for row in &mut split.recurrence.terms[0].coeff.coeffs {
        for value in row {
            *value = format_rational_coeff(&(parse_rational_coeff(value).unwrap() / q(2)));
        }
    }
    split
        .recurrence
        .terms
        .push(split.recurrence.terms[0].clone());
    assert_eq!(export_touchard_replay(&split, &target).unwrap(), expected);
    let lean = expected.to_lean("IndexDependent").unwrap();
    assert!(lean.contains("sourceFactor (m + 3)"));
    assert!(lean.contains("i < 3"));
    assert!(lean.contains("(n : ℝ)"));
    for i in 0..3 {
        let mut bad = target.clone();
        bad.initial_polynomials[i][0] = "7".into();
        assert!(export_touchard_replay(&source, &bad).is_err());
    }
}

#[test]
fn zero_constant_and_linear_factors_use_the_same_contract() {
    for factor in [vec![q(0)], vec![q(2) / q(3)], vec![q(-1), q(1)]] {
        let source = record(vec![vec![factor.clone()]]);
        let target = target_from_factor(&[factor]);
        let export = export_touchard_replay(&source, &target).unwrap();
        export.verify().unwrap();
        let lean = export.to_lean("Degenerate").unwrap();
        assert!(lean.contains("theorem target_eq_touchard"));
        assert!(lean.contains("hfactor"));
        // Even a non-PF affine factor is an algebraically valid identity.
        assert_eq!(export.lean_replay, "not_attempted");
    }
}

#[test]
fn wrong_factor_and_factorial_normalization_are_rejected() {
    let (source, target) = cubic_pair();
    let mut changed_source = source.clone();
    changed_source.recurrence.terms[0].coeff.coeffs[0][1] = "5/2".into();
    assert!(export_touchard_replay(&changed_source, &target).is_err());
    let mut changed_target = target.clone();
    changed_target.recurrence.terms[2].coeff.coeffs[0][3] = "6".into();
    assert!(export_touchard_replay(&source, &changed_target).is_err());
    // Comparing only A_0 would miss this absent highest derivative.
    let mut missing = target;
    missing.recurrence.terms.pop();
    assert!(export_touchard_replay(&source, &missing).is_err());
}

#[test]
fn a_prefix_invisible_source_perturbation_is_rejected_symbolically() {
    let (source, target) = cubic_pair();
    let mut changed = source.clone();
    let mut perturbation = vec![q(1)];
    for n in 1..=10 {
        perturbation = vec_poly::mul(&perturbation, &[q(-n), q(1)]);
    }
    let coefficient = &mut changed.recurrence.terms[0].coeff.coeffs;
    coefficient.resize(perturbation.len(), vec!["0".into(); 4]);
    for (row, value) in coefficient.iter_mut().zip(perturbation) {
        row[1] = format_rational_coeff(&(parse_rational_coeff(&row[1]).unwrap() + value));
    }
    let generated = |record: &RecurrenceJson| {
        let (rule, first, seeds) = record.to_recurrence_parts().unwrap();
        rule.generate_rows_rational(&seeds, first, 12).unwrap()
    };
    let correct = generated(&source);
    let incorrect = generated(&changed);
    assert_eq!(correct[..11], incorrect[..11]);
    assert_ne!(correct[11], incorrect[11]);
    assert!(export_touchard_replay(&changed, &target).is_err());
}

#[test]
fn all_derived_metadata_and_nested_claims_are_reconstructed() {
    let (source, target) = cubic_pair();
    let original = export_touchard_replay(&source, &target).unwrap();
    for mutation in 0..10 {
        let mut changed = original.clone();
        match mutation {
            0 => changed.schema.push('!'),
            1 => changed.basis = "falling_factorial".into(),
            2 => changed.source_factor.coeffs[0][1] = "7".into(),
            3 => changed.target.parameter = "0".into(),
            4 => changed.target.coefficient_identities[2].factorial = "1".into(),
            5 => changed.lean_module = "Unknown".into(),
            6 => changed.lean_identity_theorem.push('!'),
            7 => changed.lean_source_revision = "0000000000000000000000000000000000000000".into(),
            8 => changed.unresolved_obligations.clear(),
            _ => changed.lean_replay = "verified".into(),
        }
        assert!(changed.verify().is_err(), "mutation {mutation}");
        assert!(changed.to_lean("Rejected").is_err(), "mutation {mutation}");
    }
    for namespace in ["bad..name", "X", "sorry", "N\naxiom forged : False"] {
        assert!(original.to_lean(namespace).is_err());
    }
}

#[test]
fn unsupported_source_shapes_and_origins_are_rejected() {
    let (source, target) = cubic_pair();
    for mutation in 0..8 {
        let mut changed = source.clone();
        match mutation {
            0 => changed.first_index = 1,
            1 => changed.initial_polynomials.push(vec!["1".into()]),
            2 => changed.recurrence.terms[0].offset = 2,
            3 => changed.recurrence.terms[0].deriv_order = 1,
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
            _ => changed.initial_polynomials.clear(),
        }
        assert!(
            export_touchard_replay(&changed, &target).is_err(),
            "mutation {mutation}"
        );
    }
    let mut shifted_target = target;
    shifted_target.first_index = 1;
    assert!(export_touchard_replay(&source, &shifted_target).is_err());
}

#[test]
fn basis_workspace_is_bounded_before_generation() {
    let mut source = record(vec![vec![vec![q(0)]]]);
    let mut target = source.clone();
    let mut seed = vec!["0".into(); 200];
    seed[199] = "1".into();
    source.initial_polynomials = vec![seed.clone()];
    target.initial_polynomials = vec![seed];
    assert!(matches!(
        export_touchard_replay(&source, &target),
        Err(RecurrenceError::LimitExceeded(_))
    ));
}

#[test]
fn raw_json_dimensions_are_bounded_before_normalization() {
    let source = record(vec![vec![vec![q(0)]]]);
    let target = source.clone();
    let mut ragged = BivarPolyJson {
        coeffs: vec![Vec::new(); 201],
    };
    ragged.coeffs[0] = vec!["0".into(); 201];
    // Only 201 input strings would create 40,401 exact rational cells before
    // the all-zero polynomial is trimmed away. Check every parsed location.
    for side in 0..2 {
        for field in 0..4 {
            let mut changed_source = source.clone();
            let mut changed_target = target.clone();
            let changed = if side == 0 {
                &mut changed_source
            } else {
                &mut changed_target
            };
            match field {
                0 => changed.recurrence.terms[0].coeff = ragged.clone(),
                1 => changed.recurrence.denominator = Some(ragged.clone()),
                2 => changed.recurrence.inhomogeneous = Some(ragged.clone()),
                _ => {
                    changed.initial_polynomials[0] =
                        vec!["0".into(); MAX_TOUCHARD_REPLAY_COEFFICIENT_CELLS + 1];
                }
            }
            assert!(matches!(
                export_touchard_replay(&changed_source, &changed_target),
                Err(RecurrenceError::LimitExceeded(_))
            ));
        }
    }
    // Each record fits separately, but their joint normalization does not.
    let mut combined = source.clone();
    combined.recurrence.terms[0].coeff.coeffs = vec![Vec::new(); 101];
    combined.recurrence.terms[0].coeff.coeffs[0] = vec!["0".into(); 100];
    assert!(matches!(
        export_touchard_replay(&combined, &combined),
        Err(RecurrenceError::LimitExceeded(_))
    ));
    // Both dimension checks happen before the first rational is parsed.
    let mut malformed_source = source;
    malformed_source.recurrence.terms[0].coeff.coeffs[0][0] = "not a rational".into();
    let mut oversized_target = target;
    oversized_target.recurrence.terms[0].coeff = ragged;
    assert!(matches!(
        export_touchard_replay(&malformed_source, &oversized_target),
        Err(RecurrenceError::LimitExceeded(_))
    ));
}
