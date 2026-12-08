//! Symbolic Poisson coefficient recognition, zero tails, and conditional Lean exports.

use super::common::q;
use polytool::numeric::binomial_bigrational;
use polytool::recurrence::*;
use polytool::{vec_poly, BigRational};

fn record(coefficients: Vec<Vec<Vec<BigRational>>>) -> RecurrenceJson {
    let rule = Recurrence {
        terms: coefficients
            .into_iter()
            .enumerate()
            .map(|(j, coeffs)| RecurrenceTerm::new(1, j, BivarPoly { coeffs }))
            .collect(),
        denominator: None,
        inhomogeneous: None,
    };
    RecurrenceJson::from_recurrence_rational(&rule, 0, &[vec![q(1)]], None)
}

fn cubic() -> RecurrenceJson {
    record(vec![
        vec![vec![q(9) / q(8), q(15) / q(4), q(7) / q(2), q(1)]],
        vec![vec![q(0), q(15) / q(4), q(7), q(3)]],
        vec![vec![q(0), q(0), q(7) / q(2), q(3)]],
        vec![vec![q(0), q(0), q(0), q(1)]],
    ])
}

// Independent monomial formula: A_j[n^i X^k] = c^j binomial(k,j) F[n^i X^k].
fn from_factor(factor: Vec<Vec<BigRational>>, parameter: &BigRational) -> RecurrenceJson {
    let degree = factor.iter().map(Vec::len).max().unwrap_or(1) - 1;
    let mut parameter_power = q(1);
    let mut coefficients = Vec::new();
    for j in 0..=degree {
        coefficients.push(
            factor
                .iter()
                .map(|row| {
                    row.iter()
                        .enumerate()
                        .map(|(k, value)| value * &parameter_power * binomial_bigrational(k, j))
                        .collect()
                })
                .collect(),
        );
        parameter_power *= parameter;
    }
    record(coefficients)
}

#[test]
fn expanded_cubic_matches_exact_wire_and_lean_fixtures() {
    let export = export_poisson_replay(&cubic(), &q(1)).unwrap();
    export.verify().unwrap();
    let recorded: PoissonReplayExport =
        serde_json::from_str(include_str!("../fixtures/lean-replay/poisson_cubic.json")).unwrap();
    assert_eq!(export, recorded);
    assert_eq!(export.schema, POISSON_REPLAY_SCHEMA);
    assert_eq!(export.replay_order, 3);
    assert_eq!(export.lean_replay, "not_attempted");
    assert_eq!(export.lean_module, "RealRooted.Transforms.PoissonTransport");
    assert_eq!(
        export.lean_identity_theorem,
        "RealRooted.Poisson.sum_mul_iterate_derivative_eq_starC"
    );
    assert_eq!(
        export.lean_certificate_type,
        "RealRooted.Poisson.RecurrenceCertificate"
    );
    assert_eq!(
        export.lean_source_revision,
        "12c92de88e88aa2b8aa497dc8fc456d92f145d4c"
    );
    assert_eq!(
        export
            .coefficient_identities
            .iter()
            .map(|identity| identity.factorial.as_str())
            .collect::<Vec<_>>(),
        ["1", "1", "2", "6"]
    );
    for identity in &export.coefficient_identities {
        assert_eq!(identity.left_hand_side, identity.right_hand_side);
    }
    let lean = export
        .to_lean("RealRooted.Tactic.Examples.PoissonReplayGenerated")
        .unwrap();
    assert_eq!(
        lean,
        include_str!("../fixtures/lean-replay/poisson_cubic.lean")
    );
    for expected in [
        "def rows : ℕ → ℝ[X]",
        "Poisson.sum_mul_iterate_derivative_eq_starC",
        "Poisson.RecurrenceCertificate rows",
        "hfactor : ∀ n : ℕ, IsPFPolynomial (poissonFactor (n + 1))",
        "hseeds : ∀ i : ℕ, i < 1 → IsPFPolynomial (rows i)",
    ] {
        assert!(lean.contains(expected), "{expected}");
    }
    assert!(!lean.contains("sorry"));
    assert!(!lean.contains("axiom"));
    assert!(!lean.contains("private def"));
    assert!(lean.lines().all(|line| line.chars().count() <= 100));
}

#[test]
fn full_index_polynomials_and_split_terms_are_compared_symbolically() {
    let parameter = q(3) / q(2);
    let mut original = from_factor(
        vec![
            vec![q(9) / q(8), q(15) / q(4), q(7) / q(2), q(1)],
            vec![q(1) / q(2), -q(1) / q(3), q(0), q(2) / q(7)],
            vec![q(0), q(5) / q(11)],
        ],
        &parameter,
    );
    original.initial_polynomials = vec![vec!["1".into()], vec!["2/3".into()], vec!["0".into()]];
    let expected = export_poisson_replay(&original, &parameter).unwrap();
    let mut split = original.clone();
    let mut repeated = split.recurrence.terms.clone();
    for term in &mut repeated {
        for row in &mut term.coeff.coeffs {
            for value in row {
                *value = format_rational_coeff(&(parse_rational_coeff(value).unwrap() / q(2)));
            }
        }
    }
    split.recurrence.terms = repeated.clone();
    split.recurrence.terms.extend(repeated);
    let mut cancellation = split.recurrence.terms[0].clone();
    cancellation.coeff.coeffs = vec![vec!["0".into(); 9]; 4];
    cancellation.coeff.coeffs[3][8] = "7/13".into();
    split.recurrence.terms.push(cancellation.clone());
    cancellation.coeff.coeffs[3][8] = "-7/13".into();
    split.recurrence.terms.push(cancellation);
    let export = export_poisson_replay(&split, &parameter).unwrap();
    assert_eq!(export, expected);
    export.verify().unwrap();
    assert_eq!(
        export.recurrence.initial_polynomials,
        original.initial_polynomials
    );
    assert_eq!(export.poisson_factor.coeffs[2][1], "5/11");
    assert_eq!(export.replay_order, 3);
    let lean = export.to_lean("NonconstantIndex").unwrap();
    assert!(lean.contains("(n : ℝ) ^ 2"));
    assert!(lean.contains("factor := fun n => poissonFactor (n + 3)"));
    assert!(lean.contains("start := 2"));
    assert!(lean.contains("i < 3 → IsPFPolynomial (rows i)"));
    let generated = |record: &RecurrenceJson| {
        let (rule, first, seeds) = record.to_recurrence_parts().unwrap();
        rule.generate_rows_rational(&seeds, first, 7).unwrap()
    };
    assert_eq!(generated(&original), generated(&export.recurrence));
}

#[test]
fn coefficient_perturbation_invisible_on_sample_indices_is_rejected() {
    let original = cubic();
    let mut changed = original.clone();
    let mut perturbation = vec![q(1)];
    for n in 1..=4 {
        perturbation = vec_poly::mul(&perturbation, &[q(-n), q(1)]);
    }
    let coefficient = &mut changed.recurrence.terms[1].coeff.coeffs;
    coefficient.resize(perturbation.len(), vec!["0".into(); 4]);
    for (row, value) in coefficient.iter_mut().zip(perturbation) {
        row[1] = format_rational_coeff(&(parse_rational_coeff(&row[1]).unwrap() + value));
    }
    let generated = |record: &RecurrenceJson| {
        let (rule, first, seeds) = record.to_recurrence_parts().unwrap();
        rule.generate_rows_rational(&seeds, first, 6).unwrap()
    };
    let correct = generated(&original);
    let perturbed = generated(&changed);
    assert_eq!(correct[..5], perturbed[..5]);
    assert_ne!(correct[5], perturbed[5]);
    assert!(export_poisson_replay(&changed, &q(1)).is_err());
}

#[test]
fn factorials_and_all_missing_higher_derivatives_are_required() {
    for j in [2, 3] {
        let mut changed = cubic();
        let multiplier = if j == 2 { q(2) } else { q(6) };
        for value in &mut changed.recurrence.terms[j].coeff.coeffs[0] {
            *value = format_rational_coeff(&(parse_rational_coeff(value).unwrap() * &multiplier));
        }
        let error = export_poisson_replay(&changed, &q(1)).unwrap_err();
        assert!(error.to_string().contains(&format!("derivative order {j}")));
    }
    for retained_orders in [1, 2, 3] {
        let mut truncated = cubic();
        truncated.recurrence.terms.truncate(retained_orders);
        assert!(export_poisson_replay(&truncated, &q(1)).is_err());
    }
    let mut quadratic = from_factor(vec![vec![q(1), q(2), q(1)]], &q(1));
    quadratic.recurrence.terms.pop();
    assert!(export_poisson_replay(&quadratic, &q(1)).is_err());

    let mut excess = cubic();
    let mut tail = excess.recurrence.terms[3].clone();
    tail.deriv_order = 7;
    excess.recurrence.terms.push(tail);
    assert!(export_poisson_replay(&excess, &q(1)).is_err());
    excess.recurrence.terms.last_mut().unwrap().coeff.coeffs = vec![vec!["0".into()]];
    let export = export_poisson_replay(&excess, &q(1)).unwrap();
    assert_eq!(export.replay_order, 7);
    assert_eq!(export.derivative_coefficients.len(), 8);
    assert_eq!(export.coefficient_identities[7].factorial, "5040");
    for identity in &export.coefficient_identities[4..] {
        assert_eq!(identity.left_hand_side.coeffs, [vec!["0"]]);
        assert_eq!(identity.right_hand_side.coeffs, [vec!["0"]]);
    }
    export.verify().unwrap();
}

#[test]
fn arbitrary_finite_nonzero_derivative_orders_are_supported() {
    let parameter = q(3) / q(2);
    let factor = vec![(0..=9).map(|k| binomial_bigrational(9, k)).collect()];
    let export = export_poisson_replay(&from_factor(factor, &parameter), &parameter).unwrap();
    assert_eq!(export.replay_order, 9);
    assert_eq!(export.coefficient_identities[9].factorial, "362880");
    assert_eq!(export.derivative_coefficients[9].coeffs[0][9], "19683/512");
    export.verify().unwrap();

    // Even a positive-parameter nonconstant factor can normalize without ring.
    let monomial = from_factor(vec![vec![q(0), q(1)]], &q(1));
    let lean = export_poisson_replay(&monomial, &q(1))
        .unwrap()
        .to_lean("MonomialFactor")
        .unwrap();
    assert!(lean.contains("    run_tac do\n"));
    assert!(lean.contains("unless (← Lean.Elab.Tactic.getGoals).isEmpty do"));
    assert!(!lean.contains("] <;> ring"));
}

#[test]
fn aggregate_output_budget_precedes_factorial_witness_construction() {
    // Two tiny input terms would otherwise request thousands of factorials
    // and explicit zero witnesses. The representation budget rejects first.
    let mut zero_tail = record(vec![vec![vec![q(1)]], vec![vec![q(0)]]]);
    zero_tail.recurrence.terms[1].deriv_order = MAX_POISSON_REPLAY_COEFFICIENT_CELLS / 4;
    let error = export_poisson_replay(&zero_tail, &q(1)).unwrap_err();
    assert!(matches!(error, RecurrenceError::LimitExceeded(_)));
    assert!(error.to_string().contains("aggregate coefficient output"));

    // F = X^80 is mathematically supported, but its dense coefficient copies
    // and witnesses exceed the output budget despite the small derivative count.
    let mut factor = vec![q(0); 81];
    factor[80] = q(1);
    let dense = from_factor(vec![factor], &q(1));
    assert!(matches!(
        export_poisson_replay(&dense, &q(1)),
        Err(RecurrenceError::LimitExceeded(_))
    ));
}

#[test]
fn zero_parameter_zero_factor_and_constants_have_explicit_tails() {
    let mut multiplication = cubic();
    multiplication.recurrence.terms.truncate(1);
    let export = export_poisson_replay(&multiplication, &q(0)).unwrap();
    assert_eq!(export.replay_order, 3);
    assert_eq!(export.derivative_coefficients.len(), 4);
    for coefficient in &export.derivative_coefficients[1..] {
        assert_eq!(coefficient.coeffs, [vec!["0"]]);
    }
    export.verify().unwrap();
    let lean = export.to_lean("ZeroParameter").unwrap();
    assert!(lean.contains("unless (← Lean.Elab.Tactic.getGoals).isEmpty do"));
    assert!(!lean.contains("] <;> ring"));
    assert!(export_poisson_replay(&cubic(), &q(0)).is_err());

    let mut tail = multiplication.recurrence.terms[0].clone();
    tail.deriv_order = 7;
    tail.coeff.coeffs = vec![vec!["0".into()]];
    multiplication.recurrence.terms.push(tail);
    let export = export_poisson_replay(&multiplication, &q(0)).unwrap();
    assert_eq!(export.replay_order, 7);
    let lean = export.to_lean("ZeroParameterTail").unwrap();
    assert!(lean.contains("unless (← Lean.Elab.Tactic.getGoals).isEmpty do"));

    for parameter in [q(0), q(1), q(7) / q(3)] {
        for factor in [
            vec![vec![q(0)]],
            vec![vec![q(2) / q(5)]],
            vec![vec![q(0)], vec![q(1)]],
        ] {
            let mut input = record(vec![factor]);
            let export = export_poisson_replay(&input, &parameter).unwrap();
            assert_eq!(export.replay_order, 0);
            export.verify().unwrap();
            let lean = export.to_lean("ConstantFactor").unwrap();
            assert!(lean.contains("  interval_cases j\n  norm_num [coefficients, poissonFactor]"));
            assert!(!lean.contains("<;>"));
            assert!(!lean.contains("ring"));

            let mut tail = input.recurrence.terms[0].clone();
            tail.deriv_order = 7;
            tail.coeff.coeffs = vec![vec!["0".into()]];
            input.recurrence.terms.push(tail);
            let export = export_poisson_replay(&input, &parameter).unwrap();
            assert_eq!(export.replay_order, 7);
            let lean = export.to_lean("ConstantFactorTail").unwrap();
            assert!(lean.contains("unless (← Lean.Elab.Tactic.getGoals).isEmpty do"));
            assert!(!lean.contains("] <;> ring"));
        }
    }
    let zero = record(Vec::new());
    let export = export_poisson_replay(&zero, &q(1)).unwrap();
    assert_eq!(export.poisson_factor.coeffs, [vec!["0"]]);
    assert_eq!(export.recurrence.recurrence.terms.len(), 1);
    export.verify().unwrap();
}

#[test]
fn malformed_inputs_unsupported_shapes_and_negative_parameters_are_rejected() {
    for mutation in 0..11 {
        let mut changed = cubic();
        match mutation {
            0 => changed.first_index = 1,
            1 => changed.first_index = usize::MAX,
            2 => changed.initial_polynomials.clear(),
            3 => changed.initial_polynomials = vec![vec!["1".into()]; 65],
            4 => changed.initial_polynomials[0][0] = "1/0".into(),
            5 => changed.recurrence.terms[0].offset = 0,
            6 => changed.recurrence.terms[1].offset = 2,
            7 => changed.recurrence.terms[0].sign = "alternating_n".into(),
            8 => {
                changed.recurrence.denominator = Some(BivarPolyJson {
                    coeffs: vec![vec!["2".into()]],
                })
            }
            9 => {
                changed.recurrence.inhomogeneous = Some(BivarPolyJson {
                    coeffs: vec![vec!["1".into()]],
                })
            }
            _ => changed.schema = "polytool.recurrence.v2".into(),
        }
        assert!(
            export_poisson_replay(&changed, &q(1)).is_err(),
            "mutation {mutation}"
        );
    }
    let error = export_poisson_replay(&cubic(), &(-q(1))).unwrap_err();
    assert!(error.to_string().contains("nonnegative rational parameter"));
    let mut huge_order = cubic();
    huge_order.recurrence.terms[0].deriv_order = usize::MAX;
    assert!(matches!(
        export_poisson_replay(&huge_order, &q(1)),
        Err(RecurrenceError::LimitExceeded(_))
    ));
}

#[test]
fn wire_tampering_and_unsafe_names_are_rejected() {
    let export = export_poisson_replay(&cubic(), &q(1)).unwrap();
    for mutation in 0..16 {
        let mut changed = export.clone();
        match mutation {
            0 => changed.schema = "polytool.poisson-replay.v2".into(),
            1 => changed.lean_replay = "verified".into(),
            2 => changed.parameter = "-1".into(),
            3 => changed.poisson_factor.coeffs[0][0] = "1".into(),
            4 => changed.derivative_coefficients[1].coeffs[0][1] = "0".into(),
            5 => changed.coefficient_identities[2].factorial = "1".into(),
            6 => changed.coefficient_identities[2].left_hand_side.coeffs[0][2] = "1".into(),
            7 => changed.coefficient_identities[2].right_hand_side.coeffs[0][2] = "1".into(),
            8 => changed.replay_order = 2,
            9 => {
                changed.coefficient_identities.pop();
            }
            10 => changed.unresolved_obligations.clear(),
            11 => {
                changed.recurrence.recurrence.terms.pop();
            }
            12 => changed.lean_module = "RealRooted.Unverified".into(),
            13 => changed.lean_identity_theorem = "RealRooted.Poisson.unverified".into(),
            14 => changed.lean_certificate_type = "RealRooted.UnverifiedCertificate".into(),
            _ => changed.lean_source_revision = "0000000000000000000000000000000000000000".into(),
        }
        let decoded: PoissonReplayExport =
            serde_json::from_str(&serde_json::to_string(&changed).unwrap()).unwrap();
        assert!(decoded.verify().is_err(), "mutation {mutation}");
        assert!(decoded.to_lean("Rejected").is_err(), "mutation {mutation}");
    }
    let mut unknown = serde_json::to_value(&export).unwrap();
    unknown["claimed_proved"] = true.into();
    assert!(serde_json::from_value::<PoissonReplayExport>(unknown).is_err());
    let mut unknown_witness = serde_json::to_value(&export).unwrap();
    unknown_witness["coefficient_identities"][0]["claimed_proved"] = true.into();
    assert!(serde_json::from_value::<PoissonReplayExport>(unknown_witness).is_err());
    for namespace in ["", "bad..name", "X", "sorry", "N\naxiom forged : False"] {
        assert!(export.to_lean(namespace).is_err(), "{namespace}");
    }
}

#[test]
fn all_seeds_and_factor_pf_are_separate_obligations() {
    let mut input = cubic();
    input.initial_polynomials = vec![vec!["-1".into()], vec!["1".into(), "-2".into(), "1".into()]];
    let export = export_poisson_replay(&input, &q(1)).unwrap();
    assert_eq!(
        export.recurrence.initial_polynomials,
        input.initial_polynomials
    );
    assert_eq!(export.unresolved_obligations.len(), 3);
    assert!(export.unresolved_obligations[0].starts_with("factor_pf:"));
    assert!(export.unresolved_obligations[1].starts_with("seed_pf:"));
    assert!(export.unresolved_obligations[2].starts_with("external_family_identification:"));
    assert_eq!(export.lean_replay, "not_attempted");
    export.verify().unwrap();
    let lean = export.to_lean("ExceptionalPrefix").unwrap();
    assert!(lean.contains("factor := fun n => poissonFactor (n + 2)"));
    assert!(lean.contains("start := 1"));
    assert!(lean.contains("i < 2 → IsPFPolynomial (rows i)"));
}
