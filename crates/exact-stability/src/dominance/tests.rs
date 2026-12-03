//! Acceptance cases of polytool issue #121, decided exactly where possible
//! and otherwise checked by exact formula evaluation at known witnesses.
//! When `EXACT_STABILITY_Z3` names a Z3 executable, the formulas are also
//! solved and the answers compared with the expected verdicts.

use super::*;
use crate::parametric::solver::{SmtSolverCommand, SmtVerdict};
use crate::parametric::ConstructionError;
use crate::GaussianRational as G;
use std::time::Duration;

fn q(n: i64, d: i64) -> Q {
    Q::new(n.into(), d.into())
}

fn polynomial(rows: &[&[i64]]) -> CharacteristicPolynomial {
    CharacteristicPolynomial::from_integer_coefficients(
        &rows.iter().map(|r| r.to_vec()).collect::<Vec<_>>(),
    )
    .unwrap()
}

fn analyze(p: &CharacteristicPolynomial, compiler: DominanceCompiler) -> DominanceAnalysis {
    analyze_dominance(
        p,
        &DominanceOptions {
            compiler,
            ..Default::default()
        },
        &|| false,
    )
    .unwrap()
}

fn formula_in(analysis: &DominanceAnalysis) -> &DominanceFormula {
    match &analysis.outcome {
        DominanceOutcome::RequiresSolver(formula) => formula,
        other => panic!("formula expected, got {other:?}"),
    }
}

fn point(a: Q, y: Q, r: Q) -> [Q; 4] {
    [a, y, r, Q::zero()]
}

fn z3() -> Option<SmtSolverCommand> {
    let program = std::env::var_os("EXACT_STABILITY_Z3")?;
    Some(SmtSolverCommand::z3(program, Duration::from_secs(120)))
}

/// With Z3 available, the formula must be `sat` exactly when expected; a
/// rational model must replay.
fn check_with_solver(p: &CharacteristicPolynomial, formula: &DominanceFormula, expected: bool) {
    let Some(solver) = z3() else {
        return;
    };
    let result = solving::solve_dominance_formula(p, formula, &solver);
    match (&result.run.verdict, expected) {
        (SmtVerdict::Unsatisfiable, false) => {}
        (SmtVerdict::Satisfiable(_), true) => {
            assert!(
                !matches!(
                    &result.replay,
                    solving::ModelReplay::FormulaFails
                        | solving::ModelReplay::ParameterContradicts { .. }
                        | solving::ModelReplay::LevelContradicts { .. }
                ),
                "{p}: contradictory replay {:?}",
                result.replay
            );
        }
        (other, _) => panic!("{p}: expected failure = {expected}, solver said {other:?}"),
    }
}

#[test]
fn chebyshev_pencil_has_no_nonreal_tie() {
    // t^2 - x t + 1: x = w + 1/w is real whenever |w| = 1.
    let p = polynomial(&[&[1], &[0, -1], &[1]]);
    for compiler in [
        DominanceCompiler::Automatic,
        DominanceCompiler::Radial,
        DominanceCompiler::FirstOrder,
    ] {
        let analysis = analyze(&p, compiler);
        let formula = formula_in(&analysis);
        if compiler == DominanceCompiler::Automatic {
            assert_eq!(formula.route, DominanceRoute::Pencil);
        }
        check_with_solver(&p, formula, false);
    }
}

#[test]
fn distinct_tie_at_i_in_every_compiler() {
    // (t - x)(t - 1) and t (t - x)(t - 1) at x = i, R = 1.
    for p in [
        polynomial(&[&[0, 1], &[-1, -1], &[1]]),
        polynomial(&[&[0], &[0, 1], &[-1, -1], &[1]]),
    ] {
        for compiler in [
            DominanceCompiler::Automatic,
            DominanceCompiler::Radial,
            DominanceCompiler::FirstOrder,
        ] {
            let analysis = analyze(&p, compiler);
            let formula = formula_in(&analysis);
            assert!(
                formula
                    .query
                    .evaluate(&point(Q::zero(), Q::one(), Q::one())),
                "{p} {compiler:?}"
            );
            check_with_solver(&p, formula, true);
        }
    }
    // Full determinant of t (t - x)(t - 1) at x = i is R^5 (R - 1)^2 (R^2 + 1).
    let p = polynomial(&[&[0], &[0, 1], &[-1, -1], &[1]]);
    let minors =
        compile::parameter_radial_minors(p.t_coefficients(), &Default::default(), &|| false)
            .unwrap();
    let full = minors.last().unwrap();
    for r in [-2i64, 0, 2, 3] {
        let r = Q::from_integer(r.into());
        let expected = r.pow(5) * (&r - Q::one()).pow(2) * (&r * &r + Q::one());
        assert_eq!(full.evaluate(&point(Q::zero(), Q::one(), r)), expected);
    }
}

#[test]
fn fixed_polynomials_and_zero_radius() {
    use DominanceOutcome::*;
    // (t - 1)^2: repeated dominant value.
    let analysis = analyze(
        &polynomial(&[&[1], &[-2], &[1]]),
        DominanceCompiler::Automatic,
    );
    let NonrealDominanceFailure(DominanceFailureEvidence::FixedPolynomial(d)) = analysis.outcome
    else {
        panic!("fixed failure expected");
    };
    assert_eq!(d.dominant_multiplicity, 4);
    // t^2 - 3t + 1: unique simple dominant root.
    assert!(matches!(
        analyze(
            &polynomial(&[&[1], &[-3], &[1]]),
            DominanceCompiler::Automatic
        )
        .outcome,
        UniqueSimpleDominantRoot(DominanceUniquenessReason::FixedPolynomial(_))
    ));
    // t^3: all roots zero.
    assert_eq!(
        analyze(
            &polynomial(&[&[0], &[0], &[0], &[1]]),
            DominanceCompiler::Automatic
        )
        .outcome,
        NonrealDominanceFailure(DominanceFailureEvidence::AllRootsZeroIdentically)
    );
    // t^2 - (x^2 + 1): all roots vanish at x = ±i.
    assert!(matches!(
        analyze(
            &polynomial(&[&[-1, 0, -1], &[0], &[1]]),
            DominanceCompiler::Automatic
        )
        .outcome,
        NonrealDominanceFailure(DominanceFailureEvidence::AllRootsZeroAt { .. })
    ));
    // t - x: degree one.
    assert!(matches!(
        analyze(&polynomial(&[&[0, -1], &[1]]), DominanceCompiler::Automatic).outcome,
        UniqueSimpleDominantRoot(DominanceUniquenessReason::DegreeAtMostOne)
    ));
}

#[test]
fn smaller_repeated_conjugate_product_root_is_not_a_tie() {
    // (t - 2(x+1))(t - (x+1)), the characteristic polynomial of
    // p_n = (x+1)^n (2^n x^2 + 1): unique simple dominant root off the axis.
    let p = polynomial(&[&[2, 4, 2], &[-3, -3], &[1]]);
    for compiler in [
        DominanceCompiler::Automatic,
        DominanceCompiler::Radial,
        DominanceCompiler::FirstOrder,
    ] {
        let analysis = analyze(&p, compiler);
        let formula = formula_in(&analysis);
        for (a, y) in [(0, 1), (-1, 1), (2, 3), (-3, 5)] {
            let (a, y) = (Q::from_integer(a.into()), Q::from_integer(y.into()));
            let m = (&a + Q::one()).pow(2) + &y;
            for r in [
                m.clone(),
                m.clone() * Q::from_integer(2.into()),
                m * Q::from_integer(4.into()),
            ] {
                assert!(
                    !formula.query.evaluate(&point(a.clone(), y.clone(), r)),
                    "{compiler:?}"
                );
            }
        }
        check_with_solver(&p, formula, false);
    }
}

#[test]
fn coprime_cubic_pencil_and_noncoprime_fallback() {
    // A = t^3 - 3t, B = 1 - 5/2 t^2, P = A + xB: tie at w = 1 + i (x = i).
    let p = CharacteristicPolynomial::new(vec![
        vec![Q::zero(), Q::one()],
        vec![q(-3, 1)],
        vec![Q::zero(), q(-5, 2)],
        vec![Q::one()],
    ])
    .unwrap();
    let analysis = analyze(&p, DominanceCompiler::Automatic);
    let formula = formula_in(&analysis);
    assert_eq!(formula.route, DominanceRoute::Pencil);
    assert!(formula
        .query
        .evaluate(&point(Q::one(), Q::one(), Q::zero())));
    assert!(!formula.query.evaluate(&point(Q::one(), q(1, 4), Q::zero())));
    check_with_solver(&p, formula, true);
    // The general compilers agree at x = i, R = |1 + i|^2 = 2.
    for compiler in [DominanceCompiler::Radial, DominanceCompiler::FirstOrder] {
        let analysis = analyze(&p, compiler);
        assert!(formula_of(&analysis)
            .query
            .evaluate(&point(Q::zero(), Q::one(), q(2, 1))));
    }
    // (t^2 + 1)(t + x) is a non-coprime pencil with fixed factor t^2 + 1,
    // whose roots ±i tie. The moving root w = -x has |w| <= 1 at x = i/2.
    let p = polynomial(&[&[0, 1], &[1], &[0, 1], &[1]]);
    let analysis = analyze(&p, DominanceCompiler::Automatic);
    assert!(analysis.reductions.iter().any(|r| matches!(
        r,
        DominanceReduction::FixedFactor {
            dominant_multiplicity: 2,
            ..
        }
    )));
    let formula = formula_in(&analysis);
    assert_eq!(formula.route, DominanceRoute::Pencil);
    assert!(formula
        .query
        .evaluate(&point(Q::zero(), q(1, 4), Q::zero())));
    check_with_solver(&p, formula, true);
    // The first-order reference also accepts x = i/2 at R = 1.
    let analysis = analyze(&p, DominanceCompiler::FirstOrder);
    assert!(formula_in(&analysis)
        .query
        .evaluate(&point(Q::zero(), q(1, 4), Q::one())));
    // (t - 2)(t^2 - x t + 1): the fixed root 2 dominates unless the moving
    // pair reaches modulus 2; a nonreal x with a tie exists (w = 2i gives
    // x = 2i + 1/(2i) = 3i/2, roots 2i and -i/2 next to 2).
    let p = polynomial(&[&[-2], &[1, 2], &[-2, -1], &[1]]);
    let analysis = analyze(&p, DominanceCompiler::Automatic);
    let formula = formula_in(&analysis);
    assert_eq!(formula.route, DominanceRoute::Pencil);
    assert!(formula
        .query
        .evaluate(&point(Q::zero(), q(4, 1), Q::zero())));
    check_with_solver(&p, formula, true);
}

fn formula_of(analysis: &DominanceAnalysis) -> &DominanceFormula {
    formula_in(analysis)
}

#[test]
fn multiplicity_marker_keeps_repeated_dominant_roots() {
    // (t - x)^2 (t - 1): at |x| > 1 the marked root is dominant and repeated.
    let p = polynomial(&[&[0, 0, -1], &[0, 2, 1], &[-1, -2], &[1]]);
    let analysis = analyze(&p, DominanceCompiler::FirstOrder);
    assert!(analysis.reductions.iter().any(|r| matches!(
        r,
        DominanceReduction::SquarefreeSupport {
            support_degree: 2,
            marker_degree: 1
        }
    )));
    let formula = formula_in(&analysis);
    assert!(formula.query.evaluate(&point(Q::zero(), q(4, 1), q(4, 1))));
    check_with_solver(&p, formula, true);
    // (t - x)^2 (t - 1)^2 has every root repeated.
    let p = polynomial(&[&[0, 0, 1], &[0, -2, -2], &[1, 4, 1], &[-2, -2], &[1]]);
    assert_eq!(
        analyze(&p, DominanceCompiler::Automatic).outcome,
        DominanceOutcome::NonrealDominanceFailure(DominanceFailureEvidence::EveryRootRepeated)
    );
}

#[test]
fn structural_decisions() {
    use DominanceOutcome::*;
    // t^3 + t^2 + t - x^3: gap 3, composition degree 3, without
    // rotational symmetry (existential certificate).
    let analysis = analyze(
        &polynomial(&[&[0, 0, 0, -1], &[1], &[1], &[1]]),
        DominanceCompiler::Automatic,
    );
    assert!(matches!(
        analysis.outcome,
        NonrealDominanceFailure(DominanceFailureEvidence::DegreeGap(_))
    ));
    // t^4 + t^2 + t - x^3: even gap with an explicit witness.
    let analysis = analyze(
        &polynomial(&[&[0, 0, 0, -1], &[1], &[1], &[0], &[1]]),
        DominanceCompiler::Automatic,
    );
    let NonrealDominanceFailure(DominanceFailureEvidence::EvenDegreeGap(witness)) =
        analysis.outcome
    else {
        panic!("even-gap witness expected");
    };
    assert!(witness.verify(
        &[Q::zero(), Q::one(), Q::one(), Q::zero(), Q::one()],
        &[Q::one()],
        &[Q::zero(), Q::zero(), Q::zero(), Q::one()],
    ));
    // t^3 + t^2 + t - x: unsafe constant-term cubic.
    let analysis = analyze(
        &polynomial(&[&[0, -1], &[1], &[1], &[1]]),
        DominanceCompiler::Automatic,
    );
    let NonrealDominanceFailure(DominanceFailureEvidence::ConstantTermCubic { witness, scale }) =
        analysis.outcome
    else {
        panic!("cubic witness expected");
    };
    assert!(witness.verify(&Q::one(), &Q::one(), &Q::zero()));
    assert_eq!(scale, Q::one());
    // t^3 + t^2 - x: safe (β = 0 ∈ [-1, 1/3]).
    assert_eq!(
        analyze(
            &polynomial(&[&[0, -1], &[0], &[1], &[1]]),
            DominanceCompiler::Automatic
        )
        .outcome,
        UniqueSimpleDominantRoot(DominanceUniquenessReason::ConstantTermCubic)
    );
    // Degree gap one with cubic composition: t^2 - (x^3 - 3x) t + 1 is
    // not decided structurally; the pencil route with I_φ = [-2, 2] applies.
    let p = polynomial(&[&[1], &[0, 3, 0, -1], &[1]]);
    let analysis = analyze(&p, DominanceCompiler::Automatic);
    assert_eq!(formula_in(&analysis).route, DominanceRoute::Pencil);
    check_with_solver(&p, formula_in(&analysis), false);
    // t^2 - t - 1 + x^2: quadratic composition with the wrong sign.
    let p = polynomial(&[&[-1, 0, 1], &[-1], &[1]]);
    let analysis = analyze(&p, DominanceCompiler::Automatic);
    assert_eq!(formula_in(&analysis).route, DominanceRoute::Pencil);
    check_with_solver(&p, formula_in(&analysis), false);
}

#[test]
fn budget_exhaustion_is_an_error_not_a_verdict() {
    let p = polynomial(&[&[0, 1], &[1], &[0, 1], &[1]]);
    let result = analyze_dominance(
        &p,
        &DominanceOptions {
            compiler: DominanceCompiler::Radial,
            limits: crate::parametric::ConstructionLimits { maximum_terms: 3 },
        },
        &|| false,
    );
    assert!(matches!(
        result,
        Err(ConstructionError::TermLimitExceeded { .. })
    ));
    let result = analyze_dominance(
        &p,
        &DominanceOptions {
            compiler: DominanceCompiler::Radial,
            ..Default::default()
        },
        &|| true,
    );
    assert_eq!(result, Err(ConstructionError::TimeLimitExceeded));
}

/// Rows of rationals `(numerator, denominator)`, ascending in `x`, one per
/// power of `t`.
fn rational_polynomial(rows: &[&[(i64, i64)]]) -> CharacteristicPolynomial {
    CharacteristicPolynomial::new(
        rows.iter()
            .map(|row| row.iter().map(|&(n, d)| q(n, d)).collect())
            .collect(),
    )
    .unwrap()
}

/// `(t − 1/4)·P`: a fixed factor whose roots never dominate.
fn with_small_fixed_factor(p: &CharacteristicPolynomial) -> CharacteristicPolynomial {
    let rows = p.t_coefficients();
    let mut product = vec![Vec::new(); rows.len() + 1];
    for (j, row) in rows.iter().enumerate() {
        product[j + 1] = univariate::add(&product[j + 1], row);
        product[j] = univariate::subtract(&product[j], &univariate::scale(row, &q(1, 4)));
    }
    CharacteristicPolynomial::new(product).unwrap()
}

fn pencil_witness(u: Q, y: Q) -> [Q; 4] {
    [u, y, Q::zero(), Q::zero()]
}

/// polytool#122, false SAT: `t² − (x³ − 3x)t + 1/4` ties only at real levels
/// in `[−1, 1] ⊂ I_φ = [−2, 2]`. At `w = 1/2` the level is `A/B = 1`; scaling
/// `A` alone by 4 used to report the level 4.
#[test]
fn pencil_level_keeps_numerator_scale() {
    let p = rational_polynomial(&[&[(1, 4)], &[(0, 1), (3, 1), (0, 1), (-1, 1)], &[(1, 1)]]);
    for p in [p.clone(), with_small_fixed_factor(&p)] {
        let analysis = analyze(&p, DominanceCompiler::Automatic);
        let formula = formula_in(&analysis);
        assert_eq!(formula.route, DominanceRoute::Pencil, "{p}");
        assert!(formula.pencil.is_some());
        assert!(
            !formula.query.evaluate(&pencil_witness(q(1, 2), Q::zero())),
            "{p}"
        );
        check_with_solver(&p, formula, false);
    }
}

/// polytool#122, false UNSAT: `t² − (x³ − 3x)(t + 1/2) + 1` has the dominant
/// pair `(−3 ± i)/2` at the level `y = −3 ∉ I_φ`, reached by nonreal `x`.
/// Scaling `B` alone by 2 used to halve the level. With `φ/3` the interval
/// `I_φ = [−2/3, 2/3]` has rational endpoints and the witness stands.
#[test]
fn pencil_level_keeps_denominator_scale() {
    let original = rational_polynomial(&[
        &[(1, 1), (3, 2), (0, 1), (-1, 2)],
        &[(0, 1), (3, 1), (0, 1), (-1, 1)],
        &[(1, 1)],
    ]);
    let scaled_phi = rational_polynomial(&[
        &[(1, 1), (1, 2), (0, 1), (-1, 6)],
        &[(0, 1), (1, 1), (0, 1), (-1, 3)],
        &[(1, 1)],
    ]);
    let witness = pencil_witness(q(-3, 2), q(1, 4));
    for p in [
        original.clone(),
        with_small_fixed_factor(&original),
        scaled_phi,
    ] {
        let analysis = analyze(&p, DominanceCompiler::Automatic);
        let formula = formula_in(&analysis);
        assert_eq!(formula.route, DominanceRoute::Pencil, "{p}");
        let replay = solving::replay_rational_model(&p, formula, &witness);
        assert_eq!(
            replay,
            solving::ModelReplay::LevelConfirmed {
                dominant_root: G::new(q(-3, 2), q(1, 2)),
                level: G::from(q(-3, 1)),
            },
            "{p}"
        );
        check_with_solver(&p, formula, true);
    }
}

/// A dominant tie at a level with only real preimages is not a failure.
#[test]
fn pencil_formula_rejects_levels_with_real_preimages() {
    // t² − x t + 1: w = 1 gives the real level 2, whose preimage x = 2 is real.
    let p = polynomial(&[&[1], &[0, -1], &[1]]);
    let analysis = analyze(&p, DominanceCompiler::Automatic);
    let formula = formula_in(&analysis);
    assert_eq!(
        solving::replay_rational_model(&p, formula, &pencil_witness(q(1, 1), Q::zero())),
        solving::ModelReplay::FormulaFails
    );
}
