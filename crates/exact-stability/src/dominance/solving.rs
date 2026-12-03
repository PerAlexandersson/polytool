//! Running a [`DominanceFormula`] through an external solver, with exact
//! replay of rational models.

use super::analysis::{DominanceFormula, DominanceRoute};
use super::bivariate::Pencil;
use super::fixed::fixed_polynomial_dominance;
use super::univariate as u;
use super::CharacteristicPolynomial;
use crate::parametric::solver::{solve_real_query, SmtRun, SmtSolverCommand, SmtVerdict};
use crate::{BigRational as Q, GaussianRational as G};
use num_traits::{Signed, Zero};

/// What the exact replay of a solver answer established.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ModelReplay {
    /// The solver did not answer `sat`; nothing to replay.
    NoModel,
    /// The model has algebraic coordinates; it was not replayed.
    AlgebraicModel,
    /// The formula holds exactly at the rational model.
    FormulaHolds,
    /// The formula holds and, the parameter being Gaussian rational, an
    /// independent exact computation confirms that `P(x, ·)` has two or more
    /// dominant roots counted with multiplicity.
    ParameterConfirmed {
        /// The parameter `x`.
        parameter: G,
    },
    /// Pencil routes: the formula holds, the dominant root `w` of the model is
    /// Gaussian rational, and an independent exact computation confirms the
    /// failure at the level `y = A(w)/B(w)`. The equation `φ(x) = y` has a
    /// nonreal solution, and for every solution the coefficients of
    /// `P(x, ·)`, reduced modulo `φ(x) − y`, give a polynomial with two or
    /// more dominant roots counted with multiplicity.
    LevelConfirmed {
        /// The dominant root `w`.
        dominant_root: G,
        /// The level `y = φ(x)`.
        level: G,
    },
    /// The reconstructed parameter is real, or the original specialized
    /// polynomial has a unique simple dominant root. This contradicts the
    /// emitted formula; never treated as a mathematical verdict.
    ParameterContradicts {
        /// The parameter checked independently of the formula.
        parameter: G,
    },
    /// The recovered pencil level has no nonreal preimage, or the original
    /// coefficients reduced at that level have a unique simple dominant root.
    /// This contradicts the emitted formula; never treated as a verdict.
    LevelContradicts {
        /// The chosen root `w` used to recover the level.
        dominant_root: G,
        /// The level `y = A(w)/B(w)` checked independently of the formula.
        level: G,
    },
    /// The formula is false at the model: the solver answer is wrong or the
    /// model was misread. Never treated as a verdict.
    FormulaFails,
}

/// Solver answer with its replay.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DominanceSolverResult {
    /// Raw solver run.
    pub run: SmtRun,
    /// Exact replay.
    pub replay: ModelReplay,
}

impl DominanceSolverResult {
    /// `Some(true)` for a replayed failure, `Some(false)` for solver `unsat`
    /// (solver-backed, not a proof object), `None` otherwise.
    pub fn failure_exists(&self) -> Option<bool> {
        match (&self.run.verdict, &self.replay) {
            (SmtVerdict::Unsatisfiable, _) => Some(false),
            (
                SmtVerdict::Satisfiable(_),
                ModelReplay::FormulaHolds
                | ModelReplay::ParameterConfirmed { .. }
                | ModelReplay::LevelConfirmed { .. },
            ) => Some(true),
            _ => None,
        }
    }
}

fn rational_square_root(value: &Q) -> Option<Q> {
    if value.is_negative() {
        return None;
    }
    let root = |n: &num_bigint::BigInt| {
        let r = n.sqrt();
        (&r * &r == *n).then_some(r)
    };
    Some(Q::new(root(value.numer())?, root(value.denom())?))
}

fn evaluate_gaussian(polynomial: &[Q], point: &G) -> G {
    polynomial.iter().rev().fold(G::zero(), |acc, coefficient| {
        acc.multiply(point).add(&G::from(coefficient.clone()))
    })
}

/// `c(x) mod (φ(x) − y)` when the remainder is a constant, else `None`.
fn constant_remainder(c: &[Q], phi: &[Q], level: &G) -> Option<G> {
    let n = u::degree(phi)?;
    if n == 0 {
        return None;
    }
    let lead = phi[n].recip();
    let mut divisor: Vec<G> = phi[..n].iter().cloned().map(G::from).collect();
    divisor[0] = divisor[0].subtract(level);
    let mut remainder: Vec<G> = c.iter().cloned().map(G::from).collect();
    while remainder.len() > n {
        let top = remainder.pop().expect("nonempty").scale(&lead);
        let shift = remainder.len() - n;
        for (k, d) in divisor.iter().enumerate() {
            remainder[shift + k] = remainder[shift + k].subtract(&d.multiply(&top));
        }
    }
    while remainder.last().is_some_and(G::is_zero) {
        remainder.pop();
    }
    match remainder.len() {
        0 => Some(G::zero()),
        1 => remainder.pop(),
        _ => None,
    }
}

/// The independent check behind [`ModelReplay::LevelConfirmed`].
fn confirm_pencil_level(
    polynomial: &CharacteristicPolynomial,
    pencil: &Pencil,
    point: &[Q],
) -> Option<ModelReplay> {
    if u::degree(&pencil.phi).unwrap_or(0) == 0 {
        return None;
    }
    let dominant_root = G::new(point[0].clone(), rational_square_root(&point[1])?);
    let level = evaluate_gaussian(&pencil.a, &dominant_root)
        .checked_divide(&evaluate_gaussian(&pencil.b, &dominant_root))?;
    let nonreal_preimage = !level.imaginary.is_zero()
        || u::has_nonreal_root(&u::subtract(&pencil.phi, &u::constant(level.real.clone())));
    if !nonreal_preimage {
        return Some(ModelReplay::LevelContradicts {
            dominant_root,
            level,
        });
    }
    let coefficients = polynomial
        .t_coefficients()
        .iter()
        .map(|c| constant_remainder(c, &pencil.phi, &level))
        .collect::<Option<Vec<G>>>()?;
    let dominance = fixed_polynomial_dominance(&coefficients)?;
    Some(if dominance.has_unique_simple_dominant_root() {
        ModelReplay::LevelContradicts {
            dominant_root,
            level,
        }
    } else {
        ModelReplay::LevelConfirmed {
            dominant_root,
            level,
        }
    })
}

/// The independent check behind [`ModelReplay::ParameterConfirmed`].
fn confirm_parameter(polynomial: &CharacteristicPolynomial, point: &[Q]) -> Option<ModelReplay> {
    let parameter = G::new(point[0].clone(), rational_square_root(&point[1])?);
    if parameter.imaginary.is_zero() {
        return Some(ModelReplay::ParameterContradicts { parameter });
    }
    let coefficients: Vec<G> = polynomial
        .t_coefficients()
        .iter()
        .map(|c| evaluate_gaussian(c, &parameter))
        .collect();
    let dominance = fixed_polynomial_dominance(&coefficients)?;
    Some(if dominance.has_unique_simple_dominant_root() {
        ModelReplay::ParameterContradicts { parameter }
    } else {
        ModelReplay::ParameterConfirmed { parameter }
    })
}

/// Solve the formula and replay the model exactly.
pub fn solve_dominance_formula(
    polynomial: &CharacteristicPolynomial,
    formula: &DominanceFormula,
    solver: &SmtSolverCommand,
) -> DominanceSolverResult {
    let run = solve_real_query(&formula.query, solver);
    let replay = match &run.verdict {
        SmtVerdict::Satisfiable(_) => match run.rational_point(&formula.query) {
            None => ModelReplay::AlgebraicModel,
            Some(point) => replay_rational_model(polynomial, formula, &point),
        },
        _ => ModelReplay::NoModel,
    };
    DominanceSolverResult { run, replay }
}

/// Exact replay of a rational model: the formula at the point, then the
/// independent confirmation that the route allows.
pub fn replay_rational_model(
    polynomial: &CharacteristicPolynomial,
    formula: &DominanceFormula,
    point: &[Q; 4],
) -> ModelReplay {
    if !formula.query.evaluate(point) {
        return ModelReplay::FormulaFails;
    }
    let confirmed = match (&formula.route, &formula.pencil) {
        (DominanceRoute::Pencil, Some(pencil)) => confirm_pencil_level(polynomial, pencil, point),
        // A missing reconstruction map cannot turn the root coordinates of
        // a pencil into parameter coordinates.
        (DominanceRoute::Pencil, None) => None,
        (_, None) => confirm_parameter(polynomial, point),
        (_, Some(_)) => None,
    };
    confirmed.unwrap_or(ModelReplay::FormulaHolds)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dominance::{analyze_dominance, DominanceOptions, DominanceOutcome};
    use crate::parametric::{FormulaBuilder, RealFormula};
    use num_traits::One;
    use std::time::Duration;

    fn polynomial(rows: &[&[i64]]) -> CharacteristicPolynomial {
        CharacteristicPolynomial::from_integer_coefficients(
            &rows.iter().map(|r| r.to_vec()).collect::<Vec<_>>(),
        )
        .unwrap()
    }

    fn fake_formula(route: DominanceRoute) -> DominanceFormula {
        DominanceFormula {
            route,
            query: FormulaBuilder::new().finish(["a", "y", "R", "eps"], RealFormula::True),
            pencil: None,
        }
    }

    fn formula_for(polynomial: &CharacteristicPolynomial) -> DominanceFormula {
        let analysis =
            analyze_dominance(polynomial, &DominanceOptions::default(), &|| false).unwrap();
        let DominanceOutcome::RequiresSolver(formula) = analysis.outcome else {
            panic!("expected a pencil formula");
        };
        formula
    }

    fn result(replay: ModelReplay) -> DominanceSolverResult {
        DominanceSolverResult {
            run: SmtRun {
                verdict: SmtVerdict::Satisfiable(Vec::new()),
                elapsed: Duration::ZERO,
            },
            replay,
        }
    }

    #[test]
    fn independent_parameter_contradiction_is_inconclusive() {
        // A bad encoder accepts x=i for (t-x)(t-2x), but the original
        // polynomial has a unique simple dominant root there.
        let p = polynomial(&[&[0, 0, 2], &[0, -3], &[1]]);
        let point = [Q::zero(), Q::one(), Q::zero(), Q::zero()];
        let replay = replay_rational_model(&p, &fake_formula(DominanceRoute::Quadratic), &point);
        assert_eq!(
            replay,
            ModelReplay::ParameterContradicts {
                parameter: G::imaginary_unit()
            }
        );
        assert_eq!(result(replay).failure_exists(), None);

        // A genuine tie at real x also does not answer the nonreal query.
        let p = polynomial(&[&[1], &[0, -1], &[1]]);
        assert_eq!(
            replay_rational_model(
                &p,
                &fake_formula(DominanceRoute::Quadratic),
                &[Q::one(), Q::zero(), Q::zero(), Q::zero()]
            ),
            ModelReplay::ParameterContradicts {
                parameter: G::one()
            }
        );
    }

    #[test]
    fn pencil_models_check_original_polynomial_at_the_recovered_level() {
        let p = CharacteristicPolynomial::new(vec![
            vec![Q::zero(), Q::one()],
            vec![Q::from_integer((-3).into())],
            vec![Q::zero(), Q::new((-5).into(), 2.into())],
            vec![Q::one()],
        ])
        .unwrap();
        let formula = formula_for(&p);
        assert_eq!(
            replay_rational_model(&p, &formula, &[Q::one(), Q::one(), Q::zero(), Q::zero()]),
            ModelReplay::LevelConfirmed {
                dominant_root: G::new(Q::one(), Q::one()),
                // Recognition normalizes B to t^2-2/5, so phi(x)=5x/2.
                level: G::new(Q::zero(), Q::new(5.into(), 2.into()))
            }
        );

        // Structural zero and fixed factors must survive the independent
        // check: P=t(t^2+1)(t+x), w=i/2, phi(x)=-x=i/2.
        let p = polynomial(&[&[0], &[0, 1], &[1], &[0, 1], &[1]]);
        let formula = formula_for(&p);
        assert_eq!(
            replay_rational_model(
                &p,
                &formula,
                &[Q::zero(), Q::new(1.into(), 4.into()), Q::zero(), Q::zero()]
            ),
            ModelReplay::LevelConfirmed {
                dominant_root: G::new(Q::zero(), Q::new(1.into(), 2.into())),
                level: G::new(Q::zero(), Q::new(1.into(), 2.into()))
            }
        );
    }

    #[test]
    fn independent_level_contradictions_are_inconclusive() {
        for p in [
            polynomial(&[&[1], &[0, -1], &[1]]),
            polynomial(&[&[1], &[0, 3, 0, -1], &[1]]),
        ] {
            let mut formula = formula_for(&p);
            // Model a faulty encoder while preserving its reconstruction map.
            formula.query = FormulaBuilder::new().finish(["u", "Y", "R", "eps"], RealFormula::True);

            // w=2i gives level 3i/2, which has nonreal preimages, but the
            // roots 2i and -i/2 have unequal moduli at every such preimage.
            let replay = replay_rational_model(
                &p,
                &formula,
                &[Q::zero(), Q::from_integer(4.into()), Q::zero(), Q::zero()],
            );
            assert_eq!(
                replay,
                ModelReplay::LevelContradicts {
                    dominant_root: G::new(Q::zero(), Q::from_integer(2.into())),
                    level: G::new(Q::zero(), Q::new(3.into(), 2.into()))
                }
            );
            assert_eq!(result(replay).failure_exists(), None);

            // w=1 gives a repeated characteristic root, but level 2 has
            // only real preimages for both phi=x and phi=x^3-3x.
            let replay =
                replay_rational_model(&p, &formula, &[Q::one(), Q::zero(), Q::zero(), Q::zero()]);
            assert_eq!(
                replay,
                ModelReplay::LevelContradicts {
                    dominant_root: G::one(),
                    level: G::from(2)
                }
            );
            assert_eq!(result(replay).failure_exists(), None);
        }
    }

    #[test]
    fn unavailable_replay_remains_distinct_from_contradiction() {
        let p = polynomial(&[&[1], &[0, -1], &[1]]);
        for route in [DominanceRoute::Quadratic, DominanceRoute::Pencil] {
            assert_eq!(
                replay_rational_model(
                    &p,
                    &fake_formula(route),
                    &[Q::zero(), Q::from_integer(2.into()), Q::zero(), Q::zero()]
                ),
                ModelReplay::FormulaHolds
            );
        }
        // Root coordinates must not be interpreted as parameter coordinates
        // when a pencil reconstruction map is unavailable.
        assert_eq!(
            replay_rational_model(
                &p,
                &fake_formula(DominanceRoute::Pencil),
                &[Q::zero(), Q::one(), Q::zero(), Q::zero()]
            ),
            ModelReplay::FormulaHolds
        );
    }

    #[test]
    fn positive_verdict_requires_a_satisfiable_solver_answer() {
        for replay in [
            ModelReplay::FormulaHolds,
            ModelReplay::ParameterConfirmed {
                parameter: G::imaginary_unit(),
            },
            ModelReplay::LevelConfirmed {
                dominant_root: G::imaginary_unit(),
                level: G::imaginary_unit(),
            },
        ] {
            let mut checked = result(replay);
            assert_eq!(checked.failure_exists(), Some(true));
            checked.run.verdict = SmtVerdict::Unknown("unknown".into());
            assert_eq!(checked.failure_exists(), None);
        }
    }
}
