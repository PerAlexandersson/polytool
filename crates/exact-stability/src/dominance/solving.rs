//! Running a [`DominanceFormula`] through an external solver, with exact
//! replay of rational models.

use super::analysis::DominanceFormula;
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
                _,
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
) -> Option<(G, G)> {
    let w = G::new(point[0].clone(), rational_square_root(&point[1])?);
    let level =
        evaluate_gaussian(&pencil.a, &w).checked_divide(&evaluate_gaussian(&pencil.b, &w))?;
    let nonreal_preimage = !level.imaginary.is_zero()
        || u::has_nonreal_root(&u::subtract(&pencil.phi, &u::constant(level.real.clone())));
    if !nonreal_preimage {
        return None;
    }
    let coefficients = polynomial
        .t_coefficients()
        .iter()
        .map(|c| constant_remainder(c, &pencil.phi, &level))
        .collect::<Option<Vec<G>>>()?;
    let dominance = fixed_polynomial_dominance(&coefficients)?;
    (!dominance.has_unique_simple_dominant_root()).then_some((w, level))
}

/// The independent check behind [`ModelReplay::ParameterConfirmed`].
fn confirm_parameter(polynomial: &CharacteristicPolynomial, point: &[Q]) -> Option<G> {
    let x = G::new(point[0].clone(), rational_square_root(&point[1])?);
    let coefficients: Vec<G> = polynomial
        .t_coefficients()
        .iter()
        .map(|c| evaluate_gaussian(c, &x))
        .collect();
    let dominance = fixed_polynomial_dominance(&coefficients)?;
    (!dominance.has_unique_simple_dominant_root()).then_some(x)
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
    let confirmed = match &formula.pencil {
        Some(pencil) => {
            confirm_pencil_level(polynomial, pencil, point).map(|(dominant_root, level)| {
                ModelReplay::LevelConfirmed {
                    dominant_root,
                    level,
                }
            })
        }
        None => confirm_parameter(polynomial, point)
            .map(|parameter| ModelReplay::ParameterConfirmed { parameter }),
    };
    confirmed.unwrap_or(ModelReplay::FormulaHolds)
}
