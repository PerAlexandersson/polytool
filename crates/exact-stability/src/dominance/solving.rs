//! Running a [`DominanceFormula`] through an external solver, with exact
//! replay of rational models.

use super::analysis::{DominanceFormula, DominanceRoute};
use super::fixed::fixed_polynomial_dominance;
use super::CharacteristicPolynomial;
use crate::parametric::solver::{solve_real_query, SmtRun, SmtSolverCommand, SmtVerdict};
use crate::{BigRational as Q, GaussianRational as G};
use num_traits::Signed;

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
            (_, ModelReplay::FormulaHolds | ModelReplay::ParameterConfirmed { .. }) => Some(true),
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
            Some(point) if !formula.query.evaluate(&point) => ModelReplay::FormulaFails,
            Some(point) => {
                let confirmed = (formula.route != DominanceRoute::Pencil)
                    .then(|| rational_square_root(&point[1]))
                    .flatten()
                    .and_then(|imaginary| {
                        let x = G::new(point[0].clone(), imaginary);
                        let coefficients: Vec<G> = polynomial
                            .t_coefficients()
                            .iter()
                            .map(|c| {
                                c.iter().rev().fold(G::zero(), |acc, coefficient| {
                                    acc.multiply(&x).add(&G::from(coefficient.clone()))
                                })
                            })
                            .collect();
                        let dominance = fixed_polynomial_dominance(&coefficients)?;
                        (!dominance.has_unique_simple_dominant_root()).then_some(x)
                    });
                match confirmed {
                    Some(parameter) => ModelReplay::ParameterConfirmed { parameter },
                    None => ModelReplay::FormulaHolds,
                }
            }
        },
        _ => ModelReplay::NoModel,
    };
    DominanceSolverResult { run, replay }
}
