//! Exact queries for nonreal parameters with a non-unique dominant root.
//!
//! The input is a polynomial `P(x, t)` with rational coefficients, monic of
//! fixed degree `d` in `t`. The question is whether some nonreal `x` makes
//! `P(x, ·)` have at least two dominant roots counted with multiplicity: two
//! distinct roots of maximal modulus, or one repeated root of maximal
//! modulus. This is the spectral half of a Beraha–Kahane–Weiss argument for
//! a constant-coefficient recurrence with characteristic polynomial `P`;
//! amplitude and nondegeneracy conditions are separate.

pub mod analysis;
pub mod bivariate;
pub mod compile;
pub mod constant_term_cubic;
pub mod degree_gap;
pub mod fixed;
pub mod level_interval;
pub mod reciprocal;
pub mod solving;
pub mod trinomial;
pub mod univariate;

pub use analysis::{
    analyze_dominance, DominanceAnalysis, DominanceCompiler, DominanceFailureEvidence,
    DominanceFormula, DominanceOptions, DominanceOutcome, DominanceReduction, DominanceRoute,
    DominanceUniquenessReason,
};

use crate::BigRational as Q;
use num_traits::{One, Zero};
use std::fmt;

/// `P(x, t) = Σ_j c_j(x) t^j`, monic of fixed degree in `t`.
///
/// `t_coefficients()[j]` holds `c_j(x)` as ascending rational coefficients in
/// `x`; `c_d = 1`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CharacteristicPolynomial {
    t_coefficients: Vec<Vec<Q>>,
}

/// Rejected characteristic-polynomial input.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CharacteristicPolynomialError {
    /// The polynomial has no positive degree in `t`.
    ConstantInT,
    /// The leading `t`-coefficient is not the constant one.
    NotMonicInT,
}

impl fmt::Display for CharacteristicPolynomialError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::ConstantInT => "the characteristic polynomial must have positive degree in t",
            Self::NotMonicInT => "the leading t-coefficient must be the constant 1",
        })
    }
}

impl std::error::Error for CharacteristicPolynomialError {}

impl CharacteristicPolynomial {
    /// Build from `t`-coefficients, each an ascending polynomial in `x`.
    ///
    /// Trailing zeros are removed in both variables. A leading coefficient that
    /// is a nonzero rational constant is normalized to one.
    pub fn new(t_coefficients: Vec<Vec<Q>>) -> Result<Self, CharacteristicPolynomialError> {
        let mut t_coefficients: Vec<Vec<Q>> = t_coefficients
            .into_iter()
            .map(|c| univariate::trimmed(&c))
            .collect();
        while t_coefficients.last().is_some_and(Vec::is_empty) {
            t_coefficients.pop();
        }
        if t_coefficients.len() < 2 {
            return Err(CharacteristicPolynomialError::ConstantInT);
        }
        let leading = t_coefficients.last().expect("positive degree");
        if leading.len() != 1 {
            return Err(CharacteristicPolynomialError::NotMonicInT);
        }
        if !leading[0].is_one() {
            let inverse = leading[0].recip();
            for c in &mut t_coefficients {
                *c = univariate::scale(c, &inverse);
            }
        }
        Ok(Self { t_coefficients })
    }

    /// Build from integer coefficients `[t-power][x-power]`.
    pub fn from_integer_coefficients(
        t_coefficients: &[Vec<i64>],
    ) -> Result<Self, CharacteristicPolynomialError> {
        Self::new(
            t_coefficients
                .iter()
                .map(|c| c.iter().map(|&v| Q::from_integer(v.into())).collect())
                .collect(),
        )
    }

    /// Degree `d` in `t`.
    pub fn degree(&self) -> usize {
        self.t_coefficients.len() - 1
    }

    /// The `t`-coefficients `c_0(x), …, c_d(x) = 1`.
    pub fn t_coefficients(&self) -> &[Vec<Q>] {
        &self.t_coefficients
    }

    /// Largest degree in `x` of a coefficient.
    pub fn x_degree(&self) -> usize {
        self.t_coefficients
            .iter()
            .filter_map(|c| univariate::degree(c))
            .max()
            .unwrap_or(0)
    }

    /// Number of factors `t` dividing `P` identically (`P = t^q Q`).
    pub fn structural_zero_order(&self) -> usize {
        self.t_coefficients
            .iter()
            .position(|c| !c.is_empty())
            .unwrap_or(0)
    }

    /// Whether every coefficient is a rational constant.
    pub fn is_constant_in_x(&self) -> bool {
        self.t_coefficients.iter().all(|c| c.len() <= 1)
    }

    /// `P(x, t) / t^q` for the structural zero order `q`.
    pub fn without_structural_zero_roots(&self) -> Self {
        let order = self.structural_zero_order();
        Self {
            t_coefficients: self.t_coefficients[order..].to_vec(),
        }
    }

    /// Coefficient `c_j` at a rational parameter value.
    pub fn specialize_at_rational(&self, x: &Q) -> Vec<Q> {
        let mut values: Vec<Q> = self
            .t_coefficients
            .iter()
            .map(|c| univariate::evaluate(c, x))
            .collect();
        univariate::trim(&mut values);
        values
    }
}

impl fmt::Display for CharacteristicPolynomial {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut first = true;
        for (power, coefficient) in self.t_coefficients.iter().enumerate().rev() {
            if coefficient.is_empty() {
                continue;
            }
            if !first {
                f.write_str(" + ")?;
            }
            first = false;
            let mut terms = Vec::new();
            for (x_power, c) in coefficient.iter().enumerate().rev() {
                if c.is_zero() {
                    continue;
                }
                terms.push(match x_power {
                    0 => format!("{c}"),
                    1 => format!("{c}*x"),
                    _ => format!("{c}*x^{x_power}"),
                });
            }
            let inner = terms.join(" + ");
            match power {
                0 => write!(f, "({inner})")?,
                1 => write!(f, "({inner})*t")?,
                _ => write!(f, "({inner})*t^{power}")?,
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
