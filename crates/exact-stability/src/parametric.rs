//! Schur–Cohn disk predicates for polynomials whose coefficients depend
//! polynomially on real parameters, compiled to quantifier-free formulas.
//!
//! [`SparseIntegerPolynomial`] holds integer polynomials in at most four real
//! variables; [`SparseGaussianPolynomial`] pairs a real and an imaginary part.
//! [`schur`] builds the polynomial Schur matrix of a univariate polynomial
//! with such coefficients and its leading minors with the squared radius `R`
//! kept as an indeterminate. [`closed_disk_formula`] and
//! [`simple_boundary_closed_disk_formula`] turn the minors into finite sign
//! chains (no infinitesimal variable is emitted):
//!
//! * closed disk: all roots satisfy `|λ|² ≤ R`, exactly when every minor
//!   `D_k` is positive just to the right of `R`;
//! * closed disk with simple boundary roots (`R > 0`): in every row
//!   `E_{k,0}, …, E_{k,k}` of the first-order perturbation the first nonzero
//!   coefficient is positive.
//!
//! [`formula`] provides the shared-polynomial formula type with exact
//! evaluation at rational points and SMT-LIB export.

pub mod complex;
pub mod formula;
pub mod polynomial;
pub mod schur;
pub mod solver;

pub use complex::SparseGaussianPolynomial;
pub use formula::{FormulaBuilder, RealFormula, RealQuery, RealQueryStatistics, SignCondition};
pub use polynomial::{SparseIntegerPolynomial, MAXIMUM_VARIABLES};

use std::fmt;

/// Size limits for symbolic constructions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ConstructionLimits {
    /// Largest number of terms allowed in any intermediate polynomial.
    pub maximum_terms: usize,
}

impl Default for ConstructionLimits {
    fn default() -> Self {
        Self {
            maximum_terms: 200_000,
        }
    }
}

impl ConstructionLimits {
    fn check(&self, polynomial: &SparseIntegerPolynomial) -> Result<(), ConstructionError> {
        if polynomial.term_count() > self.maximum_terms {
            Err(ConstructionError::TermLimitExceeded {
                terms: polynomial.term_count(),
                limit: self.maximum_terms,
            })
        } else {
            Ok(())
        }
    }
}

/// Failure of a symbolic construction; never a mathematical verdict.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ConstructionError {
    /// An intermediate polynomial exceeded [`ConstructionLimits::maximum_terms`].
    TermLimitExceeded {
        /// Terms of the offending polynomial.
        terms: usize,
        /// Configured limit.
        limit: usize,
    },
    /// The caller's cooperative checkpoint expired.
    TimeLimitExceeded,
    /// A leading minor is the zero polynomial, so unpivoted elimination stops.
    SingularLeadingMinor {
        /// Order of the vanishing minor.
        size: usize,
    },
    /// A diagonal pivot had a nonzero imaginary part (internal error).
    NonHermitianPivot {
        /// Order of the minor.
        size: usize,
    },
    /// An exact division left a remainder (internal error).
    InexactDivision,
}

impl fmt::Display for ConstructionError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::TermLimitExceeded { terms, limit } => {
                write!(
                    f,
                    "intermediate polynomial has {terms} terms (limit {limit})"
                )
            }
            Self::TimeLimitExceeded => f.write_str("construction time limit exceeded"),
            Self::SingularLeadingMinor { size } => {
                write!(f, "leading minor of order {size} is identically zero")
            }
            Self::NonHermitianPivot { size } => {
                write!(f, "pivot of order {size} is not real (internal error)")
            }
            Self::InexactDivision => {
                f.write_str("exact division left a remainder (internal error)")
            }
        }
    }
}

impl std::error::Error for ConstructionError {}

/// `∧_k RightPositive(D_k, R)`: every root of the polynomial with radial
/// minors `minors` satisfies `|λ|² ≤ R` (for `R ≥ 0`).
///
/// `RightPositive(p, R)` holds when the first nonzero Taylor coefficient of
/// `p` at `R` in the squared-radius slot is positive.
pub fn closed_disk_formula(
    builder: &mut FormulaBuilder,
    minors: &[SparseIntegerPolynomial],
    squared_radius: usize,
) -> RealFormula {
    let chains: Vec<RealFormula> = minors
        .iter()
        .map(|minor| builder.first_nonzero_positive(&minor.taylor_coefficients(squared_radius)))
        .collect();
    builder.and(chains)
}

/// Same as [`closed_disk_formula`], with `R` replaced by an integer value
/// after the Taylor expansion (used for the unit disk).
pub fn closed_disk_formula_at(
    builder: &mut FormulaBuilder,
    minors: &[SparseIntegerPolynomial],
    squared_radius: usize,
    value: &num_bigint::BigInt,
) -> RealFormula {
    let chains: Vec<RealFormula> = minors
        .iter()
        .map(|minor| {
            let coefficients: Vec<SparseIntegerPolynomial> = minor
                .taylor_coefficients(squared_radius)
                .iter()
                .map(|c| c.substitute_integer(squared_radius, value))
                .collect();
            builder.first_nonzero_positive(&coefficients)
        })
        .collect();
    builder.and(chains)
}

/// For `R > 0`: all roots in the closed disk `|λ|² ≤ R` and every root on its
/// boundary simple, from the first-order rows `E_{k,0..k}`.
pub fn simple_boundary_closed_disk_formula(
    builder: &mut FormulaBuilder,
    rows: &[Vec<SparseIntegerPolynomial>],
) -> RealFormula {
    let chains: Vec<RealFormula> = rows
        .iter()
        .map(|row| builder.first_nonzero_positive(row))
        .collect();
    builder.and(chains)
}

#[cfg(test)]
mod tests;
