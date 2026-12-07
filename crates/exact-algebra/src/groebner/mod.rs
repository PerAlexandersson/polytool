//! Sparse commutative Gröbner bases over exact coefficient fields.
//!
//! [`SparsePolynomial`] borrows a consumer's term map, avoiding conversions in
//! normal-form loops. [`Polynomial`] supplies an owned representation and
//! [`RationalField`] supplies arbitrary-precision rational coefficients.
//! Variables are zero-indexed; exponent vectors have fixed length and terms
//! are sparse. [`reduced_groebner_basis`] returns descending leading terms.
//! Computation is intended for small systems. The bounded rational lex policy
//! shares a mutable subtraction budget across calls. Matrix reduction
//! uses shared symbolic reducer rows, followed by scalar verification/fallback;
//! it is not a full F4 implementation.

use num_rational::BigRational;
use std::collections::BTreeMap;
use std::fmt::Debug;
use std::ops::{Add, Sub};

mod buchberger;
mod budget;
mod certified_modular;
mod division;
mod monomial_order;

pub use buchberger::*;
pub use budget::{GroebnerBudget, GroebnerError};
pub use certified_modular::*;
pub use division::*;
pub use monomial_order::*;

pub use crate::coefficient_ring::{CoeffRing as CoefficientRing, FieldRing as ExactField};

/// Coefficient type associated with a sparse polynomial representation.
pub type Coefficient<P> = <P as SparsePolynomial>::Field;

/// Representation contract for sparse polynomials without arithmetic adapters.
///
/// Maps contain only nonzero coefficients and fixed-length exponent vectors;
/// map iteration is ascending lexicographic order. Implementations of `Add` and
/// `Sub` must preserve those invariants and reject mismatched variable counts.
pub trait SparsePolynomial: Clone + Debug + Eq + Add<Output = Self> + Sub<Output = Self> {
    /// Coefficient type; field algorithms additionally require [`ExactField`].
    type Field: CoefficientRing;
    /// Number of variables, including for zero polynomials.
    fn variable_count(&self) -> usize;
    /// Borrow the nonzero terms, indexed by exponent vectors.
    fn terms(&self) -> &BTreeMap<Vec<u32>, Coefficient<Self>>;
    /// Construct zero in a specified ambient ring.
    fn zero(num_vars: usize) -> Self;
    /// Construct from sparse terms, removing zeros.
    ///
    /// # Panics
    ///
    /// Panics if an exponent vector has length different from `num_vars`.
    fn from_terms(num_vars: usize, terms: BTreeMap<Vec<u32>, Coefficient<Self>>) -> Self;
    /// Construct a single term.
    ///
    /// # Panics
    ///
    /// Panics if the exponent vector has length different from `num_vars`.
    fn monomial(num_vars: usize, exponents: Vec<u32>, coefficient: Coefficient<Self>) -> Self {
        Self::from_terms(num_vars, BTreeMap::from([(exponents, coefficient)]))
    }
    /// Whether there are no nonzero terms.
    fn is_zero(&self) -> bool {
        self.terms().is_empty()
    }
    /// Multiply every coefficient by a scalar.
    fn scale(&self, coefficient: &Coefficient<Self>) -> Self {
        Self::from_terms(
            self.variable_count(),
            self.terms()
                .iter()
                .map(|(m, c)| (m.clone(), c.clone() * coefficient.clone()))
                .collect(),
        )
    }
}

/// Arbitrary-precision rational coefficients for an owned sparse polynomial.
pub type RationalField = BigRational;

/// An owned sparse polynomial over a coefficient ring.
///
/// Use the [`SparsePolynomial`] constructors and accessors. For example:
/// ```
/// use exact_algebra::groebner::{Polynomial, RationalField, SparsePolynomial,
///     MonomialOrder, reduced_groebner_basis};
/// let x = Polynomial::<RationalField>::monomial(1, vec![1], num_rational::BigRational::from_integer(1.into()));
/// assert_eq!(reduced_groebner_basis(&[x.clone(), x.clone()], MonomialOrder::Lex), vec![x]);
/// ```
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Polynomial<F: CoefficientRing> {
    num_vars: usize,
    terms: BTreeMap<Vec<u32>, F>,
}
impl<F: CoefficientRing> Polynomial<F> {
    /// Add one term, removing its entry if coefficients cancel.
    ///
    /// # Panics
    ///
    /// Panics if the exponent vector has the wrong length or bounded coefficients overflow.
    pub fn add_term(&mut self, monomial: Vec<u32>, coefficient: &F) {
        assert_eq!(
            monomial.len(),
            self.num_vars,
            "monomial has wrong number of variables"
        );
        let value =
            self.terms.get(&monomial).cloned().unwrap_or_else(F::zero) + coefficient.clone();
        if F::is_zero(&value) {
            self.terms.remove(&monomial);
        } else {
            self.terms.insert(monomial, value);
        }
    }
}
impl<F: CoefficientRing> SparsePolynomial for Polynomial<F> {
    type Field = F;
    fn variable_count(&self) -> usize {
        self.num_vars
    }
    fn terms(&self) -> &BTreeMap<Vec<u32>, F> {
        &self.terms
    }
    fn zero(num_vars: usize) -> Self {
        Self {
            num_vars,
            terms: BTreeMap::new(),
        }
    }
    fn from_terms(num_vars: usize, mut terms: BTreeMap<Vec<u32>, F>) -> Self {
        assert!(
            terms.keys().all(|e| e.len() == num_vars),
            "all exponent vectors must have length num_vars"
        );
        terms.retain(|_, c| !F::is_zero(c));
        Self { num_vars, terms }
    }
}
impl<F: CoefficientRing> Add for Polynomial<F> {
    type Output = Self;
    fn add(mut self, rhs: Self) -> Self {
        assert_eq!(
            self.num_vars, rhs.num_vars,
            "polynomials have different rings"
        );
        for (m, c) in rhs.terms {
            let coefficient = self.terms.get(&m).cloned().unwrap_or_else(F::zero) + c;
            if F::is_zero(&coefficient) {
                self.terms.remove(&m);
            } else {
                self.terms.insert(m, coefficient);
            }
        }
        self
    }
}
impl<F: CoefficientRing> Sub for Polynomial<F> {
    type Output = Self;
    fn sub(mut self, rhs: Self) -> Self {
        assert_eq!(
            self.num_vars, rhs.num_vars,
            "polynomials have different rings"
        );
        for (m, c) in rhs.terms {
            let coefficient = self.terms.get(&m).cloned().unwrap_or_else(F::zero) - c;
            if F::is_zero(&coefficient) {
                self.terms.remove(&m);
            } else {
                self.terms.insert(m, coefficient);
            }
        }
        self
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod bounded_tests;
