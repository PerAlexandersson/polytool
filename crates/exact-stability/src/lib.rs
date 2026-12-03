//! Exact root counts for Gaussian-rational univariate polynomials.
//!
//! [`check_univariate_stability`] counts roots with multiplicity in an open
//! circular region, on its boundary, and outside. Coefficients are ascending;
//! trailing zeros are ignored. All decisions use rational arithmetic.
//!
//! Upper/lower half-plane stability means avoidance; left/right half-plane,
//! disk and exterior stability mean that every root lies strictly inside.
//! [`StabilityConvention`] allows either reading of the same exact counts.
//! The zero polynomial is stable by the avoidance convention but has no
//! finite root counts (`counts: None`) and fails the all-inside convention.
//!
//! [`parametric`] compiles Schur–Cohn disk conditions for polynomials whose
//! coefficients depend on real parameters into quantifier-free real formulas.
//! [`dominance`] uses them, together with exact structural theorems, to
//! decide whether some nonreal parameter gives a polynomial two or more
//! dominant roots (the spectral half of a Beraha–Kahane–Weiss argument).

pub mod dominance;
pub mod gaussian;
pub mod parametric;
pub mod parse;
pub mod univariate;

pub use exact_algebra::BigRational;
pub use gaussian::GaussianRational;
pub use univariate::mobius::{MobiusTransform, TransformedPolynomial};
pub use univariate::region::StabilityRegion;
pub use univariate::{
    check_univariate_stability, check_univariate_stability_with_checkpoint,
    check_univariate_stability_with_convention, RootCounts, StabilityCertificate,
    StabilityConvention, StabilityError, StabilityMethod, StabilityReport,
};
