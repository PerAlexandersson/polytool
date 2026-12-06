//! Exact arithmetic kernels independent of consumer polynomial and combinatorial types.
//!
//! Matrices use rows of `BigInt` or `BigRational` entries. Dense solvers retain
//! exact fraction-free elimination and rational fallbacks; reconstruction APIs
//! require explicit mathematical bounds and return typed errors. Sparse Gröbner
//! kernels accept a borrowed consumer representation or the owned rational type.

#![doc = include_str!("../README.md")]

pub mod binomial;
pub mod chinese_remainder;
pub mod coefficient_ring;
pub mod denominators;
pub mod dense_modular;
mod error;
pub mod factorial;
pub mod groebner;
pub mod inertia;
pub mod integer_elimination;
pub mod integer_polynomial;
pub mod linear_systems;
pub mod modular_arithmetic;
pub mod multimodular;
mod multimodular_elimination;
pub mod nonnegative_matrix_product;
pub mod parallel;
pub mod polynomial_product;
pub mod primes;
pub mod rational;
pub mod rational_polynomial;
pub mod rational_reconstruction;
pub mod sparse_modular;
pub mod vec_poly;

#[doc(hidden)]
pub mod test_random;

pub use dense_modular::modular_leading_principal_minors_bigint;
pub use error::LimitExceededError;
pub use linear_systems::{
    rational_kernel_with_certificate, solve_full_rank_square_linear_system, solve_linear_system,
    solve_linear_system_with_rank, LinearSystemSolution, RationalKernel, RationalKernelError,
    RationalKernelLimits,
};
pub use multimodular_elimination::{
    set_reduction_profiling, take_reduction_profiles, ReductionCallProfile,
};
pub use num_rational::BigRational;
type Q = BigRational;

#[cfg(test)]
mod differential_tests;
#[cfg(test)]
mod test_support;
