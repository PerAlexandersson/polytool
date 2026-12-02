//! Linear algebra over exact rationals (BigInt/BigRational).
//!
//! Provides fraction-free Bareiss elimination, Gaussian elimination, positive
//! definiteness checks, determinants, exact characteristic polynomials
//! ([`characteristic_polynomial_bigint`]) and closed-walk counts
//! ([`closed_walk_counts_bigint`]), linear system solving, and total
//! non-negativity (TNN) checking.  The exact linear systems and kernels eliminate
//! on integer rows (a fraction-free Gauss-Jordan or Bareiss update) rather than
//! on reduced rational entries.
//!
//! # Total non-negativity
//!
//! A matrix is *totally non-negative* (TNN) if every minor (determinant of every
//! square submatrix) is non-negative. The brute-force check
//! ([`check_total_positivity`]) enumerates all submatrices up to a given size,
//! which is exponential. The Neville elimination method ([`check_totally_nonnegative_neville`])
//! checks TNN for *all* minors in O(n²m) time by performing adjacent-row
//! subtraction and verifying that no entry becomes negative.

// The implementation lives in private submodules; everything public is
// re-exported below at its historical `linalg::*` path.
mod definiteness;
mod determinants;
#[cfg(test)]
mod integer_elimination;
mod linear_systems;
mod modular;
mod sparse_modular;
#[cfg(test)]
mod test_support;
mod total_positivity;

pub use definiteness::{
    is_positive_definite, is_positive_definite_bareiss, is_positive_definite_modular,
    is_positive_semidefinite, MODULAR_POSITIVE_DEFINITE_DIMENSION_THRESHOLD,
};
pub use determinants::{
    bareiss_determinant_bigint, bareiss_determinant_polynomial_bigint,
    bareiss_leading_principal_minors_bigint, bareiss_leading_principal_minors_polynomial_bigint,
    characteristic_polynomial_bigint, closed_walk_counts_bigint, determinant,
};
#[doc(hidden)]
pub use linear_systems::solve_integer_fit_system;
#[doc(inline)]
pub use linear_systems::{
    rational_kernel_with_certificate, solve_full_rank_square_linear_system, solve_linear_system,
    solve_linear_system_with_rank, LinearSystemSolution, RationalKernel, RationalKernelError,
    RationalKernelLimits,
};
#[doc(inline)]
pub use modular::modular_leading_principal_minors_bigint;
#[allow(deprecated)]
pub use sparse_modular::sparse_modular_linear_system_consistent;
pub use sparse_modular::{
    is_sparse_modular_linear_system_consistent, sparse_modular_linear_system_consistency,
    sparse_modular_linear_system_consistency_with_options, sparse_modular_linear_system_solution,
    SparseModEliminationError, SparseModEliminationOptions, SparseModEliminationResult,
    SparseModEliminationStats, SparseModRow, SparseModRowError, SparseModRowOrder,
};
#[doc(hidden)]
pub use sparse_modular::{
    sparse_modular_linear_system_consistency_prime_unchecked_with_solution_mode,
    SparseModSolutionMode,
};
#[allow(deprecated)]
pub use total_positivity::{
    check_tnn_neville, check_tnn_neville_bigint, is_tnn, is_totally_nonnegative,
};
pub use total_positivity::{
    check_total_positivity, check_total_positivity_bigint, check_totally_nonnegative_neville,
    check_totally_nonnegative_neville_bigint, is_totally_nonnegative_by_minors,
    is_totally_nonnegative_neville, TotalPositivityError,
};

/// Thread-local control for exercising the extracted rational fallback paths.
#[cfg(feature = "test-hooks")]
#[doc(inline)]
pub use exact_algebra::integer_elimination::ForcedFallback;

type Q = crate::BigRational;

#[cfg(all(test, feature = "test-hooks"))]
mod extracted_test_hooks {
    use super::{solve_linear_system, ForcedFallback, Q};

    #[test]
    fn fallback_hook_reexport_preserves_exact_solutions() {
        let a = vec![vec![Q::from_integer(3.into())]];
        let b = vec![Q::from_integer(2.into())];
        let _guard = ForcedFallback::engage();
        assert_eq!(
            solve_linear_system(&a, &b),
            Some(vec![Q::new(2.into(), 3.into())])
        );
    }
}
