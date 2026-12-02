//! Core of Polytool: exact univariate polynomials and the general methods built on them.
//!
//! Real-rootedness, interlacing, root counting and isolation, factorization, exact linear
//! algebra, coefficient inequalities, standard polynomial sequences, power series, exact
//! encodings, and the recurrence model ([`recurrence`]: recurrence types, evaluation,
//! verification, display and JSON). The searches and proof routes built on top live in
//! `polytool-recurrence` and `polytool-proofs`; most users depend on the `polytool` facade,
//! which re-exports every layer.

pub mod basis;
pub mod coefficient_tests;
pub mod complex_roots;
pub mod decomposition;
pub mod digest;
pub mod exact_binary;
pub mod exact_encoding;
pub mod factorization;
pub mod family_check;
pub mod hurwitz;
pub mod index_real_rootedness;
pub mod integer_range_sign;
pub mod linalg;
pub mod numeric;
pub mod parallel;
pub mod polynomial;
pub mod stability;
pub mod sturm;
pub mod sturm_cf;
pub mod vec_poly;

pub use linalg::{
    bareiss_determinant_bigint, bareiss_determinant_polynomial_bigint,
    bareiss_leading_principal_minors_bigint, bareiss_leading_principal_minors_polynomial_bigint,
    check_total_positivity, check_total_positivity_bigint, check_totally_nonnegative_neville,
    check_totally_nonnegative_neville_bigint, determinant, is_positive_definite,
    is_positive_definite_bareiss, is_positive_definite_modular, is_positive_semidefinite,
    is_sparse_modular_linear_system_consistent, is_totally_nonnegative_by_minors,
    is_totally_nonnegative_neville, modular_leading_principal_minors_bigint,
    sparse_modular_linear_system_consistency,
    sparse_modular_linear_system_consistency_with_options, sparse_modular_linear_system_solution,
    SparseModEliminationError, SparseModEliminationOptions, SparseModEliminationResult,
    SparseModEliminationStats, SparseModRow, SparseModRowError, SparseModRowOrder,
    TotalPositivityError, MODULAR_POSITIVE_DEFINITE_DIMENSION_THRESHOLD,
};
#[allow(deprecated)]
pub use linalg::{
    check_tnn_neville, check_tnn_neville_bigint, is_tnn, is_totally_nonnegative,
    sparse_modular_linear_system_consistent,
};

/// Exact labelled-block exponential families, streaming checks and proof routes.
pub mod exponential_rows;
pub mod parse;
/// Exact truncated rational series and bounded formal expression language.
pub mod power_series;
pub mod real_rooted_enumeration;
pub mod real_rootedness;
pub mod root_count;
pub mod sequences;
pub use exponential_rows::{check_exponential_rows, BlockWeightSpec, ExponentialFamily};

pub use basis::{
    analyze_magic_basis_bigint, analyze_magic_basis_i64, bernstein_basis_bigint,
    bernstein_basis_coordinates, bernstein_basis_coordinates_bigint,
    bernstein_basis_coordinates_i64, coordinates_in_basis, coordinates_in_basis_bigint,
    coordinates_in_basis_i64, is_magic_positive_bigint, is_magic_positive_i64, magic_basis,
    magic_basis_coordinates_bigint, magic_basis_coordinates_i64, BasisError, MagicBasisAnalysis,
};
pub use coefficient_tests::{
    coefficient_test_report_bigint, kurtz_condition_report_bigint, newton_inequality_report_bigint,
    CoefficientCriterionReport, CoefficientInequalityCheck, CoefficientTestReport,
};
#[allow(deprecated)]
pub use decomposition::SymmetricDecompositionAnalysisBigInt;
pub use decomposition::{
    analyze_symmetric_decomposition_bigint, analyze_symmetric_decomposition_i64, f_polynomial,
    f_polynomial_i64, is_alternatingly_increasing, is_alternatingly_increasing_bigint,
    r_decomposition, r_decomposition_i64, r_transform, r_transform_i64,
    SymmetricDecompositionAnalysis,
};
pub use hurwitz::{hurwitz_leading_minors_bigint, hurwitz_matrix_bigint, is_hurwitz_stable_bigint};
pub use integer_range_sign::{
    decide_index_polynomial_sign, decide_index_rational_function_sign,
    decide_index_rational_function_sign_with_budget, IndexRootCell, IndexSign, IndexSignBudget,
    IndexSignCertificate, IndexSignCertificateError, IndexSignCondition, IndexSignDecision,
    IndexSignMethod, IndexSignSample, IntegerRange,
};
/// Exact rational number type (`Ratio<BigInt>`) used throughout the crate; the
/// modules that expose it (`basis`, `decomposition`, `recurrence`,
/// `tnn_network`) re-export this one definition.
pub use num_rational::BigRational;
pub use parse::{
    parse_polynomial, parse_polynomial_bigint, parse_polynomials, parse_polynomials_bigint,
    ParsePolynomialError, MAX_POLYNOMIAL_COEFFICIENTS, MAX_POLYNOMIAL_INPUT_BYTES,
};
pub use polynomial::{CoeffRing, FieldRing, Polynomial};
pub use real_rooted_enumeration::{
    enumerate_real_rooted_integer_polynomials_bigint,
    real_rooted_antiderivative_constant_multiples_bigint,
    real_rooted_antiderivative_integer_constants_bigint, AntiderivativeIntervalError,
    InclusiveIntegerRange, RealRootedEnumerationError, RealRootedEnumerationLimit,
    RealRootedEnumerationOptions, RealRootedEnumerationResult, RealRootedEnumerationStats,
    RealRootedEnumerationStatus,
};
pub use real_rootedness::{
    approximate_real_roots,
    approximate_real_roots_bigint_coeffs,
    // Bézout matrix directly
    bezout_matrix,
    bezout_matrix_bigint_coeffs,
    bezoutian_bigint_coeffs,
    check_interlacing,
    check_interlacing_bigint_coeffs,
    check_interlacing_sturm,
    check_weak_interlacing,
    check_weak_interlacing_bigint_coeffs,
    discriminant,
    // Ehrhart polynomial <-> h*-vector
    discriminant_bigint_coeffs,
    ehrhart_to_hstar,
    ehrhart_to_hstar_bigint,
    ehrhart_to_hstar_with_denominator,
    // Display
    format_poly,
    format_poly_bigint_coeffs,
    format_poly_bigint_var,
    format_poly_var,
    gamma_coefficients,
    gamma_coefficients_bigint_coeffs,
    gamma_coefficients_ignoring_initial_zeros,
    gamma_coefficients_ignoring_initial_zeros_bigint_coeffs,
    // Concavity and symmetry
    has_simple_roots,
    has_simple_roots_bigint_coeffs,
    hermite_biehler_parts,
    hermite_matrix_bigint_coeffs,
    hstar_to_ehrhart,
    hstar_to_ehrhart_bigint_coeffs,
    // Undirected interlacing
    interlaces_either_order,
    interlaces_either_order_bigint_coeffs,
    is_gamma_positive,
    is_gamma_positive_bigint_coeffs,
    is_gamma_positive_ignoring_initial_zeros,
    is_gamma_positive_ignoring_initial_zeros_bigint_coeffs,
    is_log_concave,
    is_log_concave_bigint_coeffs,
    is_palindromic,
    is_palindromic_bigint_coeffs,
    is_palindromic_ignoring_initial_zeros,
    is_palindromic_ignoring_initial_zeros_bigint_coeffs,
    // Default methods and explicit Bézout path
    is_real_rooted,
    is_real_rooted_bezout_bigint_coeffs,
    is_real_rooted_bezout_squarefree,
    is_real_rooted_bezout_squarefree_bigint_coeffs,
    is_real_rooted_bigint_coeffs,
    is_real_rooted_hermite,
    is_real_rooted_hermite_bigint_coeffs,
    // Sturm-chain methods (slower, but can isolate roots)
    is_real_rooted_sturm,
    is_real_rooted_sturm_bigint_coeffs,
    is_strictly_real_rooted_bezout,
    is_strictly_real_rooted_bezout_bigint_coeffs,
    is_strictly_real_rooted_hermite,
    is_strictly_real_rooted_hermite_bigint_coeffs,
    is_ultra_log_concave,
    is_ultra_log_concave_bigint_coeffs,
    is_ultra_log_concave_infinite,
    is_ultra_log_concave_infinite_bigint_coeffs,
    is_ultra_log_concave_of_degree,
    is_ultra_log_concave_of_degree_bigint_coeffs,
    is_unimodal,
    is_unimodal_bigint_coeffs,
    // Resultant and discriminant
    resultant,
    resultant_bigint_coeffs,
    squarefree_part_bigint_coeffs,
    stapledon_decomposition,
    stapledon_decomposition_bigint_coeffs,
    strip_initial_zeros,
    strip_initial_zeros_bigint_coeffs,
    sylvester_matrix,
};
pub use real_rootedness::{
    check_interlacing_bezout, check_weak_interlacing_bezout, is_real_rooted_bezout,
};
#[allow(deprecated)]
pub use real_rootedness::{ehrhart_to_hstar_with_denom, real_roots};
pub use root_count::{
    bigint_coeffs_to_i64, count_positive_roots_prs_bigint_coeffs,
    count_positive_roots_uspensky_bigint_coeffs, count_real_roots_prs_bigint_coeffs,
    count_real_roots_uspensky_bigint_coeffs, count_root_signs_prs_bigint_coeffs,
    is_real_rooted_fast_bigint_coeffs, is_real_rooted_fast_i64,
    is_real_rooted_one_signed_bigint_coeffs, is_real_rooted_prs_bigint_coeffs,
    is_real_rooted_uspensky_bigint_coeffs, is_real_rooted_uspensky_i64,
    primitive_sturm_max_coefficient_bits, satisfies_kurtz_condition_bigint_coeffs,
    satisfies_newton_inequalities_bigint_coeffs, squarefree_degree_bigint_coeffs,
    tarski_query_prs_bigint_coeffs, RootSignCounts,
};
#[allow(deprecated)]
pub use root_count::{satisfies_kurtz_condition_bigint, satisfies_newton_inequalities_bigint};
pub use sturm_cf::{
    check_sturm_continued_fraction_certificate,
    check_sturm_continued_fraction_certificate_with_options, SturmContinuedFractionError,
    SturmContinuedFractionOptions, SturmContinuedFractionSummary,
};
pub mod recurrence;
