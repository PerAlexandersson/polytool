//! Combinatorial certificates of Polytool.
//!
//! Total nonnegativity and planar networks ([`tnn_network`], [`pf_network`],
//! [`left_production`], [`interlacing_matrix`]), Brenti strip digraphs ([`brenti_sequence`],
//! [`brenti_recognition`]), cyclic sieving ([`cyclic_sieving`]) and h*-vector inequalities
//! ([`hstar_inequalities`]). These are leaf topics built on `polytool-core`; most users depend
//! on the `polytool` facade, which re-exports them at the same paths.

// The core, for paths such as `crate::vec_poly` inside this crate (not re-exported).
#[allow(unused_imports)]
use polytool_core::*;

pub mod brenti_recognition;
pub mod brenti_sequence;
pub mod cyclic_sieving;
pub mod hstar_inequalities;
pub mod interlacing_matrix;
pub mod left_production;
pub mod pf_network;
pub mod tnn_network;
pub use brenti_recognition::{
    recognize_brenti_strip_digraph, BrentiRecognition, BrentiRecognitionError,
    BrentiRecognitionOptions, BrentiWeightDomain,
};
#[allow(deprecated)]
pub use brenti_sequence::BrentiError;
pub use brenti_sequence::{
    build_brenti_sequence_certificate, BrentiCertificateError, BrentiEdge,
    BrentiSequenceCertificate, BrentiStripDigraph,
};
#[allow(deprecated)]
pub use cyclic_sieving::cyclic_sieving_check_orbit_sizes;
pub use cyclic_sieving::{
    bicyclic_sieving_report_bigint, check_cyclic_sieving_orbit_sizes,
    cyclic_sieving_orbit_decomposition_bigint, cyclic_sieving_report_bigint,
    cyclic_sieving_sequence_reports_bigint, cyclotomic_polynomial_bigint,
    fixed_points_from_orbit_counts, fixed_points_from_orbit_sizes, orbit_counts_from_fixed_points,
    orbit_counts_from_orbit_sizes, reduce_modulo_cyclic_bigint, root_of_unity_evaluation_bigint,
    BicyclicSievingReport, CyclicSievingError, CyclicSievingPowerCheck, CyclicSievingReport,
    CyclicSievingSequenceItem, OrbitDecomposition, OrbitSizeEntry, OrbitSizesCheck,
    RejectedCyclicSievingOrder, ResidueClass, RootOfUnityEvaluation, BICYCLIC_MAX_GROUP_SIZE,
    CYCLIC_SIEVING_MAX_ORDER,
};
pub use hstar_inequalities::{
    hstar_inequality_report_bigint, HStarInequalityCheck, HStarInequalityReport,
    HSTAR_INEQUALITIES_MAX_DIMENSION,
};
#[allow(deprecated)]
pub use interlacing_matrix::{
    check_lace_sequence_total_nonnegative_i64, check_lace_tnn_neville_bigint,
    check_lace_tnn_neville_i64, check_lace_total_nonnegative_i64,
    is_lace_sequence_totally_nonnegative_i64, is_lace_totally_nonnegative_i64,
};
pub use interlacing_matrix::{
    check_lace_sequence_totally_nonnegative_by_minors_i64,
    check_lace_totally_nonnegative_by_minors_i64, check_lace_totally_nonnegative_neville_bigint,
    check_lace_totally_nonnegative_neville_i64, is_lace_sequence_totally_nonnegative_by_minors_i64,
    is_lace_totally_nonnegative_by_minors_i64, lace_matrix, lace_matrix_bigint, lace_matrix_i64,
    lace_matrix_sequence, lace_matrix_sequence_bigint, lace_matrix_sequence_i64,
    InterlacingMatrixError, MAX_LACE_DIMENSION,
};
pub use left_production::{
    check_left_production_matrix, left_production_matrix, LeftProductionCertificate,
    LeftProductionError, LeftProductionReport,
};
pub use pf_network::{
    build_pf_rows_certificate, recognize_pf_network, HeightInvariantNetwork, PfNetworkError,
    PfNetworkOptions, PfNetworkRecognition, PfNetworkRecognitionError, PfRowsCertificate, PfStep,
    PfStepType,
};
#[allow(deprecated)]
pub use tnn_network::{
    build_tnn_certificate_from_monic_polynomials, check_lower_unitriangular_tnn,
    reconstruct_canonical_tnn_network, CanonicalTnnProof,
};
pub use tnn_network::{
    build_totally_nonnegative_certificate_from_monic_polynomials, chain_polynomials_bigint,
    chain_polynomials_rational, check_chain_polynomials_bigint,
    check_lower_unitriangular_totally_nonnegative, coefficient_matrix_from_monic_polynomials,
    evaluate_path_matrix, lower_triangular_rows_from_square,
    reconstruct_canonical_totally_nonnegative_network, verify_path_matrix_certificate,
    CanonicalPlanarNetwork, CanonicalTotallyNonnegativeProof, ChainPolynomialReport, NegativeMinor,
    NetworkError,
};
