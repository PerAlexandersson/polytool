//! Dense univariate polynomial toolkit for combinatorial research.
//!
//! [`digest`] provides content fingerprints. Discovery reports expose a compact
//! [`recurrence::RecurrenceProofDiscoveryReport::summary`] alongside full evidence.
//!
//! Provides [`Polynomial<C>`] with generic coefficients, plus specialized routines
//! for real-rootedness, interlacing, gamma-positivity, Stapledon decomposition, resultants, Ehrhart theory,
//! recurrence search, and standard polynomial sequences — all with exact arithmetic.
//!
//! # Quick start
//!
//! Most property-checking functions accept `&[i64]` coefficient vectors in ascending
//! degree order (`coeffs[i]` = coefficient of t^i):
//!
//! ```
//! use polytool::*;
//!
//! // Eulerian polynomial A_4(t) = 1 + 11t + 11t^2 + t^3
//! assert!(is_real_rooted(&[1, 11, 11, 1]));     // exact default path
//! assert!(is_palindromic(&[1, 11, 11, 1]));
//! assert!(is_gamma_positive(&[1, 11, 11, 1]));   // gamma = [1, 8]
//!
//! // Strict interlacing (degree diff = 1, Bézout-based)
//! assert_eq!(check_interlacing(&[8, -6, 1], &[-15, 23, -9, 1]), Some(true));
//! ```
//!
//! For polynomial arithmetic, use [`Polynomial<C>`]:
//!
//! ```
//! use polytool::Polynomial;
//!
//! let p = Polynomial::<i64>::from_i64_coeffs(&[1, 1]); // 1 + t
//! let q = p.clone() * p.clone(); // 1 + 2t + t^2
//! assert_eq!(format!("{}", q), "1 + 2t + t^2");
//! assert!(q.is_palindromic());
//! ```
//!
//! # API conventions
//!
//! Coefficient vectors are always in ascending degree order. Public `i64`
//! functions are ergonomic wrappers around exact integer implementations where
//! practical; use the `*_bigint_coeffs` variants when coefficients may exceed
//! `i64`.
//!
//! Interlacing checks return `Option<bool>` because the degree relation is part
//! of the contract. `Some(true)` and `Some(false)` mean the degree relation is
//! valid and the property was decided exactly; `None` means the input degrees
//! are not valid for that directed interlacing test. For the undirected
//! question "do these two polynomials interlace in some order?", use
//! [`interlaces_either_order`], which returns a plain `bool`.
//!
//! ```
//! use num_bigint::BigInt;
//! use polytool::check_interlacing_bigint_coeffs;
//!
//! let center = BigInt::from(10).pow(20);
//! let f = vec![-&center, BigInt::from(1)]; // t - center
//! let g = vec![
//!     (&center - 1u32) * (&center + 1u32),
//!     -BigInt::from(2) * &center,
//!     BigInt::from(1),
//! ]; // (t - center + 1)(t - center - 1)
//! assert_eq!(check_interlacing_bigint_coeffs(&f, &g), Some(true));
//! ```
//!
//! # Modules
//!
//! - [`digest`] — shared SHA-256 content and provenance fingerprints
//!   (one-shot and incremental)
//! - [`exact_encoding`] — canonical decimal, hexadecimal (`-0x1f`) and
//!   sign-magnitude byte codecs for exact integers and rationals, with strict
//!   parsers and bit limits
//! - [`exact_binary`] — a strict deterministic CBOR subset for exact values
//!   (integers, rationals, polynomials, maps), streaming containers of typed
//!   records with a digest trailer, streaming rows, and JSON mirrors of the
//!   CLI's rows documents (`doc/binary-format.md`)
//! - [`rows_document`] — streaming writers of the CLI's rows documents
//!   (`polytool.oeis-rows.v1`, `polytool.recurrence-rows.v1`) as JSON or
//!   exact binary containers, for tools that call polytool in process
//!   (`doc/library.md`, "Using polytool from another Rust tool")
//! - [`row_checks`] — exact property verdicts, real-rootedness, consecutive
//!   interlacing and interlacing profiles of many integer rows at once
//! - [`polynomial`] — `Polynomial<C>` with `CoeffRing`/`FieldRing` traits, arithmetic,
//!   derivative, evaluate, shift, reverse, dilate, GCD, division, Lagrange interpolation
//! - [`vec_poly`] — Arithmetic on plain coefficient vectors `&[C]`, generic
//!   over [`CoeffRing`]: add/sub/mul, powers, composition, derivative,
//!   reversal, Wronskian, polynomial-matrix permanent
//! - [`numeric`] — Exact binomials, factorials, falling factorials,
//!   multinomials, and a checked `u128` binomial
//! - [`linalg`] — Exact linear algebra: fraction-free Bareiss elimination,
//!   modular/CRT determinant reconstruction, Gaussian elimination over ℚ,
//!   sparse finite-field consistency/solution checks, positive
//!   definiteness/semi-definiteness, determinants, linear system solving, total
//!   non-negativity via Neville elimination
//! - [`real_rootedness`] — exact real-rootedness wrappers, Bézout/Hermite
//!   comparison paths, strict/weak interlacing (including same-degree via
//!   Cauchy bound reduction), log-concavity, ultra-log-concavity, palindromic
//!   check, gamma-positivity, Stapledon decomposition, resultant,
//!   discriminant, Ehrhart ↔ h*-vector, display utilities, exact rational
//!   root enclosures with multiplicities and interval tests
//! - [`real_rooted_enumeration`] — exact enumeration of all real-rooted
//!   integer polynomials of fixed degree with at least three prescribed
//!   leading coefficients (Greaves--Syatriadi `AllRealRooted`, certified
//!   endpoints), and the antiderivative-shift kernel behind it
//! - [`root_count`] — adaptive exact real-rootedness using primitive integer
//!   PRS and Uspensky/Descartes root counting
//! - [`stability`] — exact Gaussian-rational root counts in half-planes,
//!   disks, exteriors and Möbius images, including boundary multiplicities
//! - [`sturm`] — Sturm chains for exact root counting and isolation (the slower
//!   alternative to the default real-rootedness path)
//! - [`sturm_cf`] — signed Euclidean/Sturm continued-fraction certificates
//! - [`integer_range_sign`] — exact decisions of `f(n) > 0`, `>= 0`, `!= 0`, ...
//!   for every integer `n` of a range, `f` a rational function of `n`, with
//!   replayable certificates (Sturm root counting on integer windows)
//! - [`recurrence`] — Adaptive recurrence search for polynomial sequences,
//!   coordinate transformations with recurrence transport and optional
//!   root-domain certificates, lazy exact row generation
//!   (`RecurrenceRowIterator`), and exact image recurrences of operators
//!   (`image_recurrence_of_operator`, built on the `ore-algebra` crate), and
//!   reduced exact rational row generating functions with Riordan decomposition
//!   ([`recurrence::generating_function`])
//! - [`power_series`] — exact truncated rational series and formal expressions
//! - [`exponential_rows`] — labelled-block exponential families and exact symbolic routes
//! - [`renewal`] — Exact recognition of renewal-type recurrences
//!   `P_n = sum_j r_j t^j P_(n-1-ell*j)` with interlacing consequences,
//!   symbolic variable-predecessor recurrences `Q_n = Q_(n-1) + w(n) t Q_(p(n))`
//!   with exact hypotheses certificates, and conditional theorem matches for
//!   found or supplied recurrences
//! - [`families`] — Curated sequence-family metadata, exact generation, validation
//!   and OEIS draft exports over canonical generators.
//! - [`oeis`] — Bundled recurrence-backed OEIS polynomial families, with lazy
//!   row iterators, b-file text from any coefficient rows, and OEIS-ready
//!   text (triangle example, recurrence sentence, Mathematica and PARI/GP
//!   programs) from any recurrence
//! - [`sequences`] — Standard sequences: Eulerian, Narayana, type B Eulerian,
//!   Chebyshev T/U, Hermite, shifted Legendre, with lazy `iter_*` counterparts
//!   of the recurrence-defined families
//! - [`parse`] — Flexible polynomial parsing (comma/space-separated, bracketed,
//!   expanded polynomial notation)
//! - [`family_check`] — First failed requirement of supplied finite polynomial
//!   property, interlacing, Lace and recurrence verdicts
//! - [`basis`] — Exact expansion of polynomials in prescribed bases, including
//!   the magic basis `{t^i (1+t)^{d-i}}`
//! - [`bkw`] — Beraha--Kahane--Weiss scouts, exact limit-set checks and
//!   effective dominant-pair all-index certificates for polynomial recurrences
//! - [`complex_roots`] — exact Rouche certificates for roots in
//!   Gaussian-rational discs
//! - [`decomposition`] — `I_d` / `R_d` symmetric decompositions, `f`-polynomials,
//!   alternatingly increasing checks, and Brandén--Solus-style magic-basis analysis
//! - [`factorization`] — Exact irreducible factorization over `Q` for univariate
//!   polynomials and monic-in-first-variable bivariate polynomials
//! - [`brenti_sequence`] — Planar strip digraphs with height-dependent
//!   transitions; their path matrices are totally nonnegative (they do not by
//!   themselves certify real-rooted rows)
//! - [`brenti_recognition`] — Exact search for a planar strip digraph that
//!   reproduces a given prefix of polynomial rows
//! - [`pf_network`] — Height-shift-invariant planar networks (Brenti): exact
//!   search and verifier for Pólya frequency certificates of polynomial rows
//! - [`left_production`] — Left production matrices (Chen--Fu--Ruan): one TNN
//!   check certifying a triangle, its reversal and PF rows
//! - [`interlacing_matrix`] — Finite Athanasiadis--Wagner `Lace(A)`
//!   interlacing-matrix truncations and exact finite TNN checks
//! - [`cyclic_sieving`] — Exact cyclic and bicyclic sieving checks via
//!   root-of-unity evaluation, orbit decompositions and fixed-point tables
//! - [`hstar_inequalities`] — Named inequalities for Ehrhart h*-vectors
//!   (Hibi, Stanley, Balletti--Higashitani, Stapledon)
//! - [`coefficient_tests`] — Coefficient-only real-rootedness criteria
//!   (Newton inequalities, Kurtz condition) with structured reports
//! - [`index_real_rootedness`] — Exact real-rootedness, for every integer
//!   index, of a polynomial with index-dependent coefficients (Hermite's
//!   criterion with exact sign decisions)
//! - [`hurwitz`] — Exact Hurwitz matrices, Hurwitz determinants and the
//!   Routh--Hurwitz stability test (all roots in the open left half-plane)
//! - [`parallel`] — deterministic parallel regions (`ordered_map`,
//!   `ordered_first_success`) on one dedicated pool, thread-count control
//!   (`set_thread_count`, `POLYTOOL_THREADS`, the CLI's `--threads`) and scoped
//!   `sequential` execution; results never depend on the thread count, and the
//!   default is one thread (feature `parallel`, on by default; never on wasm32)
//! - [`version`] — build-version formatting shared by the CLI
//! - [`tnn_network`] — Constructive planar-network certificates for
//!   lower-unitriangular totally nonnegative matrices and monic polynomial
//!   sequences, structured TNN diagnostics, and Brändén--Saud Maia Leite chain
//!   polynomials
// Every layer below this crate, re-exported at the same paths.
pub use polytool_core::*;
pub mod bkw;
pub mod brenti_recognition;
pub mod brenti_sequence;
pub mod cyclic_sieving;
pub mod families;
pub mod hstar_inequalities;
pub mod interlacing_matrix;
pub mod left_production;
mod legacy_keys;
pub mod oeis;
pub mod pf_network;
pub mod recurrence;
pub mod renewal;
pub mod row_checks;
pub mod rows_document;
pub mod tnn_network;
pub mod version;
pub use bkw::{
    BkwError, BkwRootComputation, BkwRootInfo, BkwRootOptions, BkwScout, BkwScoutCandidate,
    BkwScoutFailures, BkwScoutOptions, BkwSymbol, Complex64,
};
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
