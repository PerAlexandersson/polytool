//! Wire structs: the JSON documents that the command-line program and the MCP
//! server both write for the polynomial checks (`properties`,
//! `coefficient-tests`, `interlacing`, `interlacing-profile` and the MCP tools
//! `polynomial_properties`, `coefficient_tests`, `check_interlacing_pair`,
//! `check_interlacing_sequence` and `check_interlacing_profile`).
//!
//! Both front ends build these structs with the constructors here and
//! serialize them with serde, so the two outputs cannot drift apart; the MCP
//! server only wraps each item in its `ok`/`error` envelope (an input that does
//! not parse is an error item there, while the command line rejects it).
//!
//! Conventions:
//!
//! - A polynomial is a [`PolynomialSummary`]: its display text, its exact
//!   ascending coefficients as decimal strings without trailing zeros, and its
//!   degree.  The zero polynomial has the coefficient list `[]`, the degree
//!   `null` and the text `0`, as in [`crate::row_checks`] and
//!   `Polynomial::coeffs`.
//! - An item about one polynomial carries the three keys of its summary
//!   directly (flattened); a pair of polynomials carries them as the objects
//!   `p` and `q`.
//! - Item positions are zero-based `index` keys ([`Indexed`]).
//! - Every key is always written; an absent value is `null`.
//!
//! With the `schemars` feature every type also implements
//! `schemars::JsonSchema`, which the MCP server publishes as output schemas.
//!
//! ```
//! use num_bigint::BigInt;
//! use polytool::wire::{PolynomialProperties, PolynomialSummary};
//!
//! let row: Vec<BigInt> = [1, 4, 1, 0].into_iter().map(BigInt::from).collect();
//! let properties = PolynomialProperties::check_bigint_coeffs(&row);
//! assert_eq!(properties.polynomial.coefficients, ["1", "4", "1"]);
//! assert_eq!(properties.polynomial.degree, Some(2));
//! assert!(properties.real_rooted && properties.gamma_positive);
//! let zero = PolynomialSummary::from_bigint_coeffs(&[BigInt::from(0)]);
//! assert!(zero.coefficients.is_empty() && zero.degree.is_none());
//! assert_eq!(zero.polynomial, "0");
//! ```

use crate::row_checks::{
    check_interlacing_pair_bigint_coeffs, polynomial_property_verdicts_bigint_coeffs,
    strip_trailing_zeros_bigint, InterlacingCheck,
};
use crate::{
    coefficient_test_report_bigint, format_poly_bigint_coeffs, CoefficientCriterionReport,
    CoefficientInequalityCheck,
};
use num_bigint::BigInt;
use serde::Serialize;

/// Exact integer or rational coefficients as strings.
fn exact_strings<T: ToString>(values: &[T]) -> Vec<String> {
    values.iter().map(ToString::to_string).collect()
}

/// One polynomial: display text, exact ascending coefficients and degree.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct PolynomialSummary {
    /// Display text in `t`, lowest degree first (`1 + 4t + t^2`; `0` for zero).
    pub polynomial: String,
    /// Exact coefficients in ascending degree order, as decimal strings,
    /// without trailing zeros (`[]` for the zero polynomial).
    pub coefficients: Vec<String>,
    /// Degree; `null` for the zero polynomial.
    pub degree: Option<usize>,
}

impl PolynomialSummary {
    /// The summary of the polynomial with ascending `coefficients` (trailing
    /// zeros ignored).
    pub fn from_bigint_coeffs(coefficients: &[BigInt]) -> Self {
        let coefficients = strip_trailing_zeros_bigint(coefficients);
        Self {
            polynomial: format_poly_bigint_coeffs(coefficients),
            coefficients: exact_strings(coefficients),
            degree: coefficients.len().checked_sub(1),
        }
    }
}

// Keep the MCP output schema compact. The Rust field documentation is available
// in rustdoc, and the schema still advertises all wire types and required keys.
#[cfg(feature = "schemars")]
fn compact_decomposition_schema(schema: &mut schemars::Schema) {
    if let Some(fields) = schema
        .get_mut("properties")
        .and_then(serde_json::Value::as_object_mut)
    {
        for (name, field) in fields {
            // Keep the summary's conventions for the zero polynomial and its coefficients.
            if !matches!(name.as_str(), "degree" | "polynomial" | "coefficients") {
                if let Some(property) = field.as_object_mut() {
                    property.remove("description");
                }
            }
        }
    }
}

/// A polynomial as display text and exact ascending coefficients.
#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
#[cfg_attr(feature = "schemars", schemars(transform = compact_decomposition_schema))]
pub struct DisplayedPolynomial {
    /// The polynomial in display notation.
    pub polynomial: String,
    /// Exact coefficients in ascending degree order.
    pub coefficients: Vec<String>,
}

impl DisplayedPolynomial {
    /// Display a complete coefficient row, preserving its stored width.
    pub fn from_complete_row(
        values: &[BigInt],
        encoding: crate::exact_encoding::IntegerEncoding,
    ) -> Self {
        Self {
            polynomial: format_poly_bigint_coeffs(values),
            coefficients: values
                .iter()
                .map(|c| crate::exact_encoding::format_integer(c, encoding))
                .collect(),
        }
    }
}

/// Magic-basis coordinates and their partial-sum inequalities.
#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
#[cfg_attr(feature = "schemars", schemars(transform = compact_decomposition_schema))]
pub struct MagicBasisReport {
    /// Exact coordinates in order of increasing basis index.
    pub coordinates: Vec<String>,
    /// Left-hand partial sums in index order.
    pub left_partial_sums: Vec<String>,
    /// Right-hand partial sums in index order.
    pub right_partial_sums: Vec<String>,
    /// Whether the left sum is at most the right sum at each index.
    pub partial_sum_checks: Vec<bool>,
    /// Whether every coordinate is nonnegative.
    pub all_nonnegative: bool,
    /// Whether all partial-sum inequalities hold.
    pub left_leq_right: bool,
}

/// Symmetric decomposition of one polynomial and its reflected f-polynomial.
#[derive(Debug, Clone, Serialize, PartialEq, Eq)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
#[cfg_attr(feature = "schemars", schemars(transform = compact_decomposition_schema))]
pub struct DecompositionReport {
    /// The input polynomial, flattened into this report.
    #[serde(flatten)]
    pub polynomial: PolynomialSummary,
    /// The input with its coefficients reversed.
    pub reciprocal: DisplayedPolynomial,
    /// Symmetric part a of p = a + t b.
    pub a: DisplayedPolynomial,
    /// Symmetric part b of p = a + t b.
    pub b: DisplayedPolynomial,
    /// Whether a is real-rooted.
    pub a_real_rooted: bool,
    /// Whether b is real-rooted.
    pub b_real_rooted: bool,
    /// Whether b weakly interlaces a, when defined.
    pub b_interlaces_a: Option<bool>,
    /// Whether the reversed input weakly interlaces the input, when defined.
    pub reciprocal_interlaces_input: Option<bool>,
    /// Whether the input coefficients are alternatingly increasing.
    pub alternatingly_increasing: bool,
    /// The f-polynomial corresponding to the input.
    pub f_polynomial: DisplayedPolynomial,
    /// The reflection of the f-polynomial.
    pub r_transform_of_f: DisplayedPolynomial,
    /// The first component of the reflection decomposition.
    pub r_a: DisplayedPolynomial,
    /// The second component of the reflection decomposition.
    pub r_b: DisplayedPolynomial,
    /// Whether the reflected f-polynomial weakly interlaces f, when defined.
    pub r_interlaces_f: Option<bool>,
    /// Magic-basis data of the input.
    pub magic: MagicBasisReport,
}

impl DecompositionReport {
    /// Format an exact decomposition together with the summary of its input.
    pub fn from_analysis(
        polynomial: PolynomialSummary,
        analysis: &crate::SymmetricDecompositionAnalysis<BigInt>,
    ) -> Self {
        let displayed = |coefficients: &[BigInt]| DisplayedPolynomial {
            polynomial: format_poly_bigint_coeffs(coefficients),
            coefficients: exact_strings(coefficients),
        };
        Self {
            polynomial,
            reciprocal: displayed(&analysis.reciprocal),
            a: displayed(&analysis.a),
            b: displayed(&analysis.b),
            a_real_rooted: analysis.a_real_rooted,
            b_real_rooted: analysis.b_real_rooted,
            b_interlaces_a: analysis.b_interlaces_a,
            reciprocal_interlaces_input: analysis.reciprocal_interlaces_input,
            alternatingly_increasing: analysis.alternatingly_increasing,
            f_polynomial: displayed(&analysis.f_polynomial),
            r_transform_of_f: displayed(&analysis.r_transform_of_f),
            r_a: displayed(&analysis.r_a),
            r_b: displayed(&analysis.r_b),
            r_interlaces_f: analysis.r_interlaces_f,
            magic: MagicBasisReport {
                coordinates: exact_strings(&analysis.magic.coordinates),
                left_partial_sums: exact_strings(&analysis.magic.left_partial_sums),
                right_partial_sums: exact_strings(&analysis.magic.right_partial_sums),
                partial_sum_checks: analysis
                    .magic
                    .left_partial_sums
                    .iter()
                    .zip(analysis.magic.right_partial_sums.iter())
                    .map(|(left, right)| left <= right)
                    .collect(),
                all_nonnegative: analysis.magic.all_nonnegative,
                left_leq_right: analysis.magic.left_leq_right,
            },
        }
    }
}

/// A value with its zero-based position in the input (`index`), the other
/// keys flattened next to it.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct Indexed<T> {
    /// Zero-based position of the input item.
    pub index: usize,
    /// The item.
    #[serde(flatten)]
    pub value: T,
}

impl<T> Indexed<T> {
    /// `value` at position `index`.
    pub fn new(index: usize, value: T) -> Self {
        Self { index, value }
    }
}

/// A document whose only key is `items`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct ItemsDocument<T> {
    /// One entry per input item, in input order.
    pub items: Vec<T>,
}

/// The property verdicts of one polynomial (`properties`,
/// `polynomial_properties`, and the items of `family-check`).
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct PolynomialProperties {
    /// The polynomial (flattened: `polynomial`, `coefficients`, `degree`).
    #[serde(flatten)]
    pub polynomial: PolynomialSummary,
    /// Every root is real (constants and the zero polynomial count as real-rooted).
    pub real_rooted: bool,
    /// No repeated complex root.
    pub simple_roots: bool,
    /// Palindromic after removing initial (low-order) zeros.
    pub palindromic: bool,
    /// Palindromic with nonnegative gamma coefficients.
    pub gamma_positive: bool,
    /// Ascending gamma coefficients after removing initial zeros; `null`
    /// when the polynomial is not palindromic.
    pub gamma_coefficients: Option<Vec<String>>,
    /// Coefficients unimodal.
    pub unimodal: bool,
    /// Coefficients log-concave.
    pub log_concave: bool,
    /// Coefficients ultra-log-concave.
    pub ultra_log_concave: bool,
}

impl PolynomialProperties {
    /// The verdicts of [`polynomial_property_verdicts_bigint_coeffs`] for the
    /// polynomial with ascending `coefficients` (trailing zeros ignored).
    pub fn check_bigint_coeffs(coefficients: &[BigInt]) -> Self {
        let verdicts = polynomial_property_verdicts_bigint_coeffs(coefficients);
        Self {
            polynomial: PolynomialSummary::from_bigint_coeffs(coefficients),
            real_rooted: verdicts.real_rooted,
            simple_roots: verdicts.simple_roots,
            palindromic: verdicts.palindromic,
            gamma_positive: verdicts.gamma_positive,
            gamma_coefficients: verdicts.gamma_coefficients.as_deref().map(exact_strings),
            unimodal: verdicts.unimodal,
            log_concave: verdicts.log_concave,
            ultra_log_concave: verdicts.ultra_log_concave,
        }
    }
}

/// Strict and weak interlacing of `p` before `q` (`check_interlacing_pair`).
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct InterlacingVerdict {
    /// The first polynomial.
    pub p: PolynomialSummary,
    /// The second polynomial.
    pub q: PolynomialSummary,
    /// Strict interlacing of `p` before `q`; `null` when the degrees or
    /// real-rootedness do not admit the directed test.
    pub strict: Option<bool>,
    /// Weak interlacing (shared roots allowed); `null` as for `strict`.
    pub weak: Option<bool>,
    /// `strictly_interlace`, `weakly_interlace`, `do_not_interlace` or
    /// `not_real_rooted_or_incompatible`.
    pub status: String,
}

impl InterlacingVerdict {
    /// The verdict `check` of `p` before `q` (ascending coefficients).
    pub fn from_check(p: &[BigInt], q: &[BigInt], check: &InterlacingCheck) -> Self {
        Self {
            p: PolynomialSummary::from_bigint_coeffs(p),
            q: PolynomialSummary::from_bigint_coeffs(q),
            strict: check.strict,
            weak: check.weak,
            status: check.status.as_str().to_string(),
        }
    }

    /// Check `p` before `q` with [`check_interlacing_pair_bigint_coeffs`].
    pub fn check_bigint_coeffs(p: &[BigInt], q: &[BigInt]) -> Self {
        Self::from_check(p, q, &check_interlacing_pair_bigint_coeffs(p, q))
    }

    /// Whether the pair interlaces strictly or weakly.
    pub fn interlaces(&self) -> bool {
        matches!(
            self.status.as_str(),
            "strictly_interlace" | "weakly_interlace"
        )
    }
}

/// An [`InterlacingVerdict`] with the positions of its two polynomials.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct InterlacingPair {
    /// Zero-based number of the pair in the document.
    pub pair_index: usize,
    /// Input position of `p`.
    pub left_index: usize,
    /// Input position of `q`.
    pub right_index: usize,
    /// The verdict (flattened: `p`, `q`, `strict`, `weak`, `status`).
    #[serde(flatten)]
    pub verdict: InterlacingVerdict,
}

/// The `interlacing` document: the polynomials and their consecutive pairs.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct InterlacingDocument {
    /// The input polynomials, in order.
    pub items: Vec<Indexed<PolynomialSummary>>,
    /// Pair `i` checks polynomial `i` before polynomial `i + 1`.
    pub pairs: Vec<InterlacingPair>,
}

/// How far back one polynomial interlaces its predecessors
/// (`interlacing-profile`, `check_interlacing_profile`).
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct InterlacingProfile {
    /// The polynomial (flattened: `polynomial`, `coefficients`, `degree`).
    #[serde(flatten)]
    pub polynomial: PolynomialSummary,
    /// Number of earlier polynomials (the index).
    pub previous_count: usize,
    /// Number of earlier polynomials checked: back to the first failure.
    pub checked_previous_count: usize,
    /// Number of checked predecessors that interlace this polynomial.
    pub interlacing_previous_count: usize,
    /// Number of checked predecessors that interlace strictly.
    pub strict_previous_count: usize,
    /// Number of checked predecessors that interlace weakly.
    pub weak_previous_count: usize,
    /// Positions of the predecessors that interlace this polynomial.
    pub previous_interlacing_indices: Vec<usize>,
    /// The checked pairs (predecessor before this polynomial), nearest first,
    /// up to and including the first pair that does not interlace.
    pub previous: Vec<InterlacingPair>,
}

impl InterlacingProfile {
    /// The profile of the polynomial with ascending `coefficients` at input
    /// position `index`, from its checked pairs `previous` (nearest first).
    pub fn from_pairs(
        index: usize,
        coefficients: &[BigInt],
        previous: Vec<InterlacingPair>,
    ) -> Self {
        let previous_interlacing_indices = previous
            .iter()
            .filter(|pair| pair.verdict.interlaces())
            .map(|pair| pair.left_index)
            .collect::<Vec<_>>();
        Self {
            polynomial: PolynomialSummary::from_bigint_coeffs(coefficients),
            previous_count: index,
            checked_previous_count: previous.len(),
            interlacing_previous_count: previous_interlacing_indices.len(),
            strict_previous_count: previous
                .iter()
                .filter(|pair| pair.verdict.strict == Some(true))
                .count(),
            weak_previous_count: previous
                .iter()
                .filter(|pair| pair.verdict.weak == Some(true))
                .count(),
            previous_interlacing_indices,
            previous,
        }
    }
}

/// One coefficient inequality of a criterion.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct CoefficientInequality {
    /// The coefficient index the inequality is centred on.
    pub index: usize,
    /// Exact left-hand side.
    pub lhs: String,
    /// Exact right-hand side.
    pub rhs: String,
    /// `>=` or `>`.
    pub comparison: String,
    /// Whether `lhs comparison rhs` holds.
    pub holds: bool,
}

impl From<&CoefficientInequalityCheck> for CoefficientInequality {
    fn from(check: &CoefficientInequalityCheck) -> Self {
        Self {
            index: check.index,
            lhs: check.lhs.to_string(),
            rhs: check.rhs.to_string(),
            comparison: check.comparison.to_string(),
            holds: check.holds,
        }
    }
}

/// One coefficient criterion (Newton or Kurtz) and its inequalities.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct CoefficientCriterion {
    /// Name of the criterion.
    pub name: String,
    /// Literature reference.
    pub reference: String,
    /// Whether the criterion applies to the polynomial.
    pub applicable: bool,
    /// Whether every inequality holds.
    pub holds: bool,
    /// Whether passing implies real-rootedness (Kurtz) or is only necessary (Newton).
    pub implies_real_rooted: bool,
    /// Why the criterion does not apply; `null` when it applies.
    pub reason: Option<String>,
    /// The inequalities, in index order.
    pub checks: Vec<CoefficientInequality>,
}

impl From<&CoefficientCriterionReport> for CoefficientCriterion {
    fn from(report: &CoefficientCriterionReport) -> Self {
        Self {
            name: report.name.to_string(),
            reference: report.reference.to_string(),
            applicable: report.applicable,
            holds: report.holds,
            implies_real_rooted: report.implies_real_rooted,
            reason: report.reason.clone(),
            checks: report
                .checks
                .iter()
                .map(CoefficientInequality::from)
                .collect(),
        }
    }
}

/// The Newton and Kurtz coefficient criteria of one polynomial
/// (`coefficient-tests`, `coefficient_tests`).
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct CoefficientTests {
    /// The polynomial (flattened: `polynomial`, `coefficients`, `degree`).
    #[serde(flatten)]
    pub polynomial: PolynomialSummary,
    /// Newton's inequalities (necessary for real-rootedness).
    pub newton: CoefficientCriterion,
    /// Kurtz's condition (sufficient for real-rootedness).
    pub kurtz: CoefficientCriterion,
}

impl CoefficientTests {
    /// The criteria of the polynomial with ascending `coefficients`
    /// (trailing zeros ignored).
    pub fn check_bigint_coeffs(coefficients: &[BigInt]) -> Self {
        let coefficients = strip_trailing_zeros_bigint(coefficients);
        let report = coefficient_test_report_bigint(coefficients);
        Self {
            polynomial: PolynomialSummary::from_bigint_coeffs(coefficients),
            newton: CoefficientCriterion::from(&report.newton),
            kurtz: CoefficientCriterion::from(&report.kurtz),
        }
    }
}
