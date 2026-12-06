//! Wire structs of the combinatorial certificates that the command-line program and the MCP
//! server both write: `hstar-inequalities` / `hstar_inequalities` and `cyclic-sieving` /
//! `cyclic_sieving` (also the candidate orders of `cyclic-sieving-sequence`).
//!
//! They follow the conventions of `polytool::wire` (exact integers as decimal strings, a
//! polynomial as the flattened keys of a `PolynomialSummary`, every key always written with
//! `null` for an absent value); the CLI wraps them in `{"items": [{"index", ...}]}`, the MCP
//! server in its per-item `ok`/`error` envelope.
//!
//! They live here rather than next to their library reports because those reports are in
//! `polytool-combinatorics`, a leaf layer without serde, and `polytool::wire` (in
//! `polytool-oeis`) cannot see that layer. This crate sees every layer and is where the front
//! ends' serde code is compiled once. With the `schemars` feature every type implements
//! `schemars::JsonSchema` for the MCP output schemas.
//!
//! ```
//! use num_bigint::BigInt;
//! use polytool::hstar_inequality_report_bigint;
//! use polytool_json::combinatorics_wire::HStarInequalities;
//!
//! let hstar: Vec<BigInt> = [1, 4, 1].into_iter().map(BigInt::from).collect();
//! let wire = HStarInequalities::from(&hstar_inequality_report_bigint(&hstar, None));
//! assert_eq!(wire.hstar, ["1", "4", "1"]);
//! assert!(wire.all_applicable_hold);
//! ```

use polytool_combinatorics::cyclic_sieving::{
    CyclicSievingPowerCheck, CyclicSievingReport, OrbitDecomposition, OrbitSizeEntry,
    OrbitSizesCheck, ResidueClass, RootOfUnityEvaluation,
};
use polytool_combinatorics::hstar_inequalities::{HStarInequalityCheck, HStarInequalityReport};
use polytool_proofs::format_poly_bigint_coeffs;
use polytool_proofs::wire::PolynomialSummary;
use serde::Serialize;
use std::fmt::Display;

/// Decimal strings of exact values.
fn decimal_strings<T: Display>(values: &[T]) -> Vec<String> {
    values.iter().map(ToString::to_string).collect()
}

/// One condition of [`HStarInequalities`].
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct HStarCheck {
    /// Group of the condition (`basic`, `Hibi`, `Stanley`, ...).
    pub family: String,
    /// Short name of the condition within its family.
    pub name: String,
    /// The inequality in plain text (`h*_i`, `d` the dimension, `s` the degree).
    pub formula: String,
    /// Literature reference.
    pub reference: String,
    /// URL of the reference; `null` when there is none.
    pub url: Option<String>,
    /// Instance index of an indexed family of conditions; `null` otherwise.
    pub index: Option<usize>,
    /// Whether the hypothesis of the condition is met (a non-applicable check holds).
    pub applicable: bool,
    /// Whether the condition is satisfied.
    pub holds: bool,
    /// Exact left-hand side, when it is an integer.
    pub lhs: Option<String>,
    /// Exact right-hand side, when it is an integer.
    pub rhs: Option<String>,
    /// Rational value `p` or `p/q` (the Stapledon coefficient checks).
    pub value: Option<String>,
    /// Explanation; empty when there is nothing to add.
    pub details: String,
}

impl From<&HStarInequalityCheck> for HStarCheck {
    fn from(check: &HStarInequalityCheck) -> Self {
        Self {
            family: check.family.clone(),
            name: check.name.clone(),
            formula: check.formula.clone(),
            reference: check.reference.clone(),
            url: check.url.clone(),
            index: check.index,
            applicable: check.applicable,
            holds: check.holds,
            lhs: check.lhs.as_ref().map(ToString::to_string),
            rhs: check.rhs.as_ref().map(ToString::to_string),
            value: check.value.clone(),
            details: check.details.clone(),
        }
    }
}

/// The h*-vector inequalities of one polynomial (`hstar-inequalities`, `hstar_inequalities`).
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct HStarInequalities {
    /// The h*-vector without trailing zeros (at least one entry).
    pub hstar: Vec<String>,
    /// The dimension `d` used.
    pub dimension: usize,
    /// Degree `s` of h*.
    pub degree: usize,
    /// Codegree `d + 1 - s`; `null` when `s > d`.
    pub codegree: Option<usize>,
    /// Whether every applicable check holds.
    pub all_applicable_hold: bool,
    /// Every check, in evaluation order.
    pub checks: Vec<HStarCheck>,
}

impl From<&HStarInequalityReport> for HStarInequalities {
    fn from(report: &HStarInequalityReport) -> Self {
        Self {
            hstar: decimal_strings(&report.hstar),
            dimension: report.dimension,
            degree: report.degree,
            codegree: report.codegree,
            all_applicable_hold: report.all_applicable_hold,
            checks: report.checks.iter().map(HStarCheck::from).collect(),
        }
    }
}

/// The value of a polynomial at a root of unity.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct RootOfUnityValue {
    /// Order `n` of the cyclic group.
    pub group_order: usize,
    /// Power `k` of the generator.
    pub power: usize,
    /// Order of the primitive root `zeta^k`.
    pub root_order: usize,
    /// The value, when it is an integer; `null` otherwise.
    pub integer_value: Option<String>,
    /// Ascending coefficients of the remainder modulo the cyclotomic polynomial.
    pub remainder: Vec<String>,
    /// The remainder as text.
    pub remainder_polynomial: String,
}

impl From<&RootOfUnityEvaluation> for RootOfUnityValue {
    fn from(evaluation: &RootOfUnityEvaluation) -> Self {
        Self {
            group_order: evaluation.group_order,
            power: evaluation.power,
            root_order: evaluation.root_order,
            integer_value: evaluation.integer_value.as_ref().map(ToString::to_string),
            remainder: decimal_strings(&evaluation.remainder),
            remainder_polynomial: format_poly_bigint_coeffs(&evaluation.remainder),
        }
    }
}

/// One fixed-point comparison of a cyclic sieving check.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct CyclicSievingPowerTest {
    /// Power `k` of the generator.
    pub power: usize,
    /// Order of `zeta^k`.
    pub root_order: usize,
    /// The supplied number of fixed points of the `k`-th power.
    pub expected_fixed_points: String,
    /// The polynomial at `zeta^k`.
    pub evaluation: RootOfUnityValue,
    /// Whether the value equals the expected count.
    pub holds: bool,
}

impl From<&CyclicSievingPowerCheck> for CyclicSievingPowerTest {
    fn from(check: &CyclicSievingPowerCheck) -> Self {
        Self {
            power: check.power,
            root_order: check.root_order,
            expected_fixed_points: check.expected_fixed_points.to_string(),
            evaluation: RootOfUnityValue::from(&check.evaluation),
            holds: check.holds,
        }
    }
}

/// The root-of-unity profile of one polynomial for one group order, with the fixed-point
/// checks when counts were supplied.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct CyclicSievingProfile {
    /// The polynomial (flattened: `polynomial`, `coefficients`, `degree`).
    #[serde(flatten)]
    pub polynomial: PolynomialSummary,
    /// The group order `n`.
    pub order: usize,
    /// The supplied (or derived) fixed-point counts; `null` without them.
    pub fixed_counts: Option<Vec<String>>,
    /// Whether every check holds; `null` without fixed-point counts.
    pub holds: Option<bool>,
    /// The value at `zeta^k` for every `k`.
    pub evaluations: Vec<RootOfUnityValue>,
    /// The fixed-point checks (empty without counts).
    pub checks: Vec<CyclicSievingPowerTest>,
}

impl From<&CyclicSievingReport> for CyclicSievingProfile {
    fn from(report: &CyclicSievingReport) -> Self {
        Self {
            polynomial: PolynomialSummary::from_bigint_coeffs(&report.coefficients),
            order: report.order,
            fixed_counts: report.fixed_counts.as_deref().map(decimal_strings),
            holds: report.holds,
            evaluations: report
                .evaluations
                .iter()
                .map(RootOfUnityValue::from)
                .collect(),
            checks: report
                .checks
                .iter()
                .map(CyclicSievingPowerTest::from)
                .collect(),
        }
    }
}

/// The orbits of one size.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct OrbitSizeCount {
    /// The orbit size.
    pub orbit_size: usize,
    /// `r = n / orbit_size`, the index of the orbit-basis polynomial `h_r`.
    pub basis_index: usize,
    /// Number of orbits of this size (negative: not realizable).
    pub orbit_count: String,
    /// Number of elements in orbits of this size.
    pub element_count: String,
}

impl From<&OrbitSizeEntry> for OrbitSizeCount {
    fn from(entry: &OrbitSizeEntry) -> Self {
        Self {
            orbit_size: entry.orbit_size,
            basis_index: entry.basis_index,
            orbit_count: entry.orbit_count.to_string(),
            element_count: entry.element_count.to_string(),
        }
    }
}

/// The residues `f mod q^n - 1` of one gcd class.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct ResidueClassResidues {
    /// The class `gcd(j, n)`.
    pub gcd_class: usize,
    /// The indices `j` of the class.
    pub indices: Vec<usize>,
    /// The residues `c_j` of those indices.
    pub residues: Vec<String>,
    /// Their common value when they agree; `null` otherwise.
    pub common_value: Option<String>,
}

impl From<&ResidueClass> for ResidueClassResidues {
    fn from(class: &ResidueClass) -> Self {
        Self {
            gcd_class: class.gcd_class,
            indices: class.indices.clone(),
            residues: decimal_strings(&class.residues),
            common_value: class.common_value.as_ref().map(ToString::to_string),
        }
    }
}

/// The orbit decomposition of Alexandersson-Amini (arXiv:1804.01447).
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct CyclicOrbitDecomposition {
    /// The group order `n`.
    pub order: usize,
    /// Coefficients of `f mod q^n - 1`.
    pub reduced_residues: Vec<String>,
    /// The residues by gcd class.
    pub classes: Vec<ResidueClassResidues>,
    /// `f(zeta^d)` is an integer for every `d` (iff `c_j = c_gcd(j,n)`).
    pub integral: bool,
    /// The gcd classes whose residues differ.
    pub violating_classes: Vec<usize>,
    /// The orbit counts; `null` when not integral.
    pub orbits: Option<Vec<OrbitSizeCount>>,
    /// The fixed-point counts `f(zeta^d)`; `null` when not integral.
    pub fixed_points: Option<Vec<String>>,
    /// All input coefficients are nonnegative (the theorem's hypothesis).
    pub natural_coefficients: bool,
    /// All orbit counts are nonnegative; `null` when not integral.
    pub cone_condition: Option<bool>,
    /// Some cyclic action has the fixed-point counts `f(zeta^d)`.
    pub realizable: bool,
}

impl From<&OrbitDecomposition> for CyclicOrbitDecomposition {
    fn from(decomposition: &OrbitDecomposition) -> Self {
        Self {
            order: decomposition.order,
            reduced_residues: decimal_strings(&decomposition.reduced_residues),
            classes: decomposition
                .classes
                .iter()
                .map(ResidueClassResidues::from)
                .collect(),
            integral: decomposition.integral,
            violating_classes: decomposition.violating_classes.clone(),
            orbits: decomposition
                .orbits
                .as_ref()
                .map(|orbits| orbits.iter().map(OrbitSizeCount::from).collect()),
            fixed_points: decomposition.fixed_points.as_deref().map(decimal_strings),
            natural_coefficients: decomposition.natural_coefficients,
            cone_condition: decomposition.cone_condition,
            realizable: decomposition.realizable,
        }
    }
}

/// The comparison of a supplied action (its orbit sizes) with the decomposition.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct OrbitSizesTest {
    /// The supplied orbit sizes.
    pub orbit_sizes: Vec<usize>,
    /// Number of elements of the action.
    pub num_elements: String,
    /// The orbits of the action, by size.
    pub actual_orbits: Vec<OrbitSizeCount>,
    /// The fixed-point counts of the action.
    pub actual_fixed_points: Vec<String>,
    /// The orbit sizes whose predicted counts differ.
    pub mismatched_orbit_sizes: Vec<usize>,
    /// Whether the predicted orbit counts match the action.
    pub holds: bool,
}

impl From<&OrbitSizesCheck> for OrbitSizesTest {
    fn from(check: &OrbitSizesCheck) -> Self {
        Self {
            orbit_sizes: check.orbit_sizes.clone(),
            num_elements: check.num_elements.to_string(),
            actual_orbits: check
                .actual_orbits
                .iter()
                .map(OrbitSizeCount::from)
                .collect(),
            actual_fixed_points: decimal_strings(&check.actual_fixed_points),
            mismatched_orbit_sizes: check.mismatched_orbit_sizes.clone(),
            holds: check.holds,
        }
    }
}

/// One `cyclic-sieving` answer (`cyclic_sieving`): the profile, the orbit decomposition and
/// the optional orbit-size comparison.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct CyclicSieving {
    /// The root-of-unity profile and fixed-point checks.
    pub report: CyclicSievingProfile,
    /// The orbit decomposition.
    pub orbit_decomposition: CyclicOrbitDecomposition,
    /// The comparison with supplied orbit sizes; `null` without them.
    pub orbit_sizes_check: Option<OrbitSizesTest>,
}

impl CyclicSieving {
    /// The answer for a report, its decomposition and an optional orbit-size check.
    pub fn new(
        report: &CyclicSievingReport,
        decomposition: &OrbitDecomposition,
        orbit_sizes_check: Option<&OrbitSizesCheck>,
    ) -> Self {
        Self {
            report: CyclicSievingProfile::from(report),
            orbit_decomposition: CyclicOrbitDecomposition::from(decomposition),
            orbit_sizes_check: orbit_sizes_check.map(OrbitSizesTest::from),
        }
    }
}
