//! Exact real-rootedness, for every integer index, of a polynomial whose
//! coefficients are polynomials in that index.
//!
//! [`decide_index_polynomial_real_rootedness`] decides the statement
//!
//! ```text
//! for every integer n in the range, f(n, z) = sum_j c_j(n) z^j is zero or
//! real-rooted (optionally: with every root <= 0)
//! ```
//!
//! for coefficients `c_j` in `Q[n]` (ascending in `n`; the outer vector is
//! ascending in `z`).  This is the side condition of Laguerre's theorem for an
//! index-dependent multiplier `x^k -> f(n, k) x^k` (real roots, all `<= 0`)
//! and of `phi(n, D)` (real roots), so the lift routes use it for diagonal
//! multipliers that depend on the row index.
//!
//! # The criterion
//!
//! Write `d` for the degree in `z` (the largest `j` with `c_j` not the zero
//! polynomial) and `a = c_d`.
//!
//! - `d <= 1`: `f(n, .)` is real-rooted at every `n`.  Nonpositive roots:
//!   `c_0 c_1 >= 0`.
//! - `d = 2`: real roots iff the discriminant `c_1^2 - 4 c_0 c_2 >= 0` (also
//!   where `c_2` vanishes: the polynomial is then linear or constant).
//!   Nonpositive roots: `c_i c_j >= 0` for every pair.
//! - `d >= 3`: **Hermite's criterion.**  The Hermite form
//!   `H = (s_(i+j))_(0 <= i, j < d)` of the Newton power sums `s_k` of the
//!   roots has rank equal to the number of distinct roots and signature equal
//!   to the number of distinct real roots, so `H` is positive definite iff
//!   the roots are real and simple (Hermite 1856; see Basu, Pollack and Roy,
//!   *Algorithms in Real Algebraic Geometry*, Chapter 4).  With
//!   `T_k = a^k s_k`, Newton's identities read
//!
//!   ```text
//!   T_0 = d,   T_k = - sum_(j = 1..min(k, d)) c_(d-j) a^(j-1) T'_(k-j),
//!   ```
//!
//!   where `T'_0 = k` for `j = k` and `T'_i = T_i` otherwise, so every `T_k`
//!   is a polynomial in `n`.  The matrix `M = (T_(i+j))` equals `D H D` with
//!   `D = diag(1, a, ..., a^(d-1))`; for `a(n) != 0` it is congruent to `H`
//!   and its leading principal minors are `a^(k(k-1)) Delta_k(H)`, of the same
//!   sign.  By Sylvester's criterion the statement holds at `n` when
//!   `a(n) != 0` and the minors of order `2..=d` of `M` are positive there
//!   (`Delta_1 = d > 0`).  Nonpositive roots: with real roots and `a != 0`,
//!   every root is `<= 0` iff `c_j a >= 0` for every `j < d`.
//!
//! Every condition is a polynomial in `n` whose sign is decided exactly for
//! every integer of the range by [`crate::integer_range_sign`], with a
//! replayable [`IndexSignCertificate`](crate::integer_range_sign::IndexSignCertificate).
//! The minors are computed by fraction-free Bareiss elimination over `Z[n]`
//! after scaling every `T_k` by one positive integer and are divided by their
//! positive integer content (positive factors keep the sign).
//!
//! # Outcomes
//!
//! [`IndexRealRootednessStatus::Proved`] when every condition holds.  The
//! criterion for `d >= 3` is sufficient, not necessary (a repeated root makes
//! a minor vanish), so a failed condition is examined at its first failing
//! index `m`: `f(m, .)` is checked by exact root isolation, and the status is
//! [`IndexRealRootednessStatus::Fails`] only when the property is false
//! there; otherwise the criterion is inconclusive
//! ([`IndexRealRootednessStatus::Undecided`]).  A negative minor or a
//! negative coefficient product always gives a genuine failure.
//!
//! [`IndexRealRootednessReport::verify`] recomputes the condition
//! polynomials from the recorded coefficients and replays every sign
//! certificate.
//!
//! Related: [`crate::integer_range_sign`] (sign decisions),
//! [`crate::linalg::bareiss_leading_principal_minors_polynomial_bigint`]
//! (minors), [`crate::real_rootedness::isolate_real_roots_rational_coeffs`]
//! (the failure check at one index).

use crate::integer_range_sign::{
    decide_index_rational_function_sign_with_budget, IndexSignBudget, IndexSignCondition,
    IndexSignDecision, IntegerRange,
};
use crate::linalg::bareiss_leading_principal_minors_polynomial_bigint;
use crate::polynomial::Polynomial;
use crate::real_rootedness::{isolate_real_roots_rational_coeffs, RealInterval};
use crate::recurrence::{format_rational_coeff, parse_rational_coeff};
use crate::vec_poly;
use crate::BigRational;
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Zero};
use serde::{Deserialize, Serialize};
use std::fmt;

type Q = BigRational;

/// Largest degree in `z` accepted by
/// [`decide_index_polynomial_real_rootedness`].
pub const MAX_INDEX_REAL_ROOTEDNESS_DEGREE: usize = 12;

/// Largest degree in `n` of a condition polynomial passed to the sign
/// decision (the Hermite minors grow quadratically with the degree in `z`).
pub const MAX_INDEX_REAL_ROOTEDNESS_CONDITION_DEGREE: usize = 512;

/// One exact condition of the criterion, decided for every index of the
/// range.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IndexRealRootednessCondition {
    /// Stable identifier, for example `leading_coefficient_nonzero`,
    /// `hermite_minor_3_positive` or `coefficients_0_3_same_sign`.
    pub name: String,
    /// The condition in words.
    pub statement: String,
    /// The polynomial in `n` whose sign is decided, ascending (exact
    /// strings).
    pub function: Vec<String>,
    /// Its name in the evidence (for example `c_0(n) c_3(n)`).
    pub function_name: String,
    /// The relation decided.
    pub condition: IndexSignCondition,
    /// The exact decision, with its certificate when it holds.
    pub decision: IndexSignDecision,
}

impl IndexRealRootednessCondition {
    /// Whether the condition holds at every index of the range.
    pub fn holds(&self) -> bool {
        self.decision.holds()
    }

    /// The decision in one sentence.
    pub fn evidence(&self) -> String {
        self.decision.describe(&self.function_name)
    }
}

/// The overall outcome of [`decide_index_polynomial_real_rootedness`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
pub enum IndexRealRootednessStatus {
    /// Every condition holds: the statement is proved for every index.
    Proved,
    /// The statement is false at `index` (exact root isolation there).
    Fails {
        /// The smallest failing index found (exact integer string in JSON).
        #[serde(with = "crate::integer_range_sign::exact_serde::integer")]
        index: BigInt,
        /// What fails there.
        reason: String,
    },
    /// The criterion is inconclusive or a budget was exceeded; nothing is
    /// claimed.
    Undecided {
        /// Why.
        reason: String,
    },
}

/// Why [`IndexRealRootednessReport::verify`] rejected a report.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum IndexRealRootednessError {
    /// The recorded coefficients do not parse or exceed the limits.
    InvalidInput(String),
    /// The recorded conditions differ from the recomputed ones.
    ConditionMismatch(String),
    /// A sign certificate failed its replay.
    Certificate(String),
    /// The recorded status is not supported by the conditions.
    Status(String),
}

impl fmt::Display for IndexRealRootednessError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput(message) => write!(f, "invalid input: {message}"),
            Self::ConditionMismatch(message) => write!(f, "condition mismatch: {message}"),
            Self::Certificate(message) => write!(f, "sign certificate rejected: {message}"),
            Self::Status(message) => write!(f, "status not supported: {message}"),
        }
    }
}

impl std::error::Error for IndexRealRootednessError {}

/// The decision of [`decide_index_polynomial_real_rootedness`], with every
/// condition and its certificate.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IndexRealRootednessReport {
    /// `coefficients[j]` is `c_j(n)`, ascending in `n` (exact strings); the
    /// outer vector is ascending in `z`.
    pub coefficients: Vec<Vec<String>>,
    /// The index range.
    pub range: IntegerRange,
    /// Whether every root is also required to be `<= 0`.
    pub nonpositive_roots: bool,
    /// The degree in `z` (largest `j` with `c_j` not the zero polynomial),
    /// `None` for the zero polynomial.
    pub degree: Option<usize>,
    /// The criterion used: `zero`, `linear`, `quadratic_discriminant` or
    /// `hermite_power_sums`.
    pub criterion: String,
    /// The conditions, each decided for every index of the range.
    pub conditions: Vec<IndexRealRootednessCondition>,
    /// The outcome.
    pub status: IndexRealRootednessStatus,
}

impl IndexRealRootednessReport {
    /// Whether the statement is proved for every index of the range.
    pub fn holds(&self) -> bool {
        self.status == IndexRealRootednessStatus::Proved
    }

    /// The statement in words.
    pub fn statement(&self) -> String {
        statement_text(self.nonpositive_roots)
    }

    /// Replay the report: recompute the condition polynomials from the
    /// recorded coefficients, check each recorded condition against them and
    /// replay every sign certificate; a `proved` status needs every condition
    /// to hold.
    pub fn verify(&self) -> Result<(), IndexRealRootednessError> {
        let coefficients = parse_coefficient_strings(&self.coefficients)?;
        let (degree, criterion, specs) =
            match condition_specs(&coefficients, self.nonpositive_roots) {
                Ok(specs) => specs,
                // The criterion does not apply; such a report claims nothing.
                Err(_)
                    if self.conditions.is_empty()
                        && matches!(self.status, IndexRealRootednessStatus::Undecided { .. }) =>
                {
                    return Ok(())
                }
                Err(error) => return Err(error),
            };
        if degree != self.degree || criterion != self.criterion {
            return Err(IndexRealRootednessError::ConditionMismatch(format!(
                "recomputed degree {degree:?} and criterion {criterion}"
            )));
        }
        if specs.len() != self.conditions.len() {
            return Err(IndexRealRootednessError::ConditionMismatch(format!(
                "{} conditions recorded, {} recomputed",
                self.conditions.len(),
                specs.len()
            )));
        }
        for (spec, recorded) in specs.iter().zip(&self.conditions) {
            if spec.name != recorded.name
                || spec.condition != recorded.condition
                || polynomial_strings(&spec.function) != recorded.function
            {
                return Err(IndexRealRootednessError::ConditionMismatch(format!(
                    "condition {} differs from the recomputed {}",
                    recorded.name, spec.name
                )));
            }
            if let IndexSignDecision::Holds { certificate } = &recorded.decision {
                if vec_poly::trim(&certificate.numerator) != vec_poly::trim(&spec.function)
                    || vec_poly::trim(&certificate.denominator) != vec![Q::one()]
                    || certificate.condition != spec.condition
                    || certificate.range != self.range
                {
                    return Err(IndexRealRootednessError::ConditionMismatch(format!(
                        "the certificate of {} decides another statement",
                        recorded.name
                    )));
                }
                certificate.verify().map_err(|error| {
                    IndexRealRootednessError::Certificate(format!("{}: {error}", recorded.name))
                })?;
            }
        }
        match &self.status {
            IndexRealRootednessStatus::Proved => {
                if let Some(open) = self.conditions.iter().find(|c| !c.holds()) {
                    return Err(IndexRealRootednessError::Status(format!(
                        "proved, but {} does not hold",
                        open.name
                    )));
                }
            }
            IndexRealRootednessStatus::Fails { index, .. } => {
                if !self.range.contains(index) {
                    return Err(IndexRealRootednessError::Status(format!(
                        "the failing index {index} lies outside the range"
                    )));
                }
                if property_holds_at(&coefficients, index, self.nonpositive_roots) {
                    return Err(IndexRealRootednessError::Status(format!(
                        "the property holds at the recorded failing index {index}"
                    )));
                }
            }
            IndexRealRootednessStatus::Undecided { .. } => {}
        }
        Ok(())
    }
}

/// One condition before its sign is decided.
struct ConditionSpec {
    name: String,
    statement: String,
    function: Vec<Q>,
    function_name: String,
    condition: IndexSignCondition,
}

fn statement_text(nonpositive_roots: bool) -> String {
    if nonpositive_roots {
        "for every n in the range, the polynomial f(n, z) in z is zero or real-rooted with every \
         root <= 0"
            .into()
    } else {
        "for every n in the range, the polynomial f(n, z) in z is zero or real-rooted".into()
    }
}

fn polynomial_strings(polynomial: &[Q]) -> Vec<String> {
    vec_poly::trim(polynomial)
        .iter()
        .map(format_rational_coeff)
        .collect()
}

fn parse_coefficient_strings(
    coefficients: &[Vec<String>],
) -> Result<Vec<Vec<Q>>, IndexRealRootednessError> {
    coefficients
        .iter()
        .map(|row| {
            row.iter()
                .map(|c| {
                    parse_rational_coeff(c)
                        .map_err(|e| IndexRealRootednessError::InvalidInput(e.to_string()))
                })
                .collect()
        })
        .collect()
}

/// The trimmed coefficients and the degree in `z`.
fn normalize(coefficients: &[Vec<Q>]) -> (Vec<Vec<Q>>, Option<usize>) {
    let mut out: Vec<Vec<Q>> = coefficients.iter().map(|c| vec_poly::trim(c)).collect();
    while out.last().is_some_and(|c| vec_poly::is_zero(c)) {
        out.pop();
    }
    let degree = out.len().checked_sub(1);
    (out, degree)
}

fn product_condition(
    coefficients: &[Vec<Q>],
    i: usize,
    j: usize,
    variable_note: &str,
) -> Option<ConditionSpec> {
    let (ci, cj) = (&coefficients[i], &coefficients[j]);
    if vec_poly::is_zero(ci) || vec_poly::is_zero(cj) {
        return None;
    }
    Some(ConditionSpec {
        name: format!("coefficients_{i}_{j}_same_sign"),
        statement: format!(
            "the coefficients of z^{i} and z^{j} have the same sign (or one vanishes) at every \
             n{variable_note}"
        ),
        function: vec_poly::trim(&vec_poly::mul(ci, cj)),
        function_name: format!("c_{i}(n) c_{j}(n)"),
        condition: IndexSignCondition::Nonnegative,
    })
}

/// The scaled power sums `T_0, ..., T_(2d-2)` (module documentation).
fn scaled_power_sums(coefficients: &[Vec<Q>], degree: usize) -> Vec<Vec<Q>> {
    let a = &coefficients[degree];
    let mut a_powers = vec![vec![Q::one()]];
    for _ in 1..degree {
        let next = vec_poly::mul(a_powers.last().expect("nonempty"), a);
        a_powers.push(next);
    }
    let mut sums: Vec<Vec<Q>> = vec![vec![Q::from_integer(BigInt::from(degree))]];
    for k in 1..=2 * degree - 2 {
        let mut total = vec![Q::zero()];
        for j in 1..=k.min(degree) {
            let previous = if j == k {
                vec![Q::from_integer(BigInt::from(k))]
            } else {
                sums[k - j].clone()
            };
            let term = vec_poly::mul(
                &vec_poly::mul(&coefficients[degree - j], &a_powers[j - 1]),
                &previous,
            );
            total = vec_poly::sub(&total, &term);
        }
        sums.push(vec_poly::trim(&total));
    }
    sums
}

/// The leading principal minors of order `2..=d` of `M = (T_(i+j))`, each
/// divided by a positive rational (so with the sign of the true minor), or
/// `None` when a pivot vanishes identically.
fn hermite_minors(coefficients: &[Vec<Q>], degree: usize) -> Option<Vec<Vec<Q>>> {
    let sums = scaled_power_sums(coefficients, degree);
    let mut scale = BigInt::one();
    for sum in &sums {
        for c in sum {
            scale = scale.lcm(c.denom());
        }
    }
    let integer: Vec<Polynomial<BigInt>> = sums
        .iter()
        .map(|sum| {
            Polynomial::new(
                sum.iter()
                    .map(|c| (c * Q::from_integer(scale.clone())).to_integer())
                    .collect(),
            )
        })
        .collect();
    let matrix: Vec<Vec<Polynomial<BigInt>>> = (0..degree)
        .map(|i| (0..degree).map(|j| integer[i + j].clone()).collect())
        .collect();
    let minors = bareiss_leading_principal_minors_polynomial_bigint(&matrix)?;
    Some(
        minors
            .into_iter()
            .skip(1)
            .map(|minor| {
                let coeffs = minor.coeffs();
                let content = coeffs
                    .iter()
                    .fold(BigInt::zero(), |g, c| g.gcd(c))
                    .max(BigInt::one());
                coeffs
                    .iter()
                    .map(|c| Q::from_integer(c / &content))
                    .collect()
            })
            .collect(),
    )
}

type Specs = (Option<usize>, String, Vec<ConditionSpec>);

fn condition_specs(
    coefficients: &[Vec<Q>],
    nonpositive_roots: bool,
) -> Result<Specs, IndexRealRootednessError> {
    let (coefficients, degree) = normalize(coefficients);
    let Some(degree) = degree else {
        return Ok((None, "zero".into(), Vec::new()));
    };
    if degree > MAX_INDEX_REAL_ROOTEDNESS_DEGREE {
        return Err(IndexRealRootednessError::InvalidInput(format!(
            "degree {degree} in z exceeds {MAX_INDEX_REAL_ROOTEDNESS_DEGREE}"
        )));
    }
    let mut specs = Vec::new();
    let criterion = match degree {
        0 | 1 => {
            if nonpositive_roots && degree == 1 {
                specs.extend(product_condition(&coefficients, 0, 1, ""));
            }
            "linear"
        }
        2 => {
            let (c0, c1, c2) = (&coefficients[0], &coefficients[1], &coefficients[2]);
            let discriminant = vec_poly::sub(
                &vec_poly::mul(c1, c1),
                &vec_poly::scale(&vec_poly::mul(c0, c2), &Q::from_integer(4.into())),
            );
            specs.push(ConditionSpec {
                name: "discriminant_nonnegative".into(),
                statement: "the quadratic has a nonnegative discriminant (real roots; a \
                            vanishing leading coefficient leaves a linear polynomial) at every n"
                    .into(),
                function: vec_poly::trim(&discriminant),
                function_name: "c_1(n)^2 - 4 c_0(n) c_2(n)".into(),
                condition: IndexSignCondition::Nonnegative,
            });
            if nonpositive_roots {
                for (i, j) in [(0, 1), (0, 2), (1, 2)] {
                    specs.extend(product_condition(&coefficients, i, j, ""));
                }
            }
            "quadratic_discriminant"
        }
        _ => {
            specs.push(ConditionSpec {
                name: "leading_coefficient_nonzero".into(),
                statement: format!(
                    "the coefficient of z^{degree} does not vanish at any n (the degree stays \
                     {degree})"
                ),
                function: coefficients[degree].clone(),
                function_name: format!("c_{degree}(n)"),
                condition: IndexSignCondition::Nonzero,
            });
            let minors = hermite_minors(&coefficients, degree).ok_or_else(|| {
                IndexRealRootednessError::Status(
                    "a leading principal minor of the Hermite matrix vanishes identically in n \
                     (repeated or common roots for every n); the criterion does not apply"
                        .into(),
                )
            })?;
            for (offset, minor) in minors.into_iter().enumerate() {
                let order = offset + 2;
                specs.push(ConditionSpec {
                    name: format!("hermite_minor_{order}_positive"),
                    statement: format!(
                        "the leading principal minor of order {order} of the Hermite matrix of \
                         Newton power sums is positive at every n (Sylvester's criterion; all \
                         {degree} roots are real and simple when every order 2..={degree} is)"
                    ),
                    function: minor,
                    function_name: format!("Delta_{order}(n) (a positive multiple)"),
                    condition: IndexSignCondition::Positive,
                });
            }
            if nonpositive_roots {
                for j in 0..degree {
                    specs.extend(product_condition(&coefficients, j, degree, ""));
                }
            }
            "hermite_power_sums"
        }
    };
    Ok((Some(degree), criterion.into(), specs))
}

/// `f(index, .)` evaluated at one index.
fn row_at(coefficients: &[Vec<Q>], index: &BigInt) -> Vec<Q> {
    let n = Q::from_integer(index.clone());
    vec_poly::trim(
        &coefficients
            .iter()
            .map(|c| vec_poly::evaluate(c, &n))
            .collect::<Vec<_>>(),
    )
}

/// Whether the property holds at one index (exact root isolation).
fn property_holds_at(coefficients: &[Vec<Q>], index: &BigInt, nonpositive_roots: bool) -> bool {
    let row = row_at(coefficients, index);
    let isolation = isolate_real_roots_rational_coeffs(&row);
    if nonpositive_roots {
        isolation.real_rooted_in(&RealInterval::at_most(Q::zero()))
    } else {
        isolation.is_real_rooted()
    }
}

/// Decide, for every integer `n` of `range`, that `f(n, z) = sum_j
/// coefficients[j](n) z^j` is zero or real-rooted (with every root `<= 0`
/// when `nonpositive_roots`), exactly (module documentation).
///
/// `coefficients[j]` is `c_j(n)`, ascending in `n`; the outer vector is
/// ascending in `z`.  A degree in `z` above
/// [`MAX_INDEX_REAL_ROOTEDNESS_DEGREE`] or a Hermite minor that vanishes
/// identically gives [`IndexRealRootednessStatus::Undecided`].
///
/// ```
/// use polytool::index_real_rootedness::decide_index_polynomial_real_rootedness;
/// use polytool::integer_range_sign::IntegerRange;
/// use polytool::BigRational;
///
/// let q = |v: i64| BigRational::from_integer(v.into());
/// // f(n, z) = (z + 1)(z + 2)(z + n) = 2n + (3n + 2) z + (n + 3) z^2 + z^3.
/// let f = vec![
///     vec![q(0), q(2)],
///     vec![q(2), q(3)],
///     vec![q(3), q(1)],
///     vec![q(1)],
/// ];
/// let report = decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(3), true);
/// assert!(report.holds());
/// report.verify().unwrap();
/// // At n = 1 and n = 2 a root is repeated: the criterion is inconclusive there.
/// let report = decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(0), true);
/// assert!(!report.holds());
/// ```
pub fn decide_index_polynomial_real_rootedness(
    coefficients: &[Vec<BigRational>],
    range: &IntegerRange,
    nonpositive_roots: bool,
) -> IndexRealRootednessReport {
    let (normalized, degree) = normalize(coefficients);
    let recorded: Vec<Vec<String>> = normalized.iter().map(|c| polynomial_strings(c)).collect();
    let mut report = IndexRealRootednessReport {
        coefficients: recorded,
        range: range.clone(),
        nonpositive_roots,
        degree,
        criterion: String::new(),
        conditions: Vec::new(),
        status: IndexRealRootednessStatus::Proved,
    };
    let specs = match condition_specs(&normalized, nonpositive_roots) {
        Ok((_, criterion, specs)) => {
            report.criterion = criterion;
            specs
        }
        Err(error) => {
            report.criterion = if degree.is_some_and(|d| d > MAX_INDEX_REAL_ROOTEDNESS_DEGREE) {
                "none".into()
            } else {
                "hermite_power_sums".into()
            };
            report.status = IndexRealRootednessStatus::Undecided {
                reason: error.to_string(),
            };
            return report;
        }
    };
    let budget = IndexSignBudget {
        maximum_degree: MAX_INDEX_REAL_ROOTEDNESS_CONDITION_DEGREE,
        ..IndexSignBudget::default()
    };
    for spec in specs {
        let decision = decide_index_rational_function_sign_with_budget(
            &spec.function,
            &[Q::one()],
            range,
            spec.condition,
            &budget,
        );
        report.conditions.push(IndexRealRootednessCondition {
            name: spec.name,
            statement: spec.statement,
            function: polynomial_strings(&spec.function),
            function_name: spec.function_name,
            condition: spec.condition,
            decision,
        });
    }
    report.status = overall_status(&normalized, &report.conditions, nonpositive_roots);
    report
}

fn overall_status(
    coefficients: &[Vec<Q>],
    conditions: &[IndexRealRootednessCondition],
    nonpositive_roots: bool,
) -> IndexRealRootednessStatus {
    if let Some(undecided) = conditions
        .iter()
        .find(|c| matches!(c.decision, IndexSignDecision::Undecided { .. }))
    {
        return IndexRealRootednessStatus::Undecided {
            reason: format!("{}: {}", undecided.name, undecided.evidence()),
        };
    }
    let mut failing: Vec<(&BigInt, &IndexRealRootednessCondition)> = conditions
        .iter()
        .filter_map(|c| c.decision.failing_index().map(|index| (index, c)))
        .collect();
    if failing.is_empty() {
        return IndexRealRootednessStatus::Proved;
    }
    failing.sort_by(|a, b| a.0.cmp(b.0));
    for (index, condition) in &failing {
        if !property_holds_at(coefficients, index, nonpositive_roots) {
            let what = if nonpositive_roots {
                "is not real-rooted with every root <= 0"
            } else {
                "is not real-rooted"
            };
            return IndexRealRootednessStatus::Fails {
                index: (*index).clone(),
                reason: format!(
                    "f({index}, z) {what} (exact root isolation; first seen by {})",
                    condition.name
                ),
            };
        }
    }
    let (index, condition) = failing[0];
    IndexRealRootednessStatus::Undecided {
        reason: format!(
            "{} {}, but f({index}, z) has the property there (exact root isolation): the \
             criterion is inconclusive (a repeated root or a degree drop)",
            condition.name,
            condition.evidence()
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(v: i64) -> Q {
        Q::from_integer(v.into())
    }

    fn qr(num: i64, den: i64) -> Q {
        Q::new(num.into(), den.into())
    }

    /// The coefficients in `z` of `prod (z + r_i(n))` with `r_i` affine in `n`.
    fn product_of_linear(roots: &[(i64, i64)]) -> Vec<Vec<Q>> {
        let mut out: Vec<Vec<Q>> = vec![vec![q(1)]];
        for (constant, slope) in roots {
            let linear = vec![q(*constant), q(*slope)];
            let mut next = vec![vec![q(0)]; out.len() + 1];
            for (j, c) in out.iter().enumerate() {
                next[j] = vec_poly::add(&next[j], &vec_poly::mul(c, &linear));
                next[j + 1] = vec_poly::add(&next[j + 1], c);
            }
            out = next;
        }
        out
    }

    #[test]
    fn distinct_negative_roots_are_proved_and_replay() {
        // (z + 1)(z + n + 2)(z + 2n + 5): distinct negative roots for n >= 0.
        let f = product_of_linear(&[(1, 0), (2, 1), (5, 2)]);
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(0), true);
        assert!(report.holds(), "{report:?}");
        assert_eq!(report.criterion, "hermite_power_sums");
        assert_eq!(report.degree, Some(3));
        report.verify().unwrap();
    }

    #[test]
    fn real_but_positive_roots_fail_only_the_sign_conditions() {
        // (z - 1)(z + n + 2)(z + 2n + 5) at n >= 0: real, simple, one positive root.
        let f = product_of_linear(&[(-1, 0), (2, 1), (5, 2)]);
        let range = IntegerRange::starting_at(0);
        let real = decide_index_polynomial_real_rootedness(&f, &range, false);
        assert!(real.holds(), "{real:?}");
        let nonpositive = decide_index_polynomial_real_rootedness(&f, &range, true);
        assert!(matches!(
            nonpositive.status,
            IndexRealRootednessStatus::Fails { ref index, .. } if *index == BigInt::from(0)
        ));
        nonpositive.verify().unwrap();
    }

    #[test]
    fn nonreal_roots_from_some_index_on_are_a_genuine_failure() {
        // z^3 + (n - 10) z: roots 0, +-sqrt(10 - n); real and simple for n < 10, a triple
        // root at n = 10, nonreal from n = 11 on.
        let f = vec![vec![q(0)], vec![q(-10), q(1)], vec![q(0)], vec![q(1)]];
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(11), false);
        match &report.status {
            IndexRealRootednessStatus::Fails { index, .. } => assert_eq!(*index, BigInt::from(11)),
            other => panic!("unexpected {other:?}"),
        }
        report.verify().unwrap();
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::closed(0, 9), false);
        assert!(report.holds(), "{report:?}");
        report.verify().unwrap();
        // The first failure is the triple root at n = 10: inconclusive, not false.
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(0), false);
        assert!(matches!(
            report.status,
            IndexRealRootednessStatus::Undecided { .. }
        ));
    }

    #[test]
    fn repeated_roots_at_one_index_are_inconclusive_not_failures() {
        // (z + 1)(z + 2)(z + n): a double root at n = 1 and n = 2.
        let f = product_of_linear(&[(1, 0), (2, 0), (0, 1)]);
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(1), true);
        assert!(matches!(
            report.status,
            IndexRealRootednessStatus::Undecided { .. }
        ));
        report.verify().unwrap();
    }

    #[test]
    fn identically_repeated_roots_are_undecided() {
        // (z + 1)^2 (z + n + 2): the Hermite matrix is singular for every n.
        let f = product_of_linear(&[(1, 0), (1, 0), (2, 1)]);
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(0), true);
        assert!(matches!(
            report.status,
            IndexRealRootednessStatus::Undecided { .. }
        ));
    }

    #[test]
    fn low_degrees_use_direct_conditions() {
        // n z^2 + (2n + 1) z + 1: discriminant 4n^2 + 1 > 0, signs agree for n >= 0.
        let f = vec![vec![q(1)], vec![q(1), q(2)], vec![q(0), q(1)]];
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(0), true);
        assert!(report.holds(), "{report:?}");
        assert_eq!(report.criterion, "quadratic_discriminant");
        report.verify().unwrap();
        // A linear polynomial (n - 3) + z has a positive root for n < 3.
        let f = vec![vec![q(-3), q(1)], vec![q(1)]];
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(0), true);
        assert!(matches!(
            report.status,
            IndexRealRootednessStatus::Fails { .. }
        ));
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(3), true);
        assert!(report.holds());
    }

    #[test]
    fn rational_coefficients_and_tampering_are_checked() {
        // (z + 1/2)(z + n + 1)(z + n/3 + 2) in clear form.
        let half = vec![qr(1, 2)];
        let a = vec![q(1), q(1)];
        let b = vec![q(2), qr(1, 3)];
        let f = vec![
            vec_poly::mul(&vec_poly::mul(&half, &a), &b),
            vec_poly::add(
                &vec_poly::add(&vec_poly::mul(&half, &a), &vec_poly::mul(&half, &b)),
                &vec_poly::mul(&a, &b),
            ),
            vec_poly::add(&vec_poly::add(&half, &a), &b),
            vec![q(1)],
        ];
        let report =
            decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(0), true);
        assert!(report.holds(), "{report:?}");
        report.verify().unwrap();
        let mut tampered = report.clone();
        tampered.coefficients[0] = vec!["-1".into()];
        assert!(tampered.verify().is_err());
    }

    #[test]
    fn euler_multipliers_of_rectangular_schubert_matroids() {
        // A_(w,n)(z) = sum_(i < w) (w - i)! binom(w + n, i) (z)_i for w = 4, 5, 6:
        // negative simple roots for every n >= 0.
        for w in 4..=6usize {
            let mut f: Vec<Vec<Q>> = vec![vec![q(0)]; w];
            for i in 0..w {
                // binom(w + n, i) as a polynomial in n.
                let mut binomial = vec![q(1)];
                for t in 0..i {
                    binomial =
                        vec_poly::mul(&binomial, &[Q::from_integer(BigInt::from(w - t)), q(1)]);
                    binomial = vec_poly::scale(&binomial, &qr(1, (t + 1) as i64));
                }
                let factorial: i64 = (1..=(w - i) as i64).product();
                // (z)_i = z (z + 1) ... (z + i - 1).
                let mut rising = vec![q(1)];
                for t in 0..i {
                    rising = vec_poly::mul(&rising, &[q(t as i64), q(1)]);
                }
                for (j, c) in rising.iter().enumerate() {
                    let term = vec_poly::scale(&binomial, &(c * q(factorial)));
                    f[j] = vec_poly::add(&f[j], &term);
                }
            }
            let report =
                decide_index_polynomial_real_rootedness(&f, &IntegerRange::starting_at(0), true);
            assert!(report.holds(), "w = {w}: {:?}", report.status);
            report.verify().unwrap();
        }
    }
}
