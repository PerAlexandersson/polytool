//! Exact finite input for the reverse-Hermite recurrence-transport theorem.
//!
//! This adapter checks two lag operators and all supplied seeds. It exports
//! independent recurrence definitions and a Lean proof using the corresponding
//! general RealRooted theorem; it does not run Lean or discover a parent proof.

use super::map::apply_with_rows;
use super::{EvenDerivativeCoefficients, MAX_BASIS_MAP_LIFT_CHECKED_ROWS};
use crate::recurrence::{
    format_rational_coeff, validate_lean_recurrence_name, Recurrence, RecurrenceError,
    RecurrenceJson, RecurrenceSign,
};
use crate::{vec_poly, BigRational};
use num_traits::{One, Zero};
use serde::{Deserialize, Serialize};

type Q = BigRational;

/// JSON schema of a [`ReverseHermiteReplayExport`].
pub const REVERSE_HERMITE_REPLAY_SCHEMA: &str = "polytool.reverse-hermite-replay.v1";

/// One lag operator `a(n) (X + X D) + b(n)` in the source recurrence.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReverseHermiteLagCoefficients {
    /// `a(n)`, exact rational coefficients in ascending powers of the absolute
    /// target index `n`. The target operator is `a(n) (X + 2 X D) + b(n)`.
    pub multiplication: Vec<String>,
    /// `b(n)`, exact rational coefficients in ascending powers of `n`.
    pub constant: Vec<String>,
}

/// Finite structural input for the RealRooted reverse-Hermite transport theorem.
///
/// Both records define sequences independently, starting at index zero. Their
/// homogeneous unit-leader rules start after the same seed prefix, and have
/// at most two lags. The source lag operators are `a(n) (X + X D) + b(n)`;
/// the target replaces `X D` by `2 X D`. Every target seed is the exact
/// reverse-Hermite image of the corresponding source seed.
///
/// [`Self::verify`] repeats these finite checks. [`Self::to_lean`] generates
/// source text with an all-index identity proof, but neither function invokes
/// Lean. No real-rootedness claim or identification with an external family is
/// included. In particular a finite fitted recurrence still needs a proof
/// that it defines the family of interest.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReverseHermiteReplayExport {
    /// [`REVERSE_HERMITE_REPLAY_SCHEMA`].
    pub schema: String,
    /// Independently defined source, with canonical exact seeds and coefficients.
    pub source: RecurrenceJson,
    /// Independently defined target, with canonical exact seeds and coefficients.
    pub target: RecurrenceJson,
    /// The two source operators, ordered by lag: entry zero is lag one.
    pub lag_coefficients: [ReverseHermiteLagCoefficients; 2],
    /// Always `"not_attempted"`: exporting text is not Lean elaboration.
    pub lean_replay: String,
}

#[derive(Default)]
struct Lag {
    multiplication: Vec<Q>,
    constant: Vec<Q>,
    derivative: Vec<Q>,
}

fn unsupported() -> RecurrenceError {
    RecurrenceError::Unsupported(
        "reverse-Hermite replay requires homogeneous unit-leader rules with \
         lag operators a(n) (X + X D) + b(n), and X + 2 X D in the target"
            .into(),
    )
}

fn lag_coefficients(rule: &Recurrence, derivative_scale: i32) -> Result<[Lag; 2], RecurrenceError> {
    if rule.denominator.as_ref().is_some_and(|p| !p.is_one())
        || rule.inhomogeneous.as_ref().is_some_and(|p| !p.is_zero())
    {
        return Err(unsupported());
    }
    let mut lags = [Lag::default(), Lag::default()];
    for term in &rule.terms {
        if !(1..=2).contains(&term.offset)
            || term.deriv_order > 1
            || term.sign != RecurrenceSign::None
        {
            return Err(unsupported());
        }
        let lag = &mut lags[term.offset - 1];
        for (i, row) in term.coeff.coeffs.iter().enumerate() {
            for (j, value) in row.iter().enumerate().filter(|(_, c)| !c.is_zero()) {
                let values = match (term.deriv_order, j) {
                    (0, 0) => &mut lag.constant,
                    (0, 1) => &mut lag.multiplication,
                    (1, 1) => &mut lag.derivative,
                    _ => return Err(unsupported()),
                };
                values.resize(values.len().max(i + 1), Q::zero());
                values[i] += value;
            }
        }
    }
    let scale = Q::from_integer(derivative_scale.into());
    for lag in &mut lags {
        lag.multiplication = vec_poly::trim(&lag.multiplication);
        lag.constant = vec_poly::trim(&lag.constant);
        if vec_poly::trim(&lag.derivative) != vec_poly::scale(&lag.multiplication, &scale) {
            return Err(unsupported());
        }
    }
    Ok(lags)
}

/// Export the finite coefficient identities and seeds for reverse-Hermite replay.
///
/// This checks complete exact coefficient arrays, rather than evaluating an
/// operator identity on a finite sample. The fixed identity used in Lean is
/// `T ((X + X D) p) = (X + 2 X D) (T p)`. Seed images use the existing exact
/// even-derivative basis with `c_k = 1 / (2^k k!)`.
///
/// # Errors
/// Returns [`RecurrenceError::Unsupported`] outside the documented operator
/// shape, [`RecurrenceError::InvalidInput`] for different index origins, seed
/// counts or seed images, and the exact recurrence parser's errors. Both
/// records must start at zero and supply between two and
/// [`MAX_BASIS_MAP_LIFT_CHECKED_ROWS`] seeds. Seed degrees are limited by
/// [`super::MAX_BASIS_MAP_ROWS`].
pub fn export_reverse_hermite_replay(
    source: &RecurrenceJson,
    target: &RecurrenceJson,
) -> Result<ReverseHermiteReplayExport, RecurrenceError> {
    let (source_rule, source_first, source_seeds) = source.to_recurrence_parts()?;
    let (target_rule, target_first, target_seeds) = target.to_recurrence_parts()?;
    if source_first != 0 || target_first != 0 {
        return Err(RecurrenceError::InvalidInput(
            "reverse-Hermite replay requires both sequences to start at zero".into(),
        ));
    }
    if source_seeds.len() != target_seeds.len()
        || !(2..=MAX_BASIS_MAP_LIFT_CHECKED_ROWS).contains(&source_seeds.len())
    {
        return Err(RecurrenceError::InvalidInput(
            "reverse-Hermite replay requires equal seed counts between two and 64".into(),
        ));
    }
    let source_lags = lag_coefficients(&source_rule, 1)?;
    let target_lags = lag_coefficients(&target_rule, 2)?;
    if source_lags
        .iter()
        .zip(&target_lags)
        .any(|(s, t)| s.multiplication != t.multiplication || s.constant != t.constant)
    {
        return Err(RecurrenceError::InvalidInput(
            "the two recurrences have different lag coefficients".into(),
        ));
    }
    let basis_count = source_seeds.iter().map(Vec::len).max().unwrap_or(1);
    let basis_rows = EvenDerivativeCoefficients::RationalRatio {
        numerator: vec!["1".into()],
        denominator: vec!["2".into(), "2".into()],
    }
    .basis_rows(basis_count)?;
    for (i, (source_seed, target_seed)) in source_seeds.iter().zip(&target_seeds).enumerate() {
        if apply_with_rows(source_seed, &basis_rows) != *target_seed {
            return Err(RecurrenceError::InvalidInput(format!(
                "target seed {i} is not the reverse-Hermite image of source seed {i}"
            )));
        }
    }
    Ok(ReverseHermiteReplayExport {
        schema: REVERSE_HERMITE_REPLAY_SCHEMA.into(),
        source: RecurrenceJson::from_recurrence_rational(&source_rule, 0, &source_seeds, None),
        target: RecurrenceJson::from_recurrence_rational(&target_rule, 0, &target_seeds, None),
        lag_coefficients: source_lags.map(|lag| ReverseHermiteLagCoefficients {
            multiplication: lag
                .multiplication
                .iter()
                .map(format_rational_coeff)
                .collect(),
            constant: lag.constant.iter().map(format_rational_coeff).collect(),
        }),
        lean_replay: "not_attempted".into(),
    })
}

fn lean_rational(value: &Q) -> String {
    if value.denom().is_one() {
        format!("({} : ℝ)", value.numer())
    } else {
        format!("({} : ℝ) / {}", value.numer(), value.denom())
    }
}

fn lean_polynomial(values: &[Q], index: bool) -> String {
    let terms: Vec<_> = values
        .iter()
        .enumerate()
        .filter(|(_, value)| !value.is_zero())
        .map(|(degree, value)| {
            let coefficient = lean_rational(value);
            if index {
                match degree {
                    0 => coefficient,
                    1 => format!("({coefficient}) * (n : ℝ)"),
                    _ => format!("({coefficient}) * (n : ℝ) ^ {degree}"),
                }
            } else {
                match degree {
                    0 => format!("C ({coefficient})"),
                    1 => format!("C ({coefficient}) * X"),
                    _ => format!("C ({coefficient}) * X ^ {degree}"),
                }
            }
        })
        .collect();
    if terms.is_empty() {
        "0".into()
    } else {
        terms.join(" + ")
    }
}

fn lean_definition(name: &str, seeds: &[Vec<Q>], doubled: bool) -> String {
    let count = seeds.len();
    let mut lines = vec![
        format!("/-- The {name} sequence, defined by its exported recurrence and seeds. -/"),
        format!("def {name} : ℕ → ℝ[X]"),
    ];
    for (i, row) in seeds.iter().enumerate() {
        lines.push(format!("  | {i} => {}", lean_polynomial(row, false)));
    }
    let mut summands = Vec::new();
    for (lag, a, b) in [
        (1, "lagOneMultiplication", "lagOneConstant"),
        (2, "lagTwoMultiplication", "lagTwoConstant"),
    ] {
        let previous = count - lag;
        let argument = if previous == 0 {
            "n".into()
        } else {
            format!("(n + {previous})")
        };
        let a = format!("{a} (n + {count})");
        let b = format!("{b} (n + {count})");
        let derivative = if doubled {
            format!("2 * {a}")
        } else {
            a.clone()
        };
        summands.push(format!(
            "((C ({a}) * X +\n\
             \x20         C ({b})) * {name} {argument} +\n\
             \x20       C ({derivative}) * X * ({name} {argument}).derivative)"
        ));
    }
    lines.push(format!(
        "  | n + {count} =>\n      {}",
        summands.join(" +\n      ")
    ));
    lines.join("\n")
}

impl ReverseHermiteReplayExport {
    /// Recompute every finite structural and seed check and reject altered fields.
    /// This does not invoke Lean or check a real-rootedness theorem.
    ///
    /// # Errors
    /// Errors from [`export_reverse_hermite_replay`], or
    /// [`RecurrenceError::VerificationFailed`] for changed derived data or status.
    pub fn verify(&self) -> Result<(), RecurrenceError> {
        if *self != export_reverse_hermite_replay(&self.source, &self.target)? {
            return Err(RecurrenceError::VerificationFailed(
                "reverse-Hermite export differs from its exact reconstruction".into(),
            ));
        }
        Ok(())
    }

    /// Generate independent Lean definitions `source` and `target` and their
    /// all-index identity in a simple or qualified namespace, using
    /// `RealRooted.eq_reverseHermiteTransform_of_lag_two`.
    ///
    /// The output has no proof holes. It still requires Lean elaboration in a
    /// RealRooted checkout with `Transforms.ReverseHermiteTransport`; this
    /// function never changes [`Self::lean_replay`] from `not_attempted`.
    ///
    /// # Errors
    /// A failed [`Self::verify`] or a namespace component rejected by
    /// [`validate_lean_recurrence_name`].
    pub fn to_lean(&self, namespace: &str) -> Result<String, RecurrenceError> {
        for component in namespace.split('.') {
            validate_lean_recurrence_name(component)?;
        }
        self.verify()?;
        let (source_rule, _, source_seeds) = self.source.to_recurrence_parts()?;
        let (_, _, target_seeds) = self.target.to_recurrence_parts()?;
        let [first, second] = lag_coefficients(&source_rule, 1)?;
        let count = source_seeds.len();
        let start = count - 2;
        let mut lines = vec![
            "module".into(),
            String::new(),
            "public import RealRooted.Transforms.ReverseHermite.Basic".into(),
            "import RealRooted.Transforms.ReverseHermiteTransport".into(),
            String::new(),
            "/-! Generated recurrence identity; Lean replay has not been attempted by polytool.\n\
             Both sequences are defined by their own exact recurrence and seeds.\n\
             No real-rootedness or external-family identification is asserted here. -/"
                .into(),
            String::new(),
            "@[expose] public section".into(),
            "noncomputable section".into(),
            "open Polynomial RealRooted".into(),
            format!("namespace {namespace}"),
            String::new(),
        ];
        for (name, description, coefficients) in [
            (
                "lagOneMultiplication",
                "Multiplication coefficient at lag one",
                first.multiplication,
            ),
            (
                "lagOneConstant",
                "Constant coefficient at lag one",
                first.constant,
            ),
            (
                "lagTwoMultiplication",
                "Multiplication coefficient at lag two",
                second.multiplication,
            ),
            (
                "lagTwoConstant",
                "Constant coefficient at lag two",
                second.constant,
            ),
        ] {
            let value = lean_polynomial(&coefficients, true);
            lines.push(format!(
                "/-- {description}, evaluated at the absolute target index. -/"
            ));
            lines.push(if coefficients.iter().skip(1).all(Zero::is_zero) {
                format!("def {name} : ℕ → ℝ := fun _ => {value}")
            } else {
                format!("def {name} (n : ℕ) : ℝ := {value}")
            });
            lines.push(String::new());
        }
        lines.extend([
            lean_definition("source", &source_seeds, false),
            String::new(),
            lean_definition("target", &target_seeds, true),
            String::new(),
            "/-- The two independently defined sequences agree under the reverse-Hermite transform. -/"
                .into(),
            "theorem target_eq_transform (n : ℕ) :\n\
             \x20   target n = reverseHermiteTransform (source n) := by"
                .into(),
            format!(
                "  refine eq_reverseHermiteTransform_of_lag_two (P := source) (Q := target)\n\
                 \x20   {start} (fun n => lagOneMultiplication (n + {count}))\n\
                 \x20   (fun n => lagOneConstant (n + {count}))\n\
                 \x20   (fun n => lagTwoMultiplication (n + {count}))\n\
                 \x20   (fun n => lagTwoConstant (n + {count}))\n\
                 \x20   ?_ (fun _ => rfl) (fun _ => rfl) n"
            ),
            "  intro i hi\n\
             \x20 interval_cases i <;>\n\
             \x20   norm_num [source, target, reverseHermiteTransform_add,\n\
             \x20     reverseHermiteTransform_C_mul, reverseHermiteBasis] <;> ring"
                .into(),
            String::new(),
            format!("end {namespace}"),
            "end".into(),
            String::new(),
        ]);
        Ok(lines.join("\n"))
    }
}
