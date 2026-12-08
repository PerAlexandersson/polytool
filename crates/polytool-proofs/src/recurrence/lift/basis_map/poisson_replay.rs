//! Exact coefficient recognition and conditional Lean replay for Poisson steps.
//!
//! A single-lag rule `P_n = sum_j A_j(n, X) D^j P_(n-1)` has Poisson factor
//! `F = A_0` precisely when `j! A_j = c^j X^j D^j F` at every derivative
//! order. The comparison takes place in `Q[n, X]`, including every missing
//! derivative through the degree of `F`; finite row samples play no role.
//! Exported PF conclusions retain separate factor and seed hypotheses.

use super::{MAX_BASIS_MAP_LIFT_CHECKED_ROWS, MAX_BASIS_MAP_OPERATOR_TERMS};
use crate::numeric::factorial_bigint;
use crate::recurrence::implicit::algebra::{Biv, BivarConversion};
use crate::recurrence::{
    format_rational_coeff, parse_rational_coeff, validate_lean_recurrence_name, BivarPolyJson,
    Recurrence, RecurrenceError, RecurrenceJson, RecurrenceSign, RecurrenceTerm,
};
use crate::BigRational;
use num_traits::{One, Signed, Zero};
use serde::{Deserialize, Serialize};

type Q = BigRational;

/// JSON schema of a [`PoissonReplayExport`].
pub const POISSON_REPLAY_SCHEMA: &str = "polytool.poisson-replay.v1";

/// Maximum number of exact coefficient strings in a Poisson export, counting
/// every dense polynomial copy, all seeds, factorial witnesses and the parameter.
/// This bounds the output representation, independently of the theorem's degree.
pub const MAX_POISSON_REPLAY_COEFFICIENT_CELLS: usize = MAX_BASIS_MAP_OPERATOR_TERMS;

const LEAN_MODULE: &str = "RealRooted.Transforms.PoissonTransport";
const LEAN_IDENTITY_THEOREM: &str = "RealRooted.Poisson.sum_mul_iterate_derivative_eq_starC";
const LEAN_CERTIFICATE_TYPE: &str = "RealRooted.Poisson.RecurrenceCertificate";
const LEAN_SOURCE_REVISION: &str = "12c92de88e88aa2b8aa497dc8fc456d92f145d4c";

/// One full polynomial identity `j! A_j(n, X) = c^j X^j D^j F(n, X)`.
///
/// Both sides are stored in the existing bivariate coefficient format; no
/// specialization of the absolute row index `n` is used as evidence.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PoissonCoefficientIdentity {
    /// Derivative order `j`, starting at zero.
    pub derivative_order: usize,
    /// Exact integer `j!`, serialized as a string.
    pub factorial: String,
    /// Complete polynomial `j! A_j(n, X)` in ascending powers of `(n, X)`.
    pub left_hand_side: BivarPolyJson,
    /// Complete polynomial `c^j X^j D^j F(n, X)` in ascending powers of `(n, X)`.
    pub right_hand_side: BivarPolyJson,
}

/// Finite structural input for a Poisson recurrence certificate in RealRooted.
///
/// The recurrence is homogeneous, has unit leader and a single lag, and starts
/// at index zero after its entire supplied seed prefix. Its coefficient of
/// `D^j P_(n-1)` is entry `j` of [`Self::derivative_coefficients`], with all repeated
/// terms added exactly. The parameter is nonnegative, and the factor is
/// exactly `F(n, X) = A_0(n, X)`.
///
/// [`Self::verify`] repeats the full symbolic coefficient checks and rejects
/// changed derived fields or replay claims. [`Self::to_lean`] exports an
/// independent recursive definition and a conditional
/// `RealRooted.Poisson.RecurrenceCertificate`. Neither operation establishes
/// that every factor or seed is PF, identifies an external family, or runs
/// Lean. Those obligations remain explicit in the record and generated text.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PoissonReplayExport {
    /// [`POISSON_REPLAY_SCHEMA`].
    pub schema: String,
    /// Recurrence with canonical exact seeds and one term for each order
    /// `0..=replay_order`, including zero coefficients. The row origin is zero.
    pub recurrence: RecurrenceJson,
    /// Nonnegative exact rational parameter `c`, as an integer or `num/den`.
    pub parameter: String,
    /// The Poisson factor `F(n, X) = A_0(n, X)`, indexed by the absolute
    /// target row `n`; this is not a claim that `F` is PF.
    pub poisson_factor: BivarPolyJson,
    /// Coefficients `A_0, ..., A_replay_order`, in derivative order, with
    /// explicit zeros for every missing order and the required tail.
    pub derivative_coefficients: Vec<BivarPolyJson>,
    /// Largest checked derivative order: the maximum of the supplied
    /// operator order and the degree of `F` in `X` (zero has degree zero here).
    pub replay_order: usize,
    /// Exact identities at every order `0..=replay_order`, including zero tails.
    pub coefficient_identities: Vec<PoissonCoefficientIdentity>,
    /// Imported RealRooted module containing the pinned identity and PF
    /// certificate API; this is source provenance, not replay evidence.
    pub lean_module: String,
    /// Fully qualified theorem identifying the finite differential sum with
    /// the Poisson product in [`Self::lean_module`].
    pub lean_identity_theorem: String,
    /// Fully qualified conditional PF recurrence certificate type. Its
    /// `isPFPolynomial` theorem is used only after factor and seed PF proofs.
    pub lean_certificate_type: String,
    /// Full RealRooted source revision containing the imported API. This pin
    /// does not assert that this exported file has been elaborated or replayed.
    pub lean_source_revision: String,
    /// Separate remaining factor-PF, seed-PF, and external-family obligations.
    /// Verification requires the canonical obligation texts, without a claim
    /// that any of these obligations has been discharged.
    pub unresolved_obligations: Vec<String>,
    /// Always `"not_attempted"`: exporting source is not Lean elaboration.
    pub lean_replay: String,
}

fn unsupported() -> RecurrenceError {
    RecurrenceError::Unsupported(
        "Poisson replay requires a homogeneous unit-leader single-lag recurrence \
         without alternating signs"
            .into(),
    )
}

fn operator_coefficients(rule: &Recurrence) -> Result<Vec<Biv>, RecurrenceError> {
    if rule.denominator.as_ref().is_some_and(|p| !p.is_one())
        || rule.inhomogeneous.as_ref().is_some_and(|p| !p.is_zero())
        || rule
            .terms
            .iter()
            .any(|term| term.offset != 1 || term.sign != RecurrenceSign::None)
    {
        return Err(unsupported());
    }
    let order = rule
        .terms
        .iter()
        .map(|term| term.deriv_order)
        .max()
        .unwrap_or(0);
    check_order(order)?;
    let mut coefficients = vec![Biv::zero(); order + 1];
    for term in &rule.terms {
        coefficients[term.deriv_order] =
            coefficients[term.deriv_order].add(&Biv::from_bivar(&term.coeff));
    }
    let replay_order = order.max(coefficients[0].variable_degree().unwrap_or(0));
    check_order(replay_order)?;
    coefficients.resize(replay_order + 1, Biv::zero());
    Ok(coefficients)
}

fn check_order(order: usize) -> Result<(), RecurrenceError> {
    if order >= MAX_BASIS_MAP_OPERATOR_TERMS {
        return Err(RecurrenceError::request_limit(
            "derivative_coefficients",
            MAX_BASIS_MAP_OPERATOR_TERMS as u64,
            format!(
                "Poisson replay supports at most {MAX_BASIS_MAP_OPERATOR_TERMS} derivative coefficients"
            ),
        ));
    }
    Ok(())
}

fn dense_coefficient_cells(poly: &Biv) -> Option<usize> {
    let height = poly.rows().len().max(1);
    let width = poly.rows().iter().map(Vec::len).max().unwrap_or(1).max(1);
    height.checked_mul(width)
}

fn charge_output_cells(total: &mut usize, amount: Option<usize>) -> Result<(), RecurrenceError> {
    *total = amount
        .and_then(|amount| total.checked_add(amount))
        .filter(|&value| value <= MAX_POISSON_REPLAY_COEFFICIENT_CELLS)
        .ok_or_else(|| {
            RecurrenceError::request_limit(
                "coefficient_cells",
                MAX_POISSON_REPLAY_COEFFICIENT_CELLS as u64,
                format!(
                    "Poisson replay aggregate coefficient output exceeds \
                     {MAX_POISSON_REPLAY_COEFFICIENT_CELLS} exact coefficient cells"
                ),
            )
        })?;
    Ok(())
}

fn check_output_budget(
    coefficients: &[Biv],
    parameter: &Q,
    seeds: &[Vec<Q>],
) -> Result<(), RecurrenceError> {
    // Include the parameter and factorial strings as well as polynomial cells.
    let mut total = 1;
    charge_output_cells(&mut total, Some(coefficients.len()))?;
    for seed in seeds {
        charge_output_cells(&mut total, Some(seed.len()))?;
    }
    let factor = &coefficients[0];
    charge_output_cells(&mut total, dense_coefficient_cells(factor))?;
    let factor_width = factor.variable_degree().unwrap_or(0).checked_add(1);
    for (j, coefficient) in coefficients.iter().enumerate() {
        // The canonical recurrence, coefficient array and left witness each
        // contain a dense copy. Multiplication by j! preserves its support.
        charge_output_cells(
            &mut total,
            dense_coefficient_cells(coefficient).and_then(|cells| cells.checked_mul(3)),
        )?;
        // Multiplication by X^j restores the original X exponents after
        // differentiation. Only rows with an X exponent at least j survive;
        // this support calculation needs neither derivatives nor factorials.
        let right_cells = if parameter.is_zero() && j > 0 {
            Some(1)
        } else if let Some(index_degree) = factor.rows().iter().rposition(|row| row.len() > j) {
            index_degree
                .checked_add(1)
                .and_then(|height| factor_width.and_then(|width| height.checked_mul(width)))
        } else {
            Some(1)
        };
        charge_output_cells(&mut total, right_cells)?;
    }
    Ok(())
}

pub(super) fn bivariate_json(poly: &Biv) -> BivarPolyJson {
    BivarPolyJson {
        coeffs: poly
            .to_bivar()
            .coeffs
            .iter()
            .map(|row| row.iter().map(format_rational_coeff).collect())
            .collect(),
    }
}

fn unresolved_obligations() -> Vec<String> {
    [
        "factor_pf: prove the Poisson factor is PF at every absolute target index where the recurrence applies",
        "seed_pf: prove every supplied seed polynomial is PF",
        "external_family_identification: prove that the recurrence and all supplied seeds define any externally claimed family",
    ]
    .map(str::to_string)
    .to_vec()
}

/// Recognize a complete Poisson differential step and export its exact data.
///
/// Repeated terms of the same derivative order are added in `Q[n, X]`.
/// Taking `F = A_0`, the function checks `j! A_j = c^j X^j D^j F` for every
/// `j` through `max(operator_order, degree_X F)`, treating missing terms as
/// zero. Thus omitting a nonzero higher derivative cannot pass. This also
/// handles `c = 0`, constant and zero factors without division by `c` or by
/// any polynomial coefficient.
///
/// All seeds are retained. The recurrence coefficients use the absolute
/// target row index, and the recurrence begins immediately after the supplied
/// seed prefix. The output supplies no PF or external-family proof.
///
/// # Errors
/// Returns [`RecurrenceError::Unsupported`] outside the documented recurrence
/// shape or when a polynomial coefficient identity fails;
/// [`RecurrenceError::InvalidInput`] for a negative parameter, nonzero row
/// origin, or a seed count outside `1..=MAX_BASIS_MAP_LIFT_CHECKED_ROWS`;
/// [`RecurrenceError::LimitExceeded`] when the number of derivative
/// coefficients exceeds [`MAX_BASIS_MAP_OPERATOR_TERMS`] or the complete dense
/// output exceeds [`MAX_POISSON_REPLAY_COEFFICIENT_CELLS`] coefficient strings;
/// and the existing
/// exact recurrence parser's errors for malformed coefficients or schemas.
pub fn export_poisson_replay(
    recurrence: &RecurrenceJson,
    parameter: &BigRational,
) -> Result<PoissonReplayExport, RecurrenceError> {
    if parameter.is_negative() {
        return Err(RecurrenceError::InvalidInput(
            "Poisson preservation export requires a nonnegative rational parameter c".into(),
        ));
    }
    let (rule, first_index, seeds) = recurrence.to_recurrence_parts()?;
    if first_index != 0 {
        return Err(RecurrenceError::InvalidInput(
            "Poisson replay requires the sequence to start at index zero".into(),
        ));
    }
    if !(1..=MAX_BASIS_MAP_LIFT_CHECKED_ROWS).contains(&seeds.len()) {
        return Err(RecurrenceError::InvalidInput(format!(
            "Poisson replay requires between one and {MAX_BASIS_MAP_LIFT_CHECKED_ROWS} seeds"
        )));
    }
    let coefficients = operator_coefficients(&rule)?;
    check_output_budget(&coefficients, parameter, &seeds)?;
    let replay_order = coefficients.len() - 1;
    let mut differentiated_factor = coefficients[0].clone();
    let mut parameter_power = Q::one();
    let mut coefficient_identities = Vec::with_capacity(coefficients.len());
    for (j, coefficient) in coefficients.iter().enumerate() {
        let factorial = factorial_bigint(j);
        let left = coefficient.scale(&Q::from_integer(factorial.clone()));
        let right = differentiated_factor
            .multiply_by_variable_power(j)
            .scale(&parameter_power);
        if left != right {
            return Err(RecurrenceError::Unsupported(format!(
                "Poisson coefficient identity fails at derivative order {j}: \
                 j! A_j(n, X) must equal c^j X^j D^j A_0(n, X)"
            )));
        }
        coefficient_identities.push(PoissonCoefficientIdentity {
            derivative_order: j,
            factorial: factorial.to_string(),
            left_hand_side: bivariate_json(&left),
            right_hand_side: bivariate_json(&right),
        });
        differentiated_factor = differentiated_factor.variable_derivative();
        parameter_power *= parameter;
    }
    let canonical_rule = Recurrence {
        terms: coefficients
            .iter()
            .enumerate()
            .map(|(j, coefficient)| RecurrenceTerm::new(1, j, coefficient.to_bivar()))
            .collect(),
        denominator: None,
        inhomogeneous: None,
    };
    Ok(PoissonReplayExport {
        schema: POISSON_REPLAY_SCHEMA.into(),
        recurrence: RecurrenceJson::from_recurrence_rational(&canonical_rule, 0, &seeds, None),
        parameter: format_rational_coeff(parameter),
        poisson_factor: bivariate_json(&coefficients[0]),
        derivative_coefficients: coefficients.iter().map(bivariate_json).collect(),
        replay_order,
        coefficient_identities,
        lean_module: LEAN_MODULE.into(),
        lean_identity_theorem: LEAN_IDENTITY_THEOREM.into(),
        lean_certificate_type: LEAN_CERTIFICATE_TYPE.into(),
        lean_source_revision: LEAN_SOURCE_REVISION.into(),
        unresolved_obligations: unresolved_obligations(),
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

fn lean_index_polynomial(values: &[Q]) -> String {
    values
        .iter()
        .enumerate()
        .filter(|(_, value)| !value.is_zero())
        .map(|(degree, value)| {
            let coefficient = lean_rational(value);
            match degree {
                0 => coefficient,
                1 => format!("({coefficient}) * (n : ℝ)"),
                _ => format!("({coefficient}) * (n : ℝ) ^ {degree}"),
            }
        })
        .collect::<Vec<_>>()
        .join(" + ")
}

pub(super) fn lean_polynomial(poly: &Biv) -> String {
    lean_polynomial_with_powers(poly, false)
}

/// A uniform monomial presentation for exact basis-transform proofs.
pub(super) fn lean_monomial_polynomial(poly: &Biv) -> String {
    lean_polynomial_with_powers(poly, true)
}

fn lean_polynomial_with_powers(poly: &Biv, explicit_powers: bool) -> String {
    let mut terms = Vec::new();
    for degree in 0..=poly.variable_degree().unwrap_or(0) {
        let coefficient = lean_index_polynomial(&poly.variable_coefficient(degree));
        if coefficient.is_empty() {
            continue;
        }
        terms.push(match (explicit_powers, degree) {
            (false, 0) => format!("C ({coefficient})"),
            (false, 1) => format!("C ({coefficient}) * X"),
            _ => format!("C ({coefficient}) * X ^ {degree}"),
        });
    }
    if terms.is_empty() {
        "0".into()
    } else {
        terms.join(" + ")
    }
}

pub(super) fn lean_expression_line(prefix: &str, expression: &str, continuation: usize) -> String {
    let mut lines = Vec::new();
    let mut line = prefix.to_string();
    for token in expression.split_whitespace() {
        if line.chars().count() + 1 + token.chars().count() > 100 {
            lines.push(line);
            line = format!("{}{token}", " ".repeat(continuation));
        } else {
            if !line.ends_with(' ') {
                line.push(' ');
            }
            line.push_str(token);
        }
    }
    lines.push(line);
    lines.join("\n")
}

fn lean_rows(seeds: &[Vec<Q>], order: usize) -> String {
    let count = seeds.len();
    let previous = if count == 1 {
        "n".into()
    } else {
        format!("(n + {})", count - 1)
    };
    let mut lines = vec![
        "/-- Rows defined independently by the complete differential recurrence and all seeds. -/"
            .into(),
        "def rows : ℕ → ℝ[X]".into(),
    ];
    for (i, row) in seeds.iter().enumerate() {
        lines.push(lean_expression_line(
            &format!("  | {i} =>"),
            &lean_polynomial(&Biv::from_variable_polynomial(row)),
            6,
        ));
    }
    lines.push(format!(
        "  | n + {count} =>\n\
         \x20     ∑ j ∈ Finset.range ({} + 1),\n\
         \x20       coefficients (n + {count}) j * (derivative^[j]) (rows {previous})",
        order
    ));
    lines.join("\n")
}

fn lean_coefficient_identity_proof(order: usize) -> &'static str {
    if order == 0 {
        return "  interval_cases j\n  norm_num [coefficients, poissonFactor]";
    }
    // Normalize each identity and apply ring only to a residual goal. Checking
    // Lean's goal state also handles inputs whose identities all normalize
    // completely, without predicting tactic behavior from the coefficients.
    concat!(
        "  interval_cases j <;> apply Polynomial.funext <;> intro x <;>\n",
        "    run_tac do\n",
        "      Lean.Elab.Tactic.evalTactic (← `(tactic|\n",
        "        norm_num [coefficients, poissonFactor, parameter, Function.iterate_succ_apply,\n",
        "          derivative_add, derivative_mul, derivative_C, derivative_X, derivative_pow,\n",
        "          eval_add, eval_mul, eval_pow, eval_C, eval_X]))\n",
        "      unless (← Lean.Elab.Tactic.getGoals).isEmpty do\n",
        "        Lean.Elab.Tactic.evalTactic (← `(tactic| ring))"
    )
}

impl PoissonReplayExport {
    /// Reconstruct every exact coefficient, witness, source API pin and status.
    ///
    /// The reconstruction includes all derivatives through the factor's degree,
    /// and rejects a missing tail, altered obligation or claimed Lean replay.
    /// A valid export still has the explicit factor-PF and seed-PF obligations.
    ///
    /// # Errors
    /// Errors from [`export_poisson_replay`] or parsing the parameter, or
    /// [`RecurrenceError::VerificationFailed`] for changed derived data.
    pub fn verify(&self) -> Result<(), RecurrenceError> {
        let parameter = parse_rational_coeff(&self.parameter)?;
        if *self != export_poisson_replay(&self.recurrence, &parameter)? {
            return Err(RecurrenceError::VerificationFailed(
                "Poisson replay export differs from its exact reconstruction".into(),
            ));
        }
        Ok(())
    }

    /// Emit an independent Lean row definition, the finite coefficient theorem,
    /// and a conditional `RealRooted.Poisson.RecurrenceCertificate`.
    ///
    /// The factor hypothesis covers every absolute target index at which the
    /// recurrence applies, and the seed hypothesis covers the entire supplied
    /// prefix. No external-family identity or proof of either hypothesis is
    /// inserted. The output imports `RealRooted.Transforms.PoissonTransport`,
    /// contains no proof holes, and still needs Lean elaboration; this method
    /// never changes [`Self::lean_replay`] from `not_attempted`.
    ///
    /// # Errors
    /// A failed [`Self::verify`] or a namespace component rejected by
    /// [`validate_lean_recurrence_name`].
    pub fn to_lean(&self, namespace: &str) -> Result<String, RecurrenceError> {
        for component in namespace.split('.') {
            validate_lean_recurrence_name(component)?;
        }
        self.verify()?;
        let (rule, _, seeds) = self.recurrence.to_recurrence_parts()?;
        let coefficients = operator_coefficients(&rule)?;
        let parameter = parse_rational_coeff(&self.parameter)?;
        let count = seeds.len();
        let start = count - 1;
        let order = self.replay_order;
        let factor_header = if coefficients[0].is_index_free() {
            "def poissonFactor : ℕ → ℝ[X] := fun _ =>"
        } else {
            "def poissonFactor (n : ℕ) : ℝ[X] :="
        };
        let factor_definition = format!(
            "{factor_header}\n{}",
            lean_expression_line("  ", &lean_polynomial(&coefficients[0]), 4)
        );
        let coefficients_header = if coefficients.iter().all(Biv::is_index_free) {
            "def coefficients : ℕ → ℕ → ℝ[X] := fun _ j =>\n  match j with"
        } else {
            "def coefficients (n : ℕ) : ℕ → ℝ[X]"
        };
        let mut lines = vec![
            "module".into(),
            String::new(),
            format!("public import {}", self.lean_module),
            String::new(),
            format!(
                "/-! Generated Poisson recurrence certificate; Lean replay has not been attempted by polytool.\n\
             Poisson API source revision: {}.\n\
             This pin identifies the imported API; it is not replay evidence.\n\
             Coefficient identities hold symbolically in the absolute target index and X.\n\
             Factor PF, every seed PF, and any external-family identification remain separate obligations. -/",
                self.lean_source_revision
            ),
            String::new(),
            "@[expose] public section".into(),
            "noncomputable section".into(),
            "open Polynomial RealRooted".into(),
            "open scoped BigOperators".into(),
            format!("namespace {namespace}"),
            String::new(),
            "/-- The nonnegative rational Poisson parameter. -/".into(),
            format!("def parameter : ℝ := {}", lean_rational(&parameter)),
            String::new(),
            "/-- The factor A₀, evaluated at the absolute target index; PF is a separate hypothesis. -/"
                .into(),
            factor_definition,
            String::new(),
            "/-- All differential coefficients, including the zero tail, at the absolute target index. -/"
                .into(),
            coefficients_header.into(),
        ];
        for (j, coefficient) in coefficients.iter().enumerate() {
            lines.push(lean_expression_line(
                &format!("  | {j} =>"),
                &lean_polynomial(coefficient),
                6,
            ));
        }
        lines.extend([
            "  | _ => 0".into(),
            String::new(),
            lean_rows(&seeds, order),
            String::new(),
            "/-- Complete factorial coefficient identities, with no row-index specialization. -/"
                .into(),
            format!(
                "theorem coefficient_identity (n j : ℕ) (hj : j ≤ {order}) :\n\
                 \x20   C (j.factorial : ℝ) * coefficients n j =\n\
                 \x20     C (parameter ^ j) * X ^ j * (derivative^[j]) (poissonFactor n) := by\n\
                 {}",
                lean_coefficient_identity_proof(order)
            ),
            String::new(),
            "/-- Every specialization has degree bounded by the exported finite derivative range. -/"
                .into(),
            format!(
                "theorem factor_degree (n : ℕ) : (poissonFactor n).natDegree ≤ {order} := by\n\
                 \x20 unfold poissonFactor\n\
                 \x20 compute_degree!"
            ),
            String::new(),
            "/-- The complete differential operator is the Poisson product with the recorded factor. -/"
                .into(),
            format!(
                "theorem operator_eq_starC (n : ℕ) (p : ℝ[X]) :\n\
                 \x20   (∑ j ∈ Finset.range ({order} + 1), coefficients n j * (derivative^[j]) p) =\n\
                 \x20     Poisson.starC parameter (poissonFactor n) p := by\n\
                 \x20 exact {}\n\
                 \x20   (coefficient_identity n) (factor_degree n) p",
                self.lean_identity_theorem
            ),
            String::new(),
            "/-- Conditional certificate: the factor and all seed PF obligations must be supplied. -/"
                .into(),
            format!(
                "def certificate\n\
                 \x20   (hfactor : ∀ n : ℕ, IsPFPolynomial (poissonFactor (n + {count})))\n\
                 \x20   (hseeds : ∀ i : ℕ, i < {count} → IsPFPolynomial (rows i)) :\n\
                 \x20   {} rows where\n\
                 \x20 start := {start}\n\
                 \x20 parameter := fun _ => parameter\n\
                 \x20 factor := fun n => poissonFactor (n + {count})\n\
                 \x20 nonneg_parameter := by intro n; norm_num [parameter]\n\
                 \x20 factor_isPFPolynomial := hfactor\n\
                 \x20 seeds_isPFPolynomial := by intro i hi; exact hseeds i (by lia)\n\
                 \x20 recurrence := by\n\
                 \x20   intro n\n\
                 \x20   simpa [rows, Nat.add_comm, Nat.add_left_comm, Nat.add_assoc] using\n\
                 \x20     operator_eq_starC (n + {count}) (rows (n + {start}))",
                self.lean_certificate_type
            ),
            String::new(),
            "/-- All rows are PF once the explicit factor and seed hypotheses are discharged. -/"
                .into(),
            format!(
                "theorem rows_isPFPolynomial\n\
                 \x20   (hfactor : ∀ n : ℕ, IsPFPolynomial (poissonFactor (n + {count})))\n\
                 \x20   (hseeds : ∀ i : ℕ, i < {count} → IsPFPolynomial (rows i)) (n : ℕ) :\n\
                 \x20   IsPFPolynomial (rows n) :=\n\
                 \x20 (certificate hfactor hseeds).isPFPolynomial n"
            ),
            String::new(),
            format!("end {namespace}"),
            "end".into(),
            String::new(),
        ]);
        Ok(lines.join("\n"))
    }
}
