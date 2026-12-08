//! Exact Touchard transport from product recurrences to Poisson recurrences.
//!
//! The source and target are defined independently. Full coefficient and seed
//! comparisons establish the finite data for `S(g p) = (S g) star_1 (S p)`.
//! PF assumptions concern the transformed factors and seeds, not the source.

use super::map::{apply_with_rows, CONSTRUCTION_ROWS};
use super::poisson_replay::{bivariate_json, lean_expression_line, lean_monomial_polynomial};
use super::{
    export_poisson_replay, BasisMap, PoissonReplayExport, MAX_BASIS_MAP_LIFT_CHECKED_ROWS,
    MAX_BASIS_MAP_OPERATOR_TERMS, MAX_BASIS_MAP_ROWS,
};
use crate::recurrence::implicit::algebra::{Biv, BivarConversion};
use crate::recurrence::{
    validate_lean_recurrence_name, BivarPoly, BivarPolyJson, Recurrence, RecurrenceError,
    RecurrenceJson, RecurrenceSign, RecurrenceTerm,
};
use crate::{vec_poly, BigRational};
use num_traits::{One, Zero};
use serde::{Deserialize, Serialize};

type Q = BigRational;

/// JSON schema of a [`TouchardReplayExport`].
pub const TOUCHARD_REPLAY_SCHEMA: &str = "polytool.touchard-replay.v1";

/// Aggregate coefficient-cell budget, applied separately to raw input
/// normalization and to the export plus its temporary triangular basis table.
/// The nested Poisson export has its own budget too.
pub const MAX_TOUCHARD_REPLAY_COEFFICIENT_CELLS: usize = MAX_BASIS_MAP_OPERATOR_TERMS;

const LEAN_MODULE: &str = "RealRooted.Transforms.TouchardTransport";
const LEAN_IDENTITY_THEOREM: &str = "RealRooted.eq_basisTransform_touchard_of_factor_recurrence";
const LEAN_SOURCE_REVISION: &str = "f85a6b5623d18fbcd9bb0f833c3bd9f7bad91000";

/// Finite input identifying an independent sequence as a Touchard image.
///
/// The source has the product recurrence `P_n = g(n, X) P_(n-1)` and the target
/// has a differential recurrence already recognized as parameter-one Poisson
/// multiplication. Its factor is checked to be `S(g(n, X))` symbolically in
/// the absolute target index, and every supplied target seed is `S(P_i)`.
///
/// [`Self::target`] retains the complete differential identities and the
/// separate transformed-factor and transformed-seed PF obligations. Source
/// factors may have nonreal zeros. Neither reconstruction nor source export
/// establishes PF, an external-family identification, or a successful Lean run.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TouchardReplayExport {
    /// [`TOUCHARD_REPLAY_SCHEMA`].
    pub schema: String,
    /// Fixed basis identifier: `"touchard"`, with `S(X^k) = T_k(X)`,
    /// `T_0 = 1`, and `T_(k+1) = X (T_k + T_k')`.
    pub basis: String,
    /// Canonical independent product recurrence, with all supplied seeds and
    /// row origin zero. Coefficients use the absolute target index.
    pub source: RecurrenceJson,
    /// Canonical target Poisson export with parameter one. This owns the
    /// target recurrence, seeds, factorial identities and PF obligations.
    pub target: PoissonReplayExport,
    /// Source factor `g(n, X)`, before the Touchard basis transform.
    pub source_factor: BivarPolyJson,
    /// Module providing the exact recurrence-transport theorem.
    pub lean_module: String,
    /// The all-index identity theorem invoked by the renderer.
    pub lean_identity_theorem: String,
    /// Full RealRooted revision containing the transport API. Source
    /// provenance does not assert that the generated file has been replayed.
    pub lean_source_revision: String,
    /// The target's canonical factor-PF, seed-PF and external-family
    /// obligations. There is deliberately no source-PF obligation.
    pub unresolved_obligations: Vec<String>,
    /// Always `"not_attempted"`: this exporter never invokes Lean.
    pub lean_replay: String,
}

fn unsupported_source() -> RecurrenceError {
    RecurrenceError::Unsupported(
        "Touchard replay requires a homogeneous unit-leader single-lag \
         product source without derivatives or alternating signs"
            .into(),
    )
}

fn source_factor(rule: &Recurrence) -> Result<Biv, RecurrenceError> {
    if rule.denominator.as_ref().is_some_and(|p| !p.is_one())
        || rule.inhomogeneous.as_ref().is_some_and(|p| !p.is_zero())
        || rule.terms.iter().any(|term| {
            term.offset != 1 || term.deriv_order != 0 || term.sign != RecurrenceSign::None
        })
    {
        return Err(unsupported_source());
    }
    Ok(rule.terms.iter().fold(Biv::zero(), |factor, term| {
        factor.add(&Biv::from_bivar(&term.coeff))
    }))
}

fn charge(total: &mut usize, amount: Option<usize>) -> Result<(), RecurrenceError> {
    *total = amount
        .and_then(|amount| total.checked_add(amount))
        .filter(|&value| value <= MAX_TOUCHARD_REPLAY_COEFFICIENT_CELLS)
        .ok_or_else(|| {
            RecurrenceError::request_limit(
                "coefficient_cells",
                MAX_TOUCHARD_REPLAY_COEFFICIENT_CELLS as u64,
                format!(
                    "Touchard replay aggregate input, output or basis workspace exceeds \
                     {MAX_TOUCHARD_REPLAY_COEFFICIENT_CELLS} exact coefficient cells"
                ),
            )
        })?;
    Ok(())
}

fn check_input_budget(
    source: &RecurrenceJson,
    target: &RecurrenceJson,
) -> Result<(), RecurrenceError> {
    let mut total = 0;
    for record in [source, target] {
        for seed in &record.initial_polynomials {
            charge(&mut total, Some(seed.len().max(1)))?;
        }
        for polynomial in record
            .recurrence
            .terms
            .iter()
            .map(|term| &term.coeff)
            .chain(record.recurrence.denominator.iter())
            .chain(record.recurrence.inhomogeneous.iter())
        {
            // Parsing rectangularizes before trimming: a ragged all-zero
            // input can allocate height * width cells and then disappear.
            let height = polynomial.coeffs.len().max(1);
            let width = polynomial
                .coeffs
                .iter()
                .map(Vec::len)
                .max()
                .unwrap_or(0)
                .max(1);
            charge(&mut total, height.checked_mul(width))?;
        }
    }
    Ok(())
}

fn charge_json(total: &mut usize, polynomial: &BivarPolyJson) -> Result<(), RecurrenceError> {
    for row in &polynomial.coeffs {
        charge(total, Some(row.len()))?;
    }
    Ok(())
}

fn check_budget(
    factor: &Biv,
    seeds: &[Vec<Q>],
    target: &PoissonReplayExport,
) -> Result<usize, RecurrenceError> {
    let rows = seeds
        .iter()
        .map(Vec::len)
        .chain(std::iter::once(
            factor.variable_degree().unwrap_or(0).saturating_add(1),
        ))
        .max()
        .unwrap_or(1)
        .max(1);
    if rows > MAX_BASIS_MAP_ROWS {
        return Err(RecurrenceError::request_limit(
            "basis_rows",
            MAX_BASIS_MAP_ROWS as u64,
            format!("Touchard replay requires at most {MAX_BASIS_MAP_ROWS} basis rows"),
        ));
    }
    let mut total = 0;
    // The triangular Touchard table is allocated only after this check.
    let workspace_rows = rows.max(CONSTRUCTION_ROWS);
    charge(
        &mut total,
        workspace_rows
            .checked_add(1)
            .and_then(|next| workspace_rows.checked_mul(next))
            .map(|cells| cells / 2),
    )?;
    let height = factor.rows().len().max(1);
    let width = factor.variable_degree().unwrap_or(0).saturating_add(1);
    // Source recurrence, source-factor field, and temporary transformed factor.
    charge(
        &mut total,
        height
            .checked_mul(width)
            .and_then(|cells| cells.checked_mul(3)),
    )?;
    for seed in seeds {
        // The source seed and its temporary basis image.
        charge(&mut total, seed.len().checked_mul(2))?;
    }
    // Count every coefficient-bearing field of the nested target record.
    charge(&mut total, Some(1))?;
    for seed in &target.recurrence.initial_polynomials {
        charge(&mut total, Some(seed.len()))?;
    }
    for term in &target.recurrence.recurrence.terms {
        charge_json(&mut total, &term.coeff)?;
    }
    charge_json(&mut total, &target.poisson_factor)?;
    for coefficient in &target.derivative_coefficients {
        charge_json(&mut total, coefficient)?;
    }
    for identity in &target.coefficient_identities {
        charge(&mut total, Some(1))?;
        charge_json(&mut total, &identity.left_hand_side)?;
        charge_json(&mut total, &identity.right_hand_side)?;
    }
    Ok(rows)
}

fn touchard_basis() -> Result<BasisMap, RecurrenceError> {
    let x = BivarPoly::from_coefficients_normalized(vec![vec![Q::zero(), Q::one()]]);
    BasisMap::new(
        "Touchard",
        Recurrence {
            terms: vec![
                RecurrenceTerm::new(1, 0, x.clone()),
                RecurrenceTerm::new(1, 1, x),
            ],
            denominator: None,
            inhomogeneous: None,
        },
        0,
        vec![vec![Q::one()]],
    )
}

/// Export exact Touchard transport between two independent recurrences.
///
/// The source is a homogeneous unit-leader product rule with one lag. The
/// target is recognized by [`export_poisson_replay`] at parameter one. Full
/// symbolic comparison checks that its factor is the Touchard image of the
/// source factor, and all supplied seeds are compared under the same map.
/// The factor and seed prefixes are never replaced by finite row fits.
///
/// # Errors
/// Returns [`RecurrenceError::Unsupported`] for an unsupported source shape or
/// a factor mismatch; [`RecurrenceError::InvalidInput`] for nonzero origins,
/// unequal seed counts, seed counts outside `1..=64`, or a seed mismatch;
/// [`RecurrenceError::LimitExceeded`] for the aggregate raw-input or
/// output/workspace bounds or the basis-row limit; and the existing exact
/// parser and Poisson errors. Raw dimensions are checked before either record
/// is parsed, including all zero padding in ragged coefficient arrays.
pub fn export_touchard_replay(
    source: &RecurrenceJson,
    target: &RecurrenceJson,
) -> Result<TouchardReplayExport, RecurrenceError> {
    if source.first_index != 0 || target.first_index != 0 {
        return Err(RecurrenceError::InvalidInput(
            "Touchard replay requires both sequences to start at zero".into(),
        ));
    }
    if source.initial_polynomials.len() != target.initial_polynomials.len()
        || !(1..=MAX_BASIS_MAP_LIFT_CHECKED_ROWS).contains(&source.initial_polynomials.len())
    {
        return Err(RecurrenceError::InvalidInput(format!(
            "Touchard replay requires equal seed counts between one and \
             {MAX_BASIS_MAP_LIFT_CHECKED_ROWS}"
        )));
    }
    check_input_budget(source, target)?;
    let (source_rule, _, source_seeds) = source.to_recurrence_parts()?;
    let (_, _, target_seeds) = target.to_recurrence_parts()?;
    let factor = source_factor(&source_rule)?;
    let target = export_poisson_replay(target, &Q::one())?;
    let row_count = check_budget(&factor, &source_seeds, &target)?;
    let basis_rows = touchard_basis()?.basis_rows(row_count)?;
    let transformed_factor = Biv::new(
        factor
            .rows()
            .iter()
            .map(|row| apply_with_rows(row, &basis_rows))
            .collect(),
    );
    if bivariate_json(&transformed_factor) != target.poisson_factor {
        return Err(RecurrenceError::Unsupported(
            "the target Poisson factor is not the exact Touchard image of the source factor".into(),
        ));
    }
    for (i, (source_seed, target_seed)) in source_seeds.iter().zip(&target_seeds).enumerate() {
        if apply_with_rows(source_seed, &basis_rows) != vec_poly::trim(target_seed) {
            return Err(RecurrenceError::InvalidInput(format!(
                "target seed {i} is not the exact Touchard image of source seed {i}"
            )));
        }
    }
    let canonical_source = Recurrence {
        terms: vec![RecurrenceTerm::new(1, 0, factor.to_bivar())],
        denominator: None,
        inhomogeneous: None,
    };
    Ok(TouchardReplayExport {
        schema: TOUCHARD_REPLAY_SCHEMA.into(),
        basis: "touchard".into(),
        source: RecurrenceJson::from_recurrence_rational(&canonical_source, 0, &source_seeds, None),
        unresolved_obligations: target.unresolved_obligations.clone(),
        target,
        source_factor: bivariate_json(&factor),
        lean_module: LEAN_MODULE.into(),
        lean_identity_theorem: LEAN_IDENTITY_THEOREM.into(),
        lean_source_revision: LEAN_SOURCE_REVISION.into(),
        lean_replay: "not_attempted".into(),
    })
}

// Quote each tactic separately so `apply` cannot consume the following `intro`
// as part of its term. The evaluation point has an explicit, stable binder.
fn lean_normalize(initial: &str) -> String {
    format!(
        "  run_tac do\n\
         \x20   Lean.Elab.Tactic.evalTactic (← `(tactic|\n\
         {}))\n\
         \x20   unless (← Lean.Elab.Tactic.getGoals).isEmpty do\n\
         \x20     Lean.Elab.Tactic.evalTactic (← `(tactic| apply Polynomial.funext))\n\
         \x20     Lean.Elab.Tactic.evalTactic (← `(tactic| intro x))\n\
         \x20     Lean.Elab.Tactic.evalTactic (← `(tactic|\n\
         \x20       norm_num [derivative_add, derivative_mul, derivative_C, derivative_X,\n\
         \x20         derivative_pow, eval_add, eval_mul, eval_pow, eval_C, eval_X]))\n\
         \x20   unless (← Lean.Elab.Tactic.getGoals).isEmpty do\n\
         \x20     Lean.Elab.Tactic.evalTactic (← `(tactic| ring))",
        lean_expression_line("      ", initial, 8)
    )
}

fn lean_basis_lemmas(rows: &[Vec<Q>]) -> Vec<String> {
    rows.iter()
        .enumerate()
        .map(|(i, row)| {
            let statement = lean_expression_line(
                &format!("private theorem touchard_row_{i} : touchard {i} ="),
                &format!(
                    "{} := by",
                    lean_monomial_polynomial(&Biv::from_variable_polynomial(row))
                ),
                4,
            );
            let initial = if i == 0 {
                "simp only [touchard_zero]".into()
            } else {
                format!(
                    "simp only [touchard_succ {}, touchard_row_{}]",
                    i - 1,
                    i - 1
                )
            };
            format!(
                "/-- Exact Touchard basis row, proved from its predecessor. -/\n\
                 {statement}\n{}",
                lean_normalize(&initial)
            )
        })
        .collect()
}

fn lean_source_rows(seeds: &[Vec<Q>]) -> String {
    let count = seeds.len();
    let previous = if count == 1 {
        "n".into()
    } else {
        format!("(n + {})", count - 1)
    };
    let mut lines = vec![
        "/-- Independent product recurrence with every supplied source seed. -/".into(),
        "def source : ℕ → ℝ[X]".into(),
    ];
    for (i, row) in seeds.iter().enumerate() {
        lines.push(lean_expression_line(
            &format!("  | {i} =>"),
            &lean_monomial_polynomial(&Biv::from_variable_polynomial(row)),
            6,
        ));
    }
    lines.push(format!(
        "  | n + {count} => sourceFactor (n + {count}) * source {previous}"
    ));
    lines.join("\n")
}

fn lean_transform_rules(polynomial: &Biv) -> String {
    let degrees = (0..=polynomial.variable_degree().unwrap_or(0))
        .filter(|&degree| {
            polynomial
                .variable_coefficient(degree)
                .iter()
                .any(|value| !value.is_zero())
        })
        .collect::<Vec<_>>();
    let mut rules = Vec::new();
    if degrees.is_empty() {
        rules.push("basisTransform_zero".into());
    } else {
        if degrees.len() > 1 {
            rules.push("basisTransform_add".into());
        }
        rules.push("basisTransform_C_mul_X_pow".into());
        rules.extend(
            degrees
                .iter()
                .map(|degree| format!("touchard_row_{degree}")),
        );
    }
    rules.join(", ")
}

impl TouchardReplayExport {
    /// Reconstruct the factor identity, every seed image and all metadata.
    ///
    /// This also reconstructs the nested Poisson record at parameter one,
    /// including its full coefficient identities and explicit PF obligations.
    ///
    /// # Errors
    /// Errors from [`export_touchard_replay`], or
    /// [`RecurrenceError::VerificationFailed`] for changed derived data.
    pub fn verify(&self) -> Result<(), RecurrenceError> {
        if *self != export_touchard_replay(&self.source, &self.target.recurrence)? {
            return Err(RecurrenceError::VerificationFailed(
                "Touchard replay export differs from its exact reconstruction".into(),
            ));
        }
        Ok(())
    }

    /// Emit independent source and target definitions and their all-index identity.
    ///
    /// The target namespace is `namespace.Target` and is rendered by the
    /// existing Poisson exporter. The product source, every seed identity and
    /// the Touchard factor identity are proved in `namespace`. Exact basis
    /// rows are checked once from their predecessors, avoiding repeated
    /// recursive expansion of the Touchard sequence.
    ///
    /// The target's conditional PF theorem and recurrence certificate retain
    /// all factor and seed obligations. The identity theorem has no source-PF
    /// assumption. This method generates source only; it does not run Lean.
    ///
    /// # Errors
    /// Errors from [`Self::verify`], basis generation or the nested renderer,
    /// or a namespace rejected by [`validate_lean_recurrence_name`].
    pub fn to_lean(&self, namespace: &str) -> Result<String, RecurrenceError> {
        for component in namespace.split('.') {
            validate_lean_recurrence_name(component)?;
        }
        self.verify()?;
        let (rule, _, seeds) = self.source.to_recurrence_parts()?;
        let factor = source_factor(&rule)?;
        let count = seeds.len();
        let start = count - 1;
        let basis_count = check_budget(&factor, &seeds, &self.target)?;
        let basis_rows = touchard_basis()?.basis_rows(basis_count)?;
        let target_source = self.target.to_lean(&format!("{namespace}.Target"))?;
        let imported_target = target_source.replacen(
            &format!("public import {}", self.target.lean_module),
            &format!("public import {}", self.lean_module),
            1,
        );
        let factor_header = if factor.is_index_free() {
            "def sourceFactor : ℕ → ℝ[X] := fun _ =>"
        } else {
            "def sourceFactor (n : ℕ) : ℝ[X] :="
        };
        let factor_proof = lean_normalize(&format!(
            "simp only [sourceFactor, Target.poissonFactor, {}]",
            lean_transform_rules(&factor)
        ));
        let mut seed_proofs = vec!["  interval_cases i".into()];
        for seed in &seeds {
            let proof = lean_normalize(&format!(
                "simp only [source, Target.rows, {}]",
                lean_transform_rules(&Biv::from_variable_polynomial(seed))
            ));
            let mut proof_lines = proof.lines();
            seed_proofs.push(format!(
                "  · {}",
                proof_lines.next().unwrap_or_default().trim_start()
            ));
            seed_proofs.extend(proof_lines.map(|line| format!("  {line}")));
        }
        let seed_proof = seed_proofs.join("\n");
        let mut lines = vec![
            imported_target.trim_end().into(),
            String::new(),
            format!(
                "/-! Touchard product transport; exporting source does not invoke Lean.\n\
                 Touchard API source revision: {}.\n\
                 PF assumptions remain on the target factors and seeds. -/",
                self.lean_source_revision
            ),
            String::new(),
            "noncomputable section".into(),
            "open Polynomial RealRooted".into(),
            format!("namespace {namespace}"),
            String::new(),
            "/-- Source factor in the absolute target index; its own roots are unrestricted. -/"
                .into(),
            factor_header.into(),
            lean_expression_line("  ", &lean_monomial_polynomial(&factor), 4),
            String::new(),
            lean_source_rows(&seeds),
            String::new(),
        ];
        for lemma in lean_basis_lemmas(&basis_rows) {
            lines.push(lemma);
            lines.push(String::new());
        }
        lines.extend([
            "/-- The full factor identity holds symbolically in the absolute target index. -/"
                .into(),
            "theorem factor_eq_touchard (n : ℕ) :".into(),
            "    Target.poissonFactor n = basisTransform touchard (sourceFactor n) := by".into(),
            factor_proof,
            String::new(),
            "/-- Every exceptional prefix row and the recurrence seed have the stated image. -/"
                .into(),
            format!(
                "theorem seed_identity (i : ℕ) (hi : i < {count}) :\n\
                 \x20   Target.rows i = basisTransform touchard (source i) := by\n{seed_proof}"
            ),
            String::new(),
            "/-- The independently recursive target is the Touchard image at every row. -/".into(),
            format!(
                "theorem target_eq_touchard (n : ℕ) :\n\
                 \x20   Target.rows n = basisTransform touchard (source n) := by\n\
                 \x20 apply {}\n\
                 \x20   {start} (fun m => sourceFactor (m + {count}))\n\
                 \x20   (fun m => Target.poissonFactor (m + {count}))\n\
                 \x20   (fun m => factor_eq_touchard (m + {count}))\n\
                 \x20   (fun i hi => seed_identity i (by lia)) ?_ ?_ n\n\
                 \x20 · intro m\n\
                 \x20   simp only [source, Nat.add_comm, Nat.add_assoc]\n\
                 \x20 · intro m\n\
                 \x20   simpa [Target.rows, Target.parameter, Nat.add_comm, Nat.add_left_comm,\n\
                 \x20     Nat.add_assoc] using\n\
                 \x20     Target.operator_eq_starC (m + {count}) (Target.rows (m + {start}))",
                self.lean_identity_theorem
            ),
            String::new(),
            format!("end {namespace}"),
            "end".into(),
            String::new(),
        ]);
        Ok(lines.join("\n"))
    }
}
