//! Shared JSON for nonreal dominance queries (`polytool.bkw-dominance.v1`),
//! used by the CLI command `bkw dominance` and the MCP tool `bkw_dominance`.

use super::dominance::solving::{DominanceSolverResult, ModelReplay};
use super::dominance::{
    DominanceAnalysis, DominanceFailureEvidence, DominanceOutcome, DominanceReduction,
    DominanceUniquenessReason,
};
use super::parametric::solver::{SmtValue, SmtVerdict};
use super::parse::{parse_univariate, ParseLimits};
use super::{BigRational, GaussianRational};
use serde_json::{json, Value};

/// Schema identifier of the report.
pub const DOMINANCE_SCHEMA: &str = "polytool.bkw-dominance.v1";

/// Generous bounds; the symbolic term limit governs the real cost.
pub const PARSE_LIMITS: ParseLimits = ParseLimits {
    max_degree: 200,
    max_coefficient_bits: 100_000,
    max_literal_bytes: 1024 * 1024,
};

/// Parse semicolon- or line-separated coefficients, each a rational
/// polynomial in one variable.
pub fn parse_rows(input: &str) -> Result<Vec<Vec<BigRational>>, String> {
    let pieces: Vec<&str> = if input.contains(';') {
        input.split(';').collect()
    } else {
        input.lines().collect()
    };
    let mut rows = Vec::new();
    for piece in pieces {
        let piece = piece.trim();
        if piece.is_empty() || piece.starts_with('#') {
            continue;
        }
        let coefficients = parse_univariate(piece, PARSE_LIMITS)
            .map_err(|e| format!("cannot parse coefficient `{piece}`: {e}"))?;
        if coefficients
            .iter()
            .any(|c| !num_traits::Zero::is_zero(&c.imaginary))
        {
            return Err(format!(
                "coefficient `{piece}` must have rational coefficients"
            ));
        }
        rows.push(coefficients.into_iter().map(|c| c.real).collect());
    }
    Ok(rows)
}

/// `t^r D(x, 1/t)` from the z-coefficients of `D` (the `z^0` coefficient must
/// be a nonzero rational constant).
pub fn characteristic_from_symbol(
    rows: Vec<Vec<BigRational>>,
) -> Result<Vec<Vec<BigRational>>, String> {
    let constant = rows.first().cloned().unwrap_or_default();
    let mut constant = constant;
    while constant.last().is_some_and(num_traits::Zero::is_zero) {
        constant.pop();
    }
    if constant.len() != 1 {
        return Err("the z^0 coefficient of the symbol must be a nonzero rational constant".into());
    }
    let mut reversed = rows;
    reversed.reverse();
    Ok(reversed)
}

/// JSON of a failure evidence.
pub fn evidence_json(evidence: &DominanceFailureEvidence) -> Value {
    match evidence {
        DominanceFailureEvidence::AllRootsZeroIdentically => {
            json!({"kind": "all_roots_zero_identically", "parameter": "i"})
        }
        DominanceFailureEvidence::AllRootsZeroAt { common_factor } => json!({
            "kind": "all_roots_zero_at",
            "common_factor": common_factor.iter().map(ToString::to_string).collect::<Vec<_>>(),
        }),
        DominanceFailureEvidence::EveryRootRepeated => {
            json!({"kind": "every_root_repeated", "parameter": "i"})
        }
        DominanceFailureEvidence::RotationalSymmetry { exponent_gcd } => json!({
            "kind": "rotational_symmetry",
            "exponent_gcd": exponent_gcd,
            "parameter": "i",
            "note": "spectral failure; fixed root-of-unity ratios require a separate BKW check",
        }),
        DominanceFailureEvidence::Trinomial(c) => json!({
            "kind": "trinomial",
            "degree": c.degree,
            "middle_degree": c.middle_degree,
            "equation": c.equation.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "parameter_factor": c.parameter_factor.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "bezout_degree": c.bezout_degree.to_string(),
            "bezout_gap": c.bezout_gap.to_string(),
            "parameter": c.parameter.as_ref().map(|x| [x.real.to_string(), x.imaginary.to_string()]),
            "existential": c.parameter.is_none(),
        }),
        DominanceFailureEvidence::ReciprocalParameter(c) => json!({
            "kind": "reciprocal_parameter",
            "parameter_map": "x = 1/z",
            "root_scaling": c.root_scaling,
            "transformed_coefficients": c.transformed_polynomial.t_coefficients().iter()
                .map(|row| row.iter().map(ToString::to_string).collect::<Vec<_>>())
                .collect::<Vec<_>>(),
            "pencil": {
                "a": c.pencil.a.iter().map(ToString::to_string).collect::<Vec<_>>(),
                "b": c.pencil.b.iter().map(ToString::to_string).collect::<Vec<_>>(),
                "phi": c.pencil.phi.iter().map(ToString::to_string).collect::<Vec<_>>(),
            },
            "degree_gap_certificate": {
                "gap": c.certificate.gap,
                "outer_radius": c.certificate.outer_radius.to_string(),
                "circle_quotient_bound": c.certificate.circle_quotient_bound.to_string(),
                "critical_point_bound": c.certificate.critical_point_bound.to_string(),
                "critical_value_bound": c.certificate.critical_value_bound.to_string(),
                "level_magnitude": c.certificate.level_magnitude.to_string(),
            },
            "even_gap_witness": c.even_gap_witness.as_ref().map(|w| json!({
                "level": w.level.to_string(),
                "preimage_polynomial": w.preimage_polynomial.iter().map(ToString::to_string).collect::<Vec<_>>(),
                "disk_center": [w.disk_center.real.to_string(), w.disk_center.imaginary.to_string()],
                "disk_radius": w.disk_radius.to_string(),
                "parameter": "x = 1/z for the root z of preimage_polynomial in the disk",
            })),
            "existential": c.even_gap_witness.is_none(),
        }),
        DominanceFailureEvidence::FixedPolynomial(d) => json!({
            "kind": "fixed_polynomial",
            "dominant_multiplicity": d.dominant_multiplicity,
        }),
        DominanceFailureEvidence::DegreeGap(c) => json!({
            "kind": "degree_gap",
            "gap": c.gap,
            "outer_radius": c.outer_radius.to_string(),
            "level_magnitude": c.level_magnitude.to_string(),
            "existential": true,
        }),
        DominanceFailureEvidence::EvenDegreeGap(w) => json!({
            "kind": "even_degree_gap",
            "gap": w.certificate.gap,
            "level": w.level.to_string(),
            "preimage_polynomial": w.preimage_polynomial.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "disk_center": [w.disk_center.real.to_string(), w.disk_center.imaginary.to_string()],
            "disk_radius": w.disk_radius.to_string(),
        }),
        DominanceFailureEvidence::FixedFactorTieWhereMovingRootsVanish { common_factor } => json!({
            "kind": "fixed_factor_tie_where_moving_roots_vanish",
            "common_factor": common_factor.iter().map(ToString::to_string).collect::<Vec<_>>(),
        }),
        DominanceFailureEvidence::ConstantTermCubic { witness, scale } => json!({
            "kind": "constant_term_cubic",
            "normalized_parameter_real_part": witness.real_part.to_string(),
            "normalized_parameter_imaginary_part_squared": witness.imaginary_part_squared.to_string(),
            "parameter_scale": scale.to_string(),
        }),
    }
}

/// JSON of a uniqueness reason.
pub fn reason_json(reason: &DominanceUniquenessReason) -> Value {
    match reason {
        DominanceUniquenessReason::DegreeAtMostOne => json!({"kind": "degree_at_most_one"}),
        DominanceUniquenessReason::FixedPolynomial(_) => json!({"kind": "fixed_polynomial"}),
        DominanceUniquenessReason::ConstantTermCubic => {
            json!({"kind": "constant_term_cubic_classification"})
        }
    }
}

/// JSON of a reduction.
pub fn reduction_json(reduction: &DominanceReduction) -> Value {
    match reduction {
        DominanceReduction::RemovedStructuralZeroRoots { order } => {
            json!({"kind": "removed_structural_zero_roots", "order": order})
        }
        DominanceReduction::SquarefreeSupport {
            support_degree,
            marker_degree,
        } => {
            json!({"kind": "squarefree_support", "support_degree": support_degree, "marker_degree": marker_degree})
        }
        DominanceReduction::RecognizedPencil(p) => json!({
            "kind": "pencil",
            "a": p.a.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "b": p.b.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "phi": p.phi.iter().map(ToString::to_string).collect::<Vec<_>>(),
        }),
        DominanceReduction::FixedFactor {
            factor,
            dominant_multiplicity,
        } => json!({
            "kind": "fixed_factor",
            "factor": factor.iter().map(ToString::to_string).collect::<Vec<_>>(),
            "dominant_multiplicity": dominant_multiplicity,
        }),
        DominanceReduction::DiscriminantFallback { discriminant } => json!({
            "kind": "discriminant_fallback",
            "discriminant": discriminant.iter().map(ToString::to_string).collect::<Vec<_>>(),
        }),
    }
}

/// The report for an analysis: status, reductions, evidence or reason, and
/// for formulas the route and size (with the SMT-LIB text when requested).
pub fn analysis_json(
    characteristic: &str,
    analysis: &DominanceAnalysis,
    include_smtlib: bool,
) -> Value {
    let reductions: Vec<Value> = analysis.reductions.iter().map(reduction_json).collect();
    let mut report = json!({
        "schema": DOMINANCE_SCHEMA,
        "characteristic_polynomial": characteristic,
        "reductions": reductions,
    });
    match &analysis.outcome {
        DominanceOutcome::NonrealDominanceFailure(evidence) => {
            report["status"] = json!("nonreal_dominance_failure");
            report["evidence"] = evidence_json(evidence);
        }
        DominanceOutcome::UniqueSimpleDominantRoot(reason) => {
            report["status"] = json!("unique_simple_dominant_root");
            report["reason"] = reason_json(reason);
        }
        DominanceOutcome::RequiresSolver(formula) => {
            let statistics = formula.query.statistics();
            report["status"] = json!("formula");
            report["formula"] = json!({
                "route": format!("{:?}", formula.route),
                "model_meaning": formula.model_meaning(),
                "variables": statistics.variables,
                "polynomials": statistics.polynomial_count,
                "terms": statistics.total_terms,
                "maximum_total_degree": statistics.maximum_total_degree,
                "atoms": statistics.atom_count,
                "smtlib_bytes": statistics.smtlib_bytes,
            });
            if include_smtlib {
                report["formula"]["smtlib"] = json!(formula.query.to_smtlib());
            }
        }
    }
    report
}

/// Report fields of a solver run: verdict, exact replay and model.
pub fn solver_json(result: &DominanceSolverResult) -> Value {
    let (verdict, model) = match &result.run.verdict {
        SmtVerdict::Satisfiable(model) => ("sat", Some(model)),
        SmtVerdict::Unsatisfiable => ("unsat", None),
        SmtVerdict::Unknown(_) => ("unknown", None),
        SmtVerdict::TimedOut => ("timeout", None),
        SmtVerdict::Error(_) => ("error", None),
    };
    let gaussian = |z: &GaussianRational| json!({"real": z.real.to_string(), "imaginary": z.imaginary.to_string()});
    let (replay, confirmation) = match &result.replay {
        ModelReplay::NoModel => ("none", Value::Null),
        ModelReplay::AlgebraicModel => ("algebraic_model_not_replayed", Value::Null),
        ModelReplay::FormulaHolds => ("formula_holds_exactly", Value::Null),
        ModelReplay::ParameterConfirmed { parameter } => (
            "parameter_confirmed_exactly",
            json!({"parameter": gaussian(parameter)}),
        ),
        ModelReplay::LevelConfirmed {
            dominant_root,
            level,
        } => (
            "level_confirmed_exactly",
            json!({"dominant_root": gaussian(dominant_root), "level": gaussian(level)}),
        ),
        ModelReplay::ParameterContradicts { .. } => ("parameter_contradicts_formula", Value::Null),
        ModelReplay::LevelContradicts { .. } => ("level_contradicts_formula", Value::Null),
        ModelReplay::FormulaFails => ("formula_fails_at_model", Value::Null),
    };
    let model: Vec<Value> = model
        .into_iter()
        .flatten()
        .map(|(name, value)| match value {
            SmtValue::Rational(q) => json!({"variable": name, "rational": q.to_string()}),
            SmtValue::Algebraic(a) => json!({"variable": name, "algebraic": a}),
        })
        .collect();
    json!({
        "verdict": verdict,
        "replay": replay,
        "confirmation": confirmation,
        "model": model,
        "elapsed_milliseconds": result.run.elapsed.as_millis() as u64,
        "note": "unsat is solver-backed, not a proof object",
    })
}
