//! `polytool bkw dominance`: exact nonreal dominance queries.

use crate::cli::arguments::Arguments;
use polytool::stability::dominance::solving::{solve_dominance_formula, ModelReplay};
use polytool::stability::dominance::{
    analyze_dominance, CharacteristicPolynomial, DominanceCompiler, DominanceFailureEvidence,
    DominanceOptions, DominanceOutcome, DominanceReduction, DominanceUniquenessReason,
};
use polytool::stability::parametric::solver::{SmtSolverCommand, SmtValue, SmtVerdict};
use polytool::stability::parametric::ConstructionLimits;
use polytool::stability::parse::{parse_univariate, ParseLimits};
use polytool::stability::BigRational;
use serde_json::{json, Value};
use std::time::Duration;

/// Generous bounds; the symbolic term limit governs the real cost.
const PARSE_LIMITS: ParseLimits = ParseLimits {
    max_degree: 200,
    max_coefficient_bits: 100_000,
    max_literal_bytes: 1024 * 1024,
};

fn parse_rows(input: &str) -> Result<Vec<Vec<BigRational>>, String> {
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

/// `t^r D(x, 1/t) / D(x, 0)` from the z-coefficients of `D`.
fn characteristic_from_symbol(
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

fn evidence_json(evidence: &DominanceFailureEvidence) -> Value {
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

fn reason_json(reason: &DominanceUniquenessReason) -> Value {
    match reason {
        DominanceUniquenessReason::DegreeAtMostOne => json!({"kind": "degree_at_most_one"}),
        DominanceUniquenessReason::FixedPolynomial(_) => json!({"kind": "fixed_polynomial"}),
        DominanceUniquenessReason::ConstantTermCubic => {
            json!({"kind": "constant_term_cubic_classification"})
        }
    }
}

fn reduction_json(reduction: &DominanceReduction) -> Value {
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

pub(crate) fn cmd_bkw_dominance(args: &[String]) {
    let arguments = Arguments::parse("bkw dominance", args);
    let rows = match (arguments.text("symbol"), arguments.text("characteristic")) {
        (Some(symbol), None) => parse_rows(symbol).and_then(characteristic_from_symbol),
        (None, Some(characteristic)) => parse_rows(characteristic),
        _ => arguments.fail("give exactly one of --symbol and --characteristic"),
    };
    let rows = arguments.or_fail(rows);
    let polynomial = arguments.or_fail(CharacteristicPolynomial::new(rows));
    let compiler = match arguments.text("compiler").unwrap_or("automatic") {
        "automatic" => DominanceCompiler::Automatic,
        "radial" => DominanceCompiler::Radial,
        "first-order" => DominanceCompiler::FirstOrder,
        other => arguments.fail(&format!(
            "unknown compiler {other}; expected automatic, radial or first-order"
        )),
    };
    let mut limits = ConstructionLimits::default();
    arguments.set("max-terms", &mut limits.maximum_terms);
    let json_output = arguments.switch("json");
    let analysis = match analyze_dominance(
        &polynomial,
        &DominanceOptions { compiler, limits },
        &|| false,
    ) {
        Ok(analysis) => analysis,
        Err(error) => {
            if json_output {
                println!(
                    "{}",
                    json!({"schema": "polytool.bkw-dominance.v1", "status": "resource_limit", "reason": error.to_string()})
                );
            } else {
                println!("Inconclusive: {error}");
            }
            std::process::exit(3);
        }
    };
    let reductions: Vec<Value> = analysis.reductions.iter().map(reduction_json).collect();
    let mut report = json!({
        "schema": "polytool.bkw-dominance.v1",
        "characteristic_polynomial": polynomial.to_string(),
        "reductions": reductions,
    });
    let mut text = vec![format!("P(x,t) = {polynomial}")];
    match &analysis.outcome {
        DominanceOutcome::NonrealDominanceFailure(evidence) => {
            report["status"] = json!("nonreal_dominance_failure");
            report["evidence"] = evidence_json(evidence);
            text.push(format!(
                "Exact: some nonreal x has two or more dominant roots ({}).",
                report["evidence"]["kind"].as_str().unwrap_or_default()
            ));
        }
        DominanceOutcome::UniqueSimpleDominantRoot(reason) => {
            report["status"] = json!("unique_simple_dominant_root");
            report["reason"] = reason_json(reason);
            text.push(format!(
                "Exact: every nonreal x has a unique simple dominant root ({}).",
                report["reason"]["kind"].as_str().unwrap_or_default()
            ));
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
            text.push(format!(
                "Formula ({:?} route, variables {}): {} polynomials, {} terms, total degree <= {}, {} atoms; satisfiable iff some nonreal x fails.",
                formula.route,
                statistics.variables.join(", "),
                statistics.polynomial_count,
                statistics.total_terms,
                statistics.maximum_total_degree,
                statistics.atom_count
            ));
            if let Some(path) = arguments.text("smt2") {
                let written = std::fs::write(path, formula.query.to_smtlib());
                arguments.or_fail(written.map_err(|e| format!("cannot write {path}: {e}")));
                text.push(format!("SMT-LIB query written to {path}."));
            }
            if let Some(solver) = arguments.text("solver") {
                let seconds: u64 = arguments.value_or("solver-seconds", 60);
                let command = SmtSolverCommand::z3(solver, Duration::from_secs(seconds));
                let result = solve_dominance_formula(&polynomial, formula, &command);
                let (verdict, model) = match &result.run.verdict {
                    SmtVerdict::Satisfiable(model) => ("sat", Some(model)),
                    SmtVerdict::Unsatisfiable => ("unsat", None),
                    SmtVerdict::Unknown(_) => ("unknown", None),
                    SmtVerdict::TimedOut => ("timeout", None),
                    SmtVerdict::Error(_) => ("error", None),
                };
                let replay = match &result.replay {
                    ModelReplay::NoModel => "none",
                    ModelReplay::AlgebraicModel => "algebraic_model_not_replayed",
                    ModelReplay::FormulaHolds => "formula_holds_exactly",
                    ModelReplay::ParameterConfirmed { .. } => "parameter_confirmed_exactly",
                    ModelReplay::FormulaFails => "formula_fails_at_model",
                };
                let model_json: Vec<Value> = model
                    .into_iter()
                    .flatten()
                    .map(|(name, value)| match value {
                        SmtValue::Rational(q) => {
                            json!({"variable": name, "rational": q.to_string()})
                        }
                        SmtValue::Algebraic(a) => json!({"variable": name, "algebraic": a}),
                    })
                    .collect();
                report["solver"] = json!({
                    "verdict": verdict,
                    "replay": replay,
                    "model": model_json,
                    "elapsed_milliseconds": result.run.elapsed.as_millis() as u64,
                    "note": "unsat is solver-backed, not a proof object",
                });
                text.push(format!(
                    "Solver: {verdict} in {} ms; replay: {replay}.",
                    result.run.elapsed.as_millis()
                ));
            }
        }
    }
    if json_output {
        println!("{}", serde_json::to_string_pretty(&report).expect("JSON"));
    } else {
        for line in text {
            println!("{line}");
        }
    }
}
