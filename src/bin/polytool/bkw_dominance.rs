//! `polytool bkw dominance`: exact nonreal dominance queries.

use crate::cli::arguments::Arguments;
use polytool::stability::dominance::solving::solve_dominance_formula;
use polytool::stability::dominance::{
    analyze_dominance, CharacteristicPolynomial, DominanceCompiler, DominanceOptions,
    DominanceOutcome,
};
use polytool::stability::dominance_wire::{
    analysis_json, characteristic_from_symbol, parse_rows, solver_json, DOMINANCE_SCHEMA,
};
use polytool::stability::parametric::solver::SmtSolverCommand;
use polytool::stability::parametric::ConstructionLimits;
use serde_json::json;
use std::time::Duration;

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
                    json!({"schema": DOMINANCE_SCHEMA, "status": "resource_limit", "reason": error.to_string()})
                );
            } else {
                println!("Inconclusive: {error}");
            }
            std::process::exit(3);
        }
    };
    let mut report = analysis_json(&polynomial.to_string(), &analysis, false);
    let mut text = vec![format!("P(x,t) = {polynomial}")];
    match &analysis.outcome {
        DominanceOutcome::NonrealDominanceFailure(_) => text.push(format!(
            "Exact: some nonreal x has two or more dominant roots ({}).",
            report["evidence"]["kind"].as_str().unwrap_or_default()
        )),
        DominanceOutcome::UniqueSimpleDominantRoot(_) => text.push(format!(
            "Exact: every nonreal x has a unique simple dominant root ({}).",
            report["reason"]["kind"].as_str().unwrap_or_default()
        )),
        DominanceOutcome::RequiresSolver(formula) => {
            let statistics = formula.query.statistics();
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
                let solver = solver_json(&result);
                text.push(format!(
                    "Solver: {} in {} ms; replay: {}.",
                    solver["verdict"].as_str().unwrap_or_default(),
                    result.run.elapsed.as_millis(),
                    solver["replay"].as_str().unwrap_or_default()
                ));
                report["solver"] = solver;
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
