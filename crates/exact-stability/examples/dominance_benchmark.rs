//! Benchmark of the nonreal dominance compilers (polytool issue #121).
//!
//! For each input and compiler this prints the exact outcome or the formula
//! size, the construction time and, when a solver is given, the solver
//! answer and time:
//!
//! ```text
//! cargo run --release --example dominance_benchmark -- [z3-path] [seconds] [smt2-directory] [compilers] [input-filter]
//! ```
//!
//! `compilers` is a comma-separated subset of `automatic,first-order,radial`
//! (default: all three); use `-` to skip writing SMT-LIB files.
//! The optional `input-filter` selects names containing that substring, so
//! one difficult construction can be benchmarked without running the sweep.

use exact_stability::dominance::solving::solve_dominance_formula;
use exact_stability::dominance::{
    analyze_dominance, CharacteristicPolynomial, DominanceCompiler, DominanceOptions,
    DominanceOutcome,
};
use exact_stability::parametric::solver::{SmtSolverCommand, SmtVerdict};
use exact_stability::BigRational as Q;
use std::time::{Duration, Instant};

fn polynomial(rows: &[&[i64]]) -> CharacteristicPolynomial {
    CharacteristicPolynomial::from_integer_coefficients(
        &rows.iter().map(|r| r.to_vec()).collect::<Vec<_>>(),
    )
    .expect("monic input")
}

fn cases() -> Vec<(&'static str, CharacteristicPolynomial)> {
    vec![
        ("t^2-x*t+1", polynomial(&[&[1], &[0, -1], &[1]])),
        ("(t-x)(t-1)", polynomial(&[&[0, 1], &[-1, -1], &[1]])),
        (
            "(t-2(x+1))(t-(x+1))",
            polynomial(&[&[2, 4, 2], &[-3, -3], &[1]]),
        ),
        (
            "t^3-3t+x(1-5/2t^2)",
            CharacteristicPolynomial::new(vec![
                vec![Q::from_integer(0.into()), Q::from_integer(1.into())],
                vec![Q::from_integer((-3).into())],
                vec![Q::from_integer(0.into()), Q::new((-5).into(), 2.into())],
                vec![Q::from_integer(1.into())],
            ])
            .expect("monic"),
        ),
        ("(t^2+1)(t+x)", polynomial(&[&[0, 1], &[1], &[0, 1], &[1]])),
        (
            "(t-x)^2(t-1)",
            polynomial(&[&[0, 0, -1], &[0, 2, 1], &[-1, -2], &[1]]),
        ),
        ("t^3-x*t^2-1", polynomial(&[&[-1], &[0], &[0, -1], &[1]])),
        ("t^3-x*t-1", polynomial(&[&[-1], &[0, -1], &[0], &[1]])),
        (
            "t^3-(x+1)t^2+x*t-x",
            polynomial(&[&[0, -1], &[0, 1], &[-1, -1], &[1]]),
        ),
        (
            "t^4-x*t^3-x*t-1",
            polynomial(&[&[-1], &[0, -1], &[0], &[0, -1], &[1]]),
        ),
        (
            "t^4-x*t^2-1",
            polynomial(&[&[-1], &[0], &[0, -1], &[0], &[1]]),
        ),
        (
            "t^5-x*t^4-1",
            polynomial(&[&[-1], &[0], &[0], &[0], &[0, -1], &[1]]),
        ),
        ("t^2-x^3*t+1", polynomial(&[&[1], &[0, 0, 0, -1], &[1]])),
        (
            "t^3-x*t^2-x*t-x",
            polynomial(&[&[0, -1], &[0, -1], &[0, -1], &[1]]),
        ),
        (
            "t^3-x^2*t-x",
            polynomial(&[&[0, -1], &[0, 0, -1], &[0], &[1]]),
        ),
        (
            "(t-2)(t^2-x*t+1)",
            polynomial(&[&[-2], &[1, 2], &[-2, -1], &[1]]),
        ),
        (
            "t^6-x*t^5-1",
            polynomial(&[&[-1], &[0], &[0], &[0], &[0], &[0, -1], &[1]]),
        ),
        (
            "t^8-x*t^7-1",
            polynomial(&[&[-1], &[0], &[0], &[0], &[0], &[0], &[0], &[0, -1], &[1]]),
        ),
        (
            "t^5-x*t^2-1",
            polynomial(&[&[-1], &[0], &[0, -1], &[0], &[0], &[1]]),
        ),
        (
            "t^4-x*t^3+x*t-1",
            polynomial(&[&[-1], &[0, 1], &[0], &[0, -1], &[1]]),
        ),
        (
            "t^3-x*t^2+x^2*t-1",
            polynomial(&[&[-1], &[0, 0, 1], &[0, -1], &[1]]),
        ),
    ]
}

fn main() {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let seconds = arguments.get(1).and_then(|s| s.parse().ok()).unwrap_or(60);
    let solver = arguments
        .first()
        .map(|path| SmtSolverCommand::z3(path, Duration::from_secs(seconds)));
    let directory = arguments.get(2).filter(|d| d.as_str() != "-");
    let selected = arguments
        .get(3)
        .cloned()
        .unwrap_or_else(|| "automatic,first-order,radial".into());
    let input_filter = arguments.get(4);
    println!("input\tcompiler\troute\tbuild_ms\tpolys\tterms\tmax_deg\tatoms\tsmt_bytes\tanswer\tsolve_ms");
    for (name, p) in cases() {
        if input_filter.is_some_and(|filter| !name.contains(filter.as_str())) {
            continue;
        }
        for (label, compiler) in [
            ("automatic", DominanceCompiler::Automatic),
            ("first-order", DominanceCompiler::FirstOrder),
            ("radial", DominanceCompiler::Radial),
        ] {
            if !selected.split(',').any(|s| s == label) {
                continue;
            }
            let start = Instant::now();
            let analysis = analyze_dominance(
                &p,
                &DominanceOptions {
                    compiler,
                    ..Default::default()
                },
                &|| false,
            );
            let build = start.elapsed().as_millis();
            let analysis = match analysis {
                Ok(analysis) => analysis,
                Err(error) => {
                    println!("{name}\t{compiler:?}\t-\t{build}\t-\t-\t-\t-\t-\terror: {error}\t-");
                    continue;
                }
            };
            let formula = match &analysis.outcome {
                DominanceOutcome::RequiresSolver(formula) => formula,
                DominanceOutcome::NonrealDominanceFailure(evidence) => {
                    let kind = format!("{evidence:?}");
                    let kind = kind.split(['(', ' ', '{']).next().unwrap_or("");
                    println!(
                        "{name}\t{compiler:?}\texact\t{build}\t-\t-\t-\t-\t-\tfailure ({kind})\t-"
                    );
                    continue;
                }
                DominanceOutcome::UniqueSimpleDominantRoot(reason) => {
                    let kind = format!("{reason:?}");
                    let kind = kind.split(['(', ' ', '{']).next().unwrap_or("");
                    println!(
                        "{name}\t{compiler:?}\texact\t{build}\t-\t-\t-\t-\t-\tunique ({kind})\t-"
                    );
                    continue;
                }
            };
            let statistics = formula.query.statistics();
            if let Some(directory) = directory {
                let file = format!(
                    "{directory}/{}-{compiler:?}.smt2",
                    name.replace(|c: char| !c.is_ascii_alphanumeric(), "_")
                );
                std::fs::write(file, formula.query.to_smtlib()).expect("writable directory");
            }
            let (answer, solve) = match &solver {
                Some(solver) => {
                    let result = solve_dominance_formula(&p, formula, solver);
                    let answer = match &result.run.verdict {
                        SmtVerdict::Satisfiable(_) => format!("sat ({:?})", result.replay)
                            .split(['{', '('])
                            .take(2)
                            .collect::<Vec<_>>()
                            .join("("),
                        SmtVerdict::Unsatisfiable => "unsat".into(),
                        SmtVerdict::Unknown(_) => "unknown".into(),
                        SmtVerdict::TimedOut => "timeout".into(),
                        SmtVerdict::Error(e) => format!("error: {e}"),
                    };
                    (answer, result.run.elapsed.as_millis().to_string())
                }
                None => ("-".into(), "-".into()),
            };
            println!(
                "{name}\t{compiler:?}\t{:?}\t{build}\t{}\t{}\t{}\t{}\t{}\t{answer}\t{solve}",
                formula.route,
                statistics.polynomial_count,
                statistics.total_terms,
                statistics.maximum_total_degree,
                statistics.atom_count,
                statistics.smtlib_bytes,
            );
        }
    }
}
