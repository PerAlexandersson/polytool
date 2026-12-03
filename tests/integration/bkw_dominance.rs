//! CLI regression coverage for exact BKW dominance shortcuts and evidence.

use crate::common::{json, run_polytool_without_input, stderr};
use serde_json::Value;

fn report(characteristic: &str) -> Value {
    let output = run_polytool_without_input(&[
        "bkw",
        "dominance",
        "--characteristic",
        characteristic,
        "--json",
    ]);
    assert!(output.status.success(), "{}", stderr(&output));
    json(&output)
}

#[test]
fn automatic_shortcuts_return_exact_evidence_without_solver_formulas() {
    let rotational = report("-1; 0; -x; 0; 1");
    assert_eq!(rotational["status"], "nonreal_dominance_failure");
    assert_eq!(rotational["evidence"]["kind"], "rotational_symmetry");
    assert_eq!(rotational["evidence"]["exponent_gcd"], 2);
    assert!(rotational.get("formula").is_none());

    let trinomial = report("-1; 0; 0; 0; 0; 0; 0; -x; 1");
    assert_eq!(trinomial["status"], "nonreal_dominance_failure");
    assert_eq!(trinomial["evidence"]["kind"], "trinomial");
    assert_eq!(trinomial["evidence"]["degree"], 8);
    assert_eq!(trinomial["evidence"]["existential"], true);
    assert_eq!(
        trinomial["evidence"]["parameter_factor"],
        serde_json::json!(["1", "0", "0", "0", "0", "0", "0", "0", "1"])
    );
    assert!(trinomial.get("formula").is_none());

    let saturated = report("-x; -x^2; 0; 1");
    assert_eq!(
        saturated["evidence"]["parameter_factor"],
        serde_json::json!(["1", "0", "0", "0", "1"])
    );

    let reciprocal = report("-1; x^2; -x; 1");
    assert_eq!(reciprocal["status"], "nonreal_dominance_failure");
    assert_eq!(reciprocal["evidence"]["kind"], "reciprocal_parameter");
    assert_eq!(reciprocal["evidence"]["root_scaling"], 1);
    assert_eq!(reciprocal["evidence"]["parameter_map"], "x = 1/z");
    assert_eq!(
        reciprocal["evidence"]["pencil"]["phi"],
        serde_json::json!(["0", "0", "0", "1"])
    );
    assert!(reciprocal.get("formula").is_none());
}

#[test]
fn forced_reference_compiler_remains_available() {
    let output = run_polytool_without_input(&[
        "bkw",
        "dominance",
        "--characteristic",
        "-1; 0; -x; 0; 1",
        "--compiler",
        "radial",
        "--json",
    ]);
    assert!(output.status.success(), "{}", stderr(&output));
    let report = json(&output);
    assert_eq!(report["status"], "formula");
    assert_eq!(report["formula"]["route"], "Radial");
}

#[test]
fn composed_pencil_rational_scaling_has_correct_solver_verdicts() {
    let Some(solver) = std::env::var_os("EXACT_STABILITY_Z3") else {
        return;
    };
    for (characteristic, verdict) in [
        ("1/4; -x^3+3*x; 1", "unsat"),
        ("1-x^3/2+3*x/2; -x^3+3*x; 1", "sat"),
    ] {
        let output = run_polytool_without_input(&[
            "bkw",
            "dominance",
            "--characteristic",
            characteristic,
            "--solver",
            solver.to_str().expect("UTF-8 solver path"),
            "--solver-seconds",
            "10",
            "--json",
        ]);
        assert!(output.status.success(), "{}", stderr(&output));
        assert_eq!(json(&output)["solver"]["verdict"], verdict);
    }
}
