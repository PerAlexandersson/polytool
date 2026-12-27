//! CLI discovery, explicit menu selection, certificate replay and usage failures.

use crate::common::run_polytool as run;

fn input() -> serde_json::Value {
    serde_json::json!({
        "schema": "polytool.recurrence.v1", "first_index": 0,
        "initial_polynomials": [["1"]],
        "recurrence": {"terms": [{"offset": 1, "deriv_order": 0, "sign": "none",
            "coeff": {"coeffs": [["1", "1"], ["1"]]}}]}
    })
}

#[test]
fn discover_and_replay_then_reject_tampering() {
    let result = run(
        &["recurrence", "prove", "--recurrence", "-", "--json"],
        &input().to_string(),
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let mut report: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(report["status"], "proved");
    assert_eq!(report["attempts"][0]["theorem"], "product_recurrence");
    assert_eq!(report["lean_replay"], "not_attempted");
    let mut old_report = report.clone();
    old_report
        .as_object_mut()
        .unwrap()
        .remove("trivially_real_rooted_if_rule_holds");
    assert!(run(
        &["recurrence", "prove", "--verify", "--json"],
        &old_report.to_string()
    )
    .status
    .success());
    let mut altered = report.clone();
    altered["trivially_real_rooted_if_rule_holds"] = serde_json::json!(false);
    assert_eq!(
        run(&["recurrence", "prove", "--verify"], &altered.to_string())
            .status
            .code(),
        Some(2)
    );
    let verified = run(
        &["recurrence", "prove", "--verify", "--json"],
        &report.to_string(),
    );
    assert!(verified.status.success());
    report["attempts"][0]["conclusion"]["simple_roots"] = serde_json::json!(true);
    let bad = run(&["recurrence", "prove", "--verify"], &report.to_string());
    assert_eq!(bad.status.code(), Some(2));
    assert!(bad.stdout.is_empty());
}

#[test]
fn explanation_uses_the_selected_proof_and_its_recorded_hypotheses() {
    let record = input().to_string();
    let json = run(&["recurrence", "prove", "--json"], &record);
    let report: serde_json::Value = serde_json::from_slice(&json.stdout).unwrap();
    let proof = &report["attempts"][0];
    let plain = run(&["recurrence", "prove"], &record);
    let explain = run(&["recurrence", "prove", "--explain"], &record);
    for output in [&plain, &explain] {
        assert!(output.status.success());
        let text = String::from_utf8_lossy(&output.stdout);
        assert!(text.contains("ProductRecurrence: Proved"));
        for value in [
            &proof["normal_form"],
            &proof["conclusion"]["statement"],
            &proof["reference"],
            &proof["lean_declarations"][0],
        ] {
            assert!(text.contains(value.as_str().unwrap()), "{text}");
        }
        for hypothesis in proof["hypotheses"].as_array().unwrap() {
            for key in ["name", "statement", "evidence"] {
                assert!(text.contains(hypothesis[key].as_str().unwrap()), "{text}");
            }
        }
        assert!(text.contains("replay not attempted"));
    }
    let plain = String::from_utf8_lossy(&plain.stdout);
    assert!(plain.contains("NotApplicable"));
    let text = String::from_utf8_lossy(&explain.stdout);
    assert!(!text.contains("NotApplicable"));
    assert_eq!(text.matches(": Proved").count(), 1);
}

#[test]
fn explanation_preserves_the_path_from_the_supplied_record() {
    for (id, path, step) in [
        (
            "A130749",
            "AuxiliaryInterlacing: Proved",
            "A = 2 + x, B = 1, c = 1",
        ),
        ("A046741", "AuxiliaryInterlacing: Proved", "edge mask 22"),
        (
            "A119307",
            "AuxiliaryInterlacing: Proved",
            "binomial shift 1",
        ),
        (
            "A176331",
            "AuxiliaryInterlacing: Proved",
            "signed binomial sum with d = 1",
        ),
        ("A157012", "ResidueCone: Proved", "u = 7/8"),
        ("A290448", "ResidueCone: Proved", "zero prefix 2"),
        ("A168287", "ResidueCone: Proved", "m = 2"),
        ("A176204", "ResidueCone: Proved", "endpoint_residue_bound"),
        (
            "A101919",
            "AuxiliaryInterlacing: Proved",
            "chebyshev_extrema",
        ),
        (
            "A173882",
            "AuxiliaryInterlacing: Proved",
            "endpoint_convolution",
        ),
        (
            "A174148",
            "AuxiliaryInterlacing: Proved",
            "diagonal_weights",
        ),
        ("A319251", "AuxiliaryInterlacing: Proved", "narayana_turan"),
        (
            "A104416",
            "AuxiliaryInterlacing: Proved",
            "laguerre_multiplier",
        ),
        ("A177970", "AuxiliaryInterlacing: Proved", "cosine_extrema"),
        (
            "A110319",
            "AuxiliaryInterlacing: Proved",
            "fibonacci_interlacing",
        ),
        (
            "A132014",
            "AuxiliaryInterlacing: Proved",
            "real_rooted_symbol",
        ),
        (
            "A184366",
            "AuxiliaryInterlacing: Proved",
            "scalar_tail_nonzero",
        ),
        ("A136716", "AuxiliaryInterlacing: Proved", "parity_euler"),
        (
            "A187660",
            "AuxiliaryInterlacing: Proved",
            "periodic_chebyshev",
        ),
        (
            "A390725",
            "HypergeometricRow: Proved",
            "Jensen product with a=2, b=2",
        ),
        ("A108263", "ResidueCone: Proved", "common power x^1"),
        ("A122431", "Tail from index 3", "P_2 is not real-rooted"),
        (
            "A030524",
            "Alternative rule:",
            "Equality with the family: certified",
        ),
        (
            "A118884",
            "Transformed variable:",
            "In the original variable:",
        ),
        (
            "A123125",
            "Parent A008292: equality certified",
            "LiuWang: Proved",
        ),
        ("A067613", "Basis map: A060821", "multiplier_slope_positive"),
    ] {
        let entry = run(&["oeis", "info", id, "--json"], "");
        let entry: serde_json::Value = serde_json::from_slice(&entry.stdout).unwrap();
        let output = run(
            &["recurrence", "prove", "--explain"],
            &entry["recurrence_data"].to_string(),
        );
        assert!(output.status.success(), "{id}: {output:?}");
        let text = String::from_utf8(output.stdout).unwrap();
        assert!(text.contains(path) && text.contains(step), "{id}: {text}");
        assert!(!text.contains("NotApplicable"), "{id}: {text}");
    }
}

#[test]
fn explain_distinguishes_an_open_search_from_an_exact_counterexample() {
    let mut record = input();
    record["recurrence"]["terms"][0]["coeff"]["coeffs"] = serde_json::json!([["1", "0", "1"]]);
    let check = |limit| {
        let output = run(
            &[
                "recurrence",
                "prove",
                "--explain",
                "--max-refutation-row-index",
                limit,
                "--max-representation-candidates",
                "0",
                "--max-lift-candidates",
                "0",
                "--max-affine-coordinates",
                "0",
            ],
            &record.to_string(),
        );
        assert_eq!(output.status.code(), Some(1));
        String::from_utf8(output.stdout).unwrap()
    };
    let open = check("0");
    assert!(open.contains("Proof discovery: not_proved"));
    assert!(open.contains("product_recurrence / multiplier_fixed_factor"));
    let refuted = check("1");
    assert!(refuted.contains("Proof discovery: refuted"));
    assert!(refuted.contains("P_1 coefficients in ascending order: [1, 0, 1]"));
}

#[test]
fn explicit_menu_selection_and_refutation_status() {
    let mut bad = input();
    bad["recurrence"]["terms"][0]["coeff"]["coeffs"] = serde_json::json!([["1", "0", "1"]]);
    let menu = serde_json::json!({"schema": "polytool.recurrence-representations.v1",
        "representations": [{"recurrence_json": input()}, {"recurrence_json": bad}]});
    let ambiguous = run(
        &["recurrence", "prove", "--recurrence", "-"],
        &menu.to_string(),
    );
    assert_eq!(ambiguous.status.code(), Some(2));
    let yes = run(
        &[
            "recurrence",
            "prove",
            "--recurrence",
            "-",
            "--candidate",
            "0",
        ],
        &menu.to_string(),
    );
    assert!(yes.status.success());
    assert!(String::from_utf8_lossy(&yes.stdout).contains("ProductRecurrence: Proved"));
    let no = run(
        &[
            "recurrence",
            "prove",
            "--recurrence",
            "-",
            "--candidate",
            "1",
            "--json",
        ],
        &menu.to_string(),
    );
    assert_eq!(no.status.code(), Some(1));
    let report: serde_json::Value = serde_json::from_slice(&no.stdout).unwrap();
    // P_n=(1+x^2)P_(n-1), P_0=1 now has an exact finite refutation.
    assert_eq!(report["status"], "refuted");
    assert_eq!(report["bkw_refutation"]["first_failing_row"]["index"], 1);
    assert_eq!(
        report["bkw_refutation"]["first_failing_row"]["coefficients"],
        serde_json::json!(["1", "0", "1"])
    );
    assert!(
        run(&["recurrence", "prove", "--verify"], &report.to_string())
            .status
            .success()
    );
}

#[test]
fn help_and_invalid_flags_do_not_consume_input() {
    assert!(run(&["help", "recurrence", "prove"], "").status.success());
    for args in [
        vec!["recurrence", "prove", "--unknown"],
        vec!["recurrence", "prove", "--explain", "--json"],
        vec!["recurrence", "prove", "--explain", "--verify"],
        vec!["recurrence", "prove", "--verify", "--recurrence", "-"],
        vec![
            "recurrence",
            "prove",
            "--max-start-delay",
            "17",
            "--recurrence",
            "-",
        ],
    ] {
        let result = run(&args, "invalid JSON");
        assert_eq!(result.status.code(), Some(2));
        assert!(result.stdout.is_empty());
        assert!(!String::from_utf8_lossy(&result.stderr).contains("parse recurrence JSON"));
    }
}

#[test]
fn the_record_defaults_to_the_command_input() {
    // Without --recurrence the record is read from stdin, or from the file
    // named by the universal --input option, for every command whose main
    // input is a recurrence record.
    let record = input().to_string();
    let path = std::env::temp_dir().join(format!(
        "polytool-cli-recurrence-input-{}.json",
        std::process::id()
    ));
    std::fs::write(&path, &record).unwrap();
    let file = path.to_str().unwrap();
    for (command, extra) in [
        ("prove", vec!["--json"]),
        ("degree", vec!["--json"]),
        ("theorems", vec!["--json"]),
        ("generate", vec!["--count", "3"]),
    ] {
        let from_stdin = run(&[&["recurrence", command][..], &extra].concat(), &record);
        let from_file = run(
            &[&["recurrence", command, "--input", file][..], &extra].concat(),
            "",
        );
        let explicit = run(
            &[&["recurrence", command, "--recurrence", file][..], &extra].concat(),
            "",
        );
        assert!(!from_stdin.stdout.is_empty(), "{command}");
        assert_eq!(from_stdin.stdout, from_file.stdout, "{command}");
        assert_eq!(from_stdin.stdout, explicit.stdout, "{command}");
        assert_eq!(
            from_stdin.status.code(),
            from_file.status.code(),
            "{command}"
        );
    }
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn zero_residue_classes_are_reported_by_the_cli() {
    // P_n = x^2 P_(n-2), P_0 = 1, P_1 = 0: every odd row is zero.
    let record = serde_json::json!({
        "schema": "polytool.recurrence.v1", "first_index": 0,
        "initial_polynomials": [["1"], ["0"]],
        "recurrence": {"terms": [{"offset": 2, "deriv_order": 0, "sign": "none",
            "coeff": {"coeffs": [["0", "0", "1"]]}}]}
    });
    let result = run(&["recurrence", "prove", "--json"], &record.to_string());
    assert!(result.status.success());
    let report: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(report["status"], "proved");
    assert!(report.get("real_rooted_from_index").is_none());
    assert_eq!(
        report["real_rooted_outside_zero_residue_classes"],
        serde_json::json!({"from_index": 0,
            "zero_residue_classes": {"period": 2, "residues": [1]}})
    );
    let text = run(&["recurrence", "prove"], &record.to_string());
    let text = String::from_utf8_lossy(&text.stdout);
    assert!(
        !text.contains("Every row P_n with n >= 0 is nonzero"),
        "{text}"
    );
    assert!(
        text.contains("Zero residue classes: every row P_n with n >= 0 and n mod 2 in [1] is zero")
    );
    let output = run(&["recurrence", "prove", "--explain"], &record.to_string());
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).unwrap();
    assert!(text.contains("ResidueClassSubsequences: Proved"));
    assert!(text.contains("n mod 2 in [1]"));
    assert!(text.contains("IteratedPreserver: Proved"));
    assert!(!text.contains("NotApplicable"));
}

#[test]
fn conditional_product_classification_is_visible_in_json() {
    let supplied = run(
        &["recurrence", "prove", "--recurrence", "-", "--json"],
        &input().to_string(),
    );
    let supplied: serde_json::Value = serde_json::from_slice(&supplied.stdout).unwrap();
    assert_eq!(supplied["trivially_real_rooted"], true);
    assert_eq!(supplied["trivially_real_rooted_if_rule_holds"], true);
    let mut nonreal = input();
    nonreal["recurrence"]["terms"][0]["coeff"]["coeffs"] = serde_json::json!([["1", "0", "1"]]);
    let result = run(
        &["recurrence", "prove", "--recurrence", "-", "--json"],
        &nonreal.to_string(),
    );
    let result: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(result["trivially_real_rooted"], false);
    assert_eq!(result["trivially_real_rooted_if_rule_holds"], false);
    let fit = run(
        &["recurrence", "--json"],
        "1\n1 1\n1 2 1\n1 3 3 1\n1 4 6 4 1\n1 5 10 10 5 1\n",
    );
    assert!(fit.status.success());
    let explanation = run(
        &["recurrence", "prove", "--explain"],
        std::str::from_utf8(&fit.stdout).unwrap(),
    );
    assert!(explanation.status.success());
    let text = String::from_utf8(explanation.stdout).unwrap();
    assert!(text.contains("3 fitted rows, 3 held-out rows"));
    assert!(text.contains("recurrence-defined sequence"));
    assert!(text.contains("all-index recurrence identity"));
    let result = run(
        &["recurrence", "prove", "--recurrence", "-", "--json"],
        std::str::from_utf8(&fit.stdout).unwrap(),
    );
    let result: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(result["trivially_real_rooted"], false);
    assert_eq!(result["trivially_real_rooted_if_rule_holds"], true);
    for command in ["prove", "theorems"] {
        let output = run(
            &["recurrence", command, "--recurrence", "-"],
            std::str::from_utf8(&fit.stdout).unwrap(),
        );
        assert!(String::from_utf8_lossy(&output.stdout)
            .contains("Trivially real-rooted if the rule holds: yes."));
        let plain = run(
            &["recurrence", command, "--recurrence", "-"],
            &input().to_string(),
        );
        assert!(!String::from_utf8_lossy(&plain.stdout)
            .contains("Trivially real-rooted if the rule holds:"));
    }
    let theorem = run(
        &["recurrence", "--json", "--theorem-matches"],
        "1\n1 1\n1 2 1\n1 3 3 1\n1 4 6 4 1\n1 5 10 10 5 1\n",
    );
    let theorem: serde_json::Value = serde_json::from_slice(&theorem.stdout).unwrap();
    assert!(theorem.get("trivially_real_rooted").is_none());
    assert_eq!(theorem["trivially_real_rooted_if_rule_holds"], true);
}

#[test]
fn structural_gamma_chain_text_json_and_replay() {
    let entry = polytool::oeis::by_id("A008303").unwrap();
    let (rule, seeds) = entry.recurrence_parts().unwrap();
    let record = polytool::recurrence::RecurrenceJson::from_recurrence_rational(
        &rule,
        entry.recurrence_first_index,
        &seeds,
        None,
    );
    let input = serde_json::to_string(&record).unwrap();
    let output = run(
        &["recurrence", "prove", "--recurrence", "-", "--json"],
        &input,
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let mut report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["closure_lifts"]["attempts"][0]["stage"], "gamma");
    assert!(run(
        &["recurrence", "prove", "--verify", "--json"],
        &report.to_string()
    )
    .status
    .success());
    let text = run(&["recurrence", "prove", "--recurrence", "-"], &input);
    let text = String::from_utf8(text.stdout).unwrap();
    let explanation = run(&["recurrence", "prove", "--explain"], &input);
    assert!(explanation.status.success());
    let explanation = String::from_utf8(explanation.stdout).unwrap();
    assert!(explanation.contains("Parent proof:"));
    assert!(!explanation.contains("NotApplicable"));
    for step in [
        "All-index identity",
        "Computed parent proof",
        "Closure theorem",
        "Nonzero rows",
    ] {
        assert!(text.contains(step), "{text}");
        assert!(explanation.contains(step), "{explanation}");
    }
    report["closure_lifts"]["attempts"][0]["steps"][0]["statement"] = "finite rows only".into();
    assert_eq!(
        run(&["recurrence", "prove", "--verify"], &report.to_string())
            .status
            .code(),
        Some(2)
    );
}

#[test]
fn parity_product_json_text_replay_and_negative_seeds() {
    let record = serde_json::json!({"schema":"polytool.recurrence.v1","first_index":0,
    "initial_polynomials":[["1"],["1","1"],["2","3","1"]],
    "recurrence":{"terms":[
        {"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["1","1"]]}},
        {"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["1","1"]]}},
        {"offset":3,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-1"]]}}
    ]}});
    let output = run(&["recurrence", "prove", "--json"], &record.to_string());
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    let attempt = report["attempts"]
        .as_array()
        .unwrap()
        .iter()
        .find(|a| a["theorem"] == "parity_product")
        .unwrap();
    assert_eq!(attempt["status"], "proved");
    assert_eq!(attempt["conclusion"]["interlacing"], "weak");
    assert_eq!(attempt["conclusion"]["interlacing_from"], 1);
    assert_eq!(attempt["conclusion"]["simple_roots"], false);
    assert_eq!(
        attempt["certificate"]["parity_product"]["factor_proofs"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    assert!(
        run(&["recurrence", "prove", "--verify"], &report.to_string())
            .status
            .success()
    );
    let mut altered = report;
    let a = altered["attempts"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|a| a["theorem"] == "parity_product")
        .unwrap();
    a["certificate"]["parity_product"]["proof_depth"] = serde_json::json!(2);
    assert_eq!(
        run(&["recurrence", "prove", "--verify"], &altered.to_string())
            .status
            .code(),
        Some(2)
    );
    let text = run(&["recurrence", "prove"], &record.to_string());
    assert!(String::from_utf8_lossy(&text.stdout).contains("Closure: parity product"));
    let mut bad = record;
    bad["initial_polynomials"][2] = serde_json::json!(["3", "3", "1"]);
    let output = run(
        &[
            "recurrence",
            "prove",
            "--json",
            "--max-lift-candidates",
            "0",
            "--max-representation-candidates",
            "0",
            "--max-affine-coordinates",
            "0",
        ],
        &bad.to_string(),
    );
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert!(!report["attempts"]
        .as_array()
        .unwrap()
        .iter()
        .any(|a| a["theorem"] == "parity_product" && a["status"] == "proved"));
}

#[test]
fn independent_parity_products_export_four_factors_and_reject_wrong_allocations() {
    let record = serde_json::json!({"schema":"polytool.recurrence.v1","first_index":0,
    "initial_polynomials":[["1"],["1","1"],["0","1","2"]],
    "recurrence":{"terms":[
        {"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["1","2"]]}},
        {"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-1","-2"]]}},
        {"offset":3,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["1"]]}}
    ]}});
    let output = run(&["recurrence", "prove", "--json"], &record.to_string());
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    let attempt = report["attempts"]
        .as_array()
        .unwrap()
        .iter()
        .find(|a| a["theorem"] == "parity_product")
        .unwrap();
    assert_eq!(attempt["status"], "proved");
    assert!(attempt["conclusion"]["interlacing"].is_null());
    assert_eq!(attempt["conclusion"]["simple_roots"], false);
    let certificate = &attempt["certificate"]["parity_product"];
    assert_eq!(
        certificate["independent_sections"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    assert_eq!(certificate["factor_proofs"].as_array().unwrap().len(), 4);
    assert!(
        run(&["recurrence", "prove", "--verify"], &report.to_string())
            .status
            .success()
    );
    for changed_field in ["initial_scalar_ratio", "seed_products"] {
        let mut changed = report.clone();
        let attempt = changed["attempts"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|a| a["theorem"] == "parity_product")
            .unwrap();
        let section = &mut attempt["certificate"]["parity_product"]["independent_sections"][0];
        section[changed_field] = if changed_field == "initial_scalar_ratio" {
            serde_json::json!("0")
        } else {
            serde_json::json!([["1"], ["2"], ["3"]])
        };
        assert_eq!(
            run(&["recurrence", "prove", "--verify"], &changed.to_string())
                .status
                .code(),
            Some(2)
        );
    }
    let text = run(&["recurrence", "prove"], &record.to_string());
    assert!(String::from_utf8_lossy(&text.stdout)
        .contains("Closure: independent parity-section products"));
    let mut bad = record;
    bad["initial_polynomials"][2] = serde_json::json!(["1", "0", "1"]);
    let output = run(
        &[
            "recurrence",
            "prove",
            "--json",
            "--max-representation-candidates",
            "0",
            "--max-lift-candidates",
            "0",
            "--max-affine-coordinates",
            "0",
        ],
        &bad.to_string(),
    );
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert!(!report["attempts"]
        .as_array()
        .unwrap()
        .iter()
        .any(|a| a["theorem"] == "parity_product" && a["status"] == "proved"));
}

#[test]
fn reverse_hermite_lift_exports_interlacing_metadata_and_rejects_forgery() {
    let entry = polytool::oeis::by_id("A143395").unwrap();
    let (rule, seeds) = entry.recurrence_parts().unwrap();
    let record = polytool::recurrence::RecurrenceJson::from_recurrence_rational(
        &rule,
        entry.recurrence_first_index,
        &seeds,
        None,
    );
    let output = run(
        &["recurrence", "prove", "--recurrence", "-", "--json"],
        &serde_json::to_string(&record).unwrap(),
    );
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let mut report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    let pair = &report["catalog_lifts"]["conclusion"]["interlacing"];
    assert_eq!(pair["kind"], "weak");
    assert!(pair["justification"]["transfer"]["lean_declarations"]
        .as_array()
        .unwrap()
        .iter()
        .any(|v| v == "RealRooted.Interl.reverseHermiteTransform"));
    let replay = run(
        &["recurrence", "prove", "--verify", "--json"],
        &report.to_string(),
    );
    assert!(
        replay.status.success(),
        "{}",
        String::from_utf8_lossy(&replay.stderr)
    );
    report["catalog_lifts"]["conclusion"]["interlacing"]["justification"]["transfer"]
        ["lean_declarations"][0] = serde_json::json!("forged");
    assert_eq!(
        run(
            &["recurrence", "prove", "--verify", "--json"],
            &report.to_string()
        )
        .status
        .code(),
        Some(2)
    );
}

#[test]
fn budget_stop_is_inconclusive_replayable_and_can_be_overridden() {
    let entry = run(&["oeis", "info", "A177970", "--json"], "");
    let entry: serde_json::Value = serde_json::from_slice(&entry.stdout).unwrap();
    // The original A177970 now has a direct proof. Its lag polynomial
    // contains 1-L, so adding 1/2 to every row keeps the same recurrence
    // and exercises the BKW budget path with a different set of seeds.
    let mut record = entry["recurrence_data"].clone();
    for row in record["initial_polynomials"].as_array_mut().unwrap() {
        assert_eq!(row[0], "1");
        row[0] = "3/2".into();
    }
    let input = record.to_string();
    let scan = |extra: &[&str]| {
        let mut args = vec![
            "recurrence",
            "prove",
            "--max-start-delay",
            "0",
            "--max-lift-candidates",
            "0",
            "--max-representation-candidates",
            "0",
            "--max-affine-coordinates",
            "0",
            "--json",
        ];
        args.extend_from_slice(extra);
        let output = run(&args, &input);
        assert_eq!(output.status.code(), Some(1), "{output:?}");
        serde_json::from_slice::<serde_json::Value>(&output.stdout).unwrap()
    };
    let mut limited = scan(&["--threads", "1"]);
    let stop = &limited["bkw_budget_stop"];
    assert_eq!(stop["result"], "inconclusive");
    assert!(stop["checked_through"].as_u64().unwrap() < 200);
    assert!(limited["bkw_refutation"].is_null());
    assert!(limited["statement"]
        .as_str()
        .unwrap()
        .contains("not refuted within budget"));
    assert_eq!(scan(&["--threads", "4"]), limited);
    let verify = |report: &serde_json::Value| {
        run(
            &["recurrence", "prove", "--verify", "--json"],
            &report.to_string(),
        )
        .status
        .code()
    };
    assert_eq!(verify(&limited), Some(0));
    limited["bkw_budget_stop"]["checked_through"] = 200.into();
    assert_eq!(verify(&limited), Some(2));
    let explicit = scan(&["--max-refutation-row-index", "0"]);
    assert_eq!(explicit["status"], limited["status"]);
    assert!(explicit["bkw_budget_stop"].is_null());
    assert!(explicit["bkw_refutation"].is_null());
}

#[test]
fn adaptive_search_recovers_hidden_polynomials_and_verifies_the_proof() {
    // Only the visible p_j are supplied. B and C update by (B+p)/2
    // and (3p-C)/2 respectively. See doc/auxiliary-systems.md.
    let rows = r"1
1 1
1 7 1
1 77/2 22 1
1 795/4 292 55 1
1 8075/8 12563/4 2963/2 124 1
1 81675/16 60583/2 115543/4 6181 265 1
1 825259/32 4386687/16 3758983/8 808551/4 46097/2 550 1
1 8336531/64 19080947/8 109219309/16 10364457/2 4802027/4 80146 1123 1
1 84208515/128 1294242235/64 2943459227/32 1817628763/16 370647603/8 25620883/4 532535/2 2272 1
1 850591611/256 5393723271/32 75291091223/64 4473292099/2 23516934689/16 719597105/2 126982383/4 857875 4573 1
1 8591815515/512 355535821423/256 1855379137939/128 2609585763107/64 1301277858995/32 256286784875/16 20234185559/8 597153071/4 5412485/2 9178 1
1 86785769411/1024 1453349904485/128 44495027889413/256 5618241095101/8 65163469847643/64 4841479322765/8 2468741886621/16 33056574067/2 2702545555/4 8412424 18391 1
";
    let fit = run(
        &["recurrence", "find", "--first-index", "0", "--json"],
        rows,
    );
    assert!(fit.status.success(), "{fit:?}");
    let rule = String::from_utf8(fit.stdout).unwrap();
    let result = run(&["recurrence", "prove", "--explain"], &rule);
    assert!(result.status.success(), "{result:?}");
    let text = String::from_utf8(result.stdout).unwrap();
    for phrase in [
        "2 auxiliary polynomials",
        "ResidueCone: Proved",
        "matrix_residue_bound",
        "RHS-LHS=",
    ] {
        assert!(text.contains(phrase), "{text}");
    }
    let json = run(&["recurrence", "prove", "--json"], &rule);
    assert!(json.status.success());
    let saved = String::from_utf8(json.stdout).unwrap();
    assert!(run(&["recurrence", "prove", "--verify"], &saved)
        .status
        .success());
}

fn residue_record(
    seeds: serde_json::Value,
    terms: &[(usize, usize, serde_json::Value)],
    denominator: Option<&str>,
) -> serde_json::Value {
    let terms: Vec<_> = terms
        .iter()
        .map(|(offset, order, coeffs)| {
            serde_json::json!({"offset": offset, "deriv_order": order, "sign": "none",
                "coeff": {"coeffs": coeffs}})
        })
        .collect();
    let mut recurrence = serde_json::json!({ "terms": terms });
    if let Some(value) = denominator {
        recurrence["denominator"] = serde_json::json!({"coeffs": [[value]]});
    }
    serde_json::json!({
        "schema": "polytool.recurrence.v1", "first_index": 0,
        "initial_polynomials": seeds, "recurrence": recurrence
    })
}

fn residue_cone_attempt(report: &serde_json::Value, method: &str) -> Option<usize> {
    report["attempts"].as_array()?.iter().position(|attempt| {
        attempt["status"] == "proved" && attempt["certificate"]["residue_cone"]["method"] == method
    })
}

#[test]
fn hankel_residue_certificate_explain_json_and_verify() {
    // The transfer (3+4z)/(1-2z^2) is beyond the matrix norm bound.
    // See doc/ellipsoidal-residues.md.
    use serde_json::json;
    let record = residue_record(
        json!([["1"], ["1", "1"], ["1", "7", "1"]]),
        &[
            (1, 0, json!([["4"], ["0", "1"]])),
            (1, 1, json!([["0", "1", "-1"]])),
            (2, 0, json!([["3"]])),
            (3, 0, json!([["-6", "4"], ["0", "-2"]])),
            (3, 1, json!([["0", "-2", "2"]])),
        ],
        None,
    )
    .to_string();
    let explained = run(&["recurrence", "prove", "--explain"], &record);
    assert!(explained.status.success(), "{explained:?}");
    let text = String::from_utf8(explained.stdout).unwrap();
    for phrase in [
        "ResidueCone: Proved",
        "two Hankel matrices",
        "reduced dimension 2",
        "N = [3, 4], D = [1, 0, -2]",
        "hankel_positive_definite",
        "hankel_norm_bound",
        "(2, 0, 0)",
        "(0, 0, 2)",
        "equality",
        "doc/ellipsoidal-residues.md",
    ] {
        assert!(text.contains(phrase), "{phrase}: {text}");
    }
    let output = run(&["recurrence", "prove", "--json"], &record);
    assert!(output.status.success(), "{output:?}");
    let report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["status"], "proved");
    let index = residue_cone_attempt(&report, "auxiliary_hankel").expect("Hankel attempt");
    assert_eq!(
        report["attempts"][index]["certificate"]["residue_cone"],
        json!({"method": "auxiliary_hankel", "prefix": 0, "d": "1", "c": "1", "s": "1",
            "numerator": ["3", "4"], "denominator": ["1", "0", "-2"]})
    );
    let verify = |value: &serde_json::Value| {
        run(&["recurrence", "prove", "--verify"], &value.to_string())
            .status
            .code()
    };
    assert_eq!(verify(&report), Some(0));
    for (field, value) in [
        ("s", json!("2")),
        ("numerator", json!(["3", "5"])),
        ("denominator", json!([])),
        ("method", json!("auxiliary_system")),
    ] {
        let mut corrupted = report.clone();
        corrupted["attempts"][index]["certificate"]["residue_cone"][field] = value;
        assert_ne!(verify(&corrupted), Some(0), "{field}");
    }

    // An old successful auxiliary-system report still replays.
    let old = residue_record(
        json!([["1"], ["1", "1"], ["1", "7", "1"]]),
        &[
            (1, 0, json!([["8"], ["0", "4"]])),
            (1, 1, json!([["0", "12", "-4"]])),
            (2, 0, json!([["3"]])),
            (3, 0, json!([["-7", "2"], ["0", "-1"]])),
            (3, 1, json!([["0", "-3", "1"]])),
        ],
        Some("4"),
    );
    let output = run(&["recurrence", "prove", "--json"], &old.to_string());
    assert!(output.status.success(), "{output:?}");
    let old_report: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    assert!(residue_cone_attempt(&old_report, "auxiliary_system").is_some());
    assert_eq!(verify(&old_report), Some(0));
}
