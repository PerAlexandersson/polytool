//! Tests for `polytool bench kernels`: JSON schema, digest determinism and the
//! emit/check round trip of the neutral case format.

use crate::common::polytool_command;
use serde_json::Value;
use std::fs;
use std::path::PathBuf;

const SUBSET: &str = "poly_mul,poly_gcd_q,resultant,determinant,rational_kernel";

fn kernels(args: &[&str]) -> std::process::Output {
    polytool_command()
        .args(["bench", "kernels"])
        .args(args)
        .output()
        .expect("run polytool bench kernels")
}

fn digests(report: &Value) -> Vec<(String, String)> {
    report["cases"]
        .as_array()
        .expect("cases array")
        .iter()
        .map(|c| {
            (
                c["id"].as_str().expect("id").to_string(),
                c["digest"].as_str().expect("digest").to_string(),
            )
        })
        .collect()
}

struct TempDir(PathBuf);

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn json_schema_and_digests_are_deterministic() {
    let run = || {
        let output = kernels(&["--quick", "--only", SUBSET, "--json"]);
        assert!(output.status.success(), "{:?}", output);
        serde_json::from_slice::<Value>(&output.stdout).expect("JSON output")
    };
    let first = run();
    let second = run();
    assert_eq!(first["schema"], "polytool.bench.kernels.v1");
    let cases = first["cases"].as_array().expect("cases");
    assert!(cases.len() >= 8);
    for case in cases {
        for key in [
            "id",
            "kernel",
            "parameters",
            "repetitions",
            "median_seconds",
        ] {
            assert!(case.get(key).is_some(), "missing {key}: {case}");
        }
        assert_eq!(case["digest"].as_str().expect("digest").len(), 16);
    }
    assert_eq!(digests(&first), digests(&second));
    let kernels_seen: std::collections::BTreeSet<_> = cases
        .iter()
        .map(|c| c["kernel"].as_str().unwrap())
        .collect();
    assert_eq!(kernels_seen.len(), 5);
    assert!(cases.iter().any(|c| c["parameters"]["shape"] == "common"));
}

#[test]
fn emit_and_check_round_trip() {
    let dir = TempDir(
        std::env::temp_dir().join(format!("polytool-bench-kernels-{}", std::process::id())),
    );
    let path = dir.0.to_str().expect("utf-8 path").to_string();
    let only = "poly_mul,poly_divrem_q,discriminant,bareiss_determinant";
    let output = kernels(&["--quick", "--only", only, "--emit-cases", &path]);
    assert!(output.status.success(), "{:?}", output);

    let manifest: Value =
        serde_json::from_str(&fs::read_to_string(dir.0.join("manifest.json")).unwrap()).unwrap();
    assert_eq!(manifest["schema"], "polytool.bench.kernels.manifest.v1");
    let first = &manifest["cases"][0];
    let case: Value = serde_json::from_str(
        &fs::read_to_string(dir.0.join(first["case_file"].as_str().unwrap())).unwrap(),
    )
    .unwrap();
    assert_eq!(case["schema"], "polytool.bench.kernels.case.v1");
    assert!(case["inputs"]["a"][0].is_string());

    let ok = kernels(&["--quick", "--only", only, "--check-results", &path]);
    assert!(ok.status.success(), "{:?}", ok);

    // Corrupt one result: the check must fail with status 1.
    let result_path = dir.0.join(first["result_file"].as_str().unwrap());
    let mut result: Value =
        serde_json::from_str(&fs::read_to_string(&result_path).unwrap()).unwrap();
    result["result"][0] = Value::String("123456789123456789".into());
    fs::write(&result_path, result.to_string()).unwrap();
    let bad = kernels(&["--quick", "--only", only, "--check-results", &path]);
    assert_eq!(bad.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&bad.stdout).contains("MISMATCH"));
}

#[test]
fn unknown_kernel_is_a_usage_error() {
    let output = kernels(&["--only", "nonsense"]);
    assert_eq!(output.status.code(), Some(2));
}
