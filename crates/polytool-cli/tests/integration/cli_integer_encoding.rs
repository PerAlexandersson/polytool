//! The global `--integer-encoding hex` option: hexadecimal integers in JSON
//! output and in coefficient-list and JSON input, decimal by default.

use crate::common::{run_polytool, snapshot_inputs, stderr, stdout};
use polytool::exact_encoding::{format_integer, parse_integer, IntegerEncoding};
use serde_json::{json, Value};

fn success(args: &[&str], input: &str) -> String {
    let output = run_polytool(args, input);
    assert!(output.status.success(), "{args:?}: {}", stderr(&output));
    stdout(&output)
}

fn with_hex<'a>(args: &[&'a str]) -> Vec<&'a str> {
    let mut full = vec!["--integer-encoding", "hex"];
    full.extend_from_slice(args);
    full
}

/// Decode every hexadecimal integer or rational string of `value` into
/// decimal, strip the `+hex` schema suffix and count the strings decoded.
fn decode_to_decimal(value: &mut Value, decoded: &mut usize) {
    match value {
        Value::String(text) if text.contains("0x") => {
            let parts: Vec<String> = text
                .split('/')
                .map(|part| {
                    parse_integer(part, IntegerEncoding::Hex, 1 << 20)
                        .unwrap_or_else(|error| panic!("{part}: {error}"))
                        .to_string()
                })
                .collect();
            *text = parts.join("/");
            *decoded += 1;
        }
        Value::Array(items) => items
            .iter_mut()
            .for_each(|item| decode_to_decimal(item, decoded)),
        Value::Object(map) => {
            for (key, item) in map.iter_mut() {
                match item {
                    Value::String(schema) if key == "schema" => {
                        *schema = schema.strip_suffix("+hex").expect("+hex schema").into();
                        *decoded += 1;
                    }
                    _ => decode_to_decimal(item, decoded),
                }
            }
        }
        _ => {}
    }
}

/// Run `args` with decimal and hex encoding; the hex output, decoded, must
/// equal the decimal output.  Returns the number of decoded strings.
fn assert_hex_equals_decimal(args: &[&str], input: &str, lines: bool) -> usize {
    let decimal = success(args, input);
    let hex = success(&with_hex(args), input);
    assert_ne!(decimal, hex, "{args:?}");
    let parse = |text: &str| -> Vec<Value> {
        if lines {
            text.lines()
                .map(|line| serde_json::from_str(line).unwrap())
                .collect()
        } else {
            vec![serde_json::from_str(text).unwrap()]
        }
    };
    let mut decoded = 0;
    let mut hex_values = parse(&hex);
    hex_values
        .iter_mut()
        .for_each(|value| decode_to_decimal(value, &mut decoded));
    assert_eq!(hex_values, parse(&decimal), "{args:?}");
    assert!(decoded > 0, "{args:?}");
    decoded
}

const BIG: &str = "[123456789012345678901234567890, -255, 0, 3]\n[1 -16 100000000000000000000]\n";

#[test]
fn oeis_generate_rows_use_hex_and_a_hex_schema() {
    let args = [
        "oeis", "generate", "A008292", "--rows", "40", "--format", "json",
    ];
    assert_hex_equals_decimal(&args, "", false);
    let document: Value = serde_json::from_str(&success(&with_hex(&args), "")).unwrap();
    assert_eq!(document["schema"], "polytool.family-rows.v2+hex");
    assert_eq!(document["rows"][3]["coefficients"][1], "0xb");
    let jsonl = [
        "oeis", "generate", "A008292", "--rows", "40", "--format", "jsonl",
    ];
    assert_hex_equals_decimal(&jsonl, "", true);
}

#[test]
fn recurrence_generate_json_rationals_use_hex_parts() {
    let path = snapshot_inputs().join("eulerian-recurrence.json");
    let mut record: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    record["initial_polynomials"] = json!([["1/3"]]);
    let args = [
        "recurrence",
        "generate",
        "--count",
        "30",
        "--format",
        "json",
    ];
    assert_hex_equals_decimal(&args, &record.to_string(), false);
    let hex = success(&with_hex(&args), &record.to_string());
    assert!(hex.contains("0x1/0x3"), "{hex}");
}

#[test]
fn sequence_properties_and_coefficient_tests_honour_the_encoding() {
    assert_hex_equals_decimal(&["sequence", "hermite", "40", "--json"], "", false);
    assert_hex_equals_decimal(&["properties", "--json"], BIG, false);
    assert_hex_equals_decimal(&["coefficient-tests", "--json"], BIG, false);
}

#[test]
fn root_enclosures_report_and_request_use_hex() {
    let request = r#"{"polynomials":[["-6","11","-6","1"],["-1000000000000000000000","1"]],"max_width":"1/100"}"#;
    let args = ["root-enclosures", "--compact"];
    assert_hex_equals_decimal(&args, request, false);
    let report: Value = serde_json::from_str(&success(&with_hex(&args), request)).unwrap();
    assert_eq!(report["schema"], "polytool.root-enclosures.v1+hex");
    // The hex report is a valid hex request and verifies.
    let verified = success(
        &with_hex(&["root-enclosures", "--verify"]),
        &report.to_string(),
    );
    assert!(
        verified.contains("polytool.root-enclosures.v1+hex"),
        "{verified}"
    );
    // A hex request gives the same report as the decimal one.
    let hex_request = request
        .replace("\"-6\"", "\"-0x6\"")
        .replace("\"11\"", "\"0xb\"");
    assert_eq!(
        success(&with_hex(&args), &hex_request),
        success(&with_hex(&args), request)
    );
}

#[test]
fn hex_coefficient_lists_are_read_and_expressions_are_not() {
    let hex = "[0x1f, -0xff, 0x0, 7]\n";
    let decimal = "[31, -255, 0, 7]\n";
    for command in [["properties", "--json"], ["real-rooted", "--json"]] {
        assert_eq!(
            success(&with_hex(&command), hex),
            success(&with_hex(&command), decimal)
        );
    }
    // Without the flag the text keeps its meaning as a (rejected) expression.
    assert!(!run_polytool(&["properties", "--json"], hex)
        .status
        .success());
    // Non-canonical hex is refused.
    let output = run_polytool(&with_hex(&["properties", "--json"]), "[0x01, 2]\n");
    assert!(!output.status.success());
    let output = run_polytool(&with_hex(&["properties", "--json"]), "[0xFF, 2]\n");
    assert!(!output.status.success());
    // The expression syntax is not given a hex reading.
    let output = run_polytool(&with_hex(&["properties", "--json"]), "0x1f + t\n");
    assert!(!output.status.success() || !stdout(&output).contains("\"31\""));
}

#[test]
fn default_output_is_decimal_and_the_flag_is_listed() {
    let decimal = success(&["sequence", "hermite", "6", "--json"], "");
    assert!(!decimal.contains("0x"));
    assert_eq!(
        decimal,
        success(
            &[
                "--integer-encoding",
                "decimal",
                "sequence",
                "hermite",
                "6",
                "--json"
            ],
            ""
        )
    );
    assert_eq!(
        success(
            &[
                "sequence",
                "hermite",
                "6",
                "--json",
                "--integer-encoding",
                "hex"
            ],
            ""
        ),
        success(&with_hex(&["sequence", "hermite", "6", "--json"]), "")
    );
    let help: Value = serde_json::from_str(&success(&["help", "--json"], "")).unwrap();
    let flags = help["global_flags"].as_array().unwrap();
    let flag = flags
        .iter()
        .find(|flag| flag["name"] == "integer-encoding")
        .expect("integer-encoding is a global flag");
    assert_eq!(flag["choices"], json!(["decimal", "hex"]));
    assert_eq!(format_integer(&255.into(), IntegerEncoding::Hex), "0xff");
    assert!(!run_polytool(
        &["--integer-encoding", "octal", "sequence", "hermite", "2"],
        ""
    )
    .status
    .success());
}
