//! Exact binary output of the rows commands, `polytool convert`, streaming
//! output bytes against the earlier collected formatting, and early pipe close.

use crate::common::{polytool_command, run_polytool, run_polytool_bytes, snapshot_inputs, stderr};
use num_bigint::BigInt;
use polytool::exact_binary::{ExactBinaryLimits, ExactBinaryReader, ExactValue};
use serde_json::json;
use std::io::Read;
use std::process::Stdio;

fn success(output: std::process::Output) -> Vec<u8> {
    assert!(output.status.success(), "{}", stderr(&output));
    output.stdout
}

fn convert(input: &[u8], args: &[&str]) -> Vec<u8> {
    let mut full = vec!["convert"];
    full.extend_from_slice(args);
    success(run_polytool_bytes(&full, input))
}

#[test]
fn oeis_generate_cbor_mirrors_the_json_document() {
    for (id, count, from) in [
        ("A008292", "60", None),
        ("A008292", "0", None),
        ("A001263", "12", Some("3")),
    ] {
        let mut args = vec!["oeis", "generate", id, "--count", count];
        if let Some(from) = from {
            args.extend(["--from-index", from]);
        }
        let json = success(run_polytool(
            &[args.as_slice(), &["--format", "rows-json"]].concat(),
            "",
        ));
        let cbor = success(run_polytool(
            &[args.as_slice(), &["--format", "cbor"]].concat(),
            "",
        ));
        assert_eq!(convert(&json, &["--format", "cbor"]), cbor, "{id}");
        assert_eq!(convert(&cbor, &[]), json, "{id}");
        assert_eq!(convert(&json, &[]), json, "{id}");
        assert_eq!(convert(&cbor, &["--format", "cbor"]), cbor, "{id}");
        let document: serde_json::Value = serde_json::from_slice(&json).unwrap();
        assert_eq!(
            convert(&cbor, &["--compact"]),
            (serde_json::to_string(&document).unwrap() + "\n").into_bytes()
        );
        // The container rows are native integers equal to the decimal strings.
        let mut reader =
            ExactBinaryReader::new(cbor.as_slice(), ExactBinaryLimits::default()).unwrap();
        assert_eq!(reader.header().schema, "polytool.oeis-rows.v1");
        assert_eq!(reader.header().metadata["id"], ExactValue::from(id));
        let mut rows = Vec::new();
        while let Some(row) = reader.read_integer_row().unwrap() {
            rows.push(row);
        }
        let expected: Vec<Vec<BigInt>> = document["rows"]
            .as_array()
            .unwrap()
            .iter()
            .map(|row| {
                row.as_array()
                    .unwrap()
                    .iter()
                    .map(|value| value.as_str().unwrap().parse().unwrap())
                    .collect()
            })
            .collect();
        assert_eq!(rows, expected);
        if count == "60" {
            assert!(rows.iter().flatten().any(|value| value.bits() > 64));
        }
    }
}

fn rational_recurrence() -> String {
    let path = snapshot_inputs().join("eulerian-recurrence.json");
    let mut record: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    record["initial_polynomials"] = json!([["1/3"]]);
    record.to_string()
}

#[test]
fn recurrence_generate_cbor_mirrors_the_json_document() {
    let input = rational_recurrence();
    let args = ["recurrence", "generate", "--count", "30"];
    let json = success(run_polytool(
        &[&args[..], &["--format", "json"]].concat(),
        &input,
    ));
    let cbor = success(run_polytool(
        &[&args[..], &["--format", "cbor"]].concat(),
        &input,
    ));
    assert_eq!(convert(&json, &["--format", "cbor"]), cbor);
    assert_eq!(convert(&cbor, &[]), json);
    let mut reader = ExactBinaryReader::new(cbor.as_slice(), ExactBinaryLimits::default()).unwrap();
    assert_eq!(reader.header().schema, "polytool.recurrence-rows.v1");
    let first = reader.read_rational_row().unwrap().unwrap();
    assert_eq!(first, vec![polytool::BigRational::new(1.into(), 3.into())]);
    // The streamed text and JSON equal the collected formatting of the rows.
    let text = String::from_utf8(success(run_polytool(&args, &input))).unwrap();
    let record: polytool::recurrence::RecurrenceJson = serde_json::from_str(&input).unwrap();
    let (recurrence, first_index, seeds) = record.to_recurrence_parts().unwrap();
    let rows = recurrence
        .generate_rows_rational(&seeds, first_index, 30)
        .unwrap();
    let expected_text: String = rows
        .iter()
        .map(|row| {
            row.iter()
                .map(polytool::recurrence::format_rational_coeff)
                .collect::<Vec<_>>()
                .join(", ")
                + "\n"
        })
        .collect();
    assert_eq!(text, expected_text);
    let expected_json = serde_json::to_string_pretty(&json!({
        "first_index": first_index,
        "polynomials": rows
            .iter()
            .map(|row| row.iter().map(polytool::recurrence::format_rational_coeff).collect::<Vec<_>>())
            .collect::<Vec<_>>(),
    }))
    .unwrap()
        + "\n";
    assert_eq!(String::from_utf8(json).unwrap(), expected_json);
}

/// The collected formatting of `oeis generate` before streaming (the oracle).
fn oeis_generate_oracle(id: &str, first_row: i64, count: usize, format: &str) -> String {
    let entry = polytool::oeis::by_id(id).unwrap();
    let rows = entry.generate_rows_from(first_row, count).unwrap();
    let mut out = String::new();
    let index = |offset: usize| first_row + offset as i64;
    match format {
        "rows" => {
            for row in &rows {
                out += &row
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
                    .join(", ");
                out += "\n";
            }
        }
        "triangle" => {
            for (offset, row) in rows.iter().enumerate() {
                out += &format!(
                    "{}: {}\n",
                    index(offset),
                    row.iter()
                        .map(ToString::to_string)
                        .collect::<Vec<_>>()
                        .join(" ")
                );
            }
        }
        "polynomial" => {
            for (offset, row) in rows.iter().enumerate() {
                out += &format!(
                    "P_{}(t) = {}\n",
                    index(offset),
                    polytool::format_poly_bigint_coeffs(row)
                );
            }
        }
        "rows-json" => {
            let rows_json: Vec<Vec<String>> = rows
                .iter()
                .map(|row| row.iter().map(ToString::to_string).collect())
                .collect();
            out = serde_json::to_string_pretty(&json!({
                "schema": "polytool.oeis-rows.v1",
                "id": entry.id,
                "first_row": first_row,
                "first_index": first_row,
                "row_count": rows.len(),
                "rows": rows_json,
            }))
            .unwrap()
                + "\n";
        }
        "jsonl" => {
            for (offset, row) in rows.iter().enumerate() {
                out += &json!({
                    "polynomial":polytool::format_poly_bigint_coeffs(row),
                    "n": index(offset),
                    "coefficients": row.iter().map(ToString::to_string).collect::<Vec<_>>(),
                })
                .to_string();
                out += "\n";
            }
        }
        "csv" => {
            out += "n,k,value\n";
            for (offset, row) in rows.iter().enumerate() {
                for (column, value) in row.iter().enumerate() {
                    out += &format!("{},{},{}\n", index(offset), column, value);
                }
            }
        }
        _ => unreachable!(),
    }
    out
}

#[test]
fn streamed_oeis_formats_match_the_collected_output() {
    for (id, from, count) in [
        ("A008292", None, 25usize),
        ("A001263", Some(4i64), 9),
        ("A008292", None, 0),
    ] {
        let entry = polytool::oeis::by_id(id).unwrap();
        let first_row = from.unwrap_or(entry.first_row);
        for format in [
            "rows",
            "triangle",
            "polynomial",
            "rows-json",
            "jsonl",
            "csv",
        ] {
            let count_text = count.to_string();
            let from_text = first_row.to_string();
            let args = [
                "oeis",
                "generate",
                id,
                "--count",
                &count_text,
                "--from-index",
                &from_text,
                "--format",
                format,
            ];
            let output = String::from_utf8(success(run_polytool(&args, ""))).unwrap();
            assert_eq!(
                output,
                oeis_generate_oracle(id, first_row, count, format),
                "{id} {format}"
            );
        }
    }
}

#[test]
fn early_pipe_close_exits_quietly() {
    for format in ["rows", "json", "jsonl", "cbor"] {
        let mut child = polytool_command()
            .args([
                "oeis", "generate", "A008292", "--count", "100000", "--format", format,
            ])
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let mut stdout = child.stdout.take().unwrap();
        let mut first = [0u8; 4096];
        stdout.read_exact(&mut first).unwrap();
        drop(stdout);
        let status = child.wait().unwrap();
        let mut errors = String::new();
        child
            .stderr
            .take()
            .unwrap()
            .read_to_string(&mut errors)
            .unwrap();
        assert_eq!(status.code(), Some(141), "{format}: {errors}");
        assert!(errors.is_empty(), "{format}: {errors}");
    }
}

#[test]
fn convert_rejects_invalid_input() {
    let float = run_polytool(&["convert", "--format", "cbor"], "{\"value\": 1.5}");
    assert_eq!(float.status.code(), Some(2));
    assert!(
        stderr(&float).contains("floating-point"),
        "{}",
        stderr(&float)
    );

    let cbor = success(run_polytool(
        &[
            "oeis", "generate", "A008292", "--count", "5", "--format", "cbor",
        ],
        "",
    ));
    let truncated = run_polytool_bytes(&["convert"], &cbor[..cbor.len() - 5]);
    assert_eq!(truncated.status.code(), Some(2));
    assert!(
        stderr(&truncated).contains("truncated"),
        "{}",
        stderr(&truncated)
    );
    let missing_trailer =
        run_polytool_bytes(&["convert", "--format", "cbor"], &cbor[..cbor.len() - 99]);
    assert_eq!(missing_trailer.status.code(), Some(2));

    let garbage = run_polytool(&["convert"], "not json");
    assert_eq!(garbage.status.code(), Some(2));
    assert!(garbage.stdout.is_empty());
}

#[test]
fn convert_handles_generic_reports() {
    let report = success(run_polytool(&["oeis", "info", "A008292", "--json"], ""));
    let document: serde_json::Value = serde_json::from_slice(&report).unwrap();
    let pretty = serde_json::to_string_pretty(&document).unwrap() + "\n";
    let cbor = convert(pretty.as_bytes(), &["--format", "cbor"]);
    assert_eq!(String::from_utf8(convert(&cbor, &[])).unwrap(), pretty);
    let reader = ExactBinaryReader::new(cbor.as_slice(), ExactBinaryLimits::default()).unwrap();
    assert_eq!(reader.header().value_kind.as_str(), "report");
}

/// The example of `doc/library.md`.
#[test]
fn library_documentation_example() {
    use polytool::exact_binary::{
        write_rows, ExactBinaryHeader, ExactRowReader, ExactValueKind, RowStreamFormat,
    };
    use polytool::exact_encoding::{format_integer, parse_integer, IntegerEncoding};

    let big = BigInt::from(1) << 200u32;
    let hex = format_integer(&big, IntegerEncoding::Hex);
    assert_eq!(parse_integer(&hex, IntegerEncoding::Hex, 256).unwrap(), big);

    let rows =
        (0..3u32).map(|n| Ok::<_, std::convert::Infallible>(vec![BigInt::from(1) << (100 * n)]));
    let header = ExactBinaryHeader::new("example.rows.v1", ExactValueKind::Rows);
    let (bytes, count) = write_rows(Vec::new(), RowStreamFormat::Cbor, &header, rows).unwrap();
    let read: Vec<Vec<BigInt>> = ExactRowReader::new(
        bytes.as_slice(),
        RowStreamFormat::Cbor,
        ExactBinaryLimits::default(),
    )
    .unwrap()
    .collect::<Result<_, _>>()
    .unwrap();
    assert_eq!((count, read[2][0].bits()), (3, 201));
}
