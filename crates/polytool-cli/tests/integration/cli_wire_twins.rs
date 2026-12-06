//! Outputs that the CLI shares with the MCP server.
//!
//! `tests/snapshots/cli/twins/<command>.json` records the input rows and the
//! JSON document of one command. The MCP parity test
//! (`mcp/src/tests_cli_parity.rs`) feeds the same rows to the twin tool and
//! requires the same document once its per-item `ok` envelopes are removed, so
//! the two front ends cannot drift apart. Re-bless with
//! `POLYTOOL_BLESS_CLI_TWINS=1` after a deliberate, documented output change.

use crate::common::{run_polytool_snapshot as run, snapshot_directory};
use serde_json::{json, Value};

/// The input rows: two palindromic rows, a row with a zero constant term, a
/// non-real-rooted row and the zero polynomial.
const ROWS: &[&[i64]] = &[&[1, 11, 11, 1], &[1, 4, 1], &[0, 1, 2, 1], &[1, 2, 3], &[0]];

/// Snapshot name and CLI arguments of every converted twin command.
const TWINS: &[(&str, &[&str])] = &[
    ("properties", &["properties", "--json"]),
    ("coefficient-tests", &["coefficient-tests", "--json"]),
    ("interlacing", &["interlacing", "--json"]),
    ("interlacing-profile", &["interlacing-profile", "--json"]),
    ("hstar-inequalities", &["hstar-inequalities", "--json"]),
    (
        "cyclic-sieving",
        &["cyclic-sieving", "--order", "4", "--json"],
    ),
];

#[test]
fn twin_outputs_match_their_snapshots() {
    let input: String = ROWS
        .iter()
        .map(|row| {
            let terms: Vec<String> = row.iter().map(ToString::to_string).collect();
            format!("{}\n", terms.join(","))
        })
        .collect();
    let bless = std::env::var("POLYTOOL_BLESS_CLI_TWINS").is_ok_and(|value| value == "1");
    let directory = snapshot_directory().join("twins");
    let mut failures = Vec::new();
    for &(name, args) in TWINS {
        let output = run(args, &input);
        assert!(output.status.success(), "{name}: {output:?}");
        let document: Value = serde_json::from_slice(&output.stdout).expect("JSON output");
        let snapshot = json!({"command": args, "input": ROWS, "output": document});
        let path = directory.join(format!("{name}.json"));
        let text = format!("{}\n", serde_json::to_string_pretty(&snapshot).unwrap());
        if bless {
            std::fs::create_dir_all(&directory).unwrap();
            std::fs::write(&path, text).unwrap();
        } else if std::fs::read_to_string(&path).ok().as_deref() != Some(text.as_str()) {
            failures.push(format!(
                "{name}: output differs from {} (re-bless with POLYTOOL_BLESS_CLI_TWINS=1)",
                path.display()
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn the_zero_polynomial_has_no_coefficients_and_no_degree() {
    for args in [
        &["properties", "--json"][..],
        &["coefficient-tests", "--json"],
    ] {
        let output = run(args, "0\n");
        let document: Value = serde_json::from_slice(&output.stdout).unwrap();
        let item = &document["items"][0];
        assert_eq!(item["coefficients"], json!([]), "{args:?}");
        assert_eq!(item["degree"], Value::Null, "{args:?}");
        assert_eq!(item["polynomial"], "0", "{args:?}");
    }
    for (args, key) in [
        (&["ehrhart-to-hstar", "--json"][..], "hstar"),
        (&["hstar-to-ehrhart", "--json"], "hstar"),
    ] {
        let output = run(args, "0\n");
        let document: Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(document["items"][0][key], json!([]), "{args:?}");
    }
}
