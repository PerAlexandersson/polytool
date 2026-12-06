//! `polytool verify`: replay any replayable report through the schema registry
//! (`polytool_json::replay`), the one replay entry point that the MCP server and
//! the web page use too. The `--verify` switches of the producing commands (and
//! `recurrence verify-spaces`, `stability verify`) are aliases of it that also
//! require the report to have that command's schema.

use crate::cli::arguments::Arguments;
use crate::input::{error_text, read_command_input};
use crate::json_out::{decode_integer_strings, print_json_result};
use polytool_json::replay::{
    report_schema_key, verify_report, ReplayOptions, ReplayOutcome, ReplaySummary,
};
use serde_json::Value;

/// How a replay summary is printed.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum SummaryFormat {
    /// Pretty JSON.
    Json,
    /// One-line JSON.
    CompactJson,
    /// One line of text (commands whose output is text by default).
    Text,
}

impl SummaryFormat {
    /// JSON, compact when `compact` is set.
    pub(crate) fn json(compact: bool) -> Self {
        if compact {
            Self::CompactJson
        } else {
            Self::Json
        }
    }
}

pub(crate) fn cmd_verify(args: &[String]) {
    let arguments = Arguments::parse("verify", args);
    let format = SummaryFormat::json(arguments.switch("compact"));
    let expected_request = arguments.text("expected-request").map(|path| {
        let text = std::fs::read_to_string(path).unwrap_or_else(|error| {
            fail(&format!(
                "failed to read expected request `{path}`: {error}"
            ))
        });
        serde_json::from_str::<Value>(&text).unwrap_or_else(|error| {
            fail(&format!("expected request `{path}` is not JSON: {error}"))
        })
    });
    let text = read_command_input("report").unwrap_or_else(|error| fail(&error));
    let options = ReplayOptions {
        expected_request,
        ..ReplayOptions::command_line()
    };
    finish(replay_text(&text, &[], &options), format);
}

/// Replay `text` for the `--verify` switch of a command whose reports have one of
/// `schemas`, print the summary in `format` and exit with the replay's status.
pub(crate) fn replay_command_report(text: &str, schemas: &[&str], format: SummaryFormat) -> ! {
    finish(
        replay_text(text, schemas, &ReplayOptions::command_line()),
        format,
    )
}

/// Parse `text` (decoding hexadecimal integers under `--integer-encoding hex`),
/// require one of `schemas` (any registered schema when empty) and replay it.
fn replay_text(
    text: &str,
    schemas: &[&str],
    options: &ReplayOptions,
) -> Result<ReplaySummary, String> {
    let mut report: Value = serde_json::from_str(text).map_err(error_text)?;
    decode_integer_strings(&mut report)?;
    let schema = report_schema_key(&report).map_err(error_text)?;
    if !schemas.is_empty() && !schemas.contains(&schema) {
        return Err(format!(
            "expected a report with schema {}, found {schema}; `polytool verify` replays every \
             replayable schema",
            schemas.join(" or ")
        ));
    }
    verify_report(report, options).map_err(error_text)
}

/// Print `summary` and exit: 0 verified, 1 not verified, 3 incomplete claims, 2 for an
/// error (nothing on stdout).
fn finish(summary: Result<ReplaySummary, String>, format: SummaryFormat) -> ! {
    let summary = summary.unwrap_or_else(|error| fail(&error));
    let value = Value::Object(summary.fields);
    match format {
        SummaryFormat::Text => println!("{}", summary_text(&value)),
        SummaryFormat::Json => print_json_result(Ok(value), false),
        SummaryFormat::CompactJson => print_json_result(Ok(value), true),
    }
    std::process::exit(match summary.outcome {
        ReplayOutcome::Verified => 0,
        ReplayOutcome::NotVerified => 1,
        ReplayOutcome::Incomplete => 3,
    })
}

/// `Verified polytool.<name>.v1: key value, ...` (or `Not verified ...`).
fn summary_text(summary: &Value) -> String {
    let verified = summary["verified"] == Value::Bool(true);
    let details: Vec<String> = summary
        .as_object()
        .into_iter()
        .flatten()
        .filter(|(key, _)| *key != "schema" && *key != "verified")
        .map(|(key, value)| match value {
            Value::String(text) => format!("{key} {text}"),
            other => format!("{key} {other}"),
        })
        .collect();
    let mut line = format!(
        "{} {}",
        if verified { "Verified" } else { "Not verified" },
        summary["schema"].as_str().unwrap_or("report")
    );
    if !details.is_empty() {
        line.push_str(": ");
        line.push_str(&details.join(", "));
    }
    line
}

fn fail(message: &str) -> ! {
    eprintln!("{message}");
    std::process::exit(2);
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    #[test]
    fn text_summary_names_the_schema_and_the_fields() {
        let summary = json!({
            "schema": "polytool.matrix-orbit.v1", "verified": true,
            "status": "proved", "lean_replay": "not_attempted"
        });
        assert_eq!(
            summary_text(&summary),
            "Verified polytool.matrix-orbit.v1: lean_replay not_attempted, status proved"
        );
        assert_eq!(
            summary_text(&json!({"schema": "polytool.stability.v1", "verified": false})),
            "Not verified polytool.stability.v1"
        );
    }

    #[test]
    fn a_command_alias_requires_its_schema() {
        let error = replay_text(
            r#"{"schema":"polytool.matrix-orbit.v1"}"#,
            &["polytool.recurrence-transform.v1"],
            &ReplayOptions::command_line(),
        )
        .unwrap_err();
        assert!(error.contains("expected a report with schema"), "{error}");
        assert!(replay_text("[]", &[], &ReplayOptions::command_line()).is_err());
    }
}
