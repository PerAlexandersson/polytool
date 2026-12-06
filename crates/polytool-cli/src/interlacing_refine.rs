//! JSON adapter for interlacing refinement discovery and replay.

use crate::input::{error_text, read_stdin_or_exit};
use polytool::recurrence::{
    discover_interlacing_refinements, verify_interlacing_refinements, InterlacingRefinementReport,
    InterlacingRefinementRequest,
};
use polytool_json::{FromJson, ToJson};

pub(crate) fn cmd_interlacing_refine(args: &[String]) {
    let arguments = crate::cli::arguments::Arguments::parse("interlacing-refine", args);
    let verify = arguments.switch("verify");
    let compact = arguments.switch("compact");
    let input = read_stdin_or_exit();
    let outcome: Result<(serde_json::Value, i32), String> = if verify {
        InterlacingRefinementReport::from_json_str(&input).map_err(error_text).and_then(|report| {
            verify_interlacing_refinements(&report).map_err(error_text)?;
            Ok((serde_json::json!({"verified":true,"status":report.status,"lean_replay":report.lean_replay}),0))
        })
    } else {
        InterlacingRefinementRequest::from_json_str(&input)
            .map_err(error_text)
            .and_then(|request| {
                let report = discover_interlacing_refinements(&request).map_err(error_text)?;
                Ok((
                    report.to_json_value().map_err(error_text)?,
                    exit_code(&report),
                ))
            })
    };
    match outcome {
        Ok((value, code)) => {
            let text = if compact {
                serde_json::to_string(&value)
            } else {
                serde_json::to_string_pretty(&value)
            };
            println!("{}", text.expect("serialize interlacing-refine output"));
            if code != 0 {
                std::process::exit(code);
            }
        }
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    }
}

/// Exit status of a discovery report: 0 proved, 3 not proved after the
/// candidate cap was reached (inconclusive within the budget), 1 otherwise.
fn exit_code(report: &InterlacingRefinementReport) -> i32 {
    if report.status == "proved" {
        0
    } else if report.candidate_limit_reached {
        3
    } else {
        1
    }
}
