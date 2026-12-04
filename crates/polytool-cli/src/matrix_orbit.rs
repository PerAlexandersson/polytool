//! JSON adapter for stationary interlacing-matrix orbit certificates.

use crate::input::{error_text, read_stdin_or_exit};
use polytool::recurrence::{
    check_matrix_orbit, verify_matrix_orbit, MatrixOrbitReport, MatrixOrbitRequest,
};
use polytool_json::{FromJson, ToJson};

pub(crate) fn cmd_matrix_orbit(args: &[String]) {
    let arguments = crate::cli::arguments::Arguments::parse("matrix-orbit", args);
    let verify = arguments.switch("verify");
    let compact = arguments.switch("compact");
    let input = read_stdin_or_exit();
    let outcome: Result<(serde_json::Value, bool), String> = if verify {
        MatrixOrbitReport::from_json_str(&input).map_err(error_text).and_then(|report| {
            verify_matrix_orbit(&report).map_err(error_text)?;
            Ok((serde_json::json!({"verified":true,"status":report.status,"lean_replay":report.lean_replay}),true))
        })
    } else {
        MatrixOrbitRequest::from_json_str(&input)
            .map_err(error_text)
            .and_then(|request| {
                let report = check_matrix_orbit(&request).map_err(error_text)?;
                let proved = report.status == "proved";
                Ok((report.to_json_value().map_err(error_text)?, proved))
            })
    };
    match outcome {
        Ok((value, proved)) => {
            let text = if compact {
                serde_json::to_string(&value)
            } else {
                serde_json::to_string_pretty(&value)
            };
            println!("{}", text.expect("serialize matrix-orbit output"));
            if !proved {
                std::process::exit(1);
            }
        }
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    }
}
