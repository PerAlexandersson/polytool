//! Thin CLI adapter for effective dominant-pair certificates and replay.

use crate::cli::arguments::Arguments;
use crate::input::{error_text, read_stdin_or_exit};
use crate::recurrence_input::read_recurrence_json;
use polytool::bkw::effective::{
    certify_effective_bkw, certify_effective_bkw_recurrence, EffectiveBkwReport,
    EffectiveBkwRequest,
};
use polytool_json::{FromJson, ToJson};

pub(crate) fn cmd_bkw_effective(args: &[String]) {
    match run(args) {
        Ok(0) => {}
        Ok(code) => std::process::exit(code),
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    }
}

/// Runs `bkw effective`; returns the exit status: 0 proved (or a verified
/// replay), 1 not proved.
fn run(args: &[String]) -> Result<i32, String> {
    let arguments = Arguments::parse("bkw effective", args);
    let request_path = arguments.text("request");
    let recurrence_path = arguments.text("recurrence");
    let candidate: Option<usize> = arguments.value("candidate");
    let verify = arguments.switch("verify");
    let json = arguments.switch("json");
    if verify {
        if request_path.is_some() || recurrence_path.is_some() || candidate.is_some() {
            return Err("--verify accepts only a report on stdin".into());
        }
        let report: EffectiveBkwReport =
            EffectiveBkwReport::from_json_str(&read_stdin_or_exit()).map_err(error_text)?;
        report.verify().map_err(error_text)?;
        if json {
            println!(
                "{}",
                serde_json::json!({"verified":true,"status":report.status})
            );
        } else {
            println!("Effective-BKW certificate verified: {}", report.status);
        }
        return Ok(0);
    }
    if request_path.is_some() && recurrence_path.is_some() {
        return Err("choose --request or --recurrence".into());
    }
    let report = if let Some(path) = recurrence_path {
        let record = read_recurrence_json(path, candidate)?;
        certify_effective_bkw_recurrence(&record).map_err(error_text)?
    } else {
        if candidate.is_some() {
            return Err("--candidate requires --recurrence".into());
        }
        let text = match request_path.unwrap_or("-") {
            "-" => read_stdin_or_exit(),
            path => std::fs::read_to_string(path).map_err(error_text)?,
        };
        let request: EffectiveBkwRequest =
            EffectiveBkwRequest::from_json_str(&text).map_err(error_text)?;
        certify_effective_bkw(&request).map_err(error_text)?
    };
    let code = if report.status == "proved" { 0 } else { 1 };
    if json {
        println!("{}", report.to_json_string_pretty().map_err(error_text)?);
    } else {
        println!("{}: {}", report.status, report.reason);
        if let Some(c) = report.certificate {
            let divisor = if c.zero_count.divisor == 1 {
                String::new()
            } else {
                format!(" (divide by {})", c.zero_count.divisor)
            };
            println!(
                "Local cutoff: {}; finite rows: {}; zero count: {}*n + {:?}{}",
                c.cutoff,
                c.finite_rows.len(),
                c.zero_count.slope,
                c.zero_count.offsets,
                divisor
            );
        }
    }
    Ok(code)
}
