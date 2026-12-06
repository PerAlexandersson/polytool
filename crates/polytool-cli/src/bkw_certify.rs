//! Exact BKW and all-row theorem certificates, with deterministic replay.

use crate::cli::arguments::Arguments;
use crate::input::{error_text, read_stdin_or_exit};
use crate::recurrence_input::read_recurrence_json;
use crate::verify::{replay_command_report, SummaryFormat};
use polytool::bkw::certified::{certify_recurrence, CertificationOptions};
use polytool_json::ToJson;

/// The schema of `bkw certify` reports.
const BKW_CERTIFICATION_SCHEMA: &str = "polytool.bkw-certification.v1";

pub(crate) fn cmd_bkw(args: &[String]) {
    if args.first().map(String::as_str) == Some("effective") {
        return crate::bkw_effective::cmd_bkw_effective(&args[1..]);
    }
    if args.first().map(String::as_str) == Some("dominance") {
        return crate::bkw_dominance::cmd_bkw_dominance(&args[1..]);
    }
    if args.first().map(String::as_str) != Some("certify") {
        crate::input::usage_error("bkw", "expected certify, effective or dominance");
    }
    match run(&args[1..]) {
        Ok(0) => {}
        Ok(code) => std::process::exit(code),
        Err(e) => {
            eprintln!("{e}");
            std::process::exit(2);
        }
    }
}

/// Runs `bkw certify`; returns the exit status: 0 proved (or a verified
/// replay), 1 refuted, 3 inconclusive within the row and pencil bounds.
fn run(args: &[String]) -> Result<i32, String> {
    let arguments = Arguments::parse("bkw certify", args);
    let mut options = CertificationOptions::default();
    arguments.set("max-index", &mut options.maximum_row_index);
    arguments.set("max-pencil-degree", &mut options.maximum_pencil_degree);
    if let Some(radius) = arguments.text("radius") {
        options.circle_radius = Some(radius.to_string());
    }
    let supplied_options = ["max-index", "max-pencil-degree", "radius"]
        .iter()
        .any(|name| arguments.switch(name));
    let path = arguments.text("recurrence");
    let candidate: Option<usize> = arguments.value("candidate");
    let json = arguments.switch("json");
    let verify = arguments.switch("verify");
    if verify {
        if path.is_some() || candidate.is_some() || supplied_options {
            return Err("--verify takes only a certificate on stdin".into());
        }
        replay_command_report(
            &read_stdin_or_exit(),
            &[BKW_CERTIFICATION_SCHEMA],
            if json {
                SummaryFormat::Json
            } else {
                SummaryFormat::Text
            },
        );
    }
    let record = read_recurrence_json(path.unwrap_or("-"), candidate)?;
    let report = certify_recurrence(&record, &options).map_err(error_text)?;
    if json {
        println!("{}", report.to_json_string_pretty().map_err(error_text)?);
    } else {
        println!(
            "{}; limit set: {:?}\n{}",
            report.result, report.limit_set_status, report.reason
        );
        if let Some(row) = &report.first_failing_row {
            println!("First failing row {}: {:?}", row.index, row.coefficients);
        }
        if let Some(circle) = &report.circle {
            println!("Circle radius: {}; {}", circle.radius, circle.conclusion);
        }
    }
    Ok(match report.result.as_str() {
        "proved" => 0,
        "refuted" => 1,
        _ => 3,
    })
}
