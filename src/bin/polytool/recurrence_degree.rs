//! `polytool recurrence degree`: the degree law and the signs of the leading
//! coefficients of a recurrence family for every index.

use crate::cli::arguments::Arguments;
use crate::input::{error_text, read_stdin_or_exit};
use crate::recurrence_input::read_recurrence_json;
use polytool::recurrence::{
    certify_leading_coefficient, LeadingCoefficientCertificate, LeadingCoefficientOptions,
    LiftHypothesisStatus,
};
use polytool_json::{FromJson, ToJson};

pub(crate) fn cmd_recurrence_degree(args: &[String]) {
    match run(args) {
        Ok(true) => {}
        Ok(false) => std::process::exit(1),
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    }
}

fn run(args: &[String]) -> Result<bool, String> {
    let arguments = Arguments::parse("recurrence degree", args);
    let path = arguments.text("recurrence");
    let candidate: Option<usize> = arguments.value("candidate");
    let rows: Option<usize> = arguments.value("count");
    let period: Option<usize> = arguments.value("max-period");
    let json = arguments.switch("json");
    let verify = arguments.switch("verify");
    if verify {
        if path.is_some() || candidate.is_some() || rows.is_some() || period.is_some() {
            return Err("--verify cannot be combined with search flags".into());
        }
        let certificate: LeadingCoefficientCertificate =
            LeadingCoefficientCertificate::from_json_str(&read_stdin_or_exit())
                .map_err(error_text)?;
        check_limits(&certificate.options)?;
        certificate.verify().map_err(error_text)?;
        if json {
            println!(
                "{}",
                serde_json::json!({"verified": true, "status": certificate.status})
            );
        } else {
            println!("Certificate verified; status: {:?}.", certificate.status);
        }
        return Ok(true);
    }
    let options = LeadingCoefficientOptions {
        sample_rows: rows.unwrap_or(LeadingCoefficientOptions::default().sample_rows),
        maximum_period: period.unwrap_or(LeadingCoefficientOptions::default().maximum_period),
    };
    check_limits(&options)?;
    // Without --recurrence the record is the command input (stdin or
    // --input FILE).
    let record = read_recurrence_json(path.unwrap_or("-"), candidate)?;
    let (rule, first_index, seeds) = record.to_recurrence_parts().map_err(error_text)?;
    let certificate =
        certify_leading_coefficient(&rule, first_index, &seeds, &options).map_err(error_text)?;
    if json {
        println!(
            "{}",
            certificate.to_json_string_pretty().map_err(error_text)?
        );
    } else {
        print_text(&certificate);
    }
    Ok(certificate.is_proved())
}

/// Bounds on the search options (also for a certificate read with
/// `--verify`, whose replay may rerun the search).
fn check_limits(options: &LeadingCoefficientOptions) -> Result<(), String> {
    if options.sample_rows > 400 {
        return Err("--count must be at most 400".into());
    }
    if options.maximum_period == 0 || options.maximum_period > 24 {
        return Err("--max-period must be between 1 and 24".into());
    }
    Ok(())
}

fn print_text(certificate: &LeadingCoefficientCertificate) {
    println!("Degree law: {:?}", certificate.status);
    println!("Rule: {}", certificate.normal_form);
    if let Some(conclusion) = &certificate.conclusion {
        println!("{conclusion}");
    }
    for hypothesis in &certificate.hypotheses {
        let status = match &hypothesis.status {
            LiftHypothesisStatus::Verified => "verified".to_string(),
            LiftHypothesisStatus::Failed { witness: Some(n) } => format!("failed at n = {n}"),
            LiftHypothesisStatus::Failed { witness: None } => "failed".to_string(),
            LiftHypothesisStatus::Unresolved => "unresolved".to_string(),
        };
        println!("  {} [{status}]: {}", hypothesis.name, hypothesis.evidence);
    }
    for attempt in &certificate.attempts {
        println!("  attempt: {attempt}");
    }
    if !certificate.lean_declarations.is_empty() {
        println!(
            "Related Lean: route {} ({}); replay not attempted",
            certificate.lean_route.as_deref().unwrap_or("-"),
            certificate.lean_declarations.join(", ")
        );
    }
}
