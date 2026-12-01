//! Thin exact stability CLI adapter.

use crate::cli::arguments::Arguments;
use crate::input::{read_command_input, usage_error};
use polytool::stability::{
    check_univariate_stability_with_convention,
    parse::{parse_gaussian, parse_univariate, ParseLimits},
    wire,
};
use serde_json::json;

pub(crate) fn cmd_stability(args: &[String]) {
    if let Err(error) = run(args) {
        usage_error("stability", &error);
    }
}

fn run(args: &[String]) -> Result<(), String> {
    let mut limits = ParseLimits {
        max_degree: 2000,
        max_coefficient_bits: 1_000_000,
        max_literal_bytes: 16 * 1024 * 1024,
    };
    let arguments = Arguments::parse("stability", args);
    if arguments.subcommand().is_some() {
        let text = read_command_input("stability report")?;
        let value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
        let verified = wire::verify_report(&value, limits).map_err(|e| e.to_string())?;
        println!(
            "{}",
            json!({"schema":"polytool.stability-verification.v1","verified":verified})
        );
        if !verified {
            std::process::exit(1);
        }
        return Ok(());
    }
    let region = arguments.text("region");
    let mobius = arguments.text("mobius");
    let center = arguments.text("disk-center");
    let radius = arguments.text("radius");
    let convention = arguments.text("convention");
    let certificate = arguments.text("certificate");
    let format = match arguments.last_of(&["json", "format"]) {
        Some("json") => "json",
        Some(_) => arguments.text("format").unwrap_or("summary"),
        None => "summary",
    };
    if let Some(cap) = arguments.value("max-degree") {
        limits.max_degree = cap;
    }
    if let Some(cap) = arguments.value("max-coefficient-bits") {
        limits.max_coefficient_bits = cap;
    }
    let mut expressions: Vec<String> = arguments
        .positionals()
        .iter()
        .map(|expression| expression.to_string())
        .collect();
    if limits.max_degree > 2000 || limits.max_coefficient_bits > 1_000_000 {
        return Err("caps cannot exceed degree 2000 / coefficient-part 1000000 bits".into());
    }
    let mobius = mobius
        .map(|s| {
            s.split(',')
                .map(|c| parse_gaussian(c, limits))
                .collect::<Result<Vec<_>, _>>()
        })
        .transpose()
        .map_err(|e| e.to_string())?;
    let region = wire::parse_region(region, mobius.as_deref(), center, radius, limits)
        .map_err(|e| e.to_string())?;
    let convention = wire::parse_convention(convention, &region).map_err(|e| e.to_string())?;
    if expressions.is_empty() {
        expressions = read_command_input("stability polynomials")?
            .lines()
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.starts_with('#'))
            .map(str::to_string)
            .collect();
    }
    if expressions.is_empty() {
        return Err("expected at least one polynomial".into());
    }
    if expressions.iter().map(String::len).sum::<usize>() > 16 * 1024 * 1024 {
        return Err("polynomial text exceeds 16 MiB".into());
    }
    let mut summaries = Vec::new();
    let mut full = Vec::new();
    for (index, expression) in expressions.iter().enumerate() {
        let coefficients =
            parse_univariate(expression, limits).map_err(|e| format!("item {index}: {e}"))?;
        let report = check_univariate_stability_with_convention(&coefficients, &region, convention)
            .map_err(|e| e.to_string())?;
        summaries.push(wire::summary(index, &report));
        if format == "full" || certificate.is_some() {
            full.push(wire::full_item(index, &coefficients, &report));
        }
    }
    let full = wire::full_report(full);
    if let Some(path) = certificate {
        std::fs::write(path, format!("{full}\n"))
            .map_err(|e| format!("cannot write certificate: {e}"))?;
    }
    match format {
        "json" => println!("{}", json!({"items":summaries})),
        "full" => println!("{full}"),
        "summary" => {
            for item in summaries {
                println!(
                    "{}: degree={} counts={} verdict={} meaning={} method={}",
                    item["index"],
                    item["degree"],
                    item["counts"],
                    item["verdict"],
                    item["meaning"].as_str().unwrap(),
                    item["method"].as_str().unwrap()
                );
            }
        }
        _ => return Err("invalid output format".into()),
    }
    Ok(())
}
