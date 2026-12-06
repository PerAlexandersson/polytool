//! `polytool enumerate-real-rooted`: all real-rooted integer polynomials of a
//! fixed degree with prescribed leading coefficients.

use crate::cli::arguments::Arguments;
use crate::input::OutputFormat;
use crate::json_out::{json_bigint_vec, json_string};
use num_bigint::BigInt;
use polytool::real_rooted_enumeration::{
    enumerate_real_rooted_integer_polynomials_bigint, RealRootedEnumerationError,
    RealRootedEnumerationOptions, RealRootedEnumerationResult, RealRootedEnumerationStatus,
};

const DEFAULT_MAX_NODES: u64 = 1_000_000;
const DEFAULT_MAX_RESULTS: usize = 10_000;

struct EnumerateOptions {
    format: OutputFormat,
    degree: usize,
    leading: Vec<BigInt>,
    limits: RealRootedEnumerationOptions,
}

fn parse_limit<T: std::str::FromStr>(value: &str, option: &str) -> Result<Option<T>, String> {
    if value == "none" {
        return Ok(None);
    }
    value
        .parse()
        .map(Some)
        .map_err(|_| format!("{option} expects a nonnegative integer or 'none', got '{value}'"))
}

fn parse_leading(value: &str) -> Result<Vec<BigInt>, String> {
    let mut out = Vec::new();
    for token in value
        .split(|c: char| c == ',' || c.is_whitespace())
        .filter(|token| !token.is_empty())
    {
        out.push(token.parse::<BigInt>().map_err(|_| {
            format!("--leading-coefficients-descending: invalid integer '{token}'")
        })?);
    }
    if out.is_empty() {
        return Err("--leading-coefficients-descending expects at least one integer".to_string());
    }
    Ok(out)
}

fn parse_args(arguments: &Arguments<'_>, format: OutputFormat) -> Result<EnumerateOptions, String> {
    let mut limits = RealRootedEnumerationOptions {
        max_nodes: Some(DEFAULT_MAX_NODES),
        max_results: Some(DEFAULT_MAX_RESULTS),
        max_coefficient_bits: None,
    };
    if let Some(value) = arguments.text("max-results") {
        limits.max_results = parse_limit(value, "--max-results")?;
    }
    if let Some(value) = arguments.text("max-search-nodes") {
        limits.max_nodes = parse_limit(value, "--max-search-nodes")?;
    }
    if let Some(value) = arguments.text("max-coefficient-bits") {
        limits.max_coefficient_bits = parse_limit(value, "--max-coefficient-bits")?;
    }
    let leading = arguments
        .text("leading-coefficients-descending")
        .map(parse_leading)
        .transpose()?;
    Ok(EnumerateOptions {
        format,
        degree: arguments.value("degree").ok_or("--degree is required")?,
        leading: leading.ok_or("--leading-coefficients-descending is required")?,
        limits,
    })
}

fn json_option<T: ToString>(value: Option<T>) -> String {
    value.map_or_else(|| "null".to_string(), |v| v.to_string())
}

fn limits_json(limits: &RealRootedEnumerationOptions) -> String {
    format!(
        "{{\"max_nodes\":{},\"max_results\":{},\"max_coefficient_bits\":{}}}",
        json_option(limits.max_nodes),
        json_option(limits.max_results),
        json_option(limits.max_coefficient_bits)
    )
}

fn limit_reached(status: RealRootedEnumerationStatus) -> Option<&'static str> {
    match status {
        RealRootedEnumerationStatus::Complete => None,
        RealRootedEnumerationStatus::ResourceLimit(limit) => Some(limit.as_str()),
    }
}

fn result_json(options: &EnumerateOptions, result: &RealRootedEnumerationResult) -> String {
    let s = &result.stats;
    let by_level = s
        .polynomials_by_level
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let polynomials = result
        .polynomials
        .iter()
        .map(|p| json_bigint_vec(p))
        .collect::<Vec<_>>()
        .join(",");
    format!(
        concat!(
            "{{\"command\":\"enumerate-real-rooted\",\"degree\":{},",
            "\"leading_coefficients_descending\":{},\"output_coefficient_order\":\"ascending\",",
            "\"status\":{},\"limit_reached\":{},\"limits\":{},\"count\":{},",
            "\"polynomials\":[{}],",
            "\"stats\":{{\"derivative_levels\":{},\"nodes_examined\":{},\"nodes_pruned\":{},",
            "\"exact_root_isolations\":{},\"refinement_steps\":{},\"endpoint_tests\":{},",
            "\"final_verifications\":{},\"results_emitted\":{},",
            "\"polynomials_by_level\":[{}]}}}}"
        ),
        options.degree,
        json_bigint_vec(&options.leading),
        json_string(result.status.as_str()),
        limit_reached(result.status).map_or_else(|| "null".to_string(), json_string),
        limits_json(&options.limits),
        result.polynomials.len(),
        polynomials,
        s.derivative_levels,
        s.nodes_examined,
        s.nodes_pruned,
        s.exact_root_isolations,
        s.refinement_steps,
        s.endpoint_tests,
        s.final_verifications,
        s.results_emitted,
        by_level,
    )
}

fn join_bigints(values: &[BigInt]) -> String {
    values
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(", ")
}

fn print_text(options: &EnumerateOptions, result: &RealRootedEnumerationResult) {
    let s = &result.stats;
    let show = |value: Option<String>| value.unwrap_or_else(|| "none".to_string());
    println!(
        "# degree {}; leading coefficients (descending a_0, a_1, ...): {}",
        options.degree,
        join_bigints(&options.leading)
    );
    println!("# output: ascending coefficients c_0, ..., c_n of c_0 + c_1 x + ... + c_n x^n");
    match limit_reached(result.status) {
        None => println!(
            "# status: complete ({} polynomials)",
            result.polynomials.len()
        ),
        Some(limit) => println!(
            "# status: resource_limit ({limit} reached; {} polynomials found so far)",
            result.polynomials.len()
        ),
    }
    println!(
        "# limits: max_nodes={} max_results={} max_coefficient_bits={}",
        show(options.limits.max_nodes.map(|v| v.to_string())),
        show(options.limits.max_results.map(|v| v.to_string())),
        show(options.limits.max_coefficient_bits.map(|v| v.to_string()))
    );
    println!(
        "# stats: nodes_examined={} nodes_pruned={} root_isolations={} refinement_steps={} \
         endpoint_tests={} final_verifications={} polynomials_by_level=[{}]",
        s.nodes_examined,
        s.nodes_pruned,
        s.exact_root_isolations,
        s.refinement_steps,
        s.endpoint_tests,
        s.final_verifications,
        s.polynomials_by_level
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ")
    );
    for p in &result.polynomials {
        println!("{}", join_bigints(p));
    }
}

fn fail(format: OutputFormat, status: &str, message: &str, code: i32) -> ! {
    if format == OutputFormat::Json {
        println!(
            "{{\"command\":\"enumerate-real-rooted\",\"status\":{},\"error\":{}}}",
            json_string(status),
            json_string(message)
        );
    }
    eprintln!("enumerate-real-rooted: {message}");
    std::process::exit(code);
}

pub(crate) fn cmd_enumerate_real_rooted(args: &[String]) {
    let arguments = Arguments::parse("enumerate-real-rooted", args);
    let format = match arguments.last_of(&["json", "format"]) {
        Some("json") => OutputFormat::Json,
        Some(_) if arguments.text("format") == Some("json") => OutputFormat::Json,
        _ => OutputFormat::Text,
    };
    let options = match parse_args(&arguments, format) {
        Ok(options) => options,
        Err(message) => fail(format, "invalid_input", &message, 2),
    };
    let result = match enumerate_real_rooted_integer_polynomials_bigint(
        options.degree,
        &options.leading,
        &options.limits,
    ) {
        Ok(result) => result,
        Err(error @ RealRootedEnumerationError::CertificationFailure { .. }) => {
            fail(options.format, "internal_error", &error.to_string(), 101)
        }
        Err(error) => fail(options.format, "invalid_input", &error.to_string(), 2),
    };
    match options.format {
        OutputFormat::Json => println!("{}", result_json(&options, &result)),
        OutputFormat::Text => print_text(&options, &result),
    }
    if limit_reached(result.status).is_some() {
        std::process::exit(3);
    }
}
