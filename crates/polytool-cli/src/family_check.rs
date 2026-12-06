//! `polytool family-check`: properties, consecutive interlacing and optional
//! recurrence search in one pass.

use crate::cli::arguments::Arguments;
use crate::input::{read_poly_parse_results_bigint, strip_trailing_zeros_bigint, OutputFormat};
use crate::json_out::{json_bool_option, json_string, json_text};
use crate::properties::property_labels;
use num_bigint::BigInt;
use polytool::family_check::{
    first_family_failure, FamilyFailure, FamilyPolynomialProperties, FamilyRequirements,
};
use polytool::recurrence::*;
use polytool::wire::{Indexed, InterlacingPair, InterlacingVerdict, PolynomialProperties};

#[derive(Clone, Debug)]
struct FamilyCheckOptions {
    format: OutputFormat,
    recurrence: bool,
    require_real_rooted: bool,
    require_palindromic: bool,
    require_gamma_positive: bool,
    require_unimodal: bool,
    require_log_concave: bool,
    require_ultra_log_concave: bool,
    require_weak_interlacing: bool,
}

#[derive(Clone, Debug)]
struct ParseErrorReport {
    index: usize,
    error: String,
}

#[derive(Clone, Debug)]
struct RecurrenceSummary {
    found: bool,
    recurrence: Option<String>,
    unknowns: Option<usize>,
    weighted_unknowns: Option<usize>,
    equations: Option<usize>,
    fit_polynomials: Option<usize>,
    verification_polynomials: Option<usize>,
    candidates_tried: Option<usize>,
    error: Option<String>,
}

fn parse_family_check_args(args: &[String]) -> FamilyCheckOptions {
    let arguments = Arguments::parse("family-check", args);
    FamilyCheckOptions {
        format: arguments.output_format(),
        recurrence: arguments.switch("find-recurrence"),
        require_real_rooted: arguments.switch("require-real-rooted"),
        require_palindromic: arguments.switch("require-palindromic"),
        require_gamma_positive: arguments.switch("require-gamma-positive"),
        require_unimodal: arguments.switch("require-unimodal"),
        require_log_concave: arguments.switch("require-log-concave"),
        require_ultra_log_concave: arguments.switch("require-ultra-log-concave"),
        require_weak_interlacing: arguments.switch("require-weak-interlacing"),
    }
}

fn find_family_recurrence(polys: &[Vec<BigInt>]) -> RecurrenceSummary {
    if polys.len() < 3 {
        return RecurrenceSummary {
            found: false,
            recurrence: None,
            unknowns: None,
            weighted_unknowns: None,
            equations: None,
            fit_polynomials: None,
            verification_polynomials: None,
            candidates_tried: None,
            error: Some("need at least 3 polynomials".to_string()),
        };
    }
    let search = AdaptiveSearchOptions::default();
    let rational_polys: Vec<Vec<BigRational>> = polys
        .iter()
        .map(|row| row.iter().cloned().map(BigRational::from_integer).collect())
        .collect();
    match find_recurrence_adaptive_rational(&rational_polys, &search) {
        Some(result) => RecurrenceSummary {
            found: true,
            recurrence: Some(result.recurrence.to_string()),
            unknowns: Some(result.num_unknowns),
            weighted_unknowns: Some(result.weighted_unknowns),
            equations: Some(result.num_equations),
            fit_polynomials: Some(result.fit_polynomials),
            verification_polynomials: Some(result.verification_polynomials),
            candidates_tried: Some(result.candidates_tried),
            error: None,
        },
        None => RecurrenceSummary {
            found: false,
            recurrence: None,
            unknowns: None,
            weighted_unknowns: None,
            equations: None,
            fit_polynomials: None,
            verification_polynomials: None,
            candidates_tried: None,
            error: Some("no recurrence found within the search bounds".to_string()),
        },
    }
}

fn family_recurrence_unavailable(error: impl Into<String>) -> RecurrenceSummary {
    RecurrenceSummary {
        found: false,
        recurrence: None,
        unknowns: None,
        weighted_unknowns: None,
        equations: None,
        fit_polynomials: None,
        verification_polynomials: None,
        candidates_tried: None,
        error: Some(error.into()),
    }
}

fn parse_error_report_json(report: &ParseErrorReport) -> String {
    format!(
        "{{\"index\":{},\"error\":{}}}",
        report.index,
        json_string(&report.error)
    )
}

fn recurrence_summary_json(summary: &RecurrenceSummary) -> String {
    format!(
        "{{\"found\":{},\"recurrence\":{},\"unknowns\":{},\"weighted_unknowns\":{},\
         \"equations\":{},\"fit_polynomials\":{},\"verification_polynomials\":{},\
         \"candidates_tried\":{},\"error\":{}}}",
        summary.found,
        summary
            .recurrence
            .as_ref()
            .map(|r| json_string(r))
            .unwrap_or_else(|| "null".to_string()),
        summary
            .unknowns
            .map(|n| n.to_string())
            .unwrap_or_else(|| "null".to_string()),
        summary
            .weighted_unknowns
            .map(|n| n.to_string())
            .unwrap_or_else(|| "null".to_string()),
        summary
            .equations
            .map(|n| n.to_string())
            .unwrap_or_else(|| "null".to_string()),
        summary
            .fit_polynomials
            .map(|n| n.to_string())
            .unwrap_or_else(|| "null".to_string()),
        summary
            .verification_polynomials
            .map(|n| n.to_string())
            .unwrap_or_else(|| "null".to_string()),
        summary
            .candidates_tried
            .map(|n| n.to_string())
            .unwrap_or_else(|| "null".to_string()),
        summary
            .error
            .as_ref()
            .map(|e| json_string(e))
            .unwrap_or_else(|| "null".to_string())
    )
}

pub(crate) fn cmd_family_check(args: &[String]) {
    let options = parse_family_check_args(args);
    let mut parse_errors = Vec::new();
    let mut polys = Vec::new();
    for (index, item) in read_poly_parse_results_bigint().into_iter().enumerate() {
        match item {
            Ok(coeffs) => {
                polys.push((index, strip_trailing_zeros_bigint(&coeffs).to_vec()));
            }
            Err(error) => parse_errors.push(ParseErrorReport { index, error }),
        }
    }
    let reports = polys
        .iter()
        .map(|(index, coeffs)| {
            Indexed::new(*index, PolynomialProperties::check_bigint_coeffs(coeffs))
        })
        .collect::<Vec<_>>();
    let pairs = if parse_errors.is_empty() {
        (0..polys.len().saturating_sub(1))
            .map(|pair_index| {
                let left_index = polys[pair_index].0;
                let right_index = polys[pair_index + 1].0;
                InterlacingPair {
                    pair_index,
                    left_index,
                    right_index,
                    verdict: InterlacingVerdict::check_bigint_coeffs(
                        &polys[pair_index].1,
                        &polys[pair_index + 1].1,
                    ),
                }
            })
            .collect::<Vec<_>>()
    } else {
        Vec::new()
    };
    let recurrence = options.recurrence.then(|| {
        if !parse_errors.is_empty() {
            return family_recurrence_unavailable(
                "recurrence skipped because one or more polynomials failed to parse",
            );
        }
        let rows = polys
            .iter()
            .map(|(_, coeffs)| coeffs.clone())
            .collect::<Vec<_>>();
        find_family_recurrence(&rows)
    });
    let first_failure = if let Some(error) = parse_errors.first() {
        Some(format!(
            "polynomial {} failed to parse: {}",
            error.index, error.error
        ))
    } else {
        let requirements = FamilyRequirements {
            real_rooted: options.require_real_rooted,
            palindromic: options.require_palindromic,
            gamma_positive: options.require_gamma_positive,
            unimodal: options.require_unimodal,
            log_concave: options.require_log_concave,
            ultra_log_concave: options.require_ultra_log_concave,
            consecutive_weak_interlacing: options.require_weak_interlacing,
            ..Default::default()
        };
        first_family_failure(
            &requirements,
            reports.iter().map(|report| FamilyPolynomialProperties {
                index: report.index,
                real_rooted: report.value.real_rooted,
                palindromic: report.value.palindromic,
                gamma_positive: report.value.gamma_positive,
                unimodal: report.value.unimodal,
                log_concave: report.value.log_concave,
                ultra_log_concave: report.value.ultra_log_concave,
                ..Default::default()
            }),
            pairs
                .iter()
                .map(|pair| (pair.left_index, pair.right_index, pair.verdict.weak)),
            None,
            recurrence.as_ref().map(|summary| summary.found),
        )
        .map(|failure| match failure {
            FamilyFailure::WeakInterlacing {
                left_index,
                right_index,
            } => format!("polynomials {left_index} and {right_index} do not weakly interlace"),
            FamilyFailure::Recurrence => recurrence
                .as_ref()
                .and_then(|summary| summary.error.clone())
                .unwrap_or_else(|| "no recurrence found".to_string()),
            other => other.to_string(),
        })
    };
    let passed = first_failure.is_none();

    if options.format == OutputFormat::Json {
        let parse_error_items = parse_errors
            .iter()
            .map(parse_error_report_json)
            .collect::<Vec<_>>()
            .join(",");
        let items = reports.iter().map(json_text).collect::<Vec<_>>().join(",");
        let pair_items = pairs.iter().map(json_text).collect::<Vec<_>>().join(",");
        let recurrence_json = recurrence
            .as_ref()
            .map(recurrence_summary_json)
            .unwrap_or_else(|| "null".to_string());
        let failure_json = first_failure
            .as_ref()
            .map(|failure| json_string(failure))
            .unwrap_or_else(|| "null".to_string());
        println!(
            "{{\"item_count\":{},\"all_required_checks_passed\":{},\
             \"first_failure\":{},\"parse_errors\":[{}],\"items\":[{}],\
             \"consecutive_pairs\":[{}],\"recurrence\":{}}}",
            reports.len(),
            passed,
            failure_json,
            parse_error_items,
            items,
            pair_items,
            recurrence_json
        );
        if !passed {
            std::process::exit(1);
        }
        return;
    }

    println!("Polynomial family check");
    println!("- Polynomials: {}", reports.len());
    println!(
        "- Required checks: {}",
        if passed { "passed" } else { "failed" }
    );
    if let Some(failure) = &first_failure {
        println!("- First failure: {failure}");
    }
    if !parse_errors.is_empty() {
        println!();
        println!("Parse errors:");
        for error in &parse_errors {
            println!("{}: {}", error.index, error.error);
        }
    }
    println!();
    println!("Properties:");
    for report in &reports {
        println!(
            "{}: {}",
            report.index,
            property_labels(&report.value).join(", ")
        );
    }
    if !pairs.is_empty() {
        println!();
        println!("Consecutive interlacing:");
        for pair in &pairs {
            println!(
                "{}-{}: weak={}, strict={}, status={}",
                pair.left_index,
                pair.right_index,
                json_bool_option(pair.verdict.weak),
                json_bool_option(pair.verdict.strict),
                pair.verdict.status
            );
        }
    }
    if let Some(summary) = &recurrence {
        println!();
        println!("Recurrence:");
        if let Some(rec) = &summary.recurrence {
            println!("- Found: {rec}");
        } else if let Some(error) = &summary.error {
            println!("- Not found: {error}");
        } else {
            println!("- Not found");
        }
    }
    if !passed {
        std::process::exit(1);
    }
}
