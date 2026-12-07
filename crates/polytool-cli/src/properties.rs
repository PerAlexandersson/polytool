//! `polytool real-rooted` and `polytool properties`.

use crate::input::{read_polys_bigint, strip_trailing_zeros_bigint, OutputFormat};
use crate::json_out::print_json_result;
use polytool::wire::{Indexed, ItemsDocument, PolynomialProperties};
use polytool::*;

/// The human-readable labels of the properties that hold.
pub(crate) fn property_labels(report: &PolynomialProperties) -> Vec<String> {
    let mut props = Vec::new();
    if report.real_rooted {
        props.push("real-rooted".to_string());
    }
    if report.palindromic {
        props.push("palindromic".to_string());
    }
    if report.gamma_positive {
        if let Some(gamma) = &report.gamma_coefficients {
            props.push(format!("gamma-positive [{}]", gamma.join(", ")));
        }
    }
    if report.unimodal {
        props.push("unimodal".to_string());
    }
    if report.log_concave {
        props.push("log-concave".to_string());
    }
    if report.ultra_log_concave {
        props.push("ultra-log-concave".to_string());
    }
    if props.is_empty() {
        props.push("(none)".to_string());
    }
    props
}

pub(crate) fn cmd_real_rooted(args: &[String]) {
    let format = crate::cli::arguments::Arguments::parse("real-rooted", args).output_format();
    let mut items = Vec::new();
    let mut real_rooted_from_index = 0;
    for (index, coeffs) in read_polys_bigint().into_iter().enumerate() {
        let c = strip_trailing_zeros_bigint(&coeffs);
        let rr = is_real_rooted_bigint_coeffs(c);
        if format == OutputFormat::Json {
            if !rr {
                real_rooted_from_index = index + 1;
            }
            items.push(serde_json::json!({
                "index": index,
                "degree": c.len().checked_sub(1),
                "real_rooted": rr,
            }));
            continue;
        }
        println!(
            "{}: {}",
            format_poly_bigint_coeffs(c),
            if rr { "real-rooted" } else { "NOT real-rooted" }
        );
    }
    if format == OutputFormat::Json {
        println!(
            "{}",
            serde_json::json!({"items": items, "real_rooted_from_index": real_rooted_from_index})
        );
    }
}

pub(crate) fn cmd_properties(args: &[String]) {
    let format = crate::cli::arguments::Arguments::parse("properties", args).output_format();
    let items = read_polys_bigint()
        .into_iter()
        .enumerate()
        .map(|(index, coeffs)| {
            Indexed::new(index, PolynomialProperties::check_bigint_coeffs(&coeffs))
        })
        .collect::<Vec<_>>();
    if format == OutputFormat::Json {
        print_json_result(Ok(ItemsDocument { items }), true);
        return;
    }
    for item in items {
        println!(
            "{}: {}",
            item.value.polynomial.polynomial,
            property_labels(&item.value).join(", ")
        );
    }
}
