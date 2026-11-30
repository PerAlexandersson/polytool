//! `polytool real-rooted` and `polytool properties`.

use crate::input::{
    polynomial_degree, polynomial_degree_bigint, read_polys_bigint, strip_trailing_zeros_bigint,
    OutputFormat,
};
use crate::json_out::{json_bigint_vec, json_string};
use num_bigint::BigInt;
use polytool::*;

#[derive(Clone, Debug)]
pub(crate) struct PropertyReport {
    pub(crate) index: usize,
    coefficients: Vec<BigInt>,
    polynomial: String,
    degree: usize,
    pub(crate) real_rooted: bool,
    simple_roots: bool,
    pub(crate) palindromic: bool,
    pub(crate) gamma_positive: bool,
    gamma_coefficients: Option<Vec<BigInt>>,
    pub(crate) unimodal: bool,
    pub(crate) log_concave: bool,
    pub(crate) ultra_log_concave: bool,
}

pub(crate) fn property_report(index: usize, coeffs: &[BigInt]) -> PropertyReport {
    let verdicts = polytool::row_checks::polynomial_property_verdicts_bigint_coeffs(coeffs);
    let (polynomial, degree) = match bigint_coeffs_to_i64(coeffs) {
        Some(small) => (format_poly(&small), polynomial_degree(&small)),
        None => (
            format_poly_bigint_coeffs(coeffs),
            polynomial_degree_bigint(coeffs),
        ),
    };
    PropertyReport {
        index,
        coefficients: coeffs.to_vec(),
        polynomial,
        degree,
        real_rooted: verdicts.real_rooted,
        simple_roots: verdicts.simple_roots,
        palindromic: verdicts.palindromic,
        gamma_positive: verdicts.gamma_positive,
        gamma_coefficients: verdicts.gamma_coefficients,
        unimodal: verdicts.unimodal,
        log_concave: verdicts.log_concave,
        ultra_log_concave: verdicts.ultra_log_concave,
    }
}

pub(crate) fn property_labels(report: &PropertyReport) -> Vec<String> {
    let mut props = Vec::new();
    if report.real_rooted {
        props.push("real-rooted".to_string());
    }
    if report.palindromic {
        props.push("palindromic".to_string());
    }
    if report.gamma_positive {
        if let Some(gamma) = &report.gamma_coefficients {
            props.push(format!("gamma-positive {:?}", gamma));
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

pub(crate) fn property_report_json(report: &PropertyReport) -> String {
    let gamma = report
        .gamma_coefficients
        .as_ref()
        .map(|coeffs| json_bigint_vec(coeffs))
        .unwrap_or_else(|| "null".to_string());
    format!(
        "{{\"index\":{},\"polynomial\":{},\"coefficients\":{},\"degree\":{},\
         \"real_rooted\":{},\"simple_roots\":{},\"palindromic\":{},\
         \"gamma_positive\":{},\"gamma_coefficients\":{},\"unimodal\":{},\
         \"log_concave\":{},\"ultra_log_concave\":{}}}",
        report.index,
        json_string(&report.polynomial),
        json_bigint_vec(&report.coefficients),
        report.degree,
        report.real_rooted,
        report.simple_roots,
        report.palindromic,
        report.gamma_positive,
        gamma,
        report.unimodal,
        report.log_concave,
        report.ultra_log_concave
    )
}

fn print_property_reports_json(reports: &[PropertyReport]) {
    println!(
        "{{\"items\":[{}]}}",
        reports
            .iter()
            .map(property_report_json)
            .collect::<Vec<_>>()
            .join(",")
    );
}

pub(crate) fn cmd_real_rooted(args: &[String]) {
    let format = OutputFormat::from_args(args).unwrap_or_else(|error| {
        eprintln!("{error}");
        std::process::exit(2);
    });
    let mut items = Vec::new();
    for (index, coeffs) in read_polys_bigint().into_iter().enumerate() {
        let c = strip_trailing_zeros_bigint(&coeffs);
        let rr = is_real_rooted_bigint_coeffs(c);
        if format == OutputFormat::Json {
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
        println!("{}", serde_json::json!({"items": items}));
    }
}

pub(crate) fn cmd_properties(args: &[String]) {
    let format = match OutputFormat::from_args(args) {
        Ok(format) => format,
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    };
    let reports = read_polys_bigint()
        .into_iter()
        .enumerate()
        .map(|(index, coeffs)| {
            let c = strip_trailing_zeros_bigint(&coeffs);
            property_report(index, c)
        })
        .collect::<Vec<_>>();
    if format == OutputFormat::Json {
        print_property_reports_json(&reports);
        return;
    }
    for report in reports {
        println!(
            "{}: {}",
            report.polynomial,
            property_labels(&report).join(", ")
        );
    }
}
