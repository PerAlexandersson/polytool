//! `polytool cyclic-sieving`: one cyclic sieving order.

use crate::cli::arguments::Arguments;
use crate::input::error_text;
use crate::input::{read_polys_bigint, strip_trailing_zeros_bigint, OutputFormat};
use crate::json_out::print_json_result;
use num_bigint::BigInt;
use polytool::wire::{Indexed, ItemsDocument};
use polytool::*;
use polytool_json::combinatorics_wire::CyclicSieving;

#[derive(Clone, Debug)]
struct CyclicSievingOptions {
    format: OutputFormat,
    order: Option<usize>,
    fixed_counts: Option<Vec<BigInt>>,
    orbit_sizes: Option<Vec<usize>>,
}

pub(crate) fn parse_bigint_values(input: &str) -> Result<Vec<BigInt>, String> {
    parse_polynomial_bigint(input).map_err(error_text)
}

fn parse_cyclic_sieving_args(args: &[String]) -> Result<CyclicSievingOptions, String> {
    let arguments = Arguments::parse("cyclic-sieving", args);
    let orbit_sizes = arguments
        .text("orbit-sizes")
        .map(|value| {
            value
                .split(|c: char| c == ',' || c.is_whitespace())
                .filter(|part| !part.is_empty())
                .map(|part| {
                    part.parse::<usize>().map_err(|_| {
                        format!("--orbit-sizes expects positive integers, got '{part}'")
                    })
                })
                .collect::<Result<Vec<_>, _>>()
        })
        .transpose()?;
    let options = CyclicSievingOptions {
        format: arguments.output_format(),
        order: arguments.value("order"),
        fixed_counts: arguments
            .text("fixed-counts")
            .map(parse_bigint_values)
            .transpose()?,
        orbit_sizes,
    };
    if options.fixed_counts.is_some() && options.orbit_sizes.is_some() {
        return Err("--fixed-counts and --orbit-sizes are alternatives; give only one".to_string());
    }
    Ok(options)
}

fn print_orbit_decomposition_text(dec: &OrbitDecomposition) {
    let residues = dec
        .reduced_residues
        .iter()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(", ");
    println!("  f mod q^{}-1: [{residues}]", dec.order);
    if !dec.integral {
        let classes = dec
            .violating_classes
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ");
        println!(
            "  not integral: f(zeta^d) is not an integer for some d (non-constant gcd \
             classes: {classes}); no cyclic action can satisfy CSP"
        );
        return;
    }
    println!("  integral: yes (c_j = c_gcd(j,n))");
    for entry in dec.orbits.iter().flatten() {
        println!(
            "  orbit size {}: {} orbit(s), {} element(s)  [a_{} = {}]",
            entry.orbit_size,
            entry.orbit_count,
            entry.element_count,
            entry.basis_index,
            entry.orbit_count
        );
    }
    println!(
        "  Alexandersson-Amini: natural coefficients: {}; cone condition (all orbit counts >= 0): {}",
        if dec.natural_coefficients { "yes" } else { "no" },
        if dec.cone_condition == Some(true) { "yes" } else { "no" }
    );
    println!(
        "  verdict: {}",
        if dec.realizable {
            "a C_n-action making (X, C_n, f) a CSP exists"
        } else {
            "no C_n-action makes (X, C_n, f) a CSP"
        }
    );
}

fn print_orbit_sizes_check_text(check: &OrbitSizesCheck) {
    println!(
        "  action with orbit sizes {:?} ({} elements): predicted orbit counts {}",
        check.orbit_sizes,
        check.num_elements,
        if check.holds {
            "match the action".to_string()
        } else if !check.decomposition.integral {
            "do not exist (not integral)".to_string()
        } else {
            format!("differ for orbit sizes {:?}", check.mismatched_orbit_sizes)
        }
    );
}

pub(crate) fn print_cyclic_sieving_report_text(row: usize, report: &CyclicSievingReport) {
    println!(
        "row {row}, order {}: {}",
        report.order,
        report
            .holds
            .map(|holds| if holds {
                "CSP checks passed"
            } else {
                "CSP checks failed"
            })
            .unwrap_or("profile only")
    );
    for evaluation in &report.evaluations {
        let value = evaluation
            .integer_value
            .as_ref()
            .map(ToString::to_string)
            .unwrap_or_else(|| format_poly_bigint_coeffs(&evaluation.remainder));
        println!(
            "  k={}: primitive order {}, value {}",
            evaluation.power, evaluation.root_order, value
        );
    }
    for check in report.checks.iter().filter(|check| !check.holds) {
        println!(
            "  FAIL k={}: expected {}, got {}",
            check.power,
            check.expected_fixed_points,
            check
                .evaluation
                .integer_value
                .as_ref()
                .map(ToString::to_string)
                .unwrap_or_else(|| format_poly_bigint_coeffs(&check.evaluation.remainder))
        );
    }
}

pub(crate) fn cmd_cyclic_sieving(args: &[String]) {
    let options = match parse_cyclic_sieving_args(args) {
        Ok(options) => options,
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    };
    let Some(order) = options.order else {
        eprintln!("cyclic-sieving requires --order <n>");
        std::process::exit(2);
    };
    let mut reports = Vec::new();
    let mut decompositions = Vec::new();
    let mut orbit_checks = Vec::new();
    for coeffs in read_polys_bigint() {
        let coeffs = strip_trailing_zeros_bigint(&coeffs);
        let check = match &options.orbit_sizes {
            Some(sizes) => match check_cyclic_sieving_orbit_sizes(coeffs, order, sizes) {
                Ok(check) => Some(check),
                Err(error) => {
                    eprintln!("{error}");
                    std::process::exit(2);
                }
            },
            None => None,
        };
        let fixed_counts = match &check {
            Some(check) => Some(check.actual_fixed_points.as_slice()),
            None => options.fixed_counts.as_deref(),
        };
        let report = cyclic_sieving_report_bigint(coeffs, order, fixed_counts).and_then(|report| {
            cyclic_sieving_orbit_decomposition_bigint(coeffs, order)
                .map(|decomposition| (report, decomposition))
        });
        match report {
            Ok((report, decomposition)) => {
                reports.push(report);
                decompositions.push(decomposition);
                orbit_checks.push(check);
            }
            Err(error) => {
                eprintln!("{error}");
                std::process::exit(2);
            }
        }
    }
    if options.format == OutputFormat::Json {
        let items = reports
            .iter()
            .enumerate()
            .map(|(index, report)| {
                Indexed::new(
                    index,
                    CyclicSieving::new(
                        report,
                        &decompositions[index],
                        orbit_checks[index].as_ref(),
                    ),
                )
            })
            .collect();
        print_json_result(Ok(ItemsDocument { items }), true);
        return;
    }
    for (row, report) in reports.iter().enumerate() {
        print_cyclic_sieving_report_text(row, report);
        print_orbit_decomposition_text(&decompositions[row]);
        if let Some(check) = &orbit_checks[row] {
            print_orbit_sizes_check_text(check);
        }
    }
}
