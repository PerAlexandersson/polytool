//! `polytool coefficient-tests`: Newton and Kurtz coefficient criteria.

use crate::input::{read_polys_bigint, OutputFormat};
use crate::json_out::print_json_result;
use polytool::wire::{CoefficientTests, Indexed, ItemsDocument};

fn print_coefficient_test_report_text(index: usize, report: &CoefficientTests) {
    println!("row {index}: {}", report.polynomial.polynomial);
    for criterion in [&report.newton, &report.kurtz] {
        println!(
            "  {}: {}{}",
            criterion.name,
            if criterion.holds { "passed" } else { "failed" },
            if criterion.implies_real_rooted {
                " (implies real-rooted)"
            } else {
                ""
            }
        );
        if let Some(reason) = &criterion.reason {
            println!("    {reason}");
        }
        for check in criterion.checks.iter().filter(|check| !check.holds) {
            println!(
                "    fail i={}: {} {} {} is false",
                check.index, check.lhs, check.comparison, check.rhs
            );
        }
    }
}

pub(crate) fn cmd_coefficient_tests(args: &[String]) {
    let format = crate::cli::arguments::Arguments::parse("coefficient-tests", args).output_format();
    let items = read_polys_bigint()
        .into_iter()
        .enumerate()
        .map(|(index, coeffs)| Indexed::new(index, CoefficientTests::check_bigint_coeffs(&coeffs)))
        .collect::<Vec<_>>();
    if format == OutputFormat::Json {
        print_json_result(Ok(ItemsDocument { items }), true);
        return;
    }
    for item in &items {
        print_coefficient_test_report_text(item.index, &item.value);
    }
}
