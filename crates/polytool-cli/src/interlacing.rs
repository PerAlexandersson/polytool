//! `polytool interlacing` and `polytool interlacing-profile`.

use crate::input::{read_polys_bigint, strip_trailing_zeros_bigint, OutputFormat};
use crate::json_out::print_json_result;
use polytool::wire::{
    Indexed, InterlacingDocument, InterlacingPair, InterlacingProfile, InterlacingVerdict,
    ItemsDocument, PolynomialSummary,
};

pub(crate) fn cmd_interlacing(args: &[String]) {
    let format = crate::cli::arguments::Arguments::parse("interlacing", args).output_format();
    let polys = read_polys_bigint();
    if polys.len() < 2 {
        eprintln!("Need at least two polynomials for interlacing check.");
        std::process::exit(2);
    }
    let pairs = polytool::row_checks::check_consecutive_interlacing_bigint_rows(&polys)
        .into_iter()
        .map(|pair| InterlacingPair {
            pair_index: pair.left_index,
            left_index: pair.left_index,
            right_index: pair.right_index,
            verdict: InterlacingVerdict::from_check(
                &polys[pair.left_index],
                &polys[pair.right_index],
                &pair.check,
            ),
        })
        .collect::<Vec<_>>();
    if format == OutputFormat::Json {
        let items = polys
            .iter()
            .enumerate()
            .map(|(index, row)| Indexed::new(index, PolynomialSummary::from_bigint_coeffs(row)))
            .collect();
        print_json_result(Ok(InterlacingDocument { items, pairs }), true);
        return;
    }
    for pair in pairs {
        let status = match pair.verdict.status.as_str() {
            "strictly_interlace" => "strictly interlace",
            "weakly_interlace" => "weakly interlace (shared roots)",
            "do_not_interlace" => "do NOT interlace",
            _ => "incompatible degrees",
        };
        println!(
            "{} & {}: {}",
            pair.verdict.p.polynomial, pair.verdict.q.polynomial, status
        );
    }
}

pub(crate) fn cmd_interlacing_profile(args: &[String]) {
    let format =
        crate::cli::arguments::Arguments::parse("interlacing-profile", args).output_format();
    let polys = read_polys_bigint()
        .into_iter()
        .map(|coeffs| strip_trailing_zeros_bigint(&coeffs).to_vec())
        .collect::<Vec<_>>();
    if polys.is_empty() {
        eprintln!("Need at least one polynomial for interlacing profile.");
        std::process::exit(2);
    }

    let mut pair_index = 0;
    let mut items = Vec::with_capacity(polys.len());
    for row in polytool::row_checks::interlacing_profile_bigint_rows(&polys) {
        let previous = row
            .previous
            .iter()
            .map(|pair| {
                let pair = InterlacingPair {
                    pair_index,
                    left_index: pair.left_index,
                    right_index: pair.right_index,
                    verdict: InterlacingVerdict::from_check(
                        &polys[pair.left_index],
                        &polys[pair.right_index],
                        &pair.check,
                    ),
                };
                pair_index += 1;
                pair
            })
            .collect();
        items.push(Indexed::new(
            row.index,
            InterlacingProfile::from_pairs(row.index, &polys[row.index], previous),
        ));
    }

    if format == OutputFormat::Json {
        print_json_result(Ok(ItemsDocument { items }), true);
        return;
    }

    for item in items {
        let report = &item.value;
        println!(
            "row {}: {} previous rows interlace before first failure (checked {}/{}); \
             strict={}, weak={}; indices={:?}; {}",
            item.index,
            report.interlacing_previous_count,
            report.checked_previous_count,
            report.previous_count,
            report.strict_previous_count,
            report.weak_previous_count,
            report.previous_interlacing_indices,
            report.polynomial.polynomial
        );
    }
}
