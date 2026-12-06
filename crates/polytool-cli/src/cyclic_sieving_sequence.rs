//! `polytool cyclic-sieving-sequence`: candidate cyclic sieving orders for a
//! polynomial sequence.

use crate::cli::arguments::Arguments;
use crate::cyclic_sieving::{parse_bigint_values, print_cyclic_sieving_report_text};
use crate::input::{read_polys_bigint, strip_trailing_zeros_bigint, OutputFormat};
use crate::json_out::{json_bigint_vec, json_string, json_string_vec, json_text};
use num_bigint::BigInt;
use polytool::*;
use polytool_json::combinatorics_wire::CyclicSievingProfile;
use std::collections::BTreeMap;
use std::fs;

#[derive(Clone, Debug)]
struct CyclicSievingSequenceOptions {
    format: OutputFormat,
    first_index: isize,
    offsets: Vec<isize>,
    fixed_counts: BTreeMap<(isize, usize), Vec<BigInt>>,
}

fn parse_offsets(input: &str) -> Result<Vec<isize>, String> {
    let mut offsets = Vec::new();
    for raw in input.split(',') {
        let part = raw.trim();
        if part.is_empty() {
            continue;
        }
        offsets.push(
            part.parse()
                .map_err(|_| format!("invalid offset '{part}'"))?,
        );
    }
    if offsets.is_empty() {
        return Err("offset list may not be empty".to_string());
    }
    Ok(offsets)
}

fn parse_fixed_counts_file(path: &str) -> Result<BTreeMap<(isize, usize), Vec<BigInt>>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("cannot read {path}: {e}"))?;
    let mut out = BTreeMap::new();
    for (line_index, raw_line) in text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let normalized = line.replace(':', " ");
        let mut parts = normalized.split_whitespace();
        let index_text = parts
            .next()
            .ok_or_else(|| format!("line {}: expected index", line_index + 1))?;
        let order_text = parts
            .next()
            .ok_or_else(|| format!("line {}: expected order", line_index + 1))?;
        let index = index_text
            .parse::<isize>()
            .map_err(|_| format!("line {}: invalid index '{index_text}'", line_index + 1))?;
        let order = order_text
            .parse::<usize>()
            .map_err(|_| format!("line {}: invalid order '{order_text}'", line_index + 1))?;
        let counts_text = parts.collect::<Vec<_>>().join(" ");
        let counts = parse_bigint_values(&counts_text)
            .map_err(|e| format!("line {}: {e}", line_index + 1))?;
        if counts.len() != order {
            return Err(format!(
                "line {}: order {order} expects {order} counts, got {}",
                line_index + 1,
                counts.len()
            ));
        }
        out.insert((index, order), counts);
    }
    Ok(out)
}

fn parse_cyclic_sieving_sequence_args(
    args: &[String],
) -> Result<CyclicSievingSequenceOptions, String> {
    let arguments = Arguments::parse("cyclic-sieving-sequence", args);
    Ok(CyclicSievingSequenceOptions {
        format: arguments.output_format(),
        first_index: arguments.value_or("first-index", 0),
        offsets: match arguments.text("order-offsets") {
            Some(value) => parse_offsets(value)?,
            None => vec![-2, -1, 0, 1, 2, 3],
        },
        fixed_counts: match arguments.text("fixed-counts-file") {
            Some(path) => parse_fixed_counts_file(path)?,
            None => BTreeMap::new(),
        },
    })
}

fn cyclic_sieving_sequence_item_json(item: &CyclicSievingSequenceItem) -> String {
    let reports = item
        .candidate_orders
        .iter()
        .map(|report| json_text(&CyclicSievingProfile::from(report)))
        .collect::<Vec<_>>()
        .join(",");
    // Orders whose report failed are listed with the reason (only when any).
    let rejected = if item.rejected_orders.is_empty() {
        String::new()
    } else {
        format!(
            ",\"rejected_orders\":[{}]",
            item.rejected_orders
                .iter()
                .map(|rejected| format!(
                    "{{\"order\":{},\"reason\":{}}}",
                    rejected.order,
                    json_string(&rejected.reason)
                ))
                .collect::<Vec<_>>()
                .join(",")
        )
    };
    format!(
        "{{\"row\":{},\"index\":{},\"coefficients\":{},\"polynomial\":{},\
         \"candidate_orders\":[{}]{}}}",
        item.row,
        item.index,
        json_bigint_vec(&item.coefficients),
        json_string(&format_poly_bigint_coeffs(&item.coefficients)),
        reports,
        rejected
    )
}

pub(crate) fn cmd_cyclic_sieving_sequence(args: &[String]) {
    let options = match parse_cyclic_sieving_sequence_args(args) {
        Ok(options) => options,
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    };
    let polynomials = read_polys_bigint()
        .into_iter()
        .map(|coeffs| strip_trailing_zeros_bigint(&coeffs).to_vec())
        .collect::<Vec<_>>();
    let reports = match cyclic_sieving_sequence_reports_bigint(
        &polynomials,
        options.first_index,
        &options.offsets,
        &options.fixed_counts,
    ) {
        Ok(reports) => reports,
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    };
    if options.format == OutputFormat::Json {
        let items = reports
            .iter()
            .map(cyclic_sieving_sequence_item_json)
            .collect::<Vec<_>>()
            .join(",");
        println!(
            "{{\"first_index\":{},\"offsets\":{},\"items\":[{}]}}",
            options.first_index,
            json_string_vec(
                &options
                    .offsets
                    .iter()
                    .map(ToString::to_string)
                    .collect::<Vec<_>>()
            ),
            items
        );
        return;
    }
    for item in &reports {
        println!(
            "row {}, index {}: {}",
            item.row,
            item.index,
            format_poly_bigint_coeffs(&item.coefficients)
        );
        for report in &item.candidate_orders {
            print_cyclic_sieving_report_text(item.row, report);
        }
        for rejected in &item.rejected_orders {
            println!(
                "  order {}: not evaluated: {}",
                rejected.order, rejected.reason
            );
        }
    }
}
