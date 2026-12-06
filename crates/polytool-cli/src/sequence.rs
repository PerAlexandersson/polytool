//! `polytool sequence`: standard polynomial sequences.

use crate::cli::arguments::Arguments;
use crate::input::{polynomial_degree_bigint, strip_trailing_zeros_bigint};
use crate::json_out::{json_bigint_vec, json_string};
use polytool::sequences::StandardSequence;
use polytool::*;

pub(crate) fn cmd_sequence(args: &[String]) {
    let arguments = Arguments::parse("sequence", args);
    let positional = arguments.positionals();
    let format = match arguments.last_of(&["json", "format"]) {
        Some("json") => "json",
        Some(_) => arguments.text("format").unwrap_or("text"),
        None => "text",
    };
    if positional.len() != 2 {
        crate::input::usage_error("sequence", "expected a sequence name and max-n");
    }
    let Some(kind) = StandardSequence::from_name(positional[0]) else {
        crate::input::usage_error("sequence", &format!("unknown sequence: {}", positional[0]));
    };
    let max_n = positional[1].parse::<usize>().unwrap_or_else(|_| {
        eprintln!(
            "expected a nonnegative integer max-n, got '{}'",
            positional[1]
        );
        std::process::exit(2);
    });
    let polynomials = kind.classical_polynomials_bigint(max_n);
    if format == "json" {
        let items = polynomials
            .iter()
            .enumerate()
            .map(|(index, coeffs)| {
                let c = strip_trailing_zeros_bigint(coeffs);
                format!(
                    "{{\"index\":{},\"label\":{},\"polynomial\":{},\"coefficients\":{},\
                     \"degree\":{}}}",
                    index,
                    json_string(&kind.label(index + kind.first_classical_index())),
                    json_string(&format_poly_bigint_coeffs(c)),
                    json_bigint_vec(c),
                    polynomial_degree_bigint(c)
                )
            })
            .collect::<Vec<_>>()
            .join(",");
        println!(
            "{{\"sequence\":{},\"max_n\":{},\"polynomials\":[{}]}}",
            json_string(kind.name()),
            max_n,
            items
        );
        return;
    }
    for (index, coeffs) in polynomials.iter().enumerate() {
        let c = strip_trailing_zeros_bigint(coeffs);
        if format == "rows" {
            if c.is_empty() {
                println!("0");
            } else {
                println!(
                    "{}",
                    c.iter()
                        .map(ToString::to_string)
                        .collect::<Vec<_>>()
                        .join(", ")
                );
            }
        } else {
            println!(
                "{} = {}",
                kind.label(index + kind.first_classical_index()),
                format_poly_bigint_coeffs(c)
            );
        }
    }
}
