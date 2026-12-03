//! `polytool stapledon`: Stapledon decompositions.

use crate::cli::arguments::Arguments;
use crate::cli::spec::MAXIMUM_POLYNOMIAL_DEGREE;
use crate::input::{read_polys_bigint, strip_trailing_zeros_bigint};
use polytool::*;

pub(crate) fn cmd_stapledon(args: &[String]) {
    let arguments = Arguments::parse("stapledon", args);
    let [bound] = arguments.positionals() else {
        arguments.fail("stapledon expects one degree bound");
    };
    // The decomposition has N + 1 coefficients, so N has the parser's bound.
    let n: usize = match bound.parse::<u64>() {
        Ok(n) if n <= MAXIMUM_POLYNOMIAL_DEGREE => n as usize,
        Ok(_) => arguments.fail(&format!(
            "the degree bound must be at most {MAXIMUM_POLYNOMIAL_DEGREE}"
        )),
        Err(_) => arguments.fail("Expected a nonnegative integer degree bound."),
    };

    for coeffs in read_polys_bigint() {
        let c = strip_trailing_zeros_bigint(&coeffs);
        match stapledon_decomposition_bigint_coeffs(c, n) {
            Some((a, b)) => {
                println!(
                    "{} = {} + x ({})",
                    format_poly_bigint_coeffs(c),
                    format_poly_bigint_coeffs(&a),
                    format_poly_bigint_coeffs(&b),
                );
            }
            None => {
                eprintln!(
                    "{} has degree greater than the requested bound {}.",
                    format_poly_bigint_coeffs(c),
                    n,
                );
            }
        }
    }
}
