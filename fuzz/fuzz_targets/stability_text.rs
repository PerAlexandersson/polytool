//! Exact-stability input text (rationals, Gaussian rationals, univariate
//! polynomials over them): no panic and the parse limits hold.
#![no_main]

use libfuzzer_sys::fuzz_target;
use polytool::stability::parse::{parse_gaussian, parse_rational, parse_univariate, ParseLimits};

const LIMITS: ParseLimits = ParseLimits {
    max_degree: 64,
    max_coefficient_bits: 1 << 12,
    max_literal_bytes: 256,
};

fuzz_target!(|data: &[u8]| {
    let Ok(text) = std::str::from_utf8(data) else {
        return;
    };
    let _ = parse_rational(text, LIMITS);
    let _ = parse_gaussian(text, LIMITS);
    if let Ok(polynomial) = parse_univariate(text, LIMITS) {
        assert!(polynomial.len() <= LIMITS.max_degree + 1, "{text:?}");
    }
});
