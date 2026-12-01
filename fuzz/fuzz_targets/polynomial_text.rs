//! Polynomial text (`parse_polynomial*`): no panic; an accepted polynomial
//! printed as a bracketed coefficient list parses back to itself, and the `i64` parser
//! agrees with the `BigInt` one whenever it accepts.
#![no_main]

use libfuzzer_sys::fuzz_target;
use num_bigint::BigInt;
use polytool::parse::{parse_polynomial, parse_polynomial_bigint, parse_polynomials_bigint};

fuzz_target!(|data: &[u8]| {
    let Ok(text) = std::str::from_utf8(data) else {
        return;
    };
    let _ = parse_polynomials_bigint(text);
    let Ok(coefficients) = parse_polynomial_bigint(text) else {
        assert!(parse_polynomial(text).is_err(), "{text:?}");
        return;
    };
    // Bracketed, so that the empty list `[]` (accepted, e.g. from `( )`) round-trips.
    let list = format!(
        "[{}]",
        coefficients
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    );
    assert_eq!(
        parse_polynomial_bigint(&list).unwrap(),
        coefficients,
        "{text:?}"
    );
    if let Ok(small) = parse_polynomial(text) {
        let small: Vec<BigInt> = small.into_iter().map(BigInt::from).collect();
        assert_eq!(small, coefficients, "{text:?}");
    }
});
