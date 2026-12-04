//! Exact-rational constructors shared by the library integration tests (the CLI
//! runners are in `crates/polytool-cli/tests/integration/common/mod.rs`).

use num_bigint::BigInt;
use polytool::BigRational;

/// The integer `value` as an exact rational.
pub fn q(value: i64) -> BigRational {
    BigRational::from_integer(BigInt::from(value))
}

/// A rational string parsed with the recurrence input convention.
pub fn q_from_str(value: &str) -> BigRational {
    polytool::recurrence::parse_rational_coeff(value).unwrap()
}

/// Integer rows as exact rationals.
pub fn rows(values: &[&[i64]]) -> Vec<Vec<BigRational>> {
    values
        .iter()
        .map(|row| row.iter().map(|&value| q(value)).collect())
        .collect()
}
