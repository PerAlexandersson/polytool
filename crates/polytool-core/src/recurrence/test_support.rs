//! Shared helpers for the recurrence-model unit tests.

use super::*;

pub(super) fn br(n: i64, d: i64) -> BigRational {
    BigRational::new(BigInt::from(n), BigInt::from(d))
}
