//! Cyclotomic polynomials over the integers.

use crate::vec_poly::{degree, is_zero, strip_trailing_zeros};
use num_bigint::BigInt;
use num_traits::{One, Zero};
use std::collections::BTreeMap;

/// The positive divisors of `n`, in increasing order.
#[doc(hidden)]
pub fn divisors(n: usize) -> Vec<usize> {
    let mut out = Vec::new();
    for d in 1..=n {
        if n % d == 0 {
            out.push(d);
        }
    }
    out
}

pub(crate) fn exact_div_monic(
    mut numerator: Vec<BigInt>,
    divisor: &[BigInt],
) -> Option<Vec<BigInt>> {
    strip_trailing_zeros(&mut numerator);
    let dd = degree(divisor)?;
    if divisor[dd] != BigInt::one() {
        return None;
    }
    let nd = match degree(&numerator) {
        Some(nd) => nd,
        None => return Some(Vec::new()),
    };
    if nd < dd {
        return Some(Vec::new());
    }

    let mut quotient = vec![BigInt::zero(); nd - dd + 1];
    for shift in (0..=nd - dd).rev() {
        let coeff = numerator[dd + shift].clone();
        if coeff.is_zero() {
            continue;
        }
        quotient[shift] = coeff.clone();
        for (j, dcoeff) in divisor.iter().enumerate().take(dd + 1) {
            numerator[j + shift] -= &coeff * dcoeff;
        }
    }
    if is_zero(&numerator) {
        strip_trailing_zeros(&mut quotient);
        Some(quotient)
    } else {
        None
    }
}

/// The `n`-th cyclotomic polynomial, memoized in `cache` across calls.
#[doc(hidden)]
pub fn cyclotomic_cached(n: usize, cache: &mut BTreeMap<usize, Vec<BigInt>>) -> Vec<BigInt> {
    if let Some(poly) = cache.get(&n) {
        return poly.clone();
    }
    let poly = if n == 1 {
        vec![BigInt::from(-1), BigInt::one()]
    } else {
        let mut p = vec![BigInt::zero(); n + 1];
        p[0] = BigInt::from(-1);
        p[n] = BigInt::one();
        for d in divisors(n).into_iter().filter(|&d| d < n) {
            let phi_d = cyclotomic_cached(d, cache);
            p = exact_div_monic(p, &phi_d).expect("cyclotomic division is exact");
        }
        p
    };
    cache.insert(n, poly.clone());
    poly
}

/// Return the `n`-th cyclotomic polynomial in ascending coefficient order.
///
/// # Panics
///
/// Panics if `n == 0`.
pub fn cyclotomic_polynomial_bigint(n: usize) -> Vec<BigInt> {
    assert!(n >= 1, "cyclotomic index must be positive");
    cyclotomic_cached(n, &mut BTreeMap::new())
}
