//! Minimal integer PRS glue for the real/imaginary gcd and multiplicities.
//!
//! The root-counting and squarefree kernels remain in exact-real-roots; the
//! gcd and primitive parts come from `exact_algebra::integer_polynomial`.

use super::{checkpoint, RealRootLayer, StabilityError};
use crate::BigRational as Q;
use exact_algebra::integer_polynomial;
use exact_algebra::rational::clear_big_rational_denominators_with_scale;
use num_bigint::BigInt;
use num_traits::{Signed, Zero};

fn trim(p: &mut Vec<BigInt>) {
    while p.last().is_some_and(BigInt::is_zero) {
        p.pop();
    }
}

/// The primitive part with a positive leading coefficient (zero stays empty).
fn primitive(p: Vec<BigInt>) -> Vec<BigInt> {
    let mut p = integer_polynomial::primitive_part(&p);
    if p.last().is_some_and(BigInt::is_negative) {
        for x in &mut p {
            *x = -std::mem::take(x);
        }
    }
    p
}

/// The primitive gcd with a positive leading coefficient, by the modular
/// integer gcd of `exact_algebra`.  That kernel has no cancellation hook, so
/// the deadline is checked before and after it.
pub(super) fn gcd(
    a: &[BigInt],
    b: &[BigInt],
    expired: &impl Fn() -> bool,
) -> Result<Vec<BigInt>, StabilityError> {
    checkpoint(expired)?;
    let common = primitive(integer_polynomial::gcd(a, b));
    checkpoint(expired)?;
    Ok(common)
}

pub(super) fn clear_pair(a: &[Q], b: &[Q]) -> (Vec<BigInt>, Vec<BigInt>) {
    let (_, mut first) = clear_big_rational_denominators_with_scale(a.iter().chain(b));
    let mut second = first.split_off(a.len());
    trim(&mut first);
    trim(&mut second);
    (first, second)
}

pub(super) fn divide_exact(a: &[BigInt], b: &[BigInt]) -> Vec<Q> {
    assert!(!b.is_empty(), "nonzero divisor");
    let a: Vec<_> = a.iter().cloned().map(Q::from_integer).collect();
    let b: Vec<_> = b.iter().cloned().map(Q::from_integer).collect();
    let (quotient, remainder) = integer_polynomial::rational_division_with_remainder(&a, &b);
    assert!(remainder.is_empty(), "exact polynomial divisibility");
    quotient
}

pub(super) fn count_real_roots_with_multiplicity(
    p: &[BigInt],
    expired: &impl Fn() -> bool,
) -> Result<(usize, Vec<RealRootLayer>), StabilityError> {
    let mut p = primitive(p.to_vec());
    let mut count = 0;
    let mut layers = Vec::new();
    // The j-th layer contains precisely the roots of multiplicity >= j.
    // Dividing by the existing primitive squarefree part lowers every
    // remaining multiplicity by one, so summing distinct counts is exact.
    while p.len() > 1 {
        checkpoint(expired)?;
        let distinct_real_roots = exact_real_roots::count_real_roots_prs_bigint_coeffs(&p);
        count += distinct_real_roots;
        let squarefree = exact_real_roots::squarefree_part_primitive_bigint_coeffs(&p);
        checkpoint(expired)?;
        let quotient = integer_polynomial::exact_quotient(&p, &squarefree)
            .unwrap_or_else(|| clear_pair(&divide_exact(&p, &squarefree), &[]).0);
        layers.push(RealRootLayer {
            polynomial: p,
            distinct_real_roots,
        });
        p = primitive(quotient);
    }
    Ok((count, layers))
}
