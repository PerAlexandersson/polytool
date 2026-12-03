//! Arithmetic of ascending rational coefficient vectors. Every polynomial result
//! is stripped of trailing zeros, including the empty vector for zero.

use crate::BigRational as Q;
use num_bigint::BigInt;
use num_traits::{One, Zero};

/// `a b`, without the gcd reduction when both are integers (the same
/// value as `a * b`).
#[inline]
pub fn rational_product(a: &Q, b: &Q) -> Q {
    if a.denom().is_one() && b.denom().is_one() {
        Q::new_raw(a.numer() * b.numer(), BigInt::one())
    } else {
        crate::rational::multiply_big_rationals(a, b)
    }
}

/// `target += value`, without the gcd reduction when both are integers.
#[inline]
pub fn add_rational_into(target: &mut Q, value: &Q) {
    if target.denom().is_one() && value.denom().is_one() {
        let (mut numerator, denominator) = std::mem::take(target).into_raw();
        numerator += value.numer();
        *target = Q::new_raw(numerator, denominator);
    } else {
        *target = crate::rational::add_big_rationals(target, value);
    }
}

/// Remove trailing zero coefficients.
pub fn trim(p: &mut Vec<Q>) {
    while p.last().is_some_and(Q::is_zero) {
        p.pop();
    }
}

/// Trimmed copy of a coefficient slice.
pub fn trimmed(p: &[Q]) -> Vec<Q> {
    let mut p = p.to_vec();
    trim(&mut p);
    p
}

/// Degree of a polynomial; `None` for zero.
pub fn degree(p: &[Q]) -> Option<usize> {
    p.iter().rposition(|c| !c.is_zero())
}

/// Constant polynomial (empty for zero).
pub fn constant(c: Q) -> Vec<Q> {
    if c.is_zero() {
        Vec::new()
    } else {
        vec![c]
    }
}

/// Difference `a - b`.
pub fn subtract(a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut result = vec![Q::zero(); a.len().max(b.len())];
    for (i, c) in a.iter().enumerate() {
        result[i] += c;
    }
    for (i, c) in b.iter().enumerate() {
        result[i] -= c;
    }
    trim(&mut result);
    result
}

/// Monic associate; zero stays zero.
pub fn monic(p: &[Q]) -> Vec<Q> {
    let p = trimmed(p);
    match p.last() {
        Some(leading) => {
            let inverse = leading.recip();
            scale(&p, &inverse)
        }
        None => p,
    }
}

/// Sum of two polynomials.
pub fn add(a: &[Q], b: &[Q]) -> Vec<Q> {
    let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut r = long.to_vec();
    for (x, y) in r.iter_mut().zip(short) {
        add_rational_into(x, y);
    }
    trim(&mut r);
    r
}

/// Evaluate at a rational point (Horner).
pub fn evaluate(p: &[Q], x: &Q) -> Q {
    let Some(d) = degree(p) else {
        return Q::zero();
    };
    let mut result = p[d].clone();
    for c in p[..d].iter().rev() {
        result = rational_product(&result, x);
        add_rational_into(&mut result, c);
    }
    result
}

/// Composition `p(q(x))`.
pub fn compose(p: &[Q], q: &[Q]) -> Vec<Q> {
    let Some(d) = degree(p) else {
        return Vec::new();
    };
    let mut result = vec![p[d].clone()];
    for c in p[..d].iter().rev() {
        result = multiply(&result, q);
        if result.is_empty() {
            result.push(Q::zero());
        }
        add_rational_into(&mut result[0], c);
        trim(&mut result);
    }
    result
}

/// Formal derivative.
pub fn derivative(p: &[Q]) -> Vec<Q> {
    let Some(d) = degree(p) else {
        return Vec::new();
    };
    if d == 0 {
        return Vec::new();
    }
    (1..=d)
        .map(|k| rational_product(&p[k], &Q::from_integer(k.into())))
        .collect()
}

/// Multiply every coefficient by a scalar.
pub fn scale(p: &[Q], c: &Q) -> Vec<Q> {
    if c.is_zero() {
        return Vec::new();
    }
    let Some(d) = degree(p) else {
        return Vec::new();
    };
    p[..=d].iter().map(|x| rational_product(x, c)).collect()
}

/// Product of two polynomials.
pub fn multiply(a: &[Q], b: &[Q]) -> Vec<Q> {
    let (Some(da), Some(db)) = (degree(a), degree(b)) else {
        return Vec::new();
    };
    crate::polynomial_product::rational_polynomial_product(&a[..=da], &b[..=db])
}
