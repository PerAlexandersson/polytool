//! Exact univariate polynomials over ℚ used by the dominance reductions.
//!
//! Polynomials are ascending coefficient vectors without trailing zeros; the
//! empty vector is the zero polynomial. Every function returns trimmed
//! vectors. Root counts come from the integer Sturm/PRS kernels of
//! `exact-real-roots`.

use crate::BigRational as Q;
use exact_algebra::integer_polynomial;
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};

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

/// Leading coefficient; zero for the zero polynomial.
pub fn leading_coefficient(p: &[Q]) -> Q {
    degree(p).map_or_else(Q::zero, |d| p[d].clone())
}

/// Constant polynomial (empty for zero).
pub fn constant(c: Q) -> Vec<Q> {
    if c.is_zero() {
        Vec::new()
    } else {
        vec![c]
    }
}

/// Sum of two polynomials.
pub fn add(a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut result = vec![Q::zero(); a.len().max(b.len())];
    for (i, c) in a.iter().enumerate() {
        result[i] += c;
    }
    for (i, c) in b.iter().enumerate() {
        result[i] += c;
    }
    trim(&mut result);
    result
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

/// Product of two polynomials.
pub fn multiply(a: &[Q], b: &[Q]) -> Vec<Q> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut result = vec![Q::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            result[i + j] += x * y;
        }
    }
    trim(&mut result);
    result
}

/// Multiply every coefficient by a scalar.
pub fn scale(p: &[Q], factor: &Q) -> Vec<Q> {
    let mut result: Vec<Q> = p.iter().map(|c| c * factor).collect();
    trim(&mut result);
    result
}

/// Formal derivative.
pub fn derivative(p: &[Q]) -> Vec<Q> {
    let mut result: Vec<Q> = p
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| c * Q::from_integer(BigInt::from(i)))
        .collect();
    trim(&mut result);
    result
}

/// Evaluate at a rational point (Horner).
pub fn evaluate(p: &[Q], point: &Q) -> Q {
    p.iter()
        .rev()
        .fold(Q::zero(), |accumulator, c| accumulator * point + c)
}

/// Composition `p(q(x))`.
pub fn compose(p: &[Q], q: &[Q]) -> Vec<Q> {
    p.iter().rev().fold(Vec::new(), |accumulator, c| {
        add(&multiply(&accumulator, q), &constant(c.clone()))
    })
}

/// Quotient and remainder of Euclidean division by a nonzero divisor.
///
/// # Panics
///
/// Panics when `divisor` is the zero polynomial.
pub fn divide_with_remainder(dividend: &[Q], divisor: &[Q]) -> (Vec<Q>, Vec<Q>) {
    let divisor = trimmed(divisor);
    let leading = divisor.last().expect("nonzero divisor").clone();
    let mut remainder = trimmed(dividend);
    if remainder.len() < divisor.len() {
        return (Vec::new(), remainder);
    }
    let mut quotient = vec![Q::zero(); remainder.len() - divisor.len() + 1];
    for shift in (0..quotient.len()).rev() {
        let factor = &remainder[shift + divisor.len() - 1] / &leading;
        if factor.is_zero() {
            continue;
        }
        for (i, c) in divisor.iter().enumerate() {
            remainder[shift + i] -= &factor * c;
        }
        quotient[shift] = factor;
    }
    trim(&mut quotient);
    trim(&mut remainder);
    (quotient, remainder)
}

/// Exact quotient, or `None` when the division leaves a remainder.
pub fn divide_exact(dividend: &[Q], divisor: &[Q]) -> Option<Vec<Q>> {
    let (quotient, remainder) = divide_with_remainder(dividend, divisor);
    remainder.is_empty().then_some(quotient)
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

/// Monic greatest common divisor (zero only when both inputs are zero).
pub fn gcd(a: &[Q], b: &[Q]) -> Vec<Q> {
    let (pa, pb) = (to_primitive_integer(a), to_primitive_integer(b));
    let common = integer_polynomial::gcd(&pa, &pb);
    monic(&from_integer(&common))
}

/// Monic squarefree part (`p / gcd(p, p')`); zero stays zero.
pub fn squarefree_part(p: &[Q]) -> Vec<Q> {
    let p = trimmed(p);
    if p.len() <= 1 {
        return monic(&p);
    }
    let common = gcd(&p, &derivative(&p));
    monic(&divide_exact(&p, &common).expect("gcd divides its argument"))
}

/// Integer polynomial with the same roots: denominators cleared, content
/// removed and leading coefficient positive. Zero stays empty.
pub fn to_primitive_integer(p: &[Q]) -> Vec<BigInt> {
    let p = trimmed(p);
    if p.is_empty() {
        return Vec::new();
    }
    let denominator = p.iter().fold(BigInt::one(), |d, c| d.lcm(c.denom()));
    let cleared: Vec<BigInt> = p
        .iter()
        .map(|c| c.numer() * (&denominator / c.denom()))
        .collect();
    let mut primitive = integer_polynomial::primitive_part(&cleared);
    if primitive.last().is_some_and(BigInt::is_negative) {
        for c in &mut primitive {
            *c = -std::mem::take(c);
        }
    }
    primitive
}

/// Rational copy of an integer polynomial, trimmed.
pub fn from_integer(p: &[BigInt]) -> Vec<Q> {
    let mut result: Vec<Q> = p.iter().cloned().map(Q::from_integer).collect();
    trim(&mut result);
    result
}

/// Number of distinct real roots of a nonzero polynomial (zero for constants).
pub fn count_distinct_real_roots(p: &[Q]) -> usize {
    let integer = to_primitive_integer(p);
    if integer.len() <= 1 {
        return 0;
    }
    exact_real_roots::count_real_roots_prs_bigint_coeffs(&integer)
}

/// Number of distinct complex roots of a nonzero polynomial.
pub fn count_distinct_roots(p: &[Q]) -> usize {
    degree(&squarefree_part(p)).unwrap_or(0)
}

/// Whether a nonzero polynomial has a root off the real axis.
pub fn has_nonreal_root(p: &[Q]) -> bool {
    count_distinct_roots(p) > count_distinct_real_roots(p)
}

/// Sum of absolute values of the coefficients at powers of `radius`:
/// `Σ |c_j| radius^j`, an upper bound for `|p(t)|` on `|t| <= radius`.
pub fn absolute_value_bound(p: &[Q], radius: &Q) -> Q {
    p.iter()
        .rev()
        .fold(Q::zero(), |accumulator, c| accumulator * radius + c.abs())
}

/// Cauchy root bound `1 + max |c_j / c_d|`: every complex root has strictly
/// smaller modulus. Returns one for constants.
pub fn cauchy_root_bound(p: &[Q]) -> Q {
    let p = trimmed(p);
    let Some(leading) = p.last() else {
        return Q::one();
    };
    let largest = p[..p.len() - 1]
        .iter()
        .map(|c| (c / leading).abs())
        .fold(Q::zero(), |m, c| if c > m { c } else { m });
    Q::one() + largest
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }
    fn poly(c: &[i64]) -> Vec<Q> {
        trimmed(&c.iter().map(|&x| q(x)).collect::<Vec<_>>())
    }

    #[test]
    fn gcd_squarefree_and_root_counts() {
        // (x - 1)^2 (x^2 + 1)
        let p = multiply(&poly(&[1, -2, 1]), &poly(&[1, 0, 1]));
        assert_eq!(
            squarefree_part(&p),
            multiply(&poly(&[-1, 1]), &poly(&[1, 0, 1]))
        );
        assert_eq!(gcd(&p, &derivative(&p)), poly(&[-1, 1]));
        assert_eq!(count_distinct_real_roots(&p), 1);
        assert_eq!(count_distinct_roots(&p), 3);
        assert!(has_nonreal_root(&p));
        assert!(!has_nonreal_root(&poly(&[-1, 0, 1])));
        let (quotient, remainder) = divide_with_remainder(&p, &poly(&[0, 1]));
        assert_eq!(add(&multiply(&quotient, &poly(&[0, 1])), &remainder), p);
        assert_eq!(compose(&poly(&[0, 0, 1]), &poly(&[1, 1])), poly(&[1, 2, 1]));
        assert_eq!(evaluate(&p, &q(2)), q(5));
        assert!(cauchy_root_bound(&poly(&[-6, 1])) > q(6));
    }
}
