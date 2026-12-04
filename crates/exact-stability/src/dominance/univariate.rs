//! Exact univariate polynomials over ℚ used by the dominance reductions.
//!
//! Polynomials are ascending coefficient vectors without trailing zeros; the
//! empty vector is the zero polynomial. Every function returns trimmed
//! vectors. Root counts come from the integer Sturm/PRS kernels of
//! `exact-real-roots`.

use crate::BigRational as Q;
use exact_algebra::integer_polynomial;
pub use exact_algebra::integer_polynomial::{
    rational_division_with_remainder as divide_with_remainder, rational_gcd as gcd,
};
pub use exact_algebra::rational_polynomial::{
    add, compose, constant, degree, derivative, evaluate, monic, multiply, scale, subtract, trim,
    trimmed,
};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};

/// Leading coefficient; zero for the zero polynomial.
pub fn leading_coefficient(p: &[Q]) -> Q {
    degree(p).map_or_else(Q::zero, |d| p[d].clone())
}

/// Exact quotient, or `None` when the division leaves a remainder.
pub fn divide_exact(dividend: &[Q], divisor: &[Q]) -> Option<Vec<Q>> {
    let (quotient, remainder) = divide_with_remainder(dividend, divisor);
    remainder.is_empty().then_some(quotient)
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
    integer_polynomial::positive_primitive_integer_part(p)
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
