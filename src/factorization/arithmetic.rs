use crate::{vec_poly, Polynomial};
use exact_algebra::rational::{gcd_bigint, reduced_big_rational};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

pub type Q = BigRational;

// The factorization code represents the zero polynomial by the empty vector
// (the `Polynomial` convention); these shims keep that convention on top of
// `vec_poly` and `Polynomial<Q>`, whose rational arithmetic runs through the
// `exact_algebra` kernels.

fn stripped(mut p: Vec<Q>) -> Vec<Q> {
    vec_poly::strip_trailing_zeros(&mut p);
    p
}

pub fn trim_q(p: Vec<Q>) -> Vec<Q> {
    stripped(p)
}

pub fn is_one_q(p: &[Q]) -> bool {
    p.len() == 1 && p[0].is_one()
}

pub fn derivative_q(p: &[Q]) -> Vec<Q> {
    stripped(vec_poly::derivative(p))
}

pub fn add_q(a: &[Q], b: &[Q]) -> Vec<Q> {
    stripped(vec_poly::add(a, b))
}

pub fn sub_q(a: &[Q], b: &[Q]) -> Vec<Q> {
    stripped(vec_poly::sub(a, b))
}

pub fn mul_q(a: &[Q], b: &[Q]) -> Vec<Q> {
    stripped(vec_poly::mul(a, b))
}

pub fn scale_q(a: &[Q], scalar: &Q) -> Vec<Q> {
    stripped(vec_poly::scale(a, scalar))
}

/// Quotient and remainder; panics on a zero divisor.
pub fn div_rem_q(dividend: &[Q], divisor: &[Q]) -> (Vec<Q>, Vec<Q>) {
    let (quotient, remainder) =
        Polynomial::new(dividend.to_vec()).div_rem(&Polynomial::new(divisor.to_vec()));
    (quotient.coeffs().to_vec(), remainder.coeffs().to_vec())
}

pub fn exact_div_q(dividend: &[Q], divisor: &[Q]) -> Vec<Q> {
    let (quotient, remainder) = div_rem_q(dividend, divisor);
    assert!(remainder.is_empty(), "polynomial division was not exact");
    quotient
}

pub fn monic_q(p: &[Q]) -> Vec<Q> {
    Polynomial::new(p.to_vec()).make_monic().coeffs().to_vec()
}

/// The monic gcd over `Q` (modular integer gcd); empty when both are zero.
pub fn gcd_q(a: &[Q], b: &[Q]) -> Vec<Q> {
    exact_algebra::integer_polynomial::rational_gcd(a, b)
}

/// The former Euclidean implementation, kept as the test oracle.
#[cfg(test)]
fn gcd_q_euclid(a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut left = monic_q(a);
    let mut right = monic_q(b);
    while !right.is_empty() {
        let (_, remainder) = div_rem_q(&left, &right);
        left = right;
        right = remainder;
    }
    monic_q(&left)
}

pub fn evaluate_q(p: &[Q], x: &Q) -> Q {
    vec_poly::evaluate(p, x)
}

pub fn primitive_positive(p: &[Q]) -> (Vec<BigInt>, Q) {
    let p = trim_q(p.to_vec());
    assert!(!p.is_empty(), "a factor cannot be zero");
    let (denominator_lcm, mut integer_coeffs) = crate::vec_poly::clear_denominators_with_scale(&p);
    let content = integer_coeffs
        .iter()
        .filter(|coefficient| !coefficient.is_zero())
        .fold(BigInt::zero(), |content, coefficient| {
            gcd_bigint(&content, coefficient)
        });
    if !content.is_zero() {
        for coefficient in &mut integer_coeffs {
            *coefficient /= &content;
        }
    }
    let mut scalar = reduced_big_rational(content, denominator_lcm);
    if integer_coeffs
        .last()
        .expect("nonempty polynomial")
        .is_negative()
    {
        for coefficient in &mut integer_coeffs {
            *coefficient = -coefficient.clone();
        }
        scalar = -scalar;
    }
    (integer_coeffs, scalar)
}

pub fn mod_bigint(value: &BigInt, modulus: &BigInt) -> BigInt {
    let residue = value % modulus;
    if residue.is_negative() {
        residue + modulus
    } else {
        residue
    }
}

pub fn centered_mod_bigint(value: &BigInt, modulus: &BigInt) -> BigInt {
    let residue = mod_bigint(value, modulus);
    let half = modulus / 2u32;
    if residue > half {
        residue - modulus
    } else {
        residue
    }
}

pub fn mod_inverse_bigint(value: &BigInt, modulus: &BigInt) -> BigInt {
    let egcd = value.extended_gcd(modulus);
    assert!(egcd.gcd.is_one(), "modular inverse does not exist");
    mod_bigint(&egcd.x, modulus)
}

#[cfg(test)]
mod gcd_tests {
    use super::*;

    #[test]
    fn gcd_q_matches_euclid() {
        let mut state = 3u64;
        let mut next = |bound: i64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 33) as i64) % bound
        };
        let mut random = |degree: usize| -> Vec<Q> {
            let mut c: Vec<Q> = (0..=degree)
                .map(|_| Q::new(BigInt::from(next(31)), BigInt::from(1 + next(5).abs())))
                .collect();
            c[degree] = Q::from_integer(BigInt::from(1 + next(4).abs()));
            c
        };
        for round in 0..40 {
            let common = random(round % 4);
            let a = crate::vec_poly::mul(&random(round % 6), &common);
            let b = crate::vec_poly::mul(&random((round + 2) % 5), &common);
            for (x, y) in [
                (&a, &b),
                (&a, &Vec::new()),
                (&Vec::new(), &b),
                (&Vec::new(), &Vec::new()),
            ] {
                assert_eq!(gcd_q(x, y), gcd_q_euclid(x, y));
            }
        }
    }
}
