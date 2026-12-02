use crate::{vec_poly, Polynomial};
use exact_algebra::integer_polynomial;
use exact_algebra::rational::reduced_big_rational;
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed};

pub type Q = BigRational;

// The factorization code represents the zero polynomial by the empty vector
// (the `Polynomial` convention); these adapters keep that convention on top of
// `vec_poly` and `Polynomial<Q>`, whose rational arithmetic runs through the
// `exact_algebra` kernels.  They hold no arithmetic of their own.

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

/// The primitive integer polynomial with positive leading coefficient and
/// the scalar `c` with `p = c * primitive`.  Panics on the zero polynomial.
pub fn primitive_positive(p: &[Q]) -> (Vec<BigInt>, Q) {
    let (denominator_lcm, integer_coeffs) = vec_poly::clear_denominators_with_scale(p);
    let content = integer_polynomial::content(&integer_coeffs);
    let mut primitive = integer_polynomial::primitive_part(&integer_coeffs);
    let mut scalar = reduced_big_rational(content, denominator_lcm);
    match primitive.last() {
        None => panic!("a factor cannot be zero"),
        Some(leading) if leading.is_negative() => {
            for coefficient in &mut primitive {
                *coefficient = -std::mem::take(coefficient);
            }
            scalar = -scalar;
        }
        Some(_) => {}
    }
    (primitive, scalar)
}

/// The residue of `value` in `[0, modulus)` for a positive modulus.
pub fn mod_bigint(value: &BigInt, modulus: &BigInt) -> BigInt {
    value.mod_floor(modulus)
}

/// The residue of `value` in `(-modulus/2, modulus/2]` for a positive modulus.
pub fn centered_mod_bigint(value: &BigInt, modulus: &BigInt) -> BigInt {
    let residue = mod_bigint(value, modulus);
    let half = modulus / 2u32;
    if residue > half {
        residue - modulus
    } else {
        residue
    }
}

/// The inverse of `value` modulo `modulus`; panics when they are not coprime.
pub fn mod_inverse_bigint(value: &BigInt, modulus: &BigInt) -> BigInt {
    let egcd = value.extended_gcd(modulus);
    assert!(egcd.gcd.is_one(), "modular inverse does not exist");
    mod_bigint(&egcd.x, modulus)
}
