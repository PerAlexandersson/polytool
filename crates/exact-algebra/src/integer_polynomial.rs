//! Polynomials with integer coefficients: content, primitive part,
//! pseudo-remainder, exact division, resultant and gcd.
//!
//! # Conventions
//!
//! Coefficient vectors are ascending (`p[i]` is the coefficient of `x^i`).
//! Inputs may carry trailing zeros; outputs are *stripped* (no trailing
//! zeros), and the zero polynomial is the empty vector.
//!
//! # Entry points
//!
//! - [`content`], [`primitive_part`], [`pseudo_remainder`],
//!   [`exact_quotient`]: the basic operations.
//! - [`resultant`]: the subresultant algorithm of Collins and Brown--Traub
//!   (H. Cohen, *A Course in Computational Algebraic Number Theory*,
//!   Algorithm 3.3.7), equal to the determinant of the Sylvester matrix.
//! - [`gcd`]: the greatest common divisor, normalized to a positive leading
//!   coefficient, with content the gcd of the contents.  It is computed by the
//!   small-prime modular algorithm ([`gcd_modular`]) with
//!   [`gcd_primitive_remainder_sequence`] as fallback and test oracle.
//!
//! - [`rational_gcd`]: the monic gcd over `Q[x]`, computed by clearing
//!   denominators and calling [`gcd`].
//! - [`pseudo_division`] and [`rational_division_with_remainder`]: division
//!   with remainder over `Z` (pseudo) and over `Q` with one common
//!   denominator.
//!
//! # The modular gcd
//!
//! Write `A`, `B` for the primitive parts and `g = gcd(lc A, lc B)`.  For a
//! prime `p` dividing neither leading coefficient, the degree of
//! `gcd(A mod p, B mod p)` is at least the degree of `gcd(A, B)`.  The
//! images of least degree, scaled to leading coefficient `g mod p`, are
//! combined by the Chinese remainder theorem; whenever the symmetric
//! reconstruction `H` repeats, its primitive part is tested by exact
//! division of `A` and `B`.  A primitive common divisor `H'` of `A` and `B`
//! divides their gcd, so `deg H' <= deg gcd(A, B)`; with `deg H'` equal to
//! the least modular degree, which is at least `deg gcd(A, B)`, `H'` is the
//! gcd up to sign.  No result is returned without both exact divisions, so
//! unlucky primes or a premature reconstruction cost time, never
//! correctness.  The images stabilize once the modulus exceeds twice the
//! coefficient size of `g gcd(A, B) / lc gcd(A, B)`; after
//! [`MAX_MODULAR_GCD_PRIMES`] primes the primitive remainder sequence is used
//! instead.  FLINT's documentation served as a design reference only; no
//! FLINT code is used.

use crate::chinese_remainder::ChineseRemainderAccumulator;
use crate::modular_arithmetic::{
    bigint_residue_u64, inverse_modulo_prime, multiply_modulo_u64, subtract_modulo_u64,
};
use crate::primes::ValidatedPrime;
use crate::rational::{
    clear_big_rational_denominators_with_scale, gcd_bigint, reduced_big_rational,
};
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, Zero};

/// Largest number of primes the modular gcd uses before it falls back to
/// the primitive remainder sequence.
pub const MAX_MODULAR_GCD_PRIMES: usize = 256;

/// First prime bound of the modular gcd (primes are taken downwards from
/// here).
const MODULAR_GCD_PRIME_BOUND: u64 = (1 << 62) - 1;
// The modular gcd takes its primes from the cached stream of the
// multimodular elimination, which starts at the same bound.
const _: () =
    assert!(MODULAR_GCD_PRIME_BOUND == crate::multimodular_elimination::PRIME_UPPER_BOUND);

fn stripped(p: &[BigInt]) -> Vec<BigInt> {
    let mut out = p.to_vec();
    while out.last().is_some_and(Zero::is_zero) {
        out.pop();
    }
    out
}

fn degree(p: &[BigInt]) -> usize {
    p.len() - 1
}

/// The nonnegative gcd of the coefficients (`0` for the zero polynomial).
pub fn content(p: &[BigInt]) -> BigInt {
    let mut g = BigInt::zero();
    for c in p {
        g = gcd_bigint(&g, c);
        if g.is_one() {
            break;
        }
    }
    g
}

fn divide_exactly(p: &mut [BigInt], d: &BigInt) {
    if d.is_one() {
        return;
    }
    for c in p.iter_mut() {
        *c = &*c / d;
    }
}

/// `p / content(p)`, stripped (the zero polynomial stays zero).  The sign of
/// the leading coefficient is kept.
pub fn primitive_part(p: &[BigInt]) -> Vec<BigInt> {
    let mut out = stripped(p);
    if out.is_empty() {
        return out;
    }
    let c = content(&out);
    divide_exactly(&mut out, &c);
    out
}

/// The pseudo-remainder `R` with `lc(b)^(deg a - deg b + 1) a = Q b + R` and
/// `deg R < deg b`; `a` itself (stripped) when `deg a < deg b`.
///
/// # Panics
///
/// When `b` is the zero polynomial.
pub fn pseudo_remainder(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let a = stripped(a);
    let b = stripped(b);
    assert!(!b.is_empty(), "pseudo-remainder by the zero polynomial");
    if a.len() < b.len() {
        return a;
    }
    pseudo_remainder_stripped(&a, &b)
}

/// [`pseudo_remainder`] for stripped `a`, `b` with `deg a >= deg b`.
fn pseudo_remainder_stripped(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let db = degree(b);
    let lead = &b[db];
    let mut r = a.to_vec();
    let steps = a.len() - b.len() + 1;
    for step in 0..steps {
        let top = a.len() - 1 - step;
        let c = std::mem::take(&mut r[top]);
        for x in r[..top].iter_mut() {
            *x *= lead;
        }
        if !c.is_zero() {
            let shift = top - db;
            for (k, bk) in b[..db].iter().enumerate() {
                r[shift + k] -= &c * bk;
            }
        }
    }
    r.truncate(db);
    stripped(&r)
}

/// The quotient `q` with `a = q b` over the integers, or `None` when `b`
/// does not divide `a` in `Z[x]` (or `b` is zero and `a` is not).
pub fn exact_quotient(a: &[BigInt], b: &[BigInt]) -> Option<Vec<BigInt>> {
    let mut r = stripped(a);
    let b = stripped(b);
    if r.is_empty() {
        return Some(Vec::new());
    }
    if b.is_empty() || r.len() < b.len() {
        return None;
    }
    let db = degree(&b);
    let lead = &b[db];
    let mut q = vec![BigInt::zero(); r.len() - db];
    for top in (db..r.len()).rev() {
        if r[top].is_zero() {
            continue;
        }
        let (factor, remainder) = r[top].div_rem(lead);
        if !remainder.is_zero() {
            return None;
        }
        let shift = top - db;
        for (k, bk) in b.iter().enumerate() {
            r[shift + k] -= &factor * bk;
        }
        q[shift] = factor;
    }
    if r[..db].iter().all(Zero::is_zero) {
        Some(stripped(&q))
    } else {
        None
    }
}

/// The resultant `Res(a, b)` (the determinant of the Sylvester matrix; `0`
/// when either polynomial is zero, `1` for two nonzero constants), by the
/// subresultant algorithm (module documentation).
pub fn resultant(a: &[BigInt], b: &[BigInt]) -> BigInt {
    let (mut a, mut b) = (stripped(a), stripped(b));
    if a.is_empty() || b.is_empty() {
        return BigInt::zero();
    }
    let mut negate = false;
    if degree(&a) < degree(&b) {
        std::mem::swap(&mut a, &mut b);
        negate = degree(&a) % 2 == 1 && degree(&b) % 2 == 1;
    }
    let signed = |value: BigInt, negate: bool| if negate { -value } else { value };
    if degree(&b) == 0 {
        // Res(a, c) = c^(deg a).
        return signed(num_traits::pow(b[0].clone(), degree(&a)), negate);
    }
    let content_a = content(&a);
    let content_b = content(&b);
    divide_exactly(&mut a, &content_a);
    divide_exactly(&mut b, &content_b);
    let scale = num_traits::pow(content_a, degree(&b)) * num_traits::pow(content_b, degree(&a));
    let mut g = BigInt::one();
    let mut h = BigInt::one();
    loop {
        let (da, db) = (degree(&a), degree(&b));
        let delta = da - db;
        if da % 2 == 1 && db % 2 == 1 {
            negate = !negate;
        }
        let mut r = pseudo_remainder_stripped(&a, &b);
        if r.is_empty() {
            return BigInt::zero();
        }
        let divisor = &g * num_traits::pow(h.clone(), delta);
        divide_exactly(&mut r, &divisor);
        a = std::mem::replace(&mut b, r);
        g = a[degree(&a)].clone();
        h = match delta {
            0 => h,
            1 => g.clone(),
            _ => num_traits::pow(g.clone(), delta) / num_traits::pow(h, delta - 1),
        };
        if degree(&b) == 0 {
            let da = degree(&a);
            let last = num_traits::pow(b[0].clone(), da) / num_traits::pow(h, da - 1);
            return signed(scale * last, negate);
        }
    }
}

/// `p` with a positive leading coefficient (stripped input).
fn with_positive_leading_coefficient(mut p: Vec<BigInt>) -> Vec<BigInt> {
    if p.last().is_some_and(Signed::is_negative) {
        for c in p.iter_mut() {
            *c = -std::mem::take(c);
        }
    }
    p
}

/// The trivial cases of the gcd: a zero or constant argument.
fn gcd_trivial(a: &[BigInt], b: &[BigInt]) -> Option<Vec<BigInt>> {
    if a.is_empty() {
        return Some(with_positive_leading_coefficient(b.to_vec()));
    }
    if b.is_empty() {
        return Some(with_positive_leading_coefficient(a.to_vec()));
    }
    if a.len() == 1 || b.len() == 1 {
        return Some(vec![gcd_bigint(&content(a), &content(b))]);
    }
    None
}

/// The gcd by the primitive remainder sequence (normalization as for
/// [`gcd`]); the fallback and test oracle of [`gcd_modular`].
pub fn gcd_primitive_remainder_sequence(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let (a, b) = (stripped(a), stripped(b));
    if let Some(trivial) = gcd_trivial(&a, &b) {
        return trivial;
    }
    let c = gcd_bigint(&content(&a), &content(&b));
    let (mut a, mut b) = (primitive_part(&a), primitive_part(&b));
    if a.len() < b.len() {
        std::mem::swap(&mut a, &mut b);
    }
    while !b.is_empty() {
        let r = primitive_part(&pseudo_remainder_stripped(&a, &b));
        a = std::mem::replace(&mut b, r);
        if b.len() == 1 {
            return vec![c];
        }
    }
    let mut g = with_positive_leading_coefficient(a);
    for x in g.iter_mut() {
        *x *= &c;
    }
    g
}

/// The gcd modulo `p` of residue vectors (stripped, made monic); empty for
/// two zero polynomials.
fn gcd_modulo_prime(mut a: Vec<u64>, mut b: Vec<u64>, prime: ValidatedPrime) -> Vec<u64> {
    let p = prime.get();
    let strip = |v: &mut Vec<u64>| {
        while v.last() == Some(&0) {
            v.pop();
        }
    };
    strip(&mut a);
    strip(&mut b);
    while !b.is_empty() {
        // a <- a mod b.
        let lead_inverse =
            inverse_modulo_prime(*b.last().expect("nonempty"), prime).expect("unit modulo p");
        let db = b.len() - 1;
        while a.len() > db {
            let top = a.len() - 1;
            let factor = multiply_modulo_u64(a[top], lead_inverse, p);
            if factor != 0 {
                let shift = top - db;
                for (k, &bk) in b.iter().enumerate() {
                    a[shift + k] =
                        subtract_modulo_u64(a[shift + k], multiply_modulo_u64(factor, bk, p), p);
                }
            }
            a.pop();
            strip(&mut a);
        }
        std::mem::swap(&mut a, &mut b);
    }
    if let Some(&lead) = a.last() {
        let inverse = inverse_modulo_prime(lead, prime).expect("unit modulo p");
        for x in a.iter_mut() {
            *x = multiply_modulo_u64(*x, inverse, p);
        }
    }
    a
}

/// The gcd by the small-prime modular algorithm (module documentation),
/// falling back to [`gcd_primitive_remainder_sequence`] after
/// [`MAX_MODULAR_GCD_PRIMES`] primes.  Same normalization as [`gcd`].
pub fn gcd_modular(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let (a, b) = (stripped(a), stripped(b));
    if let Some(trivial) = gcd_trivial(&a, &b) {
        return trivial;
    }
    let c = gcd_bigint(&content(&a), &content(&b));
    let (a, b) = (primitive_part(&a), primitive_part(&b));
    let lead_gcd = gcd_bigint(&a[degree(&a)], &b[degree(&b)]);
    let mut best_degree = degree(&a).min(degree(&b)) + 1;
    let mut accumulator = ChineseRemainderAccumulator::new(0);
    let mut previous: Option<Vec<BigInt>> = None;
    // The descending primes below `MODULAR_GCD_PRIME_BOUND`, the first ones cached.
    for prime in crate::multimodular_elimination::word_primes().take(MAX_MODULAR_GCD_PRIMES) {
        let p = prime.get();
        let lead_a = bigint_residue_u64(&a[degree(&a)], p);
        let lead_b = bigint_residue_u64(&b[degree(&b)], p);
        if lead_a == 0 || lead_b == 0 {
            continue;
        }
        let image = gcd_modulo_prime(
            a.iter().map(|x| bigint_residue_u64(x, p)).collect(),
            b.iter().map(|x| bigint_residue_u64(x, p)).collect(),
            prime,
        );
        let image_degree = image.len() - 1;
        if image_degree == 0 {
            // deg gcd(A, B) <= 0: the primitive parts are coprime.
            return vec![c];
        }
        if image_degree > best_degree {
            continue;
        }
        let scale = bigint_residue_u64(&lead_gcd, p);
        let scaled: Vec<u64> = image
            .iter()
            .map(|&x| multiply_modulo_u64(x, scale, p))
            .collect();
        if image_degree < best_degree {
            best_degree = image_degree;
            accumulator = ChineseRemainderAccumulator::new(image.len());
            previous = None;
        }
        if accumulator.combine_prime(&scaled, prime).is_err() {
            continue;
        }
        let modulus = accumulator.modulus().clone();
        let reconstructed: Vec<BigInt> = accumulator
            .residues()
            .iter()
            .map(|r| {
                if r * 2 > modulus {
                    r - &modulus
                } else {
                    r.clone()
                }
            })
            .collect();
        if previous.as_ref() == Some(&reconstructed) {
            let candidate = with_positive_leading_coefficient(primitive_part(&reconstructed));
            if exact_quotient(&a, &candidate).is_some() && exact_quotient(&b, &candidate).is_some()
            {
                let mut g = candidate;
                for x in g.iter_mut() {
                    *x *= &c;
                }
                return g;
            }
        }
        previous = Some(reconstructed);
    }
    gcd_primitive_remainder_sequence(&a, &b)
        .into_iter()
        .map(|x| x * &c)
        .collect()
}

/// The greatest common divisor in `Z[x]`: its leading coefficient is
/// positive and its content is the gcd of the contents of `a` and `b`
/// (`gcd(a, 0) = ±a` normalized the same way; `gcd(0, 0) = 0`).
pub fn gcd(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    gcd_modular(a, b)
}

/// `p` scaled by the least common denominator of its coefficients and divided
/// by the content, as a stripped integer polynomial.
fn primitive_integer_part(p: &[BigRational]) -> Vec<BigInt> {
    let (_, scaled) = clear_big_rational_denominators_with_scale(p);
    primitive_part(&scaled)
}

/// The monic greatest common divisor in `Q[x]`, stripped.
///
/// Both inputs may carry trailing zeros.  The zero polynomial is the empty
/// vector: `gcd(a, 0)` is `a` made monic and `gcd(0, 0)` is empty.  The
/// computation clears denominators, takes the integer [`gcd`] of the
/// primitive parts (small-prime modular algorithm) and divides by the
/// leading coefficient, so it avoids the coefficient growth of a rational
/// Euclidean remainder sequence.
pub fn rational_gcd(a: &[BigRational], b: &[BigRational]) -> Vec<BigRational> {
    let g = gcd(&primitive_integer_part(a), &primitive_integer_part(b));
    let Some(lead) = g.last().cloned() else {
        return Vec::new();
    };
    g.into_iter()
        .map(|c| reduced_big_rational(c, lead.clone()))
        .collect()
}

/// The pseudo-quotient and pseudo-remainder `(Q, R)` with
/// `lc(b)^(deg a - deg b + 1) a = Q b + R` and `deg R < deg b` (both
/// stripped); `(0, a)` when `deg a < deg b`.
///
/// # Panics
///
/// When `b` is the zero polynomial.
pub fn pseudo_division(a: &[BigInt], b: &[BigInt]) -> (Vec<BigInt>, Vec<BigInt>) {
    let a = stripped(a);
    let b = stripped(b);
    assert!(!b.is_empty(), "pseudo-division by the zero polynomial");
    if a.len() < b.len() {
        return (Vec::new(), a);
    }
    let db = degree(&b);
    let lead = &b[db];
    let steps = a.len() - b.len() + 1;
    let mut r = a.clone();
    let mut q = vec![BigInt::zero(); steps];
    for step in 0..steps {
        let top = a.len() - 1 - step;
        let shift = top - db;
        let c = std::mem::take(&mut r[top]);
        // Invariant: lc^step a = Q_partial b + r, with Q_partial scaled along.
        for x in r[..top].iter_mut() {
            *x *= lead;
        }
        for x in q[shift + 1..].iter_mut() {
            *x *= lead;
        }
        if !c.is_zero() {
            for (k, bk) in b[..db].iter().enumerate() {
                r[shift + k] -= &c * bk;
            }
        }
        q[shift] = c;
    }
    r.truncate(db);
    (stripped(&q), stripped(&r))
}

/// `(A, d)` with `p = A / d`, `A` integral and `d > 0` the least common
/// multiple of the denominators (stripped `A`).
fn cleared(p: &[BigRational]) -> (Vec<BigInt>, BigInt) {
    let (d, integral) = clear_big_rational_denominators_with_scale(p);
    (stripped(&integral), d)
}

/// Division with remainder in `Q[x]`: `(q, r)` with `a = q b + r` and
/// `deg r < deg b`, both stripped (the zero polynomial is empty).
///
/// Denominators are cleared once (`a = A / d_a`, `b = B / d_b`), the integer
/// [`pseudo_division`] gives `L^(m+1) A = Q B + R` with `L = lc(B)`, and
/// `q = Q d_b / (L^(m+1) d_a)`, `r = R / (L^(m+1) d_a)`, each coefficient
/// reduced once; this avoids normalizing a rational at every step of the
/// long division.
///
/// # Panics
///
/// When `b` is the zero polynomial.
pub fn rational_division_with_remainder(
    a: &[BigRational],
    b: &[BigRational],
) -> (Vec<BigRational>, Vec<BigRational>) {
    let (big_a, da) = cleared(a);
    let (big_b, db) = cleared(b);
    assert!(!big_b.is_empty(), "division by the zero polynomial");
    if big_a.len() < big_b.len() {
        let mut r = a.to_vec();
        while r.last().is_some_and(Zero::is_zero) {
            r.pop();
        }
        return (Vec::new(), r);
    }
    let steps = big_a.len() - big_b.len() + 1;
    let lead = big_b.last().expect("nonzero").clone();
    let (q, r) = pseudo_division(&big_a, &big_b);
    let scale = num_traits::pow(lead, steps) * &da;
    let quotient = q
        .into_iter()
        .map(|c| reduced_big_rational(c * &db, scale.clone()))
        .collect();
    let remainder = r
        .into_iter()
        .map(|c| reduced_big_rational(c, scale.clone()))
        .collect();
    (quotient, remainder)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Stream(u64);

    impl Stream {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }

        fn below(&mut self, bound: u64) -> u64 {
            self.next() % bound
        }

        fn integer(&mut self, bits: u32) -> BigInt {
            if self.below(5) == 0 {
                return BigInt::zero();
            }
            let mut value = BigInt::zero();
            let mut remaining = bits;
            while remaining > 0 {
                let take = remaining.min(32);
                value = (value << take) + BigInt::from(self.next() >> (64 - take));
                remaining -= take;
            }
            if self.below(2) == 0 {
                -value
            } else {
                value
            }
        }

        fn polynomial(&mut self, degree: usize, bits: u32) -> Vec<BigInt> {
            let mut p: Vec<BigInt> = (0..=degree).map(|_| self.integer(bits)).collect();
            if p[degree].is_zero() {
                p[degree] = BigInt::from(1 + self.below(5));
            }
            p
        }
    }

    fn b(values: &[i64]) -> Vec<BigInt> {
        values.iter().map(|&v| BigInt::from(v)).collect()
    }

    fn mul(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![BigInt::zero(); a.len() + b.len() - 1];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                out[i + j] += x * y;
            }
        }
        stripped(&out)
    }

    #[test]
    fn basic_operations() {
        assert_eq!(content(&b(&[6, -9, 12])), BigInt::from(3));
        assert_eq!(content(&[]), BigInt::zero());
        assert_eq!(primitive_part(&b(&[6, -9, -12, 0])), b(&[2, -3, -4]));
        assert_eq!(pseudo_remainder(&b(&[1, 0, 1]), &b(&[1, 2])), b(&[5]));
        assert_eq!(pseudo_remainder(&b(&[1, 2]), &b(&[1, 0, 1])), b(&[1, 2]));
        assert_eq!(
            exact_quotient(&b(&[-1, 0, 1]), &b(&[1, 1])),
            Some(b(&[-1, 1]))
        );
        assert_eq!(exact_quotient(&b(&[1, 0, 1]), &b(&[1, 1])), None);
        assert_eq!(exact_quotient(&b(&[1, 0, 2]), &b(&[0, 2])), None);
        assert_eq!(exact_quotient(&[], &b(&[3])), Some(Vec::new()));
        assert_eq!(exact_quotient(&b(&[3]), &[]), None);
        assert_eq!(resultant(&b(&[2, -3, 1]), &b(&[-3, 1])), BigInt::from(2));
        assert_eq!(resultant(&b(&[5]), &b(&[-3])), BigInt::one());
        assert_eq!(resultant(&b(&[-1, 1]), &b(&[-1, 1])), BigInt::zero());
    }

    #[test]
    fn the_cached_prime_stream_is_the_descending_prime_stream() {
        let cached: Vec<u64> = crate::multimodular_elimination::word_primes()
            .take(MAX_MODULAR_GCD_PRIMES + 8)
            .map(ValidatedPrime::get)
            .collect();
        let direct: Vec<u64> = crate::primes::DescendingPrimes::new(MODULAR_GCD_PRIME_BOUND)
            .take(MAX_MODULAR_GCD_PRIMES + 8)
            .map(ValidatedPrime::get)
            .collect();
        assert_eq!(cached, direct);
    }

    #[test]
    fn gcd_normalization_and_trivial_cases() {
        assert_eq!(gcd(&[], &[]), Vec::<BigInt>::new());
        assert_eq!(gcd(&b(&[2, -4]), &[]), b(&[-2, 4]));
        assert_eq!(gcd(&b(&[6]), &b(&[4, 8])), b(&[2]));
        // (x - 1)(x + 2) and (x - 1)(3x + 5) with contents 4 and 6.
        let a = mul(&b(&[4]), &mul(&b(&[-1, 1]), &b(&[2, 1])));
        let c = mul(&b(&[-6]), &mul(&b(&[-1, 1]), &b(&[5, 3])));
        assert_eq!(gcd(&a, &c), b(&[-2, 2]));
        assert_eq!(gcd_primitive_remainder_sequence(&a, &c), b(&[-2, 2]));
    }

    #[test]
    fn modular_gcd_matches_the_primitive_remainder_sequence() {
        let mut stream = Stream(0x0067_6364);
        for round in 0..600 {
            let bits = [2, 10, 40, 100][round % 4];
            let common_degree = stream.below(5) as usize;
            let common = stream.polynomial(common_degree, bits);
            let a_degree = stream.below(7) as usize;
            let a = mul(&stream.polynomial(a_degree, bits), &common);
            let b_degree = stream.below(7) as usize;
            let mut c = mul(&stream.polynomial(b_degree, bits), &common);
            if round % 9 == 0 {
                c = mul(&c, &b(&[12]));
            }
            let fast = gcd_modular(&a, &c);
            let oracle = gcd_primitive_remainder_sequence(&a, &c);
            assert_eq!(fast, oracle, "a = {a:?}, c = {c:?}");
            assert!(exact_quotient(&a, &fast).is_some());
            assert!(exact_quotient(&c, &fast).is_some());
            // The common factor divides the gcd.
            if !common.is_empty() {
                assert!(exact_quotient(&fast, &primitive_part(&common)).is_some());
            }
        }
    }

    #[test]
    fn modular_gcd_with_leading_coefficients_divisible_by_small_primes() {
        // Leading coefficients sharing the large primes used first.
        let p = BigInt::from((1u64 << 62) - 57);
        let a = mul(&[BigInt::from(1), p.clone()], &b(&[3, 1, 2]));
        let c = mul(&[BigInt::from(-1), p.clone()], &b(&[3, 1, 2]));
        assert_eq!(gcd(&a, &c), gcd_primitive_remainder_sequence(&a, &c));
    }

    /// Timing (`cargo test --release -p exact-algebra -- --ignored
    /// integer_polynomial::tests::timing --nocapture`).
    #[test]
    #[ignore]
    fn timing_modular_against_remainder_sequence() {
        use std::time::Instant;
        let mut stream = Stream(5);
        for (degree, common_degree, bits) in [(10, 3, 16), (25, 5, 16), (50, 10, 16), (50, 10, 64)]
        {
            let common = stream.polynomial(common_degree, bits);
            let a = mul(&stream.polynomial(degree, bits), &common);
            let c = mul(&stream.polynomial(degree, bits), &common);
            let start = Instant::now();
            let fast = gcd_modular(&a, &c);
            let fast_time = start.elapsed().as_secs_f64();
            let start = Instant::now();
            let slow = gcd_primitive_remainder_sequence(&a, &c);
            let slow_time = start.elapsed().as_secs_f64();
            assert_eq!(fast, slow);
            println!(
                "degree {degree} + {common_degree}, {bits} bits: modular {fast_time:.4} s, \
                 remainder sequence {slow_time:.4} s"
            );
        }
    }

    fn q(values: &[i64]) -> Vec<BigRational> {
        values
            .iter()
            .map(|&v| BigRational::from_integer(BigInt::from(v)))
            .collect()
    }

    fn strip_q(mut p: Vec<BigRational>) -> Vec<BigRational> {
        while p.last().is_some_and(Zero::is_zero) {
            p.pop();
        }
        p
    }

    fn mul_q(a: &[BigRational], b: &[BigRational]) -> Vec<BigRational> {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![BigRational::zero(); a.len() + b.len() - 1];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                out[i + j] += x * y;
            }
        }
        strip_q(out)
    }

    /// Plain Euclidean algorithm over `Q`, monic and stripped.
    fn euclid_oracle(a: &[BigRational], b: &[BigRational]) -> Vec<BigRational> {
        let mut x = strip_q(a.to_vec());
        let mut y = strip_q(b.to_vec());
        while !y.is_empty() {
            let lead = y.last().unwrap().clone();
            let mut r = x.clone();
            while r.len() >= y.len() {
                let factor = r.last().unwrap() / &lead;
                let shift = r.len() - y.len();
                for (i, c) in y.iter().enumerate() {
                    r[shift + i] -= &factor * c;
                }
                r = strip_q(r);
                if r.is_empty() {
                    break;
                }
            }
            x = y;
            y = r;
        }
        match x.last().cloned() {
            Some(lead) => x.into_iter().map(|c| c / &lead).collect(),
            None => x,
        }
    }

    fn random_rational_polynomial(
        stream: &mut Stream,
        degree: usize,
        bits: u32,
    ) -> Vec<BigRational> {
        let mut p: Vec<BigRational> = stream
            .polynomial(degree, bits)
            .into_iter()
            .map(|c| BigRational::new(c, BigInt::from(1 + stream.below(12))))
            .collect();
        if stream.below(4) == 0 {
            p.push(BigRational::zero()); // trailing zero
        }
        p
    }

    #[test]
    fn rational_gcd_edge_cases() {
        assert!(rational_gcd(&[], &[]).is_empty());
        assert!(rational_gcd(&q(&[0, 0]), &q(&[0])).is_empty());
        assert_eq!(rational_gcd(&q(&[3]), &[]), q(&[1]));
        assert_eq!(rational_gcd(&q(&[0, 0, -4, 0]), &[]), q(&[0, 0, 1]));
        assert_eq!(rational_gcd(&q(&[2, 4]), &q(&[5])), q(&[1]));
        // (x - 1)(x - 2) and (x - 1)(x - 3)
        assert_eq!(rational_gcd(&q(&[2, -3, 1]), &q(&[3, -4, 1])), q(&[-1, 1]));
        let half = BigRational::new(BigInt::from(1), BigInt::from(2));
        assert_eq!(
            rational_gcd(&[half.clone(), half.clone()], &q(&[0, 7, 7])),
            q(&[1, 1])
        );
    }

    #[test]
    fn rational_gcd_matches_plain_euclid() {
        let mut stream = Stream(77);
        for round in 0..120 {
            let (da, db, dc) = (
                stream.below(8) as usize,
                stream.below(8) as usize,
                stream.below(5) as usize,
            );
            let bits = [4, 16, 70][round % 3];
            let common = random_rational_polynomial(&mut stream, dc, bits);
            let a = mul_q(&random_rational_polynomial(&mut stream, da, bits), &common);
            let c = mul_q(&random_rational_polynomial(&mut stream, db, bits), &common);
            assert_eq!(rational_gcd(&a, &c), euclid_oracle(&a, &c), "round {round}");
            assert_eq!(rational_gcd(&a, &[]), euclid_oracle(&a, &[]));
            assert_eq!(rational_gcd(&a, &c), rational_gcd(&c, &a));
        }
    }

    fn rational_long_division(
        a: &[BigRational],
        b: &[BigRational],
    ) -> (Vec<BigRational>, Vec<BigRational>) {
        let mut r = strip_q(a.to_vec());
        let b = strip_q(b.to_vec());
        if r.len() < b.len() {
            return (Vec::new(), r);
        }
        let db = b.len() - 1;
        let mut q = vec![BigRational::zero(); r.len() - db];
        while r.len() > db {
            let top = r.len() - 1;
            let c = &r[top] / &b[db];
            let shift = top - db;
            for (k, bk) in b.iter().enumerate() {
                r[shift + k] -= &c * bk;
            }
            q[shift] = c;
            r.pop();
            r = strip_q(r);
        }
        (strip_q(q), r)
    }

    #[test]
    fn pseudo_and_rational_division_match_long_division() {
        let mut stream = Stream(0x0064_6976);
        for round in 0..800 {
            let bits = [3, 20, 90][round % 3];
            let a_degree = stream.below(12) as usize;
            let b_degree = stream.below(8) as usize;
            let a = stream.polynomial(a_degree, bits);
            let b = stream.polynomial(b_degree, bits);
            // Pseudo-division identity over Z.
            let (q, r) = pseudo_division(&a, &b);
            if a.len() >= b.len() {
                let power = num_traits::pow(b[b.len() - 1].clone(), a.len() - b.len() + 1);
                let left: Vec<BigInt> = a.iter().map(|x| x * &power).collect();
                let mut right = mul(&q, &b);
                right.resize(right.len().max(r.len()), BigInt::zero());
                for (k, x) in r.iter().enumerate() {
                    right[k] += x;
                }
                assert_eq!(stripped(&left), stripped(&right));
            }
            assert!(r.len() < b.len());
            // Rational division with denominators.
            let denominators = [1i64, 2, 3, 7, 12];
            let to_q = |p: &[BigInt], salt: usize| -> Vec<BigRational> {
                p.iter()
                    .enumerate()
                    .map(|(k, c)| {
                        BigRational::new(c.clone(), BigInt::from(denominators[(k + salt) % 5]))
                    })
                    .collect()
            };
            let qa = to_q(&a, round);
            let qb = to_q(&b, round + 1);
            assert_eq!(
                rational_division_with_remainder(&qa, &qb),
                rational_long_division(&qa, &qb),
                "round {round}"
            );
        }
    }

    /// Timing (`cargo test --release -p exact-algebra -- --ignored
    /// integer_polynomial::tests::timing_division --nocapture`).
    #[test]
    #[ignore]
    fn timing_division() {
        use std::time::Instant;
        let mut stream = Stream(9);
        for (a_degree, b_degree, bits) in [(50, 25, 64), (100, 50, 64), (100, 50, 256)] {
            let to_q = |p: Vec<BigInt>| -> Vec<BigRational> {
                p.into_iter()
                    .map(|c| BigRational::new(c, BigInt::from(3)))
                    .collect()
            };
            let a = to_q(stream.polynomial(a_degree, bits));
            let b = to_q(stream.polynomial(b_degree, bits));
            let start = Instant::now();
            let fast = rational_division_with_remainder(&a, &b);
            let fast_time = start.elapsed().as_secs_f64();
            let start = Instant::now();
            let slow = rational_long_division(&a, &b);
            let slow_time = start.elapsed().as_secs_f64();
            assert_eq!(fast, slow);
            println!(
                "{a_degree}/{b_degree}, {bits} bits: pseudo-division {fast_time:.4} s, \
                 rational long division {slow_time:.4} s"
            );
        }
    }
}
