//! Greatest common divisors for the rational normalization.
//!
//! Word-size operands use the binary (Stein) algorithm on `u64` or `u128`
//! without allocation.  Arbitrary-precision operands first reduce modulo a
//! word-size operand when one of them fits in 64 bits, and otherwise use
//! Lehmer's algorithm (Knuth, TAOCP vol. 2, Algorithm 4.5.2L) with 62-bit
//! leading digits until both operands fit in 128 bits.

use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{ToPrimitive, Zero};
use std::cmp::Ordering;

/// The greatest common divisor of two machine words; `gcd(0, 0) = 0`.
#[inline]
pub(super) fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    if a == 0 {
        return b;
    }
    if b == 0 {
        return a;
    }
    if a == 1 || b == 1 {
        return 1;
    }
    let shift = (a | b).trailing_zeros();
    a >>= a.trailing_zeros();
    loop {
        b >>= b.trailing_zeros();
        if a > b {
            std::mem::swap(&mut a, &mut b);
        }
        b -= a;
        if b == 0 {
            return a << shift;
        }
    }
}

/// The greatest common divisor of two double words; `gcd(0, 0) = 0`.
pub(super) fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    if let (Ok(a), Ok(b)) = (u64::try_from(a), u64::try_from(b)) {
        return u128::from(gcd_u64(a, b));
    }
    if a == 0 {
        return b;
    }
    if b == 0 {
        return a;
    }
    let shift = (a | b).trailing_zeros();
    a >>= a.trailing_zeros();
    loop {
        b >>= b.trailing_zeros();
        if a > b {
            std::mem::swap(&mut a, &mut b);
        }
        b -= a;
        if b == 0 {
            return a << shift;
        }
        if let (Ok(small_a), Ok(small_b)) = (u64::try_from(a), u64::try_from(b)) {
            return u128::from(gcd_u64(small_a, small_b)) << shift;
        }
    }
}

/// `value mod modulus` for a nonzero word-size modulus, without allocation.
#[inline]
pub(super) fn remainder_u64(value: &BigUint, modulus: u64) -> u64 {
    let modulus = u128::from(modulus);
    value
        .iter_u64_digits()
        .rev()
        .fold(0u64, |remainder, digit| {
            (((u128::from(remainder)) << 64 | u128::from(digit)) % modulus) as u64
        })
}

/// The nonnegative greatest common divisor of two arbitrary-precision
/// integers; `gcd(0, 0) = 0`.
///
/// Returns the same value as `num_integer::Integer::gcd`, faster: operands
/// that fit in 64 or 128 bits use native binary gcd, a large operand is first
/// reduced modulo a word-size one, and larger pairs use Lehmer's algorithm
/// with word-size quotient sequences.
///
/// ```
/// use exact_algebra::rational::gcd_bigint;
/// use num_bigint::BigInt;
///
/// let a = BigInt::from(2).pow(200) * 3;
/// let b = BigInt::from(-6).pow(70);
/// assert_eq!(gcd_bigint(&a, &b), BigInt::from(2).pow(70) * 3);
/// ```
pub fn gcd_bigint(a: &BigInt, b: &BigInt) -> BigInt {
    BigInt::from_biguint(Sign::Plus, gcd_biguint(a.magnitude(), b.magnitude()))
}

/// [`gcd_bigint`] on magnitudes.
pub(super) fn gcd_biguint(a: &BigUint, b: &BigUint) -> BigUint {
    match (a.to_u64(), b.to_u64()) {
        (Some(a), Some(b)) => BigUint::from(gcd_u64(a, b)),
        (Some(small), None) | (None, Some(small)) => {
            let large = if a.to_u64().is_some() { b } else { a };
            if small == 0 {
                return large.clone();
            }
            BigUint::from(gcd_u64(small, remainder_u64(large, small)))
        }
        (None, None) => match a.cmp(b) {
            Ordering::Less => lehmer_gcd(b.clone(), a.clone()),
            _ => lehmer_gcd(a.clone(), b.clone()),
        },
    }
}

/// Lehmer's gcd with `a >= b`.
fn lehmer_gcd(mut a: BigUint, mut b: BigUint) -> BigUint {
    loop {
        debug_assert!(a >= b);
        if b.is_zero() {
            return a;
        }
        if let Some(small) = b.to_u64() {
            return BigUint::from(gcd_u64(small, remainder_u64(&a, small)));
        }
        if let (Some(large), Some(small)) = (a.to_u128(), b.to_u128()) {
            return BigUint::from(gcd_u128(large, small));
        }
        let shift = a.bits() - 62;
        let leading_a = (&a >> shift).to_i64().unwrap_or(0);
        let leading_b = (&b >> shift).to_i64().unwrap_or(0);
        let [ca, cb, cc, cd] = lehmer_cofactors(leading_a, leading_b);
        if cb == 0 {
            let remainder = &a % &b;
            a = std::mem::replace(&mut b, remainder);
            continue;
        }
        let (signed_a, signed_b) = (
            BigInt::from_biguint(Sign::Plus, a),
            BigInt::from_biguint(Sign::Plus, b),
        );
        let next_a = (&signed_a * ca + &signed_b * cb).into_parts().1;
        let next_b = (&signed_a * cc + &signed_b * cd).into_parts().1;
        // The cofactor matrix is unimodular, so the gcd is unchanged; the
        // quotient test guarantees progress, which is checked anyway.
        let (next_a, next_b) = if next_a >= next_b {
            (next_a, next_b)
        } else {
            (next_b, next_a)
        };
        if next_a >= *signed_a.magnitude() {
            let (a_magnitude, b_magnitude) = (signed_a.into_parts().1, signed_b.into_parts().1);
            let remainder = &a_magnitude % &b_magnitude;
            a = b_magnitude;
            b = remainder;
        } else {
            a = next_a;
            b = next_b;
        }
    }
}

/// The cofactors `[A, B, C, D]` of the longest quotient sequence that the
/// leading digits `x >= y` (below `2^62`) determine (Knuth's Algorithm L).
fn lehmer_cofactors(mut x: i64, mut y: i64) -> [i64; 4] {
    let (mut ca, mut cb, mut cc, mut cd) = (1i64, 0i64, 0i64, 1i64);
    while let (Some(first_divisor), Some(second_divisor)) = (y.checked_add(cc), y.checked_add(cd)) {
        let (Some(first_dividend), Some(second_dividend)) = (x.checked_add(ca), x.checked_add(cb))
        else {
            break;
        };
        if first_divisor <= 0 || second_divisor <= 0 || first_dividend < 0 || second_dividend < 0 {
            break;
        }
        let quotient = first_dividend / first_divisor;
        if quotient != second_dividend / second_divisor {
            break;
        }
        let next = (
            quotient.checked_mul(cc).and_then(|p| ca.checked_sub(p)),
            quotient.checked_mul(cd).and_then(|p| cb.checked_sub(p)),
            quotient.checked_mul(y).and_then(|p| x.checked_sub(p)),
        );
        let (Some(next_c), Some(next_d), Some(next_y)) = next else {
            break;
        };
        (ca, cc) = (cc, next_c);
        (cb, cd) = (cd, next_d);
        (x, y) = (y, next_y);
    }
    [ca, cb, cc, cd]
}
