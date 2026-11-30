//! Overflow-safe word-size residue arithmetic.
//!
//! Arithmetic arguments are canonical residues in `0..modulus`, with nonzero
//! modulus. Prime-specific inversion uses a validated prime at public boundaries.

use crate::primes::ValidatedPrime;
use num_bigint::{BigInt, Sign};

/// Multiply canonical residues modulo a nonzero modulus, widening when needed.
///
/// # Panics
///
/// May panic if `modulus` is zero or an argument is not a canonical residue.
#[inline]
pub fn multiply_modulo_u64(a: u64, b: u64, modulus: u64) -> u64 {
    if modulus <= u32::MAX as u64 {
        return (a * b) % modulus;
    }
    ((a as u128 * b as u128) % modulus as u128) as u64
}

/// Subtract canonical residues modulo a nonzero modulus.
///
/// # Panics
///
/// May panic if `modulus` is zero or an argument is not a canonical residue.
#[inline]
pub fn subtract_modulo_u64(a: u64, b: u64, modulus: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        modulus - (b - a)
    }
}

/// Add canonical residues modulo a nonzero modulus without overflow.
///
/// # Panics
///
/// May panic if `modulus` is zero or an argument is not a canonical residue.
#[inline]
pub fn add_modulo_u64(a: u64, b: u64, modulus: u64) -> u64 {
    let (sum, overflow) = a.overflowing_add(b);
    if overflow {
        ((a as u128 + b as u128) % modulus as u128) as u64
    } else if sum >= modulus {
        sum - modulus
    } else {
        sum
    }
}

/// Raise a canonical residue to a nonnegative power modulo a nonzero modulus.
///
/// # Panics
///
/// Panics if `modulus` is zero.
#[inline]
pub fn power_modulo_u64(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
    let mut result = 1u64 % modulus;
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = multiply_modulo_u64(result, base, modulus);
        }
        base = multiply_modulo_u64(base, base, modulus);
        exponent >>= 1;
    }
    result
}

/// Invert a canonical residue modulo an assumed prime, or return `None` for zero.
/// Prefer [`ValidatedPrime::inverse`] at checked public boundaries.
///
/// # Panics
///
/// May panic if `prime < 2` and `value` is nonzero.
#[inline]
pub fn inverse_modulo_assumed_prime(value: u64, prime: u64) -> Option<u64> {
    (value != 0).then(|| power_modulo_u64(value, prime - 2, prime))
}

/// Reduce a signed machine integer modulo a nonzero modulus.
///
/// # Panics
///
/// Panics if `modulus` is zero.
#[inline]
pub fn signed_residue_u64(value: i64, modulus: u64) -> u64 {
    (i128::from(value).rem_euclid(i128::from(modulus))) as u64
}

/// Reduce an arbitrary integer to a word-size canonical residue.
///
/// # Panics
///
/// Panics if `modulus` is zero.
#[inline]
pub fn bigint_residue_u64(value: &BigInt, modulus: u64) -> u64 {
    assert_ne!(modulus, 0, "modulus must be nonzero");
    let wide_modulus = u128::from(modulus);
    let magnitude = value
        .magnitude()
        .iter_u64_digits()
        .rev()
        .fold(0u128, |acc, digit| {
            ((acc << 64) | u128::from(digit)) % wide_modulus
        }) as u64;
    if value.sign() == Sign::Minus && magnitude != 0 {
        modulus - magnitude
    } else {
        magnitude
    }
}

/// Invert a residue using a validated prime; inputs are reduced first.
#[inline]
pub fn inverse_modulo_prime(value: u64, prime: ValidatedPrime) -> Option<u64> {
    inverse_modulo_assumed_prime(value % prime.get(), prime.get())
}

/// A word-size modulus with precomputed Barrett constants for fast reduction.
///
/// Residues are canonical `u64` values in `0..modulus`. Products are reduced
/// with multiplications by a precomputed reciprocal and a bounded number of
/// correction steps; no `u128` division occurs outside construction. All
/// moduli `2 <= modulus <= u64::MAX` are supported (inversion needs the modulus
/// to be prime, or at least the argument to be coprime to it).
///
/// Arguments to [`add`](Self::add), [`sub`](Self::sub), [`mul`](Self::mul),
/// [`neg`](Self::neg) and the dot products must be canonical residues; use
/// one of the `reduce_*` methods ([`reduce_u64`](Self::reduce_u64),
/// [`reduce_i64`](Self::reduce_i64), [`reduce_bigint`](Self::reduce_bigint))
/// first otherwise.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PrimeField64 {
    modulus: u64,
    /// `floor((2^128 - 1) / modulus)`, used for 128-bit operands.
    reciprocal: u128,
    /// `floor((2^64 - 1) / modulus)`, used when `modulus < 2^32`.
    small_reciprocal: u64,
    /// Number of products `(modulus - 1)^2` that fit in a `u128` accumulator.
    dot_block: usize,
}

impl PrimeField64 {
    /// Build the context for a validated prime.
    #[inline]
    pub fn new(prime: ValidatedPrime) -> Self {
        Self::from_modulus(prime.get())
    }

    /// Build the context for a modulus that the caller asserts is prime.
    ///
    /// Reduction, addition, subtraction and multiplication are correct for any
    /// modulus; only [`inverse`](Self::inverse) and [`pow`](Self::pow)
    /// semantics assume primality.
    ///
    /// # Panics
    ///
    /// Panics if `modulus < 2`.
    #[inline]
    pub fn from_modulus(modulus: u64) -> Self {
        assert!(modulus >= 2, "modulus must be at least 2");
        let maximum = u128::from(modulus - 1);
        let block = u128::MAX / (maximum * maximum);
        Self {
            modulus,
            reciprocal: u128::MAX / u128::from(modulus),
            small_reciprocal: u64::MAX / modulus,
            dot_block: usize::try_from(block).unwrap_or(usize::MAX),
        }
    }

    /// The modulus.
    #[inline]
    pub const fn modulus(&self) -> u64 {
        self.modulus
    }

    /// Reduce an arbitrary `u128` to a canonical residue.
    #[inline]
    pub fn reduce_u128(&self, value: u128) -> u64 {
        let m = u128::from(self.modulus);
        // Underestimate of floor(value / m) by schoolbook high product.
        let (x_hi, x_lo) = ((value >> 64) as u64, value as u64);
        let (r_hi, r_lo) = ((self.reciprocal >> 64) as u64, self.reciprocal as u64);
        let low_high = (u128::from(x_lo) * u128::from(r_hi)) >> 64;
        let high_low = (u128::from(x_hi) * u128::from(r_lo)) >> 64;
        let cross = low_high + high_low + u128::from(x_hi) * u128::from(r_hi);
        let mut remainder = value - cross * m;
        while remainder >= m {
            remainder -= m;
        }
        remainder as u64
    }

    /// Reduce a `u64` to a canonical residue.
    #[inline]
    pub fn reduce_u64(&self, value: u64) -> u64 {
        let quotient = ((u128::from(value) * u128::from(self.small_reciprocal)) >> 64) as u64;
        let mut remainder = value - quotient * self.modulus;
        while remainder >= self.modulus {
            remainder -= self.modulus;
        }
        remainder
    }

    /// Reduce a signed machine integer to a canonical residue.
    #[inline]
    pub fn reduce_i64(&self, value: i64) -> u64 {
        let magnitude = self.reduce_u64(value.unsigned_abs());
        if value < 0 {
            self.neg(magnitude)
        } else {
            magnitude
        }
    }

    /// Reduce an arbitrary integer to a canonical residue.
    pub fn reduce_bigint(&self, value: &BigInt) -> u64 {
        let magnitude = value
            .magnitude()
            .iter_u64_digits()
            .rev()
            .fold(0u64, |acc, digit| {
                self.reduce_u128((u128::from(acc) << 64) | u128::from(digit))
            });
        if value.sign() == Sign::Minus {
            self.neg(magnitude)
        } else {
            magnitude
        }
    }

    /// Reduce a slice of integers to canonical residues.
    pub fn reduce_bigints(&self, values: &[BigInt]) -> Vec<u64> {
        values
            .iter()
            .map(|value| self.reduce_bigint(value))
            .collect()
    }

    /// Add canonical residues.
    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        let (sum, overflow) = a.overflowing_add(b);
        if overflow || sum >= self.modulus {
            sum.wrapping_sub(self.modulus)
        } else {
            sum
        }
    }

    /// Subtract canonical residues.
    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            self.modulus - (b - a)
        }
    }

    /// Negate a canonical residue.
    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.modulus - a
        }
    }

    /// Multiply canonical residues.
    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        if self.modulus <= u64::from(u32::MAX) {
            self.reduce_u64(a * b)
        } else {
            self.reduce_u128(u128::from(a) * u128::from(b))
        }
    }

    /// Compute `a + b * c` for canonical residues.
    #[inline]
    pub fn mul_add(&self, a: u64, b: u64, c: u64) -> u64 {
        self.add(a, self.mul(b, c))
    }

    /// Compute `a - b * c` for canonical residues.
    #[inline]
    pub fn sub_mul(&self, a: u64, b: u64, c: u64) -> u64 {
        self.sub(a, self.mul(b, c))
    }

    /// Compute `a * b - c * d` for canonical residues with a single reduction.
    ///
    /// Both products are formed unreduced; their difference (a non-negative
    /// value below `2^128`, negated afterwards when the second product is
    /// larger) is reduced once. This costs one Barrett reduction instead of the
    /// three of `sub(mul(a, b), mul(c, d))`.
    #[inline]
    pub fn mul_sub_mul(&self, a: u64, b: u64, c: u64, d: u64) -> u64 {
        if self.modulus <= u64::from(u32::MAX) {
            let (left, right) = (a * b, c * d);
            if left >= right {
                self.reduce_u64(left - right)
            } else {
                self.neg(self.reduce_u64(right - left))
            }
        } else {
            let (left, right) = (u128::from(a) * u128::from(b), u128::from(c) * u128::from(d));
            if left >= right {
                self.reduce_u128(left - right)
            } else {
                self.neg(self.reduce_u128(right - left))
            }
        }
    }

    /// Raise a canonical residue to a power.
    pub fn pow(&self, mut base: u64, mut exponent: u64) -> u64 {
        let mut result = 1 % self.modulus;
        while exponent > 0 {
            if exponent & 1 == 1 {
                result = self.mul(result, base);
            }
            base = self.mul(base, base);
            exponent >>= 1;
        }
        result
    }

    /// Invert a canonical residue by the extended Euclidean algorithm.
    ///
    /// Returns `None` when the residue is not invertible (zero for a prime).
    pub fn inverse(&self, value: u64) -> Option<u64> {
        let (mut r0, mut r1) = (i128::from(self.modulus), i128::from(value % self.modulus));
        let (mut t0, mut t1) = (0i128, 1i128);
        while r1 != 0 {
            let q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q * t1);
        }
        (r0 == 1).then(|| t0.rem_euclid(i128::from(self.modulus)) as u64)
    }

    /// Dot product of canonical residue slices with delayed reduction.
    ///
    /// Unreduced `u128` products are accumulated in blocks that provably cannot
    /// overflow, and each block is reduced once. Extra elements of the longer
    /// slice are ignored.
    pub fn dot(&self, left: &[u64], right: &[u64]) -> u64 {
        let mut total = 0u64;
        for (l, r) in left
            .chunks(self.dot_block)
            .zip(right.chunks(self.dot_block))
        {
            let sum: u128 = l
                .iter()
                .zip(r)
                .map(|(&a, &b)| u128::from(a) * u128::from(b))
                .sum();
            total = self.add(total, self.reduce_u128(sum));
        }
        total
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_integer::Integer;
    use num_traits::ToPrimitive;

    #[test]
    fn digit_reduction_matches_bigint_floor_remainders() {
        let mut seed = 0x63af_9814_28bc_aa31u64;
        for modulus in [
            1,
            2,
            101,
            1_000_000_007,
            1u64 << 63,
            u64::MAX - 58,
            u64::MAX,
        ] {
            for words in 0..=12 {
                let mut value = BigInt::from(0);
                for _ in 0..words {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    value = (value << 64usize) + BigInt::from(seed);
                }
                for value in [value.clone(), -value] {
                    assert_eq!(
                        bigint_residue_u64(&value, modulus),
                        value.mod_floor(&BigInt::from(modulus)).to_u64().unwrap()
                    );
                }
            }
        }
    }
    #[test]
    fn arithmetic_near_word_limit() {
        assert_eq!(power_modulo_u64(0, 0, 1), 0);
        let p = 18_446_744_073_709_551_557;
        assert_eq!(add_modulo_u64(p - 1, p - 1, p), p - 2);
        assert_eq!(multiply_modulo_u64(p - 1, p - 1, p), 1);
        assert_eq!(subtract_modulo_u64(0, p - 1, p), 1);
        assert_eq!(signed_residue_u64(i64::MIN, p), p - (1u64 << 63));
        assert_eq!(bigint_residue_u64(&BigInt::from(-1), p), p - 1);
        assert_eq!(
            inverse_modulo_prime(0, ValidatedPrime::new(p).unwrap()),
            None
        );
        assert_eq!(
            inverse_modulo_prime(p + 1, ValidatedPrime::new(p).unwrap()),
            Some(1)
        );
    }

    fn naive_mul(a: u64, b: u64, m: u64) -> u64 {
        ((a as u128 * b as u128) % m as u128) as u64
    }

    #[test]
    fn prime_field_exhaustive_for_small_primes() {
        for m in 2u64..256 {
            if !crate::primes::is_prime_u64(m) {
                continue;
            }
            let f = PrimeField64::from_modulus(m);
            for a in 0..m {
                assert_eq!(f.neg(a), (m - a) % m);
                assert_eq!(f.reduce_u64(a + 3 * m), a);
                assert_eq!(f.reduce_i64(-(a as i64)), (m - a) % m);
                for b in 0..m {
                    assert_eq!(f.add(a, b), (a + b) % m);
                    assert_eq!(f.sub(a, b), (a + m - b) % m);
                    assert_eq!(f.mul(a, b), a * b % m);
                }
                if a != 0 {
                    assert_eq!(f.mul(a, f.inverse(a).unwrap()), 1);
                    assert_eq!(f.pow(a, m - 2), f.inverse(a).unwrap());
                } else {
                    assert_eq!(f.inverse(a), None);
                }
            }
        }
    }

    fn naive_mul_sub_mul(a: u64, b: u64, c: u64, d: u64, modulus: u64) -> u64 {
        let m = u128::from(modulus);
        let left = u128::from(a) * u128::from(b) % m;
        let right = u128::from(c) * u128::from(d) % m;
        ((left + m - right) % m) as u64
    }

    #[test]
    fn mul_sub_mul_exhaustive_for_tiny_moduli() {
        for modulus in 2u64..=13 {
            let field = PrimeField64::from_modulus(modulus);
            for a in 0..modulus {
                for b in 0..modulus {
                    for c in 0..modulus {
                        for d in 0..modulus {
                            assert_eq!(
                                field.mul_sub_mul(a, b, c, d),
                                naive_mul_sub_mul(a, b, c, d, modulus)
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn mul_sub_mul_matches_naive_for_seeded_values_and_edges() {
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let moduli = [
            (1u64 << 31) - 1,
            u64::from(u32::MAX),
            (1u64 << 32) + 15,
            (1u64 << 61) - 1,
            (1u64 << 62) - 57,
            (1u64 << 63) - 25,
            u64::MAX - 58,
            u64::MAX,
        ];
        for modulus in moduli {
            let field = PrimeField64::from_modulus(modulus);
            let edges = [0, 1, 2, modulus / 2, modulus - 2, modulus - 1];
            for &a in &edges {
                for &b in &edges {
                    for &c in &edges {
                        for &d in &edges {
                            assert_eq!(
                                field.mul_sub_mul(a, b, c, d),
                                naive_mul_sub_mul(a, b, c, d, modulus),
                                "modulus {modulus}: {a} {b} {c} {d}"
                            );
                        }
                    }
                }
            }
            for _ in 0..20_000 {
                let [a, b, c, d] = [(); 4].map(|()| next() % modulus);
                assert_eq!(
                    field.mul_sub_mul(a, b, c, d),
                    naive_mul_sub_mul(a, b, c, d, modulus)
                );
            }
        }
    }

    #[test]
    fn prime_field_random_large_moduli_match_naive() {
        let mut seed = 0x1234_5678_9abc_def1u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let moduli = [
            2_147_483_647u64,
            4_294_967_291,
            4_294_967_311,
            (1u64 << 62) - 57,
            (1u64 << 63) - 25,
            (1u64 << 63) + 29,
            18_446_744_073_709_551_557,
            u64::MAX, // not prime: reduction and multiplication are still exact
            1u64 << 63,
        ];
        for m in moduli {
            let f = PrimeField64::from_modulus(m);
            let edge = [0, 1, 2, m / 2, m - 2, m - 1];
            let mut values: Vec<u64> = edge.to_vec();
            values.extend((0..200).map(|_| next() % m));
            for &a in &values {
                for &b in values.iter().take(60) {
                    assert_eq!(f.mul(a, b), naive_mul(a, b, m), "{a} {b} {m}");
                    assert_eq!(f.add(a, b), ((a as u128 + b as u128) % m as u128) as u64);
                    assert_eq!(
                        f.sub(a, b),
                        ((a as u128 + m as u128 - b as u128) % m as u128) as u64
                    );
                }
                assert_eq!(f.reduce_u64(a), a);
                if a != 0 {
                    if let Some(inv) = f.inverse(a) {
                        assert_eq!(f.mul(a, inv), 1);
                    }
                }
            }
            for _ in 0..500 {
                let x = ((next() as u128) << 64) | next() as u128;
                assert_eq!(f.reduce_u128(x), (x % m as u128) as u64);
                let y = next();
                assert_eq!(f.reduce_u64(y), y % m);
                let s = y as i64;
                assert_eq!(f.reduce_i64(s), signed_residue_u64(s, m));
            }
            for x in [
                u128::MAX,
                u128::MAX - 1,
                0,
                m as u128,
                (m as u128) * (m as u128 - 1),
            ] {
                assert_eq!(f.reduce_u128(x), (x % m as u128) as u64);
            }
            assert_eq!(f.reduce_i64(i64::MIN), signed_residue_u64(i64::MIN, m));
            assert_eq!(f.reduce_u64(u64::MAX), u64::MAX % m);
            // Dot products, long enough to cross several delay blocks for small moduli.
            for len in [0usize, 1, 5, 300] {
                let l: Vec<u64> = (0..len)
                    .map(|i| if i % 7 == 0 { m - 1 } else { next() % m })
                    .collect();
                let r: Vec<u64> = (0..len)
                    .map(|i| if i % 5 == 0 { m - 1 } else { next() % m })
                    .collect();
                let expected = l.iter().zip(&r).fold(0u128, |acc, (&a, &b)| {
                    (acc + a as u128 * b as u128 % m as u128) % m as u128
                }) as u64;
                assert_eq!(f.dot(&l, &r), expected);
            }
            // BigInt reduction.
            let mut v = BigInt::from(0);
            for _ in 0..6 {
                v = (v << 64usize) + BigInt::from(next());
                for w in [v.clone(), -v.clone()] {
                    assert_eq!(f.reduce_bigint(&w), bigint_residue_u64(&w, m));
                }
            }
        }
    }
    #[test]
    fn prime_field_pow_matches_free_function() {
        let m = 18_446_744_073_709_551_557u64;
        let f = PrimeField64::from_modulus(m);
        for (b, e) in [(2u64, 1000u64), (m - 1, 12345), (7, m - 2), (0, 0)] {
            assert_eq!(f.pow(b, e), power_modulo_u64(b, e, m));
        }
    }
    #[test]
    #[ignore = "timing measurement"]
    fn prime_field_timing_versus_percent_reduction() {
        use std::hint::black_box;
        for m in [
            2_147_483_629u64,
            (1u64 << 62) - 57,
            18_446_744_073_709_551_557,
        ] {
            let f = PrimeField64::from_modulus(m);
            let n = 20_000_000u64;
            let b = black_box(m - 12345);
            let t = std::time::Instant::now();
            let mut x = black_box(12345u64) % m;
            for i in 0..n {
                x = add_modulo_u64(multiply_modulo_u64(x, b, m), i & 3, m);
            }
            let old = t.elapsed();
            let t = std::time::Instant::now();
            let mut y = black_box(12345u64) % m;
            for i in 0..n {
                y = f.add(f.mul(y, b), i & 3);
            }
            let new = t.elapsed();
            assert_eq!(x, y);
            let l: Vec<u64> = (0..4096u64).map(|i| (i * 2_654_435_761) % m).collect();
            let t = std::time::Instant::now();
            let mut acc_old = 0u64;
            for _ in 0..2000 {
                acc_old = l.iter().zip(&l).fold(acc_old, |acc, (&a, &b)| {
                    add_modulo_u64(acc, multiply_modulo_u64(a, b, m), m)
                });
            }
            let dot_old = t.elapsed();
            let t = std::time::Instant::now();
            let mut acc_new = 0u64;
            for _ in 0..2000 {
                acc_new = f.add(acc_new, f.dot(&l, &l));
            }
            let dot_new = t.elapsed();
            assert_eq!(acc_old, acc_new);
            eprintln!(
                "m = {m}: mul loop old {old:?} new {new:?}; dot old {dot_old:?} new {dot_new:?}"
            );
        }
    }
    #[test]
    #[should_panic]
    fn zero_modulus_is_rejected() {
        multiply_modulo_u64(1, 1, 0);
    }
}
