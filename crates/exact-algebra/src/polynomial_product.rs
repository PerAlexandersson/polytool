//! Fast exact products of `BigInt` and `BigRational` coefficient vectors
//! (ascending coefficients): [`integer_polynomial_product`] and
//! [`rational_polynomial_product`]. Polytool's `vec_poly::mul` and
//! `CoeffRing::polynomial_product` use them, and so do the sibling crates.
//!
//! Every route returns exactly the schoolbook product; they differ only in
//! how the coefficients are computed.
//!
//! - **Word-size integers.**  When every coefficient of both factors fits in
//!   an `i64` and `min(len a, len b) * max|a_i| * max|b_j| < 2^127`, every
//!   product coefficient is accumulated in an `i128` without overflow and
//!   without allocating a `BigInt` per term.
//! - **Kronecker substitution** (`BigInt`, both factors with at least
//!   [`KRONECKER_MINIMUM_LENGTH`] coefficients of at most
//!   [`KRONECKER_SMALL_COEFFICIENT_BITS`] bits, or at least
//!   [`KRONECKER_LARGE_COEFFICIENT_LENGTH`] coefficients).  With `|c_m| < 2^(k-1)` for
//!   every product coefficient (bounded by the bit sizes and the shorter
//!   length), `a(2^k) b(2^k)` is one large-integer product
//!   (Karatsuba/Toom in `num-bigint`), and adding `sum_m 2^(k-1) 2^(km)`
//!   makes every base-`2^k` digit equal to `c_m + 2^(k-1)`, which lies in
//!   `[1, 2^k)`; the digits are read off the bits.  Packing places each
//!   magnitude into its own `k`-bit field (no carries), separately for the
//!   positive and the negative coefficients.
//! - **Rationals.**  Each factor is written `A / d` with `d` the least common
//!   multiple of its denominators and `A` integral; the integer product
//!   `A B` uses the routes above and each coefficient is reduced once by
//!   `d_a d_b`, instead of one normalization per term.
//!
//! The schoolbook loop stays the default for short factors and is the test oracle
//! for these routes.

use crate::rational::{add_big_rationals, gcd_bigint, multiply_big_rationals};
use num_bigint::{BigInt, BigUint, Sign};
use num_rational::Ratio;
use num_traits::{One, Signed, ToPrimitive, Zero};

/// Shortest factor length from which `BigInt` products use Kronecker
/// substitution.
pub const KRONECKER_MINIMUM_LENGTH: usize = 12;

/// Coefficient size (bits) up to which Kronecker substitution is used from
/// [`KRONECKER_MINIMUM_LENGTH`] on.
pub const KRONECKER_SMALL_COEFFICIENT_BITS: u64 = 400;

/// Shortest factor length from which Kronecker substitution is used for
/// larger coefficients.
pub const KRONECKER_LARGE_COEFFICIENT_LENGTH: usize = 48;

/// Coefficients of the schoolbook product: `self += a * b`.
trait ProductCoefficient: Clone + Zero {
    fn add_product(&mut self, a: &Self, b: &Self);
}

impl ProductCoefficient for BigInt {
    fn add_product(&mut self, a: &Self, b: &Self) {
        *self += a * b;
    }
}

impl ProductCoefficient for Ratio<BigInt> {
    fn add_product(&mut self, a: &Self, b: &Self) {
        *self = add_big_rationals(self, &multiply_big_rationals(a, b));
    }
}

/// The schoolbook product of two nonempty slices (no trimming).
fn schoolbook_product<C: ProductCoefficient>(a: &[C], b: &[C]) -> Vec<C> {
    let mut r = vec![C::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if !y.is_zero() {
                r[i + j].add_product(x, y);
            }
        }
    }
    r
}

/// The coefficients as `i64` values with the largest magnitude, when all
/// fit.
fn word_coefficients(p: &[BigInt]) -> Option<(Vec<i64>, u128)> {
    let mut largest = 0u128;
    let mut out = Vec::with_capacity(p.len());
    for c in p {
        let value = c.to_i64()?;
        largest = largest.max(u128::from(value.unsigned_abs()));
        out.push(value);
    }
    Some((out, largest))
}

/// The word-size route, when its bound holds.
fn word_product(a: &[BigInt], b: &[BigInt]) -> Option<Vec<BigInt>> {
    let (a, largest_a) = word_coefficients(a)?;
    let (b, largest_b) = word_coefficients(b)?;
    let terms = a.len().min(b.len()) as u128;
    let bound = largest_a.checked_mul(largest_b)?.checked_mul(terms)?;
    if bound >= 1u128 << 127 {
        return None;
    }
    let mut r = vec![0i128; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        if x == 0 {
            continue;
        }
        let x = i128::from(x);
        for (j, &y) in b.iter().enumerate() {
            // |partial sums| <= bound < 2^127.
            r[i + j] += x * i128::from(y);
        }
    }
    Some(r.into_iter().map(BigInt::from).collect())
}

/// Add the 32-bit words `value` into `buffer` at bit offset `offset`; the
/// target bits are zero (disjoint fields).
fn place_bits(buffer: &mut [u32], value: &[u32], offset: usize) {
    let (word, shift) = (offset / 32, offset % 32);
    for (i, &v) in value.iter().enumerate() {
        let wide = u64::from(v) << shift;
        buffer[word + i] |= wide as u32;
        let high = (wide >> 32) as u32;
        if high != 0 {
            buffer[word + i + 1] |= high;
        }
    }
}

/// `p(2^k)` for coefficients with `|p_i| < 2^(k-1)`.
fn pack(p: &[BigInt], k: usize) -> BigInt {
    let words = (p.len() * k).div_ceil(32) + 2;
    let mut positive = vec![0u32; words];
    let mut negative = vec![0u32; words];
    for (i, c) in p.iter().enumerate() {
        let (sign, digits) = c.to_u32_digits();
        match sign {
            Sign::Plus => place_bits(&mut positive, &digits, i * k),
            Sign::Minus => place_bits(&mut negative, &digits, i * k),
            Sign::NoSign => {}
        }
    }
    BigInt::from_biguint(Sign::Plus, BigUint::new(positive))
        - BigInt::from_biguint(Sign::Plus, BigUint::new(negative))
}

/// The bits `[start, start + length)` of the little-endian words `words`.
fn extract_bits(words: &[u32], start: usize, length: usize) -> BigUint {
    let (word, shift) = (start / 32, start % 32);
    let count = length.div_ceil(32);
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let low = words.get(word + i).copied().unwrap_or(0);
        let high = words.get(word + i + 1).copied().unwrap_or(0);
        let combined = (u64::from(high) << 32) | u64::from(low);
        out.push((combined >> shift) as u32);
    }
    let excess = count * 32 - length;
    if excess > 0 {
        if let Some(last) = out.last_mut() {
            *last &= u32::MAX >> excess;
        }
    }
    BigUint::new(out)
}

/// The Kronecker-substitution route (module documentation).
fn kronecker_product(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    let bits = |p: &[BigInt]| p.iter().map(|c| c.bits()).max().unwrap_or(0) as usize;
    let terms = a.len().min(b.len());
    let length_bits = usize::BITS as usize - terms.leading_zeros() as usize;
    // |c_m| <= terms * max|a| * max|b| < 2^(bits_a + bits_b + length_bits).
    let k = bits(a) + bits(b) + length_bits + 1;
    let product = pack(a, k) * pack(b, k);
    let count = a.len() + b.len() - 1;
    let half = BigInt::one() << (k - 1);
    let mut offset = vec![0u32; (count * k).div_ceil(32) + 2];
    for m in 0..count {
        let bit = m * k + k - 1;
        offset[bit / 32] |= 1 << (bit % 32);
    }
    let shifted = product + BigInt::from_biguint(Sign::Plus, BigUint::new(offset));
    let (sign, words) = shifted.to_u32_digits();
    debug_assert!(sign != Sign::Minus);
    (0..count)
        .map(|m| BigInt::from_biguint(Sign::Plus, extract_bits(&words, m * k, k)) - &half)
        .collect()
}

/// The exact product of two nonempty `BigInt` coefficient slices (ascending; the
/// result has length `a.len() + b.len() - 1` and is not trimmed).
///
/// ```
/// use exact_algebra::polynomial_product::integer_polynomial_product;
/// use num_bigint::BigInt;
/// let p = integer_polynomial_product(&[1, 1].map(BigInt::from), &[-1, 1].map(BigInt::from));
/// assert_eq!(p, [-1, 0, 1].map(BigInt::from));
/// ```
///
/// # Panics
///
/// When a factor is empty.
pub fn integer_polynomial_product(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
    assert!(!a.is_empty() && !b.is_empty(), "empty polynomial factor");
    if let Some(product) = word_product(a, b) {
        return product;
    }
    let shorter = a.len().min(b.len());
    if shorter >= KRONECKER_MINIMUM_LENGTH {
        let bits = |p: &[BigInt]| p.iter().map(BigInt::bits).max().unwrap_or(0);
        // Measured (release): Kronecker wins from length 12 up to a few
        // hundred bits per coefficient, and for ~1000-bit coefficients only
        // from length ~64 on.
        if bits(a).max(bits(b)) <= KRONECKER_SMALL_COEFFICIENT_BITS
            || shorter >= KRONECKER_LARGE_COEFFICIENT_LENGTH
        {
            return kronecker_product(a, b);
        }
    }
    schoolbook_product(a, b)
}

/// `(A, d)` with `p = A / d`, `d > 0` the lcm of the denominators.
fn common_denominator(p: &[Ratio<BigInt>]) -> (Vec<BigInt>, BigInt) {
    let mut d = BigInt::one();
    for c in p {
        if !c.denom().is_one() {
            // lcm(d, denominator) with the word-size and Lehmer gcd routes.
            let g = gcd_bigint(&d, c.denom());
            d = if g.is_one() {
                d * c.denom()
            } else {
                d / g * c.denom()
            };
        }
    }
    let integral = p
        .iter()
        .map(|c| {
            if c.denom() == &d {
                c.numer().clone()
            } else {
                c.numer() * (&d / c.denom())
            }
        })
        .collect();
    (integral, d)
}

/// The exact product of two nonempty rational coefficient slices (ascending; not
/// trimmed), by one integer product over the common denominators.
///
/// # Panics
///
/// When a factor is empty.
pub fn rational_polynomial_product(a: &[Ratio<BigInt>], b: &[Ratio<BigInt>]) -> Vec<Ratio<BigInt>> {
    assert!(!a.is_empty() && !b.is_empty(), "empty polynomial factor");
    if a.len().min(b.len()) == 1 {
        return schoolbook_product(a, b);
    }
    let (a, da) = common_denominator(a);
    let (b, db) = common_denominator(b);
    let d = da * db;
    let product = integer_polynomial_product(&a, &b);
    if d.is_one() {
        return product.into_iter().map(Ratio::from_integer).collect();
    }
    product
        .into_iter()
        .map(|c| {
            if c.is_zero() {
                Ratio::zero()
            } else {
                let g = gcd_bigint(&c, &d);
                let (numerator, denominator) = (c / &g, &d / &g);
                // `d > 0`, so the reduced denominator is positive.
                debug_assert!(denominator.is_positive());
                Ratio::new_raw(numerator, denominator)
            }
        })
        .collect()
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
            match self.below(8) {
                0 => return BigInt::zero(),
                1 => {
                    // Extremes of the word range.
                    let extremes = [i64::MIN, i64::MAX, -i64::MAX, 1, -1];
                    let pick = extremes[self.below(extremes.len() as u64) as usize];
                    return BigInt::from(pick);
                }
                _ => {}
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

        fn polynomial(&mut self, length: usize, bits: u32) -> Vec<BigInt> {
            (0..length).map(|_| self.integer(bits)).collect()
        }
    }

    #[test]
    fn integer_routes_equal_the_schoolbook_product() {
        let mut stream = Stream(0x006d_756c);
        for round in 0..1200 {
            let bits = [1, 7, 31, 63, 64, 65, 120, 300][round % 8];
            let la = 1 + stream.below(40) as usize;
            let lb = 1 + stream.below(40) as usize;
            let a = stream.polynomial(la, bits);
            let b = stream.polynomial(lb, bits);
            let expected = schoolbook_product(&a, &b);
            assert_eq!(
                integer_polynomial_product(&a, &b),
                expected,
                "a = {a:?}, b = {b:?}"
            );
            if la.min(lb) >= 2 {
                assert_eq!(kronecker_product(&a, &b), expected, "a = {a:?}, b = {b:?}");
            }
            if let Some(word) = word_product(&a, &b) {
                assert_eq!(word, expected);
            }
        }
    }

    #[test]
    fn kronecker_handles_signs_zeros_and_long_factors() {
        let big = BigInt::one() << 200usize;
        let a = vec![-big.clone(), BigInt::zero(), big.clone(), BigInt::from(-1)];
        let b = vec![big.clone(), -big.clone(), BigInt::zero(), BigInt::from(5)];
        assert_eq!(kronecker_product(&a, &b), schoolbook_product(&a, &b));
        let mut stream = Stream(7);
        let a = stream.polynomial(300, 90);
        let b = stream.polynomial(257, 13);
        assert_eq!(
            integer_polynomial_product(&a, &b),
            schoolbook_product(&a, &b)
        );
        // All coefficients negative.
        let a: Vec<BigInt> = (1..30).map(|i| BigInt::from(-i) << 70usize).collect();
        assert_eq!(kronecker_product(&a, &a), schoolbook_product(&a, &a));
    }

    #[test]
    fn rational_route_equals_the_schoolbook_product() {
        let mut stream = Stream(0x0072_6174);
        for round in 0..600 {
            let la = 1 + stream.below(20) as usize;
            let lb = 1 + stream.below(20) as usize;
            let bits = [3, 20, 70][round % 3];
            let mut rational = |len: usize| -> Vec<Ratio<BigInt>> {
                (0..len)
                    .map(|_| {
                        let numerator = stream.integer(bits);
                        let mut denominator = stream.integer(6).abs();
                        if denominator.is_zero() || round % 4 == 0 {
                            denominator = BigInt::one();
                        }
                        Ratio::new(numerator, denominator)
                    })
                    .collect()
            };
            let a = rational(la);
            let b = rational(lb);
            assert_eq!(
                rational_polynomial_product(&a, &b),
                schoolbook_product(&a, &b)
            );
        }
    }

    /// Timing table for the thresholds (`cargo test --release -- --ignored
    /// polynomial_product::tests::timing --nocapture`).
    #[test]
    #[ignore]
    fn timing_table() {
        use std::time::Instant;
        let mut stream = Stream(99);
        for bits in [8u32, 60, 200, 1000] {
            for length in [4usize, 8, 12, 16, 32, 64, 128] {
                let a = stream.polynomial(length, bits);
                let b = stream.polynomial(length, bits);
                let reps = (20_000 / (length * length)).max(3);
                let time = |f: &dyn Fn() -> Vec<BigInt>| {
                    let start = Instant::now();
                    for _ in 0..reps {
                        std::hint::black_box(f());
                    }
                    start.elapsed().as_secs_f64() / reps as f64 * 1e6
                };
                let school = time(&|| schoolbook_product(&a, &b));
                let kron = time(&|| kronecker_product(&a, &b));
                let auto = time(&|| integer_polynomial_product(&a, &b));
                let ra: Vec<Ratio<BigInt>> = a
                    .iter()
                    .map(|c| Ratio::new(c.clone(), BigInt::from(3)))
                    .collect();
                let rb: Vec<Ratio<BigInt>> = b
                    .iter()
                    .map(|c| Ratio::new(c.clone(), BigInt::from(7)))
                    .collect();
                let start = Instant::now();
                for _ in 0..reps {
                    std::hint::black_box(schoolbook_product(&ra, &rb));
                }
                let rs = start.elapsed().as_secs_f64() / reps as f64 * 1e6;
                let start = Instant::now();
                for _ in 0..reps {
                    std::hint::black_box(rational_polynomial_product(&ra, &rb));
                }
                let rf = start.elapsed().as_secs_f64() / reps as f64 * 1e6;
                println!(
                    "bits {bits:5} len {length:4}: schoolbook {school:9.1} us, kronecker \
                     {kron:9.1} us, chosen {auto:9.1} us | rational schoolbook {rs:9.1} us, \
                     common denominator {rf:9.1} us"
                );
            }
        }
    }
}
