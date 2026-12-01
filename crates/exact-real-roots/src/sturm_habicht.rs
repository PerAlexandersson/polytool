//! Multimodular Sturm--Habicht counts of distinct real roots.
//!
//! The Sturm count of `P` (degree `n >= 1`) only needs the degrees and the
//! signs of the leading coefficients of its signed remainder sequence with
//! `P'`. Those are recovered here from the *principal subresultant
//! coefficients* `psc_j(P, P')`, `0 <= j < n`, which are integer
//! determinants. Each `psc_j` is computed modulo word-size primes by one
//! Euclidean remainder sequence over `F_p` (`O(n^2)` operations per prime),
//! reconstructed by the Chinese remainder theorem until the product of the
//! primes exceeds twice a Hadamard bound for that determinant, and only its
//! sign is read off (from the mixed-radix digits, without building the
//! integer). No modular result is trusted beyond that bound, so every sign is
//! exact.
//!
//! # Conventions and correctness
//!
//! `psc_j(P, Q)` (with `deg P = n`, `Q` of formal degree `m = n - 1`) is the
//! determinant of the first `n + m - 2j` columns of the matrix whose rows are
//! the coefficient vectors, from degree `n + m - j - 1` down to `0`, of
//! `x^(m-j-1) P, ..., x P, P, x^(n-j-1) Q, ..., x Q, Q` (Collins' order).
//!
//! Over any field let `F_0 = P`, `F_1 = Q = P'` and
//! `F_(i+1) = -rem(F_(i-1), F_i)` until `F_(k+1) = 0`, with degrees
//! `d_0 = n > d_1 = n - 1 > ... > d_k` and leading coefficients `c_i`, and put
//! `delta_i = d_(i-1) - d_i`. Row operations that replace each shifted `P`
//! row by the corresponding shifted remainder, followed by reordering the rows
//! and expanding along a triangular block of `lc(Q)` entries, give for
//! `j <= deg R`, where `P = A Q + R`,
//!
//! `S_j(P, Q) = (-1)^((n-j)(m-j)) lc(Q)^(n - deg R) S_j(Q, R)`,
//!
//! and `psc_j(P, Q) = 0` for `deg R < j < deg Q`. Applying this along the
//! sequence (with `S_j(Q, -R) = (-1)^(deg Q - j) S_j(Q, R)` and
//! `psc_(d_(i+1))(F_i, F_(i+1)) = c_(i+1)^(delta_(i+1))`) yields
//!
//! - `psc_j(P, P') != 0` exactly for `j` in `{d_1, ..., d_k}`;
//! - `psc_(d_1) = c_1`, and for `k >= 1`
//!   `psc_(d_(k+1)) = (-1)^(delta_(k+1) (n - d_k)) (c_k c_(k+1))^(delta_(k+1)) psc_(d_k)`.
//!
//! The Sturm count `V(-inf) - V(+inf)` of the sequence is the sum over
//! consecutive pairs `(F_i, F_(i+1))` with odd `delta_(i+1)` of
//! `sign(c_i c_(i+1))`; pairs with even gaps contribute nothing. The first
//! pair contributes `+1` because `c_1 = n c_0`. For `k >= 1` and odd
//! `delta_(k+1)` the recurrence gives
//! `sign(c_k c_(k+1)) = (-1)^(n - d_k) sign(psc_(d_k)) sign(psc_(d_(k+1)))`.
//! Hence, with `n - 1 = j_1 > j_2 > ... > j_k` the indices of the nonzero
//! `psc_j(P, P')`,
//!
//! `#distinct real roots = 1 + sum over t with j_t - j_(t+1) odd of
//! (-1)^(n - j_t) sign(psc_(j_t)) sign(psc_(j_(t+1)))`,
//!
//! and the square-free degree is `n - j_k`. This is the Sturm--Habicht
//! (Cauchy-index) count of Basu, Pollack and Roy, *Algorithms in Real
//! Algebraic Geometry*, Chapter 4, written for Collins' sign convention. It is
//! exactly the number the signed pseudo-remainder sequence in `prs` returns,
//! since its members are positive multiples of the `F_i`.
//!
//! The same identities hold over `F_p`. For a prime `p` that does not divide
//! `lc(P)` (and `p > n`, true for the primes used here) the reductions of `P`
//! and `P'` keep their degrees, so the determinant `psc_j(P mod p, P' mod p)`
//! is `psc_j(P, P') mod p` for *every* `j`, including indices where the
//! modular sequence skips a degree. Primes dividing `lc(P)` are the only
//! unlucky ones; they are skipped.
//!
//! Hadamard's inequality bounds `|psc_j| <= ||P||_2^(n-1-j) ||P'||_2^(n-j)`.
//! All primes lie in `(2^62, 2^63)`, so `k` of them have product above
//! `2^(62 k)`; the reconstruction for `j` uses the smallest `k` with
//! `62 k >= bound_bits + 1`, which makes the symmetric residue equal to
//! `psc_j` itself.

use crate::arithmetic::{degree, sign_i8};
use crate::prs::DerivativeSturmSummary;
use num_bigint::{BigInt, Sign};
use num_traits::Zero;
use std::sync::{Arc, Mutex};

/// Every prime used lies strictly between `2^62` and `2^63`.
const PRIME_LOWER_BITS: u64 = 62;

/// A prime modulus in `(2^62, 2^63)` with a precomputed Barrett reciprocal.
///
/// Residues are canonical values in `0..modulus`.
#[derive(Clone, Copy, Debug)]
pub(super) struct WordPrimeField {
    modulus: u64,
    /// `floor((2^128 - 1) / modulus)`.
    reciprocal: u128,
}

impl WordPrimeField {
    pub(super) fn new(modulus: u64) -> Self {
        debug_assert!(modulus > 1 << 62 && modulus < 1 << 63);
        Self {
            modulus,
            reciprocal: u128::MAX / u128::from(modulus),
        }
    }

    #[inline]
    pub(super) fn modulus(&self) -> u64 {
        self.modulus
    }

    /// Reduce an arbitrary `u128` without division.
    #[inline]
    pub(super) fn reduce_u128(&self, value: u128) -> u64 {
        let modulus = u128::from(self.modulus);
        let (high, low) = ((value >> 64) as u64, value as u64);
        let (reciprocal_high, reciprocal_low) =
            ((self.reciprocal >> 64) as u64, self.reciprocal as u64);
        // An underestimate of floor(value / modulus): the dropped low products
        // and carries lose at most a few units.
        let low_high = (u128::from(low) * u128::from(reciprocal_high)) >> 64;
        let high_low = (u128::from(high) * u128::from(reciprocal_low)) >> 64;
        let quotient = low_high + high_low + u128::from(high) * u128::from(reciprocal_high);
        let mut remainder = value - quotient * modulus;
        // The estimate is short by at most three; two branch-free steps
        // reduce below `modulus` (data-dependent branches would mispredict),
        // and the loop is only a safety net.
        remainder = remainder.min(remainder.wrapping_sub(2 * modulus));
        remainder = remainder.min(remainder.wrapping_sub(modulus));
        while remainder >= modulus {
            remainder -= modulus;
        }
        remainder as u64
    }

    // The additive operations are branch-free: each takes the `min` with a
    // wrapped alternative that is huge exactly when it is not canonical.
    #[inline]
    pub(super) fn add(&self, a: u64, b: u64) -> u64 {
        // Both operands are below 2^63, so the sum does not overflow.
        let sum = a + b;
        sum.min(sum.wrapping_sub(self.modulus))
    }

    #[inline]
    pub(super) fn sub(&self, a: u64, b: u64) -> u64 {
        let difference = a.wrapping_sub(b);
        difference.min(difference.wrapping_add(self.modulus))
    }

    #[inline]
    pub(super) fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.modulus - a
        }
    }

    #[inline]
    pub(super) fn mul(&self, a: u64, b: u64) -> u64 {
        self.reduce_u128(u128::from(a) * u128::from(b))
    }

    pub(super) fn pow(&self, mut base: u64, mut exponent: u64) -> u64 {
        let mut result = 1;
        while exponent > 0 {
            if exponent & 1 == 1 {
                result = self.mul(result, base);
            }
            base = self.mul(base, base);
            exponent >>= 1;
        }
        result
    }

    /// Inverse of a nonzero canonical residue (extended Euclid on words).
    ///
    /// The Bezout coefficients alternate in sign and their magnitudes add,
    /// `|t_(i+1)| = |t_(i-1)| + q_i |t_i| <= p < 2^63`, so `i64` never overflows.
    pub(super) fn inverse(&self, value: u64) -> u64 {
        debug_assert!(value != 0 && value < self.modulus);
        let (mut r0, mut r1) = (self.modulus, value);
        let (mut t0, mut t1) = (0i64, 1i64);
        while r1 != 0 {
            let q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q as i64 * t1);
        }
        debug_assert_eq!(r0, 1, "inverse of a non-unit");
        if t0 < 0 {
            (t0 + self.modulus as i64) as u64
        } else {
            t0 as u64
        }
    }

    /// Shoup's precomputed quotient `floor(w 2^64 / p)` for a fixed factor `w`.
    #[inline]
    pub(super) fn shoup_quotient(&self, w: u64) -> u64 {
        ((u128::from(w) << 64) / u128::from(self.modulus)) as u64
    }

    /// `a * w mod p` for a canonical `a` and a fixed `w` with its Shoup quotient.
    #[inline]
    pub(super) fn mul_shoup(&self, a: u64, w: u64, w_quotient: u64) -> u64 {
        let quotient = ((u128::from(a) * u128::from(w_quotient)) >> 64) as u64;
        // The exact remainder lies in [0, 2p) and 2p < 2^64, so wrapping
        // arithmetic computes it exactly.
        let remainder = a
            .wrapping_mul(w)
            .wrapping_sub(quotient.wrapping_mul(self.modulus));
        remainder.min(remainder.wrapping_sub(self.modulus))
    }

    /// Reduce the integer whose magnitude has the given little-endian 64-bit digits.
    fn reduce_digits(&self, negative: bool, digits: &[u64]) -> u64 {
        let magnitude = digits.iter().rev().fold(0u64, |accumulator, &digit| {
            self.reduce_u128((u128::from(accumulator) << 64) | u128::from(digit))
        });
        if negative {
            self.neg(magnitude)
        } else {
            magnitude
        }
    }
}

/// Deterministic Miller--Rabin test for odd `n` in `(2^62, 2^63)`.
///
/// The first twelve prime bases are deterministic for every `n < 3.3 * 10^24`.
pub(super) fn is_word_prime(n: u64) -> bool {
    const SMALL_PRIMES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    debug_assert!(n > 1 << 62 && n < 1 << 63);
    for p in SMALL_PRIMES
        .iter()
        .copied()
        .chain([41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97])
    {
        if n % p == 0 {
            return false;
        }
    }
    let field = WordPrimeField {
        modulus: n,
        reciprocal: u128::MAX / u128::from(n),
    };
    let mut odd_part = n - 1;
    let mut twos = 0;
    while odd_part & 1 == 0 {
        odd_part >>= 1;
        twos += 1;
    }
    'bases: for base in SMALL_PRIMES {
        let mut x = field.pow(base, odd_part);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..twos {
            x = field.mul(x, x);
            if x == n - 1 {
                continue 'bases;
            }
        }
        return false;
    }
    true
}

/// Process-wide cache of the primes below `2^63`, in descending order.
static WORD_PRIMES: Mutex<Option<Arc<Vec<u64>>>> = Mutex::new(None);

/// The first `count` primes below `2^63` in descending order (cached).
pub(super) fn descending_word_primes(count: usize) -> Arc<Vec<u64>> {
    let mut guard = WORD_PRIMES
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if let Some(primes) = guard.as_ref() {
        if primes.len() >= count {
            return Arc::clone(primes);
        }
    }
    let mut primes: Vec<u64> = guard.as_ref().map(|p| p.to_vec()).unwrap_or_default();
    let mut candidate = primes.last().map_or((1u64 << 63) - 1, |&p| p - 2);
    while primes.len() < count {
        assert!(candidate > 1 << 62, "word-size prime table exhausted");
        if is_word_prime(candidate) {
            primes.push(candidate);
        }
        candidate -= 2;
    }
    let primes = Arc::new(primes);
    *guard = Some(Arc::clone(&primes));
    primes
}

/// Residues `psc_j(P, P') mod p` for `j = 0, ..., n - 1`, written to `output`.
///
/// `polynomial` is `P mod p` with nonzero leading coefficient at index
/// `n = polynomial.len() - 1 >= 1`; `scratch` is reused between primes. The
/// computation follows the recurrence in the module documentation.
pub(super) fn principal_subresultant_residues(
    field: &WordPrimeField,
    polynomial: &[u64],
    scratch: &mut (Vec<u64>, Vec<u64>),
    output: &mut [u64],
) {
    let n = polynomial.len() - 1;
    debug_assert!(n >= 1 && polynomial[n] != 0);
    debug_assert_eq!(output.len(), n);
    output.fill(0);

    let (previous, current) = scratch;
    previous.clear();
    previous.extend_from_slice(polynomial);
    current.clear();
    current.extend(
        polynomial
            .iter()
            .enumerate()
            .skip(1)
            .map(|(i, &c)| field.mul(i as u64 % field.modulus(), c)),
    );
    // p > n and p does not divide lc(P), so deg P' = n - 1 modulo p.
    debug_assert!(current[n - 1] != 0);

    let mut current_degree = n - 1;
    let mut current_leading = current[n - 1];
    let mut coefficient = current_leading;
    output[n - 1] = coefficient;

    loop {
        // previous <- rem(previous, current) over F_p.
        let inverse = field.inverse(current_leading);
        let previous_degree = previous.len() - 1;
        for top in (current_degree..=previous_degree).rev() {
            let lead = previous[top];
            if lead == 0 {
                continue;
            }
            let quotient = field.mul(lead, inverse);
            let quotient_shoup = field.shoup_quotient(quotient);
            let shift = top - current_degree;
            for (target, &divisor) in previous[shift..top]
                .iter_mut()
                .zip(&current[..current_degree])
            {
                *target = field.sub(*target, field.mul_shoup(divisor, quotient, quotient_shoup));
            }
            previous[top] = 0;
        }
        previous.truncate(current_degree);
        while previous.last() == Some(&0) {
            previous.pop();
        }
        if previous.is_empty() {
            break;
        }
        // F_(k+1) = -rem(F_(k-1), F_k).
        for c in previous.iter_mut() {
            *c = field.neg(*c);
        }
        let next_degree = previous.len() - 1;
        let next_leading = previous[next_degree];
        let gap = current_degree - next_degree;
        coefficient = field.mul(
            coefficient,
            field.pow(field.mul(current_leading, next_leading), gap as u64),
        );
        if (gap * (n - current_degree)) % 2 == 1 {
            coefficient = field.neg(coefficient);
        }
        output[next_degree] = coefficient;

        std::mem::swap(previous, current);
        current_degree = next_degree;
        current_leading = next_leading;
    }
}

/// Mixed-radix (Garner) digits of the principal subresultant coefficients.
///
/// `digits[j]` holds the mixed-radix digits of `psc_j(P, P')` with respect to
/// `primes` (index `i` uses `primes[i]`), of length equal to the number of
/// primes that the Hadamard bound for `j` requires.
#[derive(Clone, Debug)]
pub(super) struct SubresultantDigits {
    pub(super) primes: Vec<u64>,
    pub(super) digits: Vec<Vec<u64>>,
}

impl SubresultantDigits {
    /// Exact sign of `psc_j` from its mixed-radix digits.
    ///
    /// With odd primes, `(M - 1) / 2` has the mixed-radix digits
    /// `(p_i - 1) / 2`, so comparing digits from the most significant end
    /// decides whether the residue in `[0, M)` lies above `(M - 1) / 2`,
    /// that is, whether the symmetric representative is negative.
    pub(super) fn sign(&self, j: usize) -> i8 {
        let digits = &self.digits[j];
        if digits.iter().all(|&digit| digit == 0) {
            return 0;
        }
        for (digit, &prime) in digits.iter().zip(&self.primes).rev() {
            let half = (prime - 1) / 2;
            if *digit != half {
                return if *digit > half { -1 } else { 1 };
            }
        }
        1
    }
}

/// Bit bounds `h_j` with `|psc_j(P, P')| < 2^(h_j)` for `j = 0, ..., n - 1`.
///
/// Each `h_j` is the smaller of two rigorous bounds, with `k = n - j`:
///
/// - Hadamard's inequality on the defining matrix:
///   `|psc_j| <= ||P||_2^(k-1) ||P'||_2^k`.
/// - The root formula `psc_j(P, P') = +-a^(2k-1) sum_{|S| = k}
///   prod_{i < l in S} (alpha_i - alpha_l)^2` over the roots `alpha_i` of `P`
///   with leading coefficient `a` (`a` times the `j`-th subdiscriminant; Basu,
///   Pollack and Roy, Chapter 4). Hadamard's inequality on the Vandermonde
///   matrix of `S` bounds each product by `k^k R^(2k(k-1))`, where
///   `R = max(1, max |alpha_i|)`, so
///   `|psc_j| <= |a|^(2k-1) C(n, k) k^k R^(2k(k-1))`. `R <= 2^rho` comes from
///   Fujiwara's bound `|alpha| <= 2 max_i |a_i / a_n|^(1 / (n - i))`.
/// - The same root formula with `|alpha_i - alpha_l| <= 2 R` for each of the
///   `k (k - 1) / 2` factors instead of Hadamard's inequality:
///   `|psc_j| <= |a|^(2k-1) C(n, k) (2R)^(k(k-1))`. Its exponent of `R` is
///   half the one above, so it wins once `R` exceeds about `2k`; for widely
///   spaced roots it is close to the true size.
///
/// The root bounds are much smaller than Hadamard's when the roots are small
/// compared with the coefficients (products of many linear factors), above all
/// for large `j`.
pub(super) fn subresultant_bound_bits(polynomial: &[BigInt]) -> Vec<u64> {
    let n = polynomial.len() - 1;
    let polynomial_norm_squared: BigInt = polynomial.iter().map(|c| c * c).sum();
    let derivative_norm_squared: BigInt = polynomial
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| {
            let term = c * BigInt::from(i);
            &term * &term
        })
        .sum();
    // ||P||_2 < 2^(polynomial_bits / 2) and ||P'||_2 < 2^(derivative_bits / 2).
    let polynomial_bits = polynomial_norm_squared.bits();
    let derivative_bits = derivative_norm_squared.bits();

    // |a_i| < 2^bits(a_i) and |a_n| >= 2^(bits(a_n) - 1), so
    // |a_i / a_n|^(1 / (n - i)) < 2^ceil((bits(a_i) - bits(a_n) + 1) / (n - i)).
    let leading_bits = polynomial[n].bits();
    let root_exponent = 1 + polynomial[..n]
        .iter()
        .enumerate()
        .filter(|(_, c)| !c.is_zero())
        .map(|(i, c)| {
            let numerator = (c.bits() + 1).saturating_sub(leading_bits);
            numerator.div_ceil((n - i) as u64)
        })
        .max()
        .unwrap_or(0);

    (0..n)
        .map(|j| {
            let k = (n - j) as u64;
            let hadamard = ((k - 1) * polynomial_bits + k * derivative_bits).div_ceil(2);
            // log2 C(n, k) <= n, log2 k^k <= k bits(k), log2 |a| < bits(a).
            let k_bits = u64::BITS as u64 - k.leading_zeros() as u64;
            let leading_and_subsets = (2 * k - 1) * leading_bits + n as u64;
            let roots_vandermonde =
                leading_and_subsets + k * k_bits + 2 * k * (k - 1) * root_exponent;
            let roots_pairwise = leading_and_subsets + k * (k - 1) * (root_exponent + 1);
            hadamard.min(roots_vandermonde).min(roots_pairwise)
        })
        .collect()
}

/// Number of primes needed for each `psc_j`: `2^(62 m) >= 2^(h_j + 1) > 2 |psc_j|`.
fn primes_needed_per_index(polynomial: &[BigInt]) -> Vec<usize> {
    subresultant_bound_bits(polynomial)
        .into_iter()
        .map(|bound_bits| {
            usize::try_from((bound_bits + 1).div_ceil(PRIME_LOWER_BITS))
                .expect("prime count fits in usize")
        })
        .collect()
}

/// Number of primes whose residues are computed (and held) at a time.
const RESIDUE_WINDOW: usize = 256;

/// Compute the Garner digits of every `psc_j(P, P')`.
///
/// `polynomial` must be trimmed with degree at least one. `is_rejected` lets
/// tests force primes to be treated as unlucky; primes dividing `lc(P)` are
/// always skipped.
pub(super) fn principal_subresultant_digits(
    polynomial: &[BigInt],
    is_rejected: &dyn Fn(u64) -> bool,
) -> SubresultantDigits {
    let n = polynomial.len() - 1;
    debug_assert!(n >= 1 && degree(polynomial) == Some(n));
    let needed = primes_needed_per_index(polynomial);
    let total_needed = needed.iter().copied().max().unwrap_or(1);

    let coefficient_digits: Vec<(bool, Vec<u64>)> = polynomial
        .iter()
        .map(|c| {
            (
                c.sign() == Sign::Minus,
                c.magnitude().iter_u64_digits().collect(),
            )
        })
        .collect();

    // Choose the primes up front: the first `total_needed` that are not rejected and do not
    // divide the leading coefficient (the only unlucky primes: the degree of P would drop).
    let leading = &coefficient_digits[n];
    let mut primes_used: Vec<u64> = Vec::with_capacity(total_needed);
    let mut table = descending_word_primes(total_needed + 4);
    let mut table_index = 0;
    while primes_used.len() < total_needed {
        if table_index == table.len() {
            table = descending_word_primes(2 * table.len() + 4);
        }
        let prime = table[table_index];
        table_index += 1;
        if is_rejected(prime) {
            continue;
        }
        if WordPrimeField::new(prime).reduce_digits(leading.0, &leading.1) == 0 {
            continue;
        }
        primes_used.push(prime);
    }

    // The residues of different primes are independent: compute them in windows (in
    // parallel when worthwhile), then fold each window in prime order.
    let word_count = coefficient_digits
        .iter()
        .map(|(_, magnitude)| magnitude.len() as u64)
        .max()
        .unwrap_or(1)
        .max(1);
    let n64 = n as u64;
    let per_prime_nanoseconds = n64 * n64 + 10 * n64 * word_count + 100 * n64;
    let mut digits: Vec<Vec<u64>> = needed.iter().map(|&k| Vec::with_capacity(k)).collect();
    let mut nonzero = vec![false; n];
    let mut radix_row: Vec<u64> = Vec::with_capacity(total_needed);
    let two_64_of = |field: &WordPrimeField| field.reduce_u128(1u128 << 64);

    for (window_index, window) in primes_used.chunks(RESIDUE_WINDOW).enumerate() {
        let total_work_microseconds =
            per_prime_nanoseconds.saturating_mul(window.len() as u64) / 1000;
        let window_residues = exact_algebra::parallel::ordered_map_with_state(
            window,
            exact_algebra::parallel::WorkEstimate::per_item_microseconds(
                total_work_microseconds / window.len().max(1) as u64,
            ),
            || {
                (
                    vec![0u64; n + 1],
                    (Vec::with_capacity(n + 1), Vec::with_capacity(n + 1)),
                )
            },
            |(reduced, scratch), &prime| {
                let field = WordPrimeField::new(prime);
                for (target, (negative, magnitude)) in reduced.iter_mut().zip(&coefficient_digits) {
                    *target = field.reduce_digits(*negative, magnitude);
                }
                let mut residues = vec![0u64; n];
                principal_subresultant_residues(&field, reduced, scratch, &mut residues);
                residues
            },
        );
        for (offset, (&prime, residues)) in window.iter().zip(&window_residues).enumerate() {
            let index = window_index * RESIDUE_WINDOW + offset;
            let field = WordPrimeField::new(prime);

            // Garner step: radix_row[l] = p_0 ... p_(l-1) mod p for l <= i.
            radix_row.clear();
            radix_row.push(1);
            for &earlier in &primes_used[..index] {
                let earlier_residue = if earlier >= prime {
                    earlier - prime
                } else {
                    earlier
                };
                let last = *radix_row.last().expect("radix row starts at 1");
                radix_row.push(field.mul(last, earlier_residue));
            }
            let radix_inverse = field.inverse(radix_row[index]);
            let two_64 = two_64_of(&field);
            for j in 0..n {
                if needed[j] <= index {
                    continue;
                }
                let residue = residues[j];
                if !nonzero[j] {
                    // All earlier digits vanish, so the partial value is zero.
                    if residue == 0 {
                        digits[j].push(0);
                        continue;
                    }
                    nonzero[j] = true;
                    digits[j].push(field.mul(residue, radix_inverse));
                    continue;
                }
                // Delayed reduction of sum_l digit_l * radix_row[l]: each product is
                // below 2^126, split into 64-bit halves accumulated in u128.
                let (mut low, mut high) = (0u128, 0u128);
                for (&digit, &radix) in digits[j].iter().zip(&radix_row[..index]) {
                    let product = u128::from(digit) * u128::from(radix);
                    low += u128::from(product as u64);
                    high += product >> 64;
                }
                let partial = field.add(
                    field.mul(field.reduce_u128(high), two_64),
                    field.reduce_u128(low),
                );
                digits[j].push(field.mul(field.sub(residue, partial), radix_inverse));
            }
        }
    }
    SubresultantDigits {
        primes: primes_used,
        digits,
    }
}

/// Count distinct real roots and the square-free degree from the signs of
/// `psc_j(P, P')`, following the formula in the module documentation.
///
/// `signs[j]` is the sign of `psc_j`, `0 <= j < n`. Returns `None` if the signs
/// are inconsistent with the theory (the top coefficient must be positive for
/// a positive leading coefficient, and the count must lie in
/// `0..=squarefree_degree` with the parity of the square-free degree); the
/// caller then falls back to the pseudo-remainder sequence.
pub(super) fn summary_from_subresultant_signs(signs: &[i8]) -> Option<DerivativeSturmSummary> {
    let n = signs.len();
    if n == 0 || signs[n - 1] <= 0 {
        return None;
    }
    let mut count: i64 = 1;
    let mut previous = n - 1;
    for j in (0..n - 1).rev() {
        if signs[j] == 0 {
            continue;
        }
        if (previous - j) % 2 == 1 {
            let term = i64::from(signs[previous]) * i64::from(signs[j]);
            count += if (n - previous) % 2 == 0 { term } else { -term };
        }
        previous = j;
    }
    let squarefree_degree = n - previous;
    let real_roots = usize::try_from(count).ok()?;
    if real_roots > squarefree_degree || (squarefree_degree - real_roots) % 2 != 0 {
        return None;
    }
    Some(DerivativeSturmSummary {
        real_roots,
        positive_roots: 0,
        squarefree_degree,
    })
}

/// Estimated cost of the multimodular route, in units of about a nanosecond
/// (release measurements): the quadratic Garner reconstruction, and per prime
/// the remainder sequence, the reduction of the input and the modular
/// inverses, plus fixed setup costs.
pub(super) fn multimodular_work_estimate(polynomial: &[BigInt]) -> u64 {
    let n = (polynomial.len() - 1) as u64;
    let needed = primes_needed_per_index(polynomial);
    let primes = needed.iter().copied().max().unwrap_or(1) as u64;
    let coefficient_words = polynomial
        .iter()
        .map(|c| c.bits().div_ceil(64))
        .max()
        .unwrap_or(1);
    let garner: u64 = needed.iter().map(|&k| (k as u64) * (k as u64) / 2).sum();
    primes
        .saturating_mul(n * n + 10 * n * coefficient_words + 100 * n)
        .saturating_add(garner)
        .saturating_add(2000)
}

/// Degrees of the signed remainder sequence of `P` and `P'` modulo the first
/// word prime not dividing `lc(P)`: `n, n - 1` and then the indices of the
/// nonzero `psc_j` residues. With high probability (always, unless the prime
/// divides some `psc_j`) these are the degrees over Q; they only feed a cost
/// prediction.
pub(super) fn modular_remainder_degrees(polynomial: &[BigInt]) -> Vec<usize> {
    let n = polynomial.len() - 1;
    let mut index = 0;
    let field = loop {
        let table = descending_word_primes(index + 1);
        let field = WordPrimeField::new(table[index]);
        let lc = &polynomial[n];
        let reduced = field.reduce_digits(
            lc.sign() == Sign::Minus,
            &lc.magnitude().iter_u64_digits().collect::<Vec<_>>(),
        );
        if reduced != 0 {
            break field;
        }
        index += 1;
    };
    let reduced: Vec<u64> = polynomial
        .iter()
        .map(|c| {
            field.reduce_digits(
                c.sign() == Sign::Minus,
                &c.magnitude().iter_u64_digits().collect::<Vec<_>>(),
            )
        })
        .collect();
    let mut residues = vec![0u64; n];
    let mut scratch = (Vec::new(), Vec::new());
    principal_subresultant_residues(&field, &reduced, &mut scratch, &mut residues);
    std::iter::once(n)
        .chain((0..n).rev().filter(|&j| residues[j] != 0))
        .collect()
}

/// Multimodular Sturm--Habicht summary of a trimmed polynomial with positive
/// leading coefficient and degree at least one.
///
/// Only `real_roots` and `squarefree_degree` are filled; `positive_roots` is
/// zero. `None` signals inconsistent signs (never expected); the caller then
/// uses the pseudo-remainder sequence.
pub(super) fn multimodular_derivative_summary_with(
    polynomial: &[BigInt],
    is_rejected: &dyn Fn(u64) -> bool,
) -> Option<DerivativeSturmSummary> {
    debug_assert!(polynomial.last().is_some_and(|c| sign_i8(c) > 0));
    let digits = principal_subresultant_digits(polynomial, is_rejected);
    let signs: Vec<i8> = (0..digits.digits.len()).map(|j| digits.sign(j)).collect();
    let summary = summary_from_subresultant_signs(&signs);
    debug_assert!(
        summary.is_some(),
        "inconsistent subresultant signs {signs:?}"
    );
    summary
}

/// [`multimodular_derivative_summary_with`] using every available prime.
pub(super) fn multimodular_derivative_summary(
    polynomial: &[BigInt],
) -> Option<DerivativeSturmSummary> {
    multimodular_derivative_summary_with(polynomial, &|_| false)
}

#[cfg(test)]
mod tests;
