//! Exact binomial coefficients: single values and whole rows.
//!
//! These are the kernels behind `polytool::numeric`'s binomials and the binomials of
//! the sibling crates. Small values run in machine words (no allocation per step) and
//! then continue with in-place single-word multiplications and divisions of one
//! [`BigUint`]. Large single values (`min(k, n - k)` at least
//! [`PRIME_FACTORIZATION_THRESHOLD`] and `n` not too large against it) are assembled from their prime factorization
//! (Legendre's formula) by a balanced product tree, which uses the subquadratic
//! multiplication of `num-bigint` instead of `min(k, n - k)` linear-time steps.
//!
//! Conventions: `C(n, k) = 0` for `k > n`; `C(n, 0) = C(n, n) = 1`.

use num_bigint::{BigInt, BigUint};
use num_integer::Integer;

/// The binomial coefficient `C(n, k)` as an exact [`BigInt`] (`0` when `k > n`).
///
/// Uses the multiplicative formula `C(m, i) = C(m - 1, i - 1) m / i` with the
/// smaller of `k` and `n - k` steps. Every step is exact. Steps run on `u64`
/// values with a `u128` product while the value fits in a word, then on one
/// [`BigUint`] with single-word operands.
///
/// ```
/// use exact_algebra::binomial::binomial_bigint;
/// assert_eq!(binomial_bigint(5, 2).to_string(), "10");
/// assert_eq!(binomial_bigint(3, 5).to_string(), "0");
/// assert_eq!(binomial_bigint(100, 50).to_string(), "100891344545564193334812497256");
/// ```
pub fn binomial_bigint(n: usize, k: usize) -> BigInt {
    if k > n {
        return BigInt::from(0u8);
    }
    let k = k.min(n - k);
    if prime_factorization_pays(n, k) {
        return BigInt::from(binomial_by_prime_factorization(n, k));
    }
    let base = n - k;
    let mut word = 1u64;
    let mut step = 1;
    // After step i the value is C(base + i, i).
    while step <= k {
        let product = u128::from(word) * word_of(base + step);
        match u64::try_from(product / word_of(step)) {
            Ok(next) => word = next,
            Err(_) => break,
        }
        step += 1;
    }
    if step > k {
        return BigInt::from(word);
    }
    let mut value = BigUint::from(word);
    for i in step..=k {
        multiply_word(&mut value, base + i);
        divide_word(&mut value, i);
    }
    BigInt::from(value)
}

/// The checked binomial coefficient `C(n, k)` as a `u128`.
///
/// Returns `Some(0)` when `k > n` and `None` if the value does not fit in a
/// `u128`. Intermediate values never exceed the result, and every product is
/// checked, so the function never panics.
///
/// ```
/// use exact_algebra::binomial::binomial_u128;
/// assert_eq!(binomial_u128(10, 3), Some(120));
/// assert_eq!(binomial_u128(200, 100), None);
/// ```
pub fn binomial_u128(n: usize, k: usize) -> Option<u128> {
    if k > n {
        return Some(0);
    }
    let k = k.min(n - k);
    let mut result = 1u128;
    for i in 1..=k {
        // C(n-k+i, i) = C(n-k+i-1, i-1) * factor / i.  After cancelling
        // g = gcd(factor, i), the reduced divisor is coprime to the reduced
        // factor and therefore divides the previous value exactly.
        let mut factor = (n - k + i) as u128;
        let mut divisor = i as u128;
        let g = Integer::gcd(&factor, &divisor);
        factor /= g;
        divisor /= g;
        result = (result / divisor).checked_mul(factor)?;
    }
    Some(result)
}

/// The row `[C(n, 0), C(n, 1), ..., C(n, n)]` as exact [`BigInt`]s.
///
/// Computes the first half with `C(n, j) = C(n, j - 1) (n - j + 1) / j` (in machine
/// words while the values fit, then with single-word big-integer operations) and
/// mirrors it, so the row costs `n / 2` exact steps instead of the `O(n^2)` of
/// separate [`binomial_bigint`] calls.
///
/// ```
/// use exact_algebra::binomial::binomial_row_bigint;
/// let row: Vec<String> = binomial_row_bigint(4).iter().map(ToString::to_string).collect();
/// assert_eq!(row, ["1", "4", "6", "4", "1"]);
/// ```
///
/// # Panics
///
/// When the row of `n + 1` entries cannot be allocated (always for
/// `n == usize::MAX`).
pub fn binomial_row_bigint(n: usize) -> Vec<BigInt> {
    let half = n / 2;
    let length = n
        .checked_add(1)
        .expect("binomial row length overflows usize");
    let mut row = Vec::with_capacity(length);
    row.push(BigInt::from(1u8));
    let mut word = 1u64;
    let mut j = 1;
    while j <= half {
        let product = u128::from(word) * word_of(n - j + 1);
        match u64::try_from(product / word_of(j)) {
            Ok(next) => word = next,
            Err(_) => break,
        }
        row.push(BigInt::from(word));
        j += 1;
    }
    if j <= half {
        let mut value = BigUint::from(word);
        while j <= half {
            multiply_word(&mut value, n - j + 1);
            divide_word(&mut value, j);
            row.push(BigInt::from(value.clone()));
            j += 1;
        }
    }
    for j in half + 1..=n {
        let mirrored = row[n - j].clone();
        row.push(mirrored);
    }
    row
}

/// From this `min(k, n - k)` on, [`binomial_bigint`] may multiply the prime powers of
/// `C(n, k)` in a product tree, when `n` is also at most about `k^2 log2(n / k) / 16`.
pub const PRIME_FACTORIZATION_THRESHOLD: usize = 32;

/// The prime-factorization route sieves the primes up to `n`, so it is used only up to
/// this `n` (a sieve of a few megabytes); beyond it the multiplicative formula is used.
const PRIME_FACTORIZATION_MAXIMUM_N: usize = 1 << 24;

/// Whether the prime-factorization route is cheaper for `C(n, k)`, `k <= n - k`.
///
/// The sieve costs about `n` operations; the multiplicative formula about `k` steps on
/// values of `k log2(n / k) / 64` words. The rule `n <= k^2 log2(n / k) / 16` was
/// measured: at `C(2000, 128)` the routes take 3.2 and 4.1 microseconds, at
/// `C(20000, 10000)` 63 and 9,000 microseconds.
fn prime_factorization_pays(n: usize, k: usize) -> bool {
    if k < PRIME_FACTORIZATION_THRESHOLD || n > PRIME_FACTORIZATION_MAXIMUM_N {
        return false;
    }
    let bits = (n / k).ilog2() as usize + 1;
    n <= k.saturating_mul(k).saturating_mul(bits) / 16
}

/// `C(n, k)` as the product of `p^e_p` over the primes `p <= n`, with
/// `e_p = sum_i (floor(n / p^i) - floor(k / p^i) - floor((n - k) / p^i))` (Legendre).
/// The prime powers are packed into `u64` words and multiplied in a balanced tree.
fn binomial_by_prime_factorization(n: usize, k: usize) -> BigUint {
    let mut words = Vec::new();
    let mut word = 1u64;
    for p in primes_up_to(n) {
        let mut exponent = 0u32;
        let mut power = p;
        loop {
            exponent += u32::try_from(n / power - k / power - (n - k) / power)
                .expect("a Legendre term is at most log2(n)");
            match power.checked_mul(p) {
                Some(next) if next <= n => power = next,
                _ => break,
            }
        }
        let p = u64::try_from(p).expect("usize fits in u64");
        for _ in 0..exponent {
            match word.checked_mul(p) {
                Some(next) => word = next,
                None => {
                    words.push(BigUint::from(word));
                    word = p;
                }
            }
        }
    }
    words.push(BigUint::from(word));
    balanced_product(&words)
}

/// The primes up to `n` by the sieve of Eratosthenes.
fn primes_up_to(n: usize) -> impl Iterator<Item = usize> {
    let mut composite = vec![false; n + 1];
    let mut p = 2;
    while p * p <= n {
        if !composite[p] {
            for multiple in (p * p..=n).step_by(p) {
                composite[multiple] = true;
            }
        }
        p += 1;
    }
    composite
        .into_iter()
        .enumerate()
        .skip(2)
        .filter_map(|(value, is_composite)| (!is_composite).then_some(value))
}

pub(crate) fn balanced_product(factors: &[BigUint]) -> BigUint {
    match factors {
        [] => BigUint::from(1u8),
        [single] => single.clone(),
        _ => {
            let (left, right) = factors.split_at(factors.len() / 2);
            balanced_product(left) * balanced_product(right)
        }
    }
}

fn word_of(value: usize) -> u128 {
    u128::try_from(value).expect("usize fits in u128")
}

fn multiply_word(value: &mut BigUint, factor: usize) {
    *value *= u64::try_from(factor).expect("usize fits in u64");
}

fn divide_word(value: &mut BigUint, divisor: usize) {
    *value /= u64::try_from(divisor).expect("usize fits in u64");
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pascal(rows: usize) -> Vec<Vec<BigInt>> {
        let mut triangle: Vec<Vec<BigInt>> = vec![vec![BigInt::from(1)]];
        for n in 1..rows {
            let previous = &triangle[n - 1];
            let mut row = vec![BigInt::from(1)];
            for k in 1..n {
                row.push(&previous[k - 1] + &previous[k]);
            }
            row.push(BigInt::from(1));
            triangle.push(row);
        }
        triangle
    }

    #[test]
    #[should_panic(expected = "binomial row length overflows usize")]
    fn row_length_overflow_is_checked() {
        binomial_row_bigint(usize::MAX);
    }

    #[test]
    fn values_and_rows_match_pascal_across_the_word_boundary() {
        // C(n, n/2) leaves u64 at n = 68 and u128 at n = 132.
        for (n, row) in pascal(200).iter().enumerate() {
            assert_eq!(&binomial_row_bigint(n), row, "row {n}");
            for (k, value) in row.iter().enumerate() {
                assert_eq!(&binomial_bigint(n, k), value, "C({n}, {k})");
                assert_eq!(
                    binomial_u128(n, k).map(BigInt::from).as_ref(),
                    (value.bits() <= 128).then_some(value),
                    "C({n}, {k}) as u128"
                );
            }
            assert_eq!(binomial_bigint(n, n + 1), BigInt::from(0));
        }
    }

    #[test]
    fn large_arguments_stay_exact() {
        // C(n, 2) with a large n.
        let n = 1_000_000_000usize;
        let expected = BigInt::from(n) * BigInt::from(n - 1) / BigInt::from(2);
        assert_eq!(binomial_bigint(n, 2), expected);
        assert_eq!(binomial_bigint(n, n - 2), expected);
        let row = binomial_row_bigint(1000);
        assert_eq!(row.iter().sum::<BigInt>(), BigInt::from(1) << 1000usize);
        assert_eq!(row[500], binomial_bigint(1000, 500));
        // The Pascal test above covers both routes (the prime route from C(64, 32) on);
        // here they agree on a large central value.
        assert!(prime_factorization_pays(64, 32) && !prime_factorization_pays(1000, 32));
        let n = 6000;
        let multiplicative = (1..=n / 2).fold(BigUint::from(1u8), |mut value, i| {
            multiply_word(&mut value, n / 2 + i);
            divide_word(&mut value, i);
            value
        });
        assert_eq!(binomial_bigint(n, n / 2), BigInt::from(multiplicative));
    }
}
