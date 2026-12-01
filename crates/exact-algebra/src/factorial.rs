//! Exact factorials, falling factorials and multinomial coefficients.
//!
//! Factorials pack consecutive factors into `u64` words and multiply the words in a
//! balanced product tree, so large factorials use the subquadratic multiplication of
//! `num-bigint` instead of `n` linear-time steps.
//!
//! Conventions: `0! = 1`; the falling factorial `x (x-1) ... (x-k+1)` is `1` for
//! `k = 0` and is defined for every integer `x`; `multinomial_bigint(&[]) = 1`.

use crate::binomial::{balanced_product, binomial_bigint};
use num_bigint::{BigInt, BigUint};

/// The factorial `n!` as an exact [`BigInt`] (`0! = 1`).
///
/// ```
/// use exact_algebra::factorial::factorial_bigint;
/// assert_eq!(factorial_bigint(20).to_string(), "2432902008176640000");
/// ```
pub fn factorial_bigint(n: usize) -> BigInt {
    BigInt::from(product_of_range(2, n))
}

/// The falling factorial `x (x-1) ... (x-k+1)` as an exact [`BigInt`].
///
/// `k = 0` gives `1`. The argument `x` may be negative or smaller than `k`
/// (then the product contains a zero factor exactly when `0 <= x < k`).
///
/// ```
/// use exact_algebra::factorial::falling_factorial_bigint;
/// use num_bigint::BigInt;
/// assert_eq!(falling_factorial_bigint(&BigInt::from(-2), 3), BigInt::from(-24));
/// assert_eq!(falling_factorial_bigint(&BigInt::from(5), 2), BigInt::from(20));
/// ```
pub fn falling_factorial_bigint(x: &BigInt, k: usize) -> BigInt {
    if k == 0 {
        return BigInt::from(1u8);
    }
    let last = x - BigInt::from(k - 1);
    // A machine-word range `last..=x` of positive factors: a packed product tree.
    if let (Ok(first), Ok(top)) = (usize::try_from(&last), usize::try_from(x)) {
        if first >= 1 {
            return BigInt::from(product_of_range(first, top));
        }
        // 0 <= last <= x: the product contains the factor zero.
        return BigInt::from(0u8);
    }
    let factors: Vec<BigInt> = (0..k).map(|offset| x - BigInt::from(offset)).collect();
    balanced_product_signed(&factors)
}

/// The multinomial coefficient `(p_1 + ... + p_m)! / (p_1! ... p_m!)`.
///
/// The empty slice and all-zero parts give `1`. Computed as a product of
/// binomials `C(p_1 + ... + p_i, p_i)`, so no huge factorial is formed.
///
/// ```
/// use exact_algebra::factorial::multinomial_bigint;
/// assert_eq!(multinomial_bigint(&[2, 1, 1]).to_string(), "12");
/// ```
pub fn multinomial_bigint(parts: &[usize]) -> BigInt {
    let mut total = 0usize;
    let mut result = BigInt::from(1u8);
    for &part in parts {
        total += part;
        result *= binomial_bigint(total, part);
    }
    result
}

/// `first (first + 1) ... last` (`1` when the range is empty) with the factors packed
/// into `u64` words and the words multiplied in a balanced tree.
fn product_of_range(first: usize, last: usize) -> BigUint {
    let mut words = Vec::new();
    let mut word = 1u64;
    for factor in first..=last {
        let factor = u64::try_from(factor).expect("usize fits in u64");
        match word.checked_mul(factor) {
            Some(next) => word = next,
            None => {
                words.push(BigUint::from(word));
                word = factor;
            }
        }
    }
    words.push(BigUint::from(word));
    balanced_product(&words)
}

fn balanced_product_signed(factors: &[BigInt]) -> BigInt {
    match factors {
        [] => BigInt::from(1u8),
        [single] => single.clone(),
        _ => {
            let (left, right) = factors.split_at(factors.len() / 2);
            balanced_product_signed(left) * balanced_product_signed(right)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn falling_by_loop(x: &BigInt, k: usize) -> BigInt {
        (0..k).fold(BigInt::from(1), |product, offset| {
            product * (x - BigInt::from(offset))
        })
    }

    #[test]
    fn factorials_match_the_product_loop() {
        let mut expected = BigInt::from(1);
        for n in 0..400 {
            if n > 1 {
                expected *= BigInt::from(n);
            }
            assert_eq!(factorial_bigint(n), expected, "{n}!");
        }
    }

    #[test]
    fn falling_factorials_for_every_sign_and_size() {
        for x in [-7i64, -1, 0, 1, 2, 5, 9, 40] {
            for k in 0..12 {
                let x = BigInt::from(x);
                assert_eq!(
                    falling_factorial_bigint(&x, k),
                    falling_by_loop(&x, k),
                    "({x})_{k}"
                );
            }
        }
        let huge = BigInt::from(u64::MAX) * 7u8;
        assert_eq!(
            falling_factorial_bigint(&huge, 5),
            falling_by_loop(&huge, 5)
        );
        assert_eq!(
            falling_factorial_bigint(&BigInt::from(300), 300),
            factorial_bigint(300)
        );
    }

    #[test]
    fn multinomials() {
        assert_eq!(multinomial_bigint(&[]), BigInt::from(1));
        assert_eq!(multinomial_bigint(&[0, 3, 0]), BigInt::from(1));
        assert_eq!(multinomial_bigint(&[2, 1, 1]), BigInt::from(12));
        assert_eq!(
            multinomial_bigint(&[50, 50]),
            crate::binomial::binomial_bigint(100, 50)
        );
    }
}
