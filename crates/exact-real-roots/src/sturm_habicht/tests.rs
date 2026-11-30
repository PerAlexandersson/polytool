//! Differential tests of the multimodular Sturm--Habicht count against
//! determinant and pseudo-remainder oracles.

use super::*;
use crate::arithmetic::{poly_mul, primitive_positive, trim_slice};
use crate::prs::{
    derivative_sturm_summary, derivative_sturm_summary_prs, MULTIMODULAR_MINIMUM_DEGREE,
};
use num_traits::{One, Zero};

/// Deterministic SplitMix64 generator.
struct TestRng(u64);

impl TestRng {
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

    /// A uniformly random signed integer with at most `bits` bits.
    fn signed_integer(&mut self, bits: u64) -> BigInt {
        let mut value = BigInt::zero();
        let mut remaining = bits;
        while remaining > 0 {
            let take = remaining.min(64);
            let word = if take == 64 {
                self.next()
            } else {
                self.next() & ((1u64 << take) - 1)
            };
            value = (value << take) + BigInt::from(word);
            remaining -= take;
        }
        if self.next() & 1 == 1 {
            -value
        } else {
            value
        }
    }

    /// A random signed integer of `1..=maximum_bits` random bits.
    fn signed_integer_up_to(&mut self, maximum_bits: u64) -> BigInt {
        let bits = 1 + self.below(maximum_bits);
        self.signed_integer(bits)
    }

    fn small(&mut self, magnitude: i64) -> i64 {
        self.below(2 * magnitude as u64 + 1) as i64 - magnitude
    }
}

fn big(values: &[i64]) -> Vec<BigInt> {
    values.iter().map(|&v| BigInt::from(v)).collect()
}

fn power(base: &[BigInt], exponent: usize) -> Vec<BigInt> {
    let mut result = vec![BigInt::one()];
    for _ in 0..exponent {
        result = poly_mul(&result, base);
    }
    result
}

/// Exact integer from mixed-radix digits, in the symmetric range.
fn reconstruct(digits: &[u64], primes: &[u64]) -> BigInt {
    let mut value = BigInt::zero();
    let mut radix = BigInt::one();
    for (&digit, &prime) in digits.iter().zip(primes) {
        value += &radix * BigInt::from(digit);
        radix *= BigInt::from(prime);
    }
    if &value * 2 > radix {
        value - radix
    } else {
        value
    }
}

/// Fraction-free (Bareiss) determinant with row pivoting.
fn bareiss_determinant(mut matrix: Vec<Vec<BigInt>>) -> BigInt {
    let size = matrix.len();
    if size == 0 {
        return BigInt::one();
    }
    let mut sign = BigInt::one();
    let mut previous_pivot = BigInt::one();
    for k in 0..size {
        let Some(pivot_row) = (k..size).find(|&r| !matrix[r][k].is_zero()) else {
            return BigInt::zero();
        };
        if pivot_row != k {
            matrix.swap(pivot_row, k);
            sign = -sign;
        }
        for i in k + 1..size {
            for j in k + 1..size {
                let value = &matrix[i][j] * &matrix[k][k] - &matrix[i][k] * &matrix[k][j];
                matrix[i][j] = value / &previous_pivot;
            }
            matrix[i][k] = BigInt::zero();
        }
        previous_pivot = matrix[k][k].clone();
    }
    sign * &matrix[size - 1][size - 1]
}

/// `psc_j(P, P')` straight from its defining determinant (Collins' row order).
fn principal_subresultant_by_determinant(polynomial: &[BigInt], j: usize) -> BigInt {
    let n = polynomial.len() - 1;
    let m = n - 1;
    let derivative: Vec<BigInt> = polynomial
        .iter()
        .enumerate()
        .skip(1)
        .map(|(i, c)| c * BigInt::from(i))
        .collect();
    let columns = n + m - j;
    let size = n + m - 2 * j;
    let row = |coefficients: &[BigInt], shift: usize| -> Vec<BigInt> {
        // Column c holds the coefficient of x^(columns - 1 - c).
        (0..size)
            .map(|c| {
                let exponent = columns - 1 - c;
                exponent
                    .checked_sub(shift)
                    .and_then(|e| coefficients.get(e))
                    .cloned()
                    .unwrap_or_else(BigInt::zero)
            })
            .collect()
    };
    let mut matrix = Vec::with_capacity(size);
    for shift in (0..m - j).rev() {
        matrix.push(row(polynomial, shift));
    }
    for shift in (0..n - j).rev() {
        matrix.push(row(&derivative, shift));
    }
    bareiss_determinant(matrix)
}

fn normalized(coefficients: Vec<BigInt>) -> Vec<BigInt> {
    primitive_positive(trim_slice(&coefficients))
}

fn random_dense(degree: usize, bits: u64, zero_percent: u64, rng: &mut TestRng) -> Vec<BigInt> {
    let mut coefficients: Vec<BigInt> = (0..=degree)
        .map(|_| {
            if rng.below(100) < zero_percent {
                BigInt::zero()
            } else {
                rng.signed_integer(bits)
            }
        })
        .collect();
    while coefficients[degree].is_zero() {
        coefficients[degree] = rng.signed_integer(bits.max(1));
    }
    coefficients
}

/// A product of small random factors, some of them squared or cubed.
fn random_product_with_repeats(maximum_degree: usize, rng: &mut TestRng) -> Vec<BigInt> {
    let mut product = vec![BigInt::one()];
    while product.len() - 1 < maximum_degree {
        let factor_degree = 1 + rng.below(3) as usize;
        let factor = random_dense(factor_degree, 1 + rng.below(12), 20, rng);
        let multiplicity = 1 + rng.below(3) as usize;
        if product.len() - 1 + factor_degree * multiplicity > maximum_degree {
            break;
        }
        product = poly_mul(&product, &power(&factor, multiplicity));
    }
    if product.len() < 2 {
        product = poly_mul(&product, &big(&[rng.small(5), 1]));
    }
    product
}

/// Product of linear factors `b x - a` with small, often repeated or close roots.
fn random_linear_factor_product(degree: usize, root_bits: u64, rng: &mut TestRng) -> Vec<BigInt> {
    let mut product = vec![BigInt::one()];
    for _ in 0..degree {
        let numerator = rng.signed_integer(root_bits);
        let denominator = if rng.below(3) == 0 {
            BigInt::from(1 + rng.below(7))
        } else {
            BigInt::one()
        };
        product = poly_mul(&product, &[-numerator, denominator]);
    }
    product
}

/// Inputs whose remainder sequences are defective (degree gaps above one).
fn random_defective(maximum_degree: usize, rng: &mut TestRng) -> Vec<BigInt> {
    let degree = 2 + rng.below(maximum_degree as u64 - 1) as usize;
    match rng.below(4) {
        // Trinomials a x^n + b x^k + c.
        0 => {
            let mut p = vec![BigInt::zero(); degree + 1];
            p[degree] = BigInt::from(1 + rng.below(5));
            let middle = rng.below(degree as u64) as usize;
            p[middle] += rng.signed_integer_up_to(20);
            p[0] += rng.signed_integer_up_to(20);
            p
        }
        // Even polynomials Q(x^2) and odd polynomials x Q(x^2).
        1 => {
            let half = (degree / 2).max(1);
            let q = random_dense(half, 1 + rng.below(16), 30, rng);
            let mut p = vec![BigInt::zero(); 2 * half + 2];
            let offset = rng.below(2) as usize;
            for (i, c) in q.into_iter().enumerate() {
                p[2 * i + offset] = c;
            }
            trim_slice(&p)
        }
        // x^n + c, and x^n - c^n style binomials.
        2 => {
            let mut p = vec![BigInt::zero(); degree + 1];
            p[degree] = BigInt::one();
            p[0] = rng.signed_integer_up_to(30);
            if p[0].is_zero() {
                p[0] = BigInt::one();
            }
            p
        }
        // Polynomials in x^k: Q(x^k).
        _ => {
            let stride = 2 + rng.below(3) as usize;
            let inner = (degree / stride).max(1);
            let q = random_dense(inner, 1 + rng.below(10), 20, rng);
            let mut p = vec![BigInt::zero(); stride * inner + 1];
            for (i, c) in q.into_iter().enumerate() {
                p[stride * i] = c;
            }
            p
        }
    }
}

/// Cyclotomic-like products: (x^a - 1), (x^b + 1) and their powers.
fn random_cyclotomic_like(maximum_degree: usize, rng: &mut TestRng) -> Vec<BigInt> {
    let mut product = vec![BigInt::one()];
    loop {
        let exponent = 1 + rng.below(8) as usize;
        let mut factor = vec![BigInt::zero(); exponent + 1];
        factor[exponent] = BigInt::one();
        factor[0] = if rng.below(2) == 0 {
            -BigInt::one()
        } else {
            BigInt::one()
        };
        if product.len() - 1 + exponent > maximum_degree {
            break;
        }
        product = poly_mul(&product, &factor);
    }
    if product.len() < 2 {
        product = big(&[-1, 0, 1]);
    }
    product
}

/// Nearly degenerate inputs: clusters of close rational roots, perturbed
/// squares and Mignotte-type polynomials x^n - 2 (a x - 1)^2.
fn random_nearly_degenerate(maximum_degree: usize, rng: &mut TestRng) -> Vec<BigInt> {
    match rng.below(3) {
        0 => {
            let scale = BigInt::from(1u64 << (10 + rng.below(40)));
            let centre = rng.signed_integer(8) * &scale;
            let mut product = vec![BigInt::one()];
            let count = 2 + rng.below((maximum_degree as u64).min(12) - 1) as usize;
            for _ in 0..count {
                let offset = BigInt::from(rng.small(2));
                product = poly_mul(&product, &[-(&centre + offset), scale.clone()]);
            }
            product
        }
        1 => {
            let factor = random_dense(1 + rng.below(4) as usize, 1 + rng.below(20), 0, rng);
            let mut square = poly_mul(&factor, &factor);
            let sign = if rng.below(2) == 0 { 1 } else { -1 };
            square[0] += BigInt::from(sign);
            square
        }
        _ => {
            let degree = 3 + rng.below(maximum_degree as u64 - 2) as usize;
            let a = BigInt::from(2 + rng.below(1000));
            let mut p = vec![BigInt::zero(); degree + 1];
            p[degree] = BigInt::one();
            // -2 (a x - 1)^2 = -2 a^2 x^2 + 4 a x - 2.
            p[2] -= BigInt::from(2) * &a * &a;
            p[1] += BigInt::from(4) * &a;
            p[0] -= BigInt::from(2);
            p
        }
    }
}

/// The multimodular summary without the short-sequence routing shortcut.
fn forced_multimodular_summary(polynomial: &[BigInt]) -> Option<DerivativeSturmSummary> {
    multimodular_derivative_summary_with(polynomial, &|_| false)
}

fn assert_matches_prs(polynomial: &[BigInt], context: &str) {
    let p = normalized(polynomial.to_vec());
    if p.len() < 2 {
        return;
    }
    let expected = derivative_sturm_summary_prs(&p, true, false);
    let actual = forced_multimodular_summary(&p)
        .unwrap_or_else(|| panic!("inconsistent signs for {context}: {p:?}"));
    assert_eq!(
        (actual.real_roots, actual.squarefree_degree),
        (expected.real_roots, expected.squarefree_degree),
        "{context}: {p:?}"
    );
}

#[test]
fn barrett_shoup_and_inverse_agree_with_division() {
    let mut rng = TestRng(1);
    for prime in descending_word_primes(6).iter().copied() {
        let field = WordPrimeField::new(prime);
        for _ in 0..2000 {
            let wide = u128::from(rng.next()) << 64 | u128::from(rng.next());
            assert_eq!(field.reduce_u128(wide), (wide % u128::from(prime)) as u64);
            let a = rng.next() % prime;
            let b = rng.next() % prime;
            let expected = (u128::from(a) * u128::from(b) % u128::from(prime)) as u64;
            assert_eq!(field.mul(a, b), expected);
            assert_eq!(field.mul_shoup(a, b, field.shoup_quotient(b)), expected);
            assert_eq!(
                field.add(a, b),
                ((u128::from(a) + u128::from(b)) % u128::from(prime)) as u64
            );
            assert_eq!(field.add(field.sub(a, b), b), a);
            assert_eq!(field.add(field.neg(a), a), 0);
            if a != 0 {
                assert_eq!(field.mul(a, field.inverse(a)), 1);
            }
        }
        for extreme in [0, 1, prime - 1] {
            assert_eq!(
                field.mul(extreme, prime - 1),
                ((u128::from(extreme) * u128::from(prime - 1)) % u128::from(prime)) as u64
            );
            assert_eq!(
                field.mul_shoup(prime - 1, extreme, field.shoup_quotient(extreme)),
                field.mul(prime - 1, extreme)
            );
        }
    }
}

#[test]
fn word_primes_are_prime_descending_and_in_range() {
    let table = descending_word_primes(40);
    let primes = &table[..40];
    assert_eq!(primes[0], 9_223_372_036_854_775_783); // largest prime below 2^63
    for window in primes.windows(2) {
        assert!(window[0] > window[1]);
    }
    for &p in primes {
        assert!(p > 1 << 62 && p < 1 << 63);
        // Fermat check with an independent u128 % implementation.
        let mut result = 1u128;
        let mut base = 3u128;
        let mut exponent = p - 1;
        while exponent > 0 {
            if exponent & 1 == 1 {
                result = result * base % u128::from(p);
            }
            base = base * base % u128::from(p);
            exponent >>= 1;
        }
        assert_eq!(result, 1);
    }
    // Composites with no small factor are rejected: products of two primes
    // near 2^31.5 and a strong pseudoprime pattern.
    let a = 3_037_000_493u64; // prime
    let b = 3_037_000_453u64; // prime
    let product = a * b;
    if product > 1 << 62 {
        assert!(!is_word_prime(product));
    }
    // Every odd number between consecutive table primes is composite.
    for candidate in (primes[1] + 2..primes[0]).step_by(2) {
        assert!(!is_word_prime(candidate), "{candidate}");
    }
    // The cache returns a prefix-consistent longer table.
    assert_eq!(&descending_word_primes(80)[..40], primes);
}

#[test]
fn reconstructed_subresultants_equal_determinants() {
    let mut rng = TestRng(0x5eed_0001);
    let mut cases: Vec<Vec<BigInt>> = vec![
        big(&[-1, 0, 1]),
        big(&[1, 0, 1]),
        big(&[0, 0, 0, 1]),
        big(&[1, 0, 0, 0, 0, 1]),
        big(&[0, -1, 0, 1]),
        power(&big(&[1, 1]), 5),
        poly_mul(&power(&big(&[-2, 1]), 2), &power(&big(&[1, 0, 1]), 2)),
    ];
    for _ in 0..60 {
        let degree = 1 + rng.below(9) as usize;
        cases.push(random_dense(degree, 1 + rng.below(40), 30, &mut rng));
        cases.push(random_defective(9, &mut rng));
        cases.push(random_product_with_repeats(9, &mut rng));
    }
    for case in cases {
        let p = normalized(case);
        if p.len() < 2 {
            continue;
        }
        let digits = principal_subresultant_digits(&p, &|_| false);
        for j in 0..p.len() - 1 {
            let expected = principal_subresultant_by_determinant(&p, j);
            let actual = reconstruct(&digits.digits[j], &digits.primes);
            assert_eq!(actual, expected, "j={j}, p={p:?}");
            assert_eq!(digits.sign(j), sign_i8(&expected), "j={j}, p={p:?}");
        }
    }
}

#[test]
fn bounds_dominate_exact_subresultants() {
    // Small roots with large coefficients (where the root bound is the
    // smaller one), dense inputs and repeated roots.
    let mut rng = TestRng(0x5eed_0008);
    let mut cases = Vec::new();
    for _ in 0..40 {
        let degree = 1 + rng.below(10) as usize;
        cases.push(random_linear_factor_product(
            degree,
            1 + rng.below(12),
            &mut rng,
        ));
        cases.push(random_dense(degree, 1 + rng.below(100), 20, &mut rng));
        cases.push(random_product_with_repeats(10, &mut rng));
        cases.push(random_nearly_degenerate(10, &mut rng));
    }
    for case in cases {
        let p = normalized(case);
        if p.len() < 2 {
            continue;
        }
        let bounds = subresultant_bound_bits(&p);
        for (j, &bound) in bounds.iter().enumerate() {
            let exact = principal_subresultant_by_determinant(&p, j);
            assert!(
                exact.bits() <= bound,
                "j={j}, bound={bound}, {exact}, p={p:?}"
            );
        }
    }
    // Distinct roots spaced 2^s apart, where the pairwise root bound is the
    // smallest and close to the true size.
    for spacing_bits in [1u32, 16, 40, 64] {
        for degree in [2usize, 5, 8] {
            let spacing = BigInt::one() << spacing_bits;
            let mut p = vec![BigInt::one()];
            for index in 0..degree {
                let root: BigInt = BigInt::from(index as i64 - 3) * &spacing + 1;
                p = poly_mul(&p, &[-root, BigInt::one()]);
            }
            let bounds = subresultant_bound_bits(&p);
            for (j, &bound) in bounds.iter().enumerate() {
                let exact = principal_subresultant_by_determinant(&p, j);
                assert!(
                    exact.bits() <= bound,
                    "spaced j={j}, bound={bound}, p={p:?}"
                );
            }
            if spacing_bits >= 40 {
                let exact = principal_subresultant_by_determinant(&p, 0).bits();
                assert!(
                    bounds[0] <= exact + exact / 4 + 64,
                    "{} vs {exact}",
                    bounds[0]
                );
            }
        }
    }
    // For (x - 1) ... (x - 30) the root bound is far below Hadamard's
    // (several thousand bits) at j = 20.
    let mut product = vec![BigInt::one()];
    for root in 1..=30 {
        product = poly_mul(&product, &big(&[-root, 1]));
    }
    assert!(subresultant_bound_bits(&product)[20] < 2000);
}

#[test]
fn signs_of_hand_computed_examples() {
    // x^2 - 1: psc_1 = 2, psc_0 = res(P, P') = -4.
    let digits = principal_subresultant_digits(&big(&[-1, 0, 1]), &|_| false);
    assert_eq!(
        reconstruct(&digits.digits[1], &digits.primes),
        BigInt::from(2)
    );
    assert_eq!(
        reconstruct(&digits.digits[0], &digits.primes),
        BigInt::from(-4)
    );
    // x^2 + 1: psc_0 = 4, no real roots.
    let digits = principal_subresultant_digits(&big(&[1, 0, 1]), &|_| false);
    assert_eq!(
        reconstruct(&digits.digits[0], &digits.primes),
        BigInt::from(4)
    );
    assert_eq!(
        summary_from_subresultant_signs(&[1, 1]).map(|s| s.real_roots),
        Some(0)
    );
    assert_eq!(
        summary_from_subresultant_signs(&[-1, 1]).map(|s| s.real_roots),
        Some(2)
    );
    // An inconsistent sign pattern is rejected, never miscounted.
    assert_eq!(summary_from_subresultant_signs(&[1, -1]), None);
    assert_eq!(summary_from_subresultant_signs(&[0, 0, -1]), None);
}

#[test]
fn edge_cases_through_public_entry_points() {
    let zero: Vec<BigInt> = Vec::new();
    assert_eq!(crate::count_real_roots_prs_bigint_coeffs(&zero), 0);
    assert_eq!(
        crate::count_real_roots_prs_bigint_coeffs(&big(&[0, 0, 0])),
        0
    );
    assert_eq!(crate::count_real_roots_prs_bigint_coeffs(&big(&[-7])), 0);
    assert_eq!(crate::squarefree_degree_bigint_coeffs(&big(&[5, 0])), 0);
    // Above the routing threshold: (x - 1)^20 (x + 2)^3 x^5 and x^40 + 1.
    let repeated = poly_mul(
        &poly_mul(&power(&big(&[-1, 1]), 20), &power(&big(&[2, 1]), 3)),
        &power(&big(&[0, 1]), 5),
    );
    assert_eq!(crate::count_real_roots_prs_bigint_coeffs(&repeated), 3);
    assert_eq!(crate::squarefree_degree_bigint_coeffs(&repeated), 3);
    assert!(crate::is_real_rooted_prs_bigint_coeffs(&repeated));
    let mut binomial = vec![BigInt::zero(); 41];
    binomial[0] = BigInt::one();
    binomial[40] = BigInt::one();
    assert_eq!(crate::count_real_roots_prs_bigint_coeffs(&binomial), 0);
    binomial[0] = -BigInt::one();
    assert_eq!(crate::count_real_roots_prs_bigint_coeffs(&binomial), 2);
    // Negative leading coefficients and non-primitive inputs.
    let negated: Vec<BigInt> = repeated.iter().map(|c| -c * BigInt::from(6)).collect();
    assert_eq!(crate::count_real_roots_prs_bigint_coeffs(&negated), 3);
}

#[test]
fn routed_summary_matches_prs_above_threshold() {
    let mut rng = TestRng(0x5eed_0002);
    for _ in 0..40 {
        let degree = MULTIMODULAR_MINIMUM_DEGREE + rng.below(20) as usize;
        let p = random_dense(degree, 1 + rng.below(60), 20, &mut rng);
        let routed = derivative_sturm_summary(&p, true, false);
        let oracle = derivative_sturm_summary_prs(&p, true, false);
        assert_eq!(routed, oracle, "{p:?}");
        // Positive-root counts keep the PRS.
        assert_eq!(
            derivative_sturm_summary(&p, false, true),
            derivative_sturm_summary_prs(&p, false, true)
        );
    }
}

#[test]
fn random_dense_polynomials_match_prs() {
    let mut rng = TestRng(0x5eed_0003);
    for case in 0..2500 {
        // Mostly small, occasionally up to degree 60 and 200-bit coefficients.
        let (degree, bits) = if case % 10 == 0 {
            (1 + rng.below(60) as usize, 1 + rng.below(200))
        } else {
            (1 + rng.below(25) as usize, 1 + rng.below(80))
        };
        let zero_percent = [0, 0, 30, 60, 85][rng.below(5) as usize];
        let p = random_dense(degree, bits, zero_percent, &mut rng);
        assert_matches_prs(&p, &format!("dense case {case}"));
    }
}

#[test]
fn structured_polynomials_match_prs() {
    let mut rng = TestRng(0x5eed_0004);
    for case in 0..2500 {
        let maximum_degree = if case % 8 == 0 { 60 } else { 24 };
        let p = match case % 5 {
            0 => random_product_with_repeats(maximum_degree, &mut rng),
            1 => {
                let degree = 1 + rng.below(maximum_degree as u64) as usize;
                random_linear_factor_product(degree, 1 + rng.below(6), &mut rng)
            }
            2 => random_defective(maximum_degree, &mut rng),
            3 => random_cyclotomic_like(maximum_degree, &mut rng),
            _ => random_nearly_degenerate(maximum_degree, &mut rng),
        };
        assert_matches_prs(&p, &format!("structured case {case}"));
        // Squaring or multiplying by a random square keeps distinct roots
        // and exercises gcd chains of positive degree.
        if case % 7 == 0 && p.len() <= 25 {
            let square = poly_mul(&p, &p);
            assert_matches_prs(&square, &format!("squared structured case {case}"));
        }
    }
}

#[test]
fn forced_unlucky_primes_are_skipped() {
    let mut rng = TestRng(0x5eed_0005);
    let table = descending_word_primes(64);
    for skipped in [1usize, 3, 17, 50] {
        let rejected: Vec<u64> = table[..skipped].to_vec();
        for _ in 0..20 {
            let degree = 1 + rng.below(30) as usize;
            let p = normalized(random_dense(degree, 1 + rng.below(100), 25, &mut rng));
            if p.len() < 2 {
                continue;
            }
            let digits = principal_subresultant_digits(&p, &|q| rejected.contains(&q));
            assert!(digits.primes.iter().all(|q| !rejected.contains(q)));
            let reference = principal_subresultant_digits(&p, &|_| false);
            for j in 0..p.len() - 1 {
                assert_eq!(
                    reconstruct(&digits.digits[j], &digits.primes),
                    reconstruct(&reference.digits[j], &reference.primes)
                );
            }
            assert_eq!(
                multimodular_derivative_summary_with(&p, &|q| rejected.contains(&q)),
                Some(derivative_sturm_summary_prs(&p, true, false)).map(|s| {
                    DerivativeSturmSummary {
                        positive_roots: 0,
                        ..s
                    }
                })
            );
        }
    }
}

#[test]
fn primes_dividing_the_leading_coefficient_are_skipped() {
    // lc(P) = p_0 p_1 p_2, so the first three table primes are unlucky.
    let table = descending_word_primes(8);
    let leading: BigInt = table[..3].iter().map(|&p| BigInt::from(p)).product();
    let mut rng = TestRng(0x5eed_0006);
    for degree in [1usize, 2, 5, 13, 30] {
        let mut p = random_dense(degree, 40, 10, &mut rng);
        p[degree] = leading.clone();
        let p = normalized(p);
        let digits = principal_subresultant_digits(&p, &|_| false);
        assert!(!digits.primes.iter().any(|q| table[..3].contains(q)));
        for j in 0..degree.min(6) {
            if degree <= 8 {
                assert_eq!(
                    reconstruct(&digits.digits[j], &digits.primes),
                    principal_subresultant_by_determinant(&p, j)
                );
            }
        }
        assert_matches_prs(&p, "leading coefficient divisible by table primes");
    }
}

#[test]
fn large_coefficient_signs_near_the_bound() {
    // Large coefficients make the reconstruction use many primes; the
    // determinant oracle still fixes every value exactly.
    let mut rng = TestRng(0x5eed_0007);
    for _ in 0..6 {
        let degree = 2 + rng.below(5) as usize;
        let p = normalized(random_dense(degree, 300 + rng.below(400), 0, &mut rng));
        let digits = principal_subresultant_digits(&p, &|_| false);
        for j in 0..degree {
            assert_eq!(
                reconstruct(&digits.digits[j], &digits.primes),
                principal_subresultant_by_determinant(&p, j)
            );
        }
        assert_matches_prs(&p, "large coefficients");
    }
}

#[test]
fn probe_keeps_short_sequences_and_hands_dense_inputs_over() {
    // (x - 1)^60 (x + 2)^30 (x - 3)^9: three distinct roots, a very short
    // remainder sequence; the PRS finishes within its predicted budget.
    let repeated = normalized(poly_mul(
        &poly_mul(&power(&big(&[-1, 1]), 60), &power(&big(&[2, 1]), 30)),
        &power(&big(&[-3, 1]), 9),
    ));
    assert!(crate::prs::pseudo_remainder_probe_completes(&repeated));
    assert_eq!(crate::count_real_roots_prs_bigint_coeffs(&repeated), 3);
    // A dense degree-60 input with 64-bit coefficients goes to the modular route.
    let dense = timing_input("dense", 60, 64);
    assert!(!crate::prs::pseudo_remainder_probe_completes(&dense));
    assert_eq!(
        derivative_sturm_summary(&dense, true, false),
        derivative_sturm_summary_prs(&dense, true, false)
    );
}

/// Eulerian polynomial `A_n(t) = sum_k A(n, k) t^k` (degree `n - 1`).
fn eulerian(n: usize) -> Vec<BigInt> {
    let mut row = vec![BigInt::one()];
    for m in 2..=n {
        let mut next = vec![BigInt::zero(); m];
        for (k, value) in row.iter().enumerate() {
            next[k] += value * BigInt::from(k + 1);
            next[k + 1] += value * BigInt::from(m - k - 1);
        }
        row = next;
    }
    row
}

/// A timing input of the given shape, degree and coefficient (or root) bits.
fn timing_input(shape: &str, degree: usize, bits: u64) -> Vec<BigInt> {
    let mut rng = TestRng(0x7173 ^ (degree as u64) << 16 ^ bits);
    let polynomial = match shape {
        "dense" => random_dense(degree, bits, 0, &mut rng),
        "sparse" => random_dense(degree, bits, 70, &mut rng),
        // The `polytool bench kernels` shape: roots below 2^(bits/8), many repeated.
        "linear_factors" => {
            let root_bits = (bits / 8).max(2);
            let mut product = vec![BigInt::one()];
            for _ in 0..degree {
                let root = rng.signed_integer(root_bits);
                product = poly_mul(&product, &[-root, BigInt::one()]);
            }
            product
        }
        // Distinct integer roots spaced 2^(bits/8) apart.
        "distinct_roots" => {
            let spacing = BigInt::one() << (bits / 8).max(1);
            let mut product = vec![BigInt::one()];
            for index in 0..degree {
                let root: BigInt = BigInt::from(index as i64 - (degree as i64) / 2) * &spacing + 1;
                product = poly_mul(&product, &[-root, BigInt::one()]);
            }
            product
        }
        // Q^2 for a random dense Q: gcd(P, P') = Q.
        "square" => {
            let half = random_dense((degree / 2).max(1), bits, 0, &mut rng);
            poly_mul(&half, &half)
        }
        "eulerian" => eulerian(degree + 1),
        _ => unreachable!("unknown timing shape"),
    };
    normalized(polynomial)
}

/// Best wall time in milliseconds (three runs, or one for slow cases).
fn best_milliseconds(run: &dyn Fn() -> DerivativeSturmSummary) -> (f64, DerivativeSturmSummary) {
    use std::time::Instant;
    let start = Instant::now();
    let result = run();
    let mut best = start.elapsed().as_secs_f64() * 1e3;
    if best < 500.0 {
        for _ in 0..2 {
            let start = Instant::now();
            std::hint::black_box(run());
            best = best.min(start.elapsed().as_secs_f64() * 1e3);
        }
    }
    (best, result)
}

/// Release timing of the multimodular count against the streamed PRS.
///
/// Run with `cargo test --release -p exact-real-roots sturm_habicht_timing --
/// --ignored --nocapture`. Columns: PRS, multimodular forced, and the routed
/// default (`derivative_sturm_summary`).
#[test]
#[ignore = "timing run"]
fn sturm_habicht_timing() {
    println!(
        "shape\tdegree\tbits\tprs_ms\tmultimodular_ms\trouted_ms\tprs/routed\tprobe_completes"
    );
    let shapes = [
        "dense",
        "sparse",
        "linear_factors",
        "distinct_roots",
        "square",
        "eulerian",
    ];
    for shape in shapes {
        for degree in [8usize, 10, 12, 16, 20, 30, 50, 100, 200] {
            if degree == 200 && !matches!(shape, "dense" | "sparse" | "square") {
                continue;
            }
            let bit_list: &[u64] = if shape == "eulerian" {
                &[0]
            } else if degree == 200 {
                &[8, 64]
            } else {
                &[8, 64, 256]
            };
            for &bits in bit_list {
                let p = timing_input(shape, degree, bits);
                let (prs_ms, prs) =
                    best_milliseconds(&|| derivative_sturm_summary_prs(&p, true, false));
                let (mm_ms, mm) = best_milliseconds(&|| {
                    forced_multimodular_summary(&p).expect("consistent signs")
                });
                let (routed_ms, routed) =
                    best_milliseconds(&|| derivative_sturm_summary(&p, true, false));
                assert_eq!(
                    (mm.real_roots, mm.squarefree_degree),
                    (prs.real_roots, prs.squarefree_degree)
                );
                assert_eq!(routed, prs);
                let probe_completes = crate::prs::pseudo_remainder_probe_completes(&p);
                println!(
                    "{shape}\t{degree}\t{bits}\t{prs_ms:.3}\t{mm_ms:.3}\t{routed_ms:.3}\t{:.1}\t{probe_completes}",
                    prs_ms / routed_ms,
                );
            }
        }
    }
}

#[test]
fn power_of_two_scaling_divides_exactly() {
    use crate::prs::divide_exactly;
    let divisor = BigInt::from(3) << 130;
    let mut values: Vec<BigInt> = [-7i64, 0, 5, 1 << 40]
        .iter()
        .map(|&v| BigInt::from(v) * &divisor)
        .collect();
    divide_exactly(&mut values, &divisor);
    assert_eq!(values, big(&[-7, 0, 5, 1 << 40]));
    // A pure power of two and an odd divisor.
    let mut values = vec![BigInt::from(-12) << 70, BigInt::from(5) << 64];
    divide_exactly(&mut values, &(BigInt::one() << 64));
    assert_eq!(values, vec![BigInt::from(-12) << 6, BigInt::from(5)]);
    let mut values = big(&[-21, 14]);
    divide_exactly(&mut values, &BigInt::from(7));
    assert_eq!(values, big(&[-3, 2]));
}

#[test]
fn power_of_two_spaced_roots_are_counted_on_every_route() {
    // prod (x - (i 2^s + 1)) has `degree` distinct real roots; its
    // subresultants carry large powers of two (the shifted exact divisions),
    // and times (x^2 + 2^(2s)) it keeps that count.
    for spacing_bits in [1u32, 31, 32, 64, 100] {
        let spacing = BigInt::one() << spacing_bits;
        for degree in [16usize, 24, 33] {
            let mut p = vec![BigInt::one()];
            for index in 0..degree {
                let root: BigInt = BigInt::from(index as i64 - (degree as i64) / 2) * &spacing + 1;
                p = poly_mul(&p, &[-root, BigInt::one()]);
            }
            let p = normalized(p);
            let with_complex = normalized(poly_mul(
                &p,
                &[&spacing * &spacing, BigInt::zero(), BigInt::one()],
            ));
            for (polynomial, roots) in [(&p, degree), (&with_complex, degree)] {
                let prs = derivative_sturm_summary_prs(polynomial, true, false);
                assert_eq!(
                    prs.real_roots, roots,
                    "PRS, 2^{spacing_bits}, degree {degree}"
                );
                assert_eq!(derivative_sturm_summary(polynomial, true, false), prs);
                let forced = forced_multimodular_summary(polynomial).expect("consistent signs");
                assert_eq!(forced.real_roots, roots);
            }
        }
    }
}
