//! Differential tests of [`Rational`] against `num_rational::BigRational`.

use super::gcd::{gcd_biguint, gcd_u128, gcd_u64, remainder_u64};
use super::*;
use num_bigint::BigUint;
use num_integer::Integer;
use std::collections::hash_map::DefaultHasher;
use std::hash::{Hash, Hasher};

/// A deterministic SplitMix64 generator.
struct SplitMix(u64);

impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn below(&mut self, bound: u64) -> u64 {
        self.next() % bound
    }

    /// A nonnegative integer with a uniformly chosen bit length up to `bits`.
    fn biguint(&mut self, bits: u64) -> BigUint {
        let length = self.below(bits + 1);
        let mut digits = Vec::new();
        let mut remaining = length;
        while remaining > 0 {
            let take = remaining.min(64);
            let digit = if take == 64 {
                self.next()
            } else {
                self.next() & ((1u64 << take) - 1)
            };
            digits.push(digit);
            remaining -= take;
        }
        let mut value = BigUint::zero();
        for digit in digits.iter().rev() {
            value = (value << 64u32) + BigUint::from(*digit);
        }
        value
    }

    fn bigint(&mut self, bits: u64) -> BigInt {
        let magnitude = self.biguint(bits);
        if self.next() & 1 == 1 {
            -BigInt::from(magnitude)
        } else {
            BigInt::from(magnitude)
        }
    }
}

fn big(value: i128) -> BigInt {
    BigInt::from(value)
}

fn power_of_two(exponent: u32) -> BigInt {
    BigInt::one() << exponent
}

/// Numerators around the inline boundaries.
fn boundary_numerators() -> Vec<BigInt> {
    let mut values = vec![
        big(0),
        big(1),
        big(-1),
        big(2),
        big(-3),
        big(6),
        big(i128::from(i64::MAX)),
        big(i128::from(i64::MIN)),
        big(i128::from(i64::MIN) + 1),
        big(i128::from(i64::MAX) - 1),
        big(1 << 62),
        big(-(1 << 62)),
        big(1 << 63),
        big(-(1 << 63) - 1),
        big(i128::from(u64::MAX)),
        big(-i128::from(u64::MAX)),
        big(1 << 64),
        big(3 << 70),
        big(i128::MAX),
        big(i128::MIN),
        power_of_two(127),
        power_of_two(128),
        -power_of_two(200),
    ];
    values.push(&values[6] * &values[6]);
    values
}

/// Positive denominators around the inline boundaries.
fn boundary_denominators() -> Vec<BigInt> {
    vec![
        big(1),
        big(2),
        big(3),
        big(4),
        big(6),
        big(i128::from(i64::MAX)),
        big(1 << 63),
        big((1 << 63) + 1),
        big(i128::from(u64::MAX) - 1),
        big(i128::from(u64::MAX)),
        big(1 << 64),
        big((1 << 64) + 1),
        big(3 << 70),
        big(i128::MAX),
        power_of_two(128),
        power_of_two(130) * 3,
    ]
}

/// Boundary values and seeded random values of several sizes.
fn sample_values(seed: u64, random: usize) -> Vec<BigRational> {
    let mut values = Vec::new();
    for numerator in boundary_numerators() {
        for denominator in boundary_denominators() {
            values.push(BigRational::new(numerator.clone(), denominator));
        }
    }
    let mut rng = SplitMix(seed);
    for index in 0..random {
        let bits = [8, 32, 63, 64, 65, 100, 130, 300][index % 8];
        let numerator = rng.bigint(bits);
        let mut denominator = rng.biguint(bits);
        if denominator.is_zero() {
            denominator = BigUint::one();
        }
        values.push(BigRational::new(numerator, BigInt::from(denominator)));
    }
    values
}

/// The canonical representation of `expected`: inline exactly when it fits.
fn assert_canonical(actual: &Rational, expected: &BigRational, context: &str) {
    assert_eq!(&actual.to_big_rational(), expected, "{context}");
    let fits = expected.numer().to_i64().is_some() && expected.denom().to_u64().is_some();
    assert_eq!(actual.is_inline(), fits, "{context}: representation");
    if let Some((numerator, denominator)) = actual.inline_parts() {
        assert!(denominator >= 1, "{context}");
        assert_eq!(
            gcd_u64(numerator.unsigned_abs(), denominator),
            1,
            "{context}"
        );
    }
}

fn hash_of(value: &Rational) -> u64 {
    let mut hasher = DefaultHasher::new();
    value.hash(&mut hasher);
    hasher.finish()
}

#[test]
fn the_inline_form_is_three_words() {
    assert_eq!(std::mem::size_of::<Rational>(), 24);
}

#[test]
fn arithmetic_matches_big_rational_at_the_boundaries_and_on_random_values() {
    let values = sample_values(0x5EED_0001, 160);
    let converted: Vec<Rational> = values.iter().map(Rational::from).collect();
    for (x, bx) in converted.iter().zip(&values) {
        assert_canonical(x, bx, "conversion");
        assert_canonical(&-x, &-bx, "negation");
        assert_canonical(&x.abs(), &bx.abs(), "absolute value");
        for (y, by) in converted.iter().zip(&values) {
            let context = format!("{bx} and {by}");
            assert_canonical(&(x + y), &(bx + by), &format!("{context}: sum"));
            assert_canonical(&(x - y), &(bx - by), &format!("{context}: difference"));
            assert_canonical(&(x * y), &(bx * by), &format!("{context}: product"));
            if !by.is_zero() {
                assert_canonical(&(x / y), &(bx / by), &format!("{context}: quotient"));
                assert_canonical(&(x % y), &(bx % by), &format!("{context}: remainder"));
            }
            assert_eq!(x.cmp(y), bx.cmp(by), "{context}: order");
            assert_eq!(x == y, bx == by, "{context}: equality");
            let mut accumulated = x.clone();
            accumulated += y;
            accumulated *= y;
            accumulated -= x;
            assert_canonical(
                &accumulated,
                &((bx + by) * by - bx),
                &format!("{context}: assignment operators"),
            );
        }
    }
}

#[test]
fn owned_and_borrowed_operators_agree() {
    let values = sample_values(0x5EED_0002, 24);
    let converted: Vec<Rational> = values.iter().map(Rational::from).collect();
    for x in &converted {
        for y in &converted {
            let sum = x + y;
            assert_eq!(x.clone() + y.clone(), sum);
            assert_eq!(x.clone() + y, sum);
            assert_eq!(x + y.clone(), sum);
            let product = x * y;
            assert_eq!(x.clone() * y.clone(), product);
            assert_eq!(-(x.clone()) * y, -(&product));
        }
    }
}

#[test]
fn overflow_promotes_and_results_that_fit_demote() {
    let max = Rational::from(i64::MAX);
    let min = Rational::from(i64::MIN);
    let promoted = &max + &Rational::one();
    assert!(!promoted.is_inline());
    assert!((&promoted - &Rational::one()).is_inline());
    assert_eq!(&promoted - &Rational::one(), max);
    // -i64::MIN does not fit, and negating it back demotes.
    let negated = -&min;
    assert!(!negated.is_inline());
    assert_eq!(-&negated, min);
    assert!((-&negated).is_inline());
    // Denominators up to u64::MAX stay inline.
    let tiny = Rational::new(BigInt::one(), BigInt::from(u64::MAX));
    assert!(tiny.is_inline());
    let tinier = &tiny * &Rational::from_i64_fraction(1, 2);
    assert!(!tinier.is_inline());
    assert_eq!(&tinier * &Rational::from(2), tiny);
    assert!((&tinier * &Rational::from(2)).is_inline());
    // Sums whose numerator leaves the i128 range.
    let near = Rational::new(BigInt::from(i64::MIN), BigInt::from(u64::MAX));
    let other = Rational::new(BigInt::from(i64::MIN), BigInt::from(u64::MAX - 1));
    let expected = near.to_big_rational() + other.to_big_rational();
    assert_canonical(&(&near + &other), &expected, "i128 overflow of a sum");
    // Products of boundary values.
    assert_eq!(
        (&min * &min).to_big_rational(),
        BigRational::from_integer(big(1 << 126))
    );
    assert_eq!((&min / &min), Rational::one());
}

#[test]
fn equal_values_have_equal_hashes_whatever_the_route() {
    let values = sample_values(0x5EED_0003, 40);
    let converted: Vec<Rational> = values.iter().map(Rational::from).collect();
    let factor = Rational::new(power_of_two(90) + 1, big(7));
    for x in &converted {
        let around = &(x * &factor) / &factor;
        assert_eq!(&around, x);
        assert_eq!(hash_of(&around), hash_of(x));
        let shifted = &(x + &factor) - &factor;
        assert_eq!(hash_of(&shifted), hash_of(x));
    }
}

#[test]
fn text_matches_big_rational() {
    let values = sample_values(0x5EED_0004, 64);
    for value in &values {
        let converted = Rational::from(value);
        assert_eq!(converted.to_string(), value.to_string());
        assert_eq!(format!("{converted:?}"), format!("{value:?}"));
        assert_eq!(format!("{converted:#?}"), format!("{value:#?}"));
        assert_eq!(format!("{converted:>40}"), format!("{value:>40}"));
        assert_eq!(format!("{converted:<40}"), format!("{value:<40}"));
        assert_eq!(format!("{converted:+}"), format!("{value:+}"));
        assert_eq!(format!("{converted:030}"), format!("{value:030}"));
        assert_eq!(format!("{converted:*^31}"), format!("{value:*^31}"));
        let parsed: Rational = value.to_string().parse().unwrap();
        assert_eq!(parsed, converted);
    }
    for text in [
        "0",
        "-0",
        "4/6",
        "-4/6",
        "3/-6",
        "+7",
        "1/0",
        "",
        "/",
        "1/",
        "abc",
        "1/2/3",
        " 1",
        "18446744073709551615/18446744073709551616",
        "-9223372036854775808/18446744073709551615",
        "9223372036854775808",
    ] {
        let expected = text.parse::<BigRational>();
        let actual = text.parse::<Rational>();
        match (expected, actual) {
            (Ok(expected), Ok(actual)) => assert_canonical(&actual, &expected, text),
            (Err(expected), Err(actual)) => assert_eq!(expected.to_string(), actual.to_string()),
            (expected, actual) => panic!("{text}: {expected:?} versus {actual:?}"),
        }
    }
    assert_eq!(
        Rational::from_str_radix("-ff/a", 16).unwrap(),
        Rational::from(BigRational::from_str_radix("-ff/a", 16).unwrap())
    );
}

#[test]
fn powers_reciprocals_and_signs_match_big_rational() {
    let values = sample_values(0x5EED_0005, 24);
    for value in &values {
        let converted = Rational::from(value);
        for exponent in [-3, -1, 0, 1, 2, 5, 9] {
            if value.is_zero() && exponent < 0 {
                continue;
            }
            assert_canonical(
                &converted.pow(exponent),
                &value.pow(exponent),
                &format!("{value}^{exponent}"),
            );
        }
        if !value.is_zero() {
            assert_canonical(&converted.reciprocal(), &value.recip(), "reciprocal");
        }
        assert_eq!(converted.is_negative(), value.is_negative());
        assert_eq!(converted.is_positive(), value.is_positive());
        assert_eq!(converted.signum().to_big_rational(), value.signum());
        assert_eq!(converted.is_integer(), value.is_integer());
        assert_eq!(converted.numerator(), *value.numer());
        assert_eq!(converted.denominator(), *value.denom());
        assert_eq!(BigRational::from(converted.clone()), *value);
    }
}

#[test]
fn constructors_normalize() {
    assert_eq!(Rational::from_i64_fraction(4, -6).to_string(), "-2/3");
    assert_eq!(Rational::from_i64_fraction(0, -6), Rational::zero());
    assert_eq!(
        Rational::from_i64_fraction(i64::MIN, -1).to_big_rational(),
        BigRational::from_integer(big(1 << 63))
    );
    assert_eq!(
        Rational::from_i64_fraction(i64::MIN, i64::MIN),
        Rational::one()
    );
    assert_eq!(Rational::new(big(-4), big(-6)).to_string(), "2/3");
    assert_eq!(
        Rational::from(BigRational::new_raw(big(2), big(-4))),
        Rational::from_i64_fraction(-1, 2)
    );
    assert_eq!(
        Rational::from(BigRational::new_raw(big(6), big(4))),
        Rational::from_i64_fraction(3, 2)
    );
    assert!(Rational::from(u64::MAX).inline_parts().is_none());
    assert_eq!(
        Rational::from(usize::MAX).numerator(),
        BigInt::from(usize::MAX)
    );
    let sum: Rational = [1, 2, 3]
        .map(|d| Rational::from_i64_fraction(1, d))
        .iter()
        .sum();
    assert_eq!(sum, Rational::from_i64_fraction(11, 6));
    let product: Rational = [2, 3]
        .map(|d| Rational::from_i64_fraction(1, d))
        .into_iter()
        .product();
    assert_eq!(product, Rational::from_i64_fraction(1, 6));
}

#[test]
#[should_panic(expected = "division by zero")]
fn inline_division_by_zero_panics() {
    let _ = Rational::one() / Rational::zero();
}

#[test]
#[should_panic(expected = "division by zero")]
fn boxed_division_by_zero_panics() {
    let _ = Rational::from(power_of_two(100)) / Rational::zero();
}

#[test]
fn word_gcds_match_num_integer() {
    let mut rng = SplitMix(0x5EED_0006);
    let specials = [0u64, 1, 2, 3, 1 << 63, u64::MAX, u64::MAX - 1, 6, 1 << 40];
    for &a in &specials {
        for &b in &specials {
            assert_eq!(gcd_u64(a, b), a.gcd(&b), "{a} {b}");
        }
    }
    for _ in 0..20_000 {
        let shift = rng.below(40) as u32;
        let (a, b) = (
            rng.next() >> rng.below(64),
            (rng.next() >> rng.below(64)) << shift,
        );
        assert_eq!(gcd_u64(a, b), a.gcd(&b), "{a} {b}");
        let (a, b) = (
            u128::from(rng.next()) << rng.below(64) | u128::from(rng.next()),
            u128::from(rng.next()) << rng.below(64),
        );
        assert_eq!(gcd_u128(a, b), a.gcd(&b), "{a} {b}");
        let common = u128::from(rng.next() >> 20);
        assert_eq!(
            gcd_u128(a.wrapping_mul(common), b.wrapping_mul(common) >> 1),
            a.wrapping_mul(common).gcd(&(b.wrapping_mul(common) >> 1))
        );
    }
}

#[test]
fn big_gcds_match_num_integer() {
    let mut rng = SplitMix(0x5EED_0007);
    for round in 0..3_000 {
        let bits = [64, 65, 127, 128, 129, 200, 700, 2_000][round % 8];
        let common = rng.biguint(bits / 2);
        let a = rng.biguint(bits) * &common;
        let b = rng.biguint([1, 64, bits][round % 3]) * &common;
        assert_eq!(gcd_biguint(&a, &b), a.gcd(&b), "{a} {b}");
        assert_eq!(gcd_biguint(&b, &a), a.gcd(&b), "{a} {b}");
        let (signed_a, signed_b) = (-BigInt::from(a.clone()), BigInt::from(b.clone()));
        assert_eq!(gcd_bigint(&signed_a, &signed_b), signed_a.gcd(&signed_b));
        if let Some(modulus) = b.to_u64().filter(|m| *m != 0) {
            assert_eq!(BigUint::from(remainder_u64(&a, modulus)), &a % modulus);
        }
    }
    // Consecutive Fibonacci numbers: the longest quotient sequences.
    let (mut f, mut g) = (BigUint::one(), BigUint::one());
    for _ in 0..1_500 {
        let next = &f + &g;
        f = g;
        g = next;
    }
    assert!(gcd_biguint(&g, &f).is_one());
    assert_eq!(gcd_biguint(&(&g * 6u32), &(&f * 6u32)), BigUint::from(6u32));
}

#[test]
fn clearing_denominators_matches_the_big_rational_formula() {
    fn oracle(values: &[BigRational]) -> (BigInt, Vec<BigInt>) {
        let scale = values
            .iter()
            .fold(BigInt::one(), |scale, value| scale.lcm(value.denom()));
        let integers = values
            .iter()
            .map(|value| value.numer() * (&scale / value.denom()))
            .collect();
        (scale, integers)
    }
    let values = sample_values(0x5EED_0008, 64);
    let mut rng = SplitMix(0x5EED_0009);
    let mut cases: Vec<Vec<BigRational>> = vec![Vec::new(), vec![BigRational::zero()]];
    for _ in 0..400 {
        let length = rng.below(7) as usize;
        cases.push(
            (0..length)
                .map(|_| values[rng.below(values.len() as u64) as usize].clone())
                .collect(),
        );
        // Small denominators whose lcm overflows a word.
        cases.push(
            (0..length * 4)
                .map(|_| {
                    BigRational::new(rng.bigint(63), {
                        let bits = 1 + rng.below(40);
                        BigInt::from(rng.below(1 << bits) + 1)
                    })
                })
                .collect(),
        );
    }
    for case in cases {
        let converted: Vec<Rational> = case.iter().map(Rational::from).collect();
        assert_eq!(clear_denominators_with_scale(&converted), oracle(&case));
        assert_eq!(clear_denominators(&converted), oracle(&case).1);
    }
}

#[test]
fn big_rational_kernels_match_num_rational_including_raw_inputs() {
    let mut values = sample_values(0x5EED_000A, 60);
    // Unreduced and negative-denominator inputs take the num-rational route.
    values.push(BigRational::new_raw(big(2), big(4)));
    values.push(BigRational::new_raw(big(-3), big(-6)));
    values.push(BigRational::new_raw(big(1), big(-1)));
    values.push(BigRational::new_raw(big(6), big(3)));
    values.push(BigRational::new_raw(
        power_of_two(80) * 3,
        power_of_two(70) * 9,
    ));
    values.push(BigRational::new_raw(power_of_two(90), big(-6)));
    values.push(BigRational::new_raw(big(0), power_of_two(70)));
    for x in &values {
        for y in &values {
            for (actual, expected) in [
                (add_big_rationals(x, y), x + y),
                (subtract_big_rationals(x, y), x - y),
                (multiply_big_rationals(x, y), x * y),
            ] {
                assert_eq!(actual.numer(), expected.numer(), "{x:?} {y:?}");
                assert_eq!(actual.denom(), expected.denom(), "{x:?} {y:?}");
            }
        }
    }
}

#[test]
fn division_and_reduction_kernels_match_num_rational() {
    let mut values = sample_values(0x5EED_000B, 60);
    values.push(BigRational::new_raw(big(2), big(4)));
    values.push(BigRational::new_raw(big(-3), big(-6)));
    values.push(BigRational::new_raw(power_of_two(90), big(-6)));
    for x in &values {
        for y in &values {
            if y.is_zero() {
                continue;
            }
            let (actual, expected) = (divide_big_rationals(x, y), x / y);
            assert_eq!(actual.numer(), expected.numer(), "{x:?} / {y:?}");
            assert_eq!(actual.denom(), expected.denom(), "{x:?} / {y:?}");
        }
    }
    let integers: Vec<BigInt> = boundary_numerators()
        .into_iter()
        .chain(boundary_denominators())
        .chain(boundary_denominators().into_iter().map(|d| -d))
        .chain([big(i128::from(i64::MIN)), big(0)])
        .collect();
    for numerator in &integers {
        for denominator in &integers {
            if denominator.is_zero() {
                continue;
            }
            let actual = reduced_big_rational(numerator.clone(), denominator.clone());
            let expected = BigRational::new(numerator.clone(), denominator.clone());
            assert_eq!(
                actual.numer(),
                expected.numer(),
                "{numerator}/{denominator}"
            );
            assert_eq!(
                actual.denom(),
                expected.denom(),
                "{numerator}/{denominator}"
            );
            assert_eq!(
                lcm_bigint(numerator, denominator),
                numerator.lcm(denominator),
                "lcm({numerator}, {denominator})"
            );
        }
    }
    let mut rng = SplitMix(0x5EED_000C);
    for round in 0..2_000 {
        let bits = [16, 63, 64, 65, 128, 200][round % 6];
        let (a, b) = (rng.bigint(bits), rng.bigint([8, 64, bits][round % 3]));
        assert_eq!(lcm_bigint(&a, &b), a.lcm(&b), "lcm({a}, {b})");
        if !b.is_zero() {
            let actual = reduced_big_rational(a.clone() * 6, b.clone() * 4);
            assert_eq!(actual, BigRational::new(a * 6, b * 4));
        }
    }
}

#[test]
#[should_panic(expected = "denominator == 0")]
fn reduced_big_rational_panics_like_the_constructor() {
    let _ = reduced_big_rational(big(1), big(0));
}

#[test]
#[should_panic(expected = "denominator == 0")]
fn dividing_big_rationals_by_zero_panics_like_the_operator() {
    let _ = divide_big_rationals(&BigRational::one(), &BigRational::zero());
}

#[test]
fn clearing_big_rational_denominators_matches_the_lcm_formula() {
    fn oracle(values: &[BigRational]) -> (BigInt, Vec<BigInt>) {
        let scale = values
            .iter()
            .fold(BigInt::one(), |scale, value| scale.lcm(value.denom()));
        let integers = values
            .iter()
            .map(|value| value.numer() * (&scale / value.denom()))
            .collect();
        (scale, integers)
    }
    let values = sample_values(0x5EED_000D, 64);
    let mut rng = SplitMix(0x5EED_000E);
    let mut cases: Vec<Vec<BigRational>> = vec![Vec::new(), vec![BigRational::zero()]];
    for _ in 0..400 {
        let length = rng.below(7) as usize;
        cases.push(
            (0..length)
                .map(|_| values[rng.below(values.len() as u64) as usize].clone())
                .collect(),
        );
        // Small denominators whose lcm overflows a word, and integer runs.
        cases.push(
            (0..length * 4)
                .map(|_| {
                    let bits = 1 + rng.below(40);
                    let denominator = if rng.below(3) == 0 {
                        1
                    } else {
                        rng.below(1 << bits) + 1
                    };
                    BigRational::new(rng.bigint(70), BigInt::from(denominator))
                })
                .collect(),
        );
    }
    // Non-canonical inputs follow the same formula.
    cases.push(vec![BigRational::new_raw(big(1), big(-1))]);
    cases.push(vec![
        BigRational::new_raw(big(2), big(4)),
        BigRational::new_raw(big(1), big(-2)),
        BigRational::new_raw(big(0), big(-2)),
    ]);
    cases.push(vec![
        BigRational::new_raw(big(3), -power_of_two(70)),
        BigRational::new(big(1), big(6)),
    ]);
    for case in cases {
        assert_eq!(
            clear_big_rational_denominators_with_scale(&case),
            oracle(&case)
        );
        assert_eq!(least_common_denominator(&case), oracle(&case).0);
    }
}
