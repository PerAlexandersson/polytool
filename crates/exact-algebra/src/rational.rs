//! Exact rationals with an inline word-size representation.
//!
//! [`Rational`] is an exact rational number that stores a reduced fraction
//! with an `i64` numerator and a `u64` denominator inline, and switches to a
//! boxed [`BigRational`] only when the reduced value does not fit.  Most
//! coefficients met in recurrence searches and certificates are small, and
//! for them every operation runs on machine words: the normalizing gcd is a
//! native binary gcd instead of an arbitrary-precision one, and no heap
//! memory is allocated.
//!
//! # Representation and invariants
//!
//! * The value is always reduced, with a positive denominator; zero is `0/1`.
//! * It is stored inline exactly when the reduced numerator fits in `i64` and
//!   the reduced denominator fits in `u64`, and boxed otherwise.  Every
//!   operation demotes its result to the inline form when it fits, so the
//!   representation of a value is unique and the derived `Eq` and `Hash` are
//!   those of the value.  `Ord` compares values.
//! * Word-size operations use `i128`/`u128` intermediates, which cannot
//!   overflow for the products of two inline operands; a sum that leaves the
//!   `i128` range is redone with arbitrary-precision integers.  Results are
//!   exact in every case: there is no wrapping and no panic on overflow.
//! * Arithmetic follows Henrici's formulas (gcds of the denominators and
//!   cross gcds for products) rather than reducing full products, with the
//!   word-size, mixed-size and Lehmer routes of [`gcd_bigint`].
//!
//! # Compatibility with `num-rational`
//!
//! Conversions to and from [`BigRational`] and [`BigInt`] are exact.
//! `Display`, `Debug` and `FromStr` (including its errors) match
//! `num_rational::BigRational` character for character, so a module can use
//! [`Rational`] internally and convert at its boundary without changing any
//! output.  Conversions from [`BigRational`] assume num-rational's canonical
//! form (reduced, positive denominator), which every `BigRational`
//! constructor except `new_raw` guarantees; a negative denominator is
//! normalized, and inline-size values are reduced.
//!
//! ```
//! use exact_algebra::rational::Rational;
//! use num_rational::BigRational;
//!
//! let third = Rational::from_i64_fraction(1, 3);
//! let sum = &third + &Rational::from_i64_fraction(1, 6);
//! assert_eq!(sum, Rational::from_i64_fraction(1, 2));
//! assert_eq!(sum.to_string(), "1/2");
//! // Values beyond 64 bits are promoted to the boxed form and back.
//! let large = Rational::from(i64::MAX) * Rational::from(4);
//! assert!(!large.is_inline());
//! assert!((large / Rational::from(4)).is_inline());
//! let big: BigRational = third.clone().into();
//! assert_eq!(Rational::from(&big), third);
//! ```
//!
//! Related: [`crate::denominators`] clears denominators of [`BigRational`]
//! rows; [`clear_denominators_with_scale`] is its counterpart here.

mod gcd;
#[cfg(test)]
mod tests;

pub use gcd::gcd_bigint;
use gcd::gcd_u64;

use num_bigint::{BigInt, Sign};
use num_rational::{BigRational, ParseRatioError};
use num_traits::{Num, One, Signed, ToPrimitive, Zero};
use std::borrow::Cow;
use std::cmp::Ordering;
use std::fmt;
use std::iter::{Product, Sum};
use std::ops::{
    Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Rem, RemAssign, Sub, SubAssign,
};
use std::str::FromStr;

/// An exact rational number with an inline `i64 / u64` form and a boxed
/// arbitrary-precision fallback (module documentation).
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct Rational(Representation);

#[derive(Clone, PartialEq, Eq, Hash)]
enum Representation {
    /// Reduced, `denominator >= 1`.
    Inline { numerator: i64, denominator: u64 },
    /// Reduced, positive denominator, and not representable inline.
    Boxed(Box<BigRational>),
}

use Representation::{Boxed, Inline};

/// Raise a rational to a signed power by exponentiation by squaring.
/// Returns one for exponent zero, and `None` if the magnitude exceeds
/// `u32::MAX` or a negative power would divide by zero.
pub fn checked_power(base: &BigRational, exponent: i64) -> Option<BigRational> {
    let magnitude = u32::try_from(exponent.unsigned_abs()).ok()?;
    if exponent < 0 && base.is_zero() {
        return None;
    }
    let power = num_traits::pow::Pow::pow(base, magnitude);
    Some(if exponent < 0 { power.recip() } else { power })
}

const fn inline(numerator: i64, denominator: u64) -> Rational {
    Rational(Inline {
        numerator,
        denominator,
    })
}

/// A reduced fraction with a positive denominator, demoted when it fits.
#[inline]
fn from_reduced_wide(numerator: i128, denominator: u128) -> Rational {
    match (i64::try_from(numerator), u64::try_from(denominator)) {
        (Ok(numerator), Ok(denominator)) => inline(numerator, denominator),
        _ => Rational(Boxed(Box::new(BigRational::new_raw(
            BigInt::from(numerator),
            BigInt::from(denominator),
        )))),
    }
}

/// A reduced fraction with a positive denominator, demoted when it fits.
fn from_reduced_big(numerator: BigInt, denominator: BigInt) -> Rational {
    match (numerator.to_i64(), denominator.to_u64()) {
        (Some(numerator), Some(denominator)) => inline(numerator, denominator),
        _ => Rational(Boxed(Box::new(BigRational::new_raw(
            numerator,
            denominator,
        )))),
    }
}

impl Rational {
    /// The integer `value`.
    pub const fn from_i64(value: i64) -> Self {
        inline(value, 1)
    }

    /// The integer `value`.
    pub fn from_integer(value: BigInt) -> Self {
        from_reduced_big(value, BigInt::one())
    }

    /// The reduced fraction `numerator / denominator`.
    ///
    /// # Panics
    ///
    /// Panics if `denominator` is zero.
    pub fn new(numerator: BigInt, denominator: BigInt) -> Self {
        assert!(!denominator.is_zero(), "denominator == 0");
        let (numerator, denominator) = if denominator.sign() == Sign::Minus {
            (-numerator, -denominator)
        } else {
            (numerator, denominator)
        };
        let divisor = gcd_bigint(&numerator, &denominator);
        if divisor.is_one() {
            from_reduced_big(numerator, denominator)
        } else {
            from_reduced_big(numerator / &divisor, denominator / divisor)
        }
    }

    /// The reduced fraction `numerator / denominator` of machine integers.
    ///
    /// # Panics
    ///
    /// Panics if `denominator` is zero.
    pub fn from_i64_fraction(numerator: i64, denominator: i64) -> Self {
        assert!(denominator != 0, "denominator == 0");
        let divisor = gcd_u64(numerator.unsigned_abs(), denominator.unsigned_abs());
        let numerator = i128::from(numerator) / i128::from(divisor);
        let reduced_denominator = u128::from(denominator.unsigned_abs() / divisor);
        from_reduced_wide(
            if denominator < 0 {
                -numerator
            } else {
                numerator
            },
            reduced_denominator,
        )
    }

    /// The value as a [`BigRational`].
    pub fn to_big_rational(&self) -> BigRational {
        match &self.0 {
            Inline {
                numerator,
                denominator,
            } => BigRational::new_raw(BigInt::from(*numerator), BigInt::from(*denominator)),
            Boxed(value) => (**value).clone(),
        }
    }

    /// The value as a [`BigRational`], reusing a boxed value's storage.
    pub fn into_big_rational(self) -> BigRational {
        match self.0 {
            Inline {
                numerator,
                denominator,
            } => BigRational::new_raw(BigInt::from(numerator), BigInt::from(denominator)),
            Boxed(value) => *value,
        }
    }

    /// The numerator of the reduced fraction (its sign is the sign of the
    /// value).
    pub fn numerator(&self) -> BigInt {
        match &self.0 {
            Inline { numerator, .. } => BigInt::from(*numerator),
            Boxed(value) => value.numer().clone(),
        }
    }

    /// The (positive) denominator of the reduced fraction.
    pub fn denominator(&self) -> BigInt {
        match &self.0 {
            Inline { denominator, .. } => BigInt::from(*denominator),
            Boxed(value) => value.denom().clone(),
        }
    }

    /// The reduced numerator and denominator when the value is stored
    /// inline, that is when they fit in `i64` and `u64`.
    #[cfg(test)]
    fn inline_parts(&self) -> Option<(i64, u64)> {
        match &self.0 {
            Inline {
                numerator,
                denominator,
            } => Some((*numerator, *denominator)),
            Boxed(_) => None,
        }
    }

    /// Whether the value is stored inline (numerator in `i64` and
    /// denominator in `u64`).
    pub fn is_inline(&self) -> bool {
        matches!(self.0, Inline { .. })
    }

    /// Whether the value is an integer.
    pub fn is_integer(&self) -> bool {
        match &self.0 {
            Inline { denominator, .. } => *denominator == 1,
            Boxed(value) => value.is_integer(),
        }
    }

    /// The reciprocal `1 / self`.
    ///
    /// # Panics
    ///
    /// Panics if the value is zero.
    pub fn reciprocal(&self) -> Self {
        match &self.0 {
            Inline {
                numerator,
                denominator,
            } => {
                assert!(*numerator != 0, "denominator == 0");
                let magnitude = u128::from(numerator.unsigned_abs());
                let signed_denominator = i128::from(*denominator);
                if *numerator < 0 {
                    from_reduced_wide(-signed_denominator, magnitude)
                } else {
                    from_reduced_wide(signed_denominator, magnitude)
                }
            }
            Boxed(value) => {
                let (numerator, denominator) = (value.numer(), value.denom());
                if numerator.sign() == Sign::Minus {
                    from_reduced_big(-denominator, -numerator)
                } else {
                    from_reduced_big(denominator.clone(), numerator.clone())
                }
            }
        }
    }

    /// `self^exponent`; a negative exponent raises the reciprocal, and
    /// `x^0 = 1` for every `x` (also zero).
    ///
    /// # Panics
    ///
    /// Panics if the value is zero and `exponent` is negative.
    pub fn pow(&self, exponent: i32) -> Self {
        let base = if exponent < 0 {
            self.reciprocal()
        } else {
            self.clone()
        };
        let mut remaining = exponent.unsigned_abs();
        let mut result = Rational::one();
        let mut square = base;
        while remaining > 0 {
            if remaining & 1 == 1 {
                result = &result * &square;
            }
            remaining >>= 1;
            if remaining > 0 {
                square = &square * &square;
            }
        }
        result
    }

    /// The numerator and denominator as arbitrary-precision integers,
    /// borrowed when the value is boxed.
    fn big_parts(&self) -> (Cow<'_, BigInt>, Cow<'_, BigInt>) {
        match &self.0 {
            Inline {
                numerator,
                denominator,
            } => (
                Cow::Owned(BigInt::from(*numerator)),
                Cow::Owned(BigInt::from(*denominator)),
            ),
            Boxed(value) => (Cow::Borrowed(value.numer()), Cow::Borrowed(value.denom())),
        }
    }
}

/// `(scale, integers)` with `integers[i] = scale * values[i]` and `scale` the
/// positive least common multiple of the denominators, `1` for an empty
/// slice; the same result as `crate::vec_poly::clear_denominators_with_scale`
/// on the corresponding [`BigRational`] values.
///
/// ```
/// use exact_algebra::rational::{clear_denominators_with_scale, Rational};
/// use num_bigint::BigInt;
///
/// let values = [Rational::from_i64_fraction(1, 2), Rational::from_i64_fraction(-1, 3)];
/// let (scale, integers) = clear_denominators_with_scale(&values);
/// assert_eq!(scale, BigInt::from(6));
/// assert_eq!(integers, vec![BigInt::from(3), BigInt::from(-2)]);
/// ```
pub fn clear_denominators_with_scale(values: &[Rational]) -> (BigInt, Vec<BigInt>) {
    // The least common multiple in a machine word while it fits.
    let mut word_scale = Some(1u64);
    for value in values {
        let Some(scale) = word_scale else { break };
        word_scale = match &value.0 {
            Inline { denominator, .. } if *denominator == 1 => Some(scale),
            Inline { denominator, .. } => {
                (scale / gcd_u64(scale, *denominator)).checked_mul(*denominator)
            }
            Boxed(_) => None,
        };
    }
    if let Some(scale) = word_scale {
        let integers = values
            .iter()
            .map(|value| match &value.0 {
                Inline {
                    numerator,
                    denominator,
                } => BigInt::from(i128::from(*numerator) * i128::from(scale / denominator)),
                Boxed(_) => unreachable!("a boxed value has a denominator above u64"),
            })
            .collect();
        return (BigInt::from(scale), integers);
    }
    let mut scale = BigInt::one();
    for value in values {
        if value.is_integer() {
            continue;
        }
        let (_, denominator) = value.big_parts();
        let divisor = gcd_bigint(&scale, &denominator);
        scale = if divisor.is_one() {
            scale * denominator.as_ref()
        } else {
            scale / divisor * denominator.as_ref()
        };
    }
    let integers = values
        .iter()
        .map(|value| match &value.0 {
            Inline {
                numerator,
                denominator,
            } => {
                if *denominator == 1 {
                    &scale * *numerator
                } else {
                    (&scale / *denominator) * *numerator
                }
            }
            Boxed(value) => value.numer() * (&scale / value.denom()),
        })
        .collect();
    (scale, integers)
}

/// [`clear_denominators_with_scale`] without the scale.
pub fn clear_denominators(values: &[Rational]) -> Vec<BigInt> {
    clear_denominators_with_scale(values).1
}

// ---------------------------------------------------------------------------
// BigRational arithmetic with the word-size kernels.
// ---------------------------------------------------------------------------

/// The numerator and denominator of `value` when it is a reduced fraction
/// with a positive denominator that fits inline.
#[inline]
fn canonical_inline_parts(value: &BigRational) -> Option<(i64, u64)> {
    let numerator = value.numer().to_i64()?;
    let denominator = value.denom().to_u64()?;
    if denominator == 0 || (denominator != 1 && gcd_u64(numerator.unsigned_abs(), denominator) != 1)
    {
        return None;
    }
    Some((numerator, denominator))
}

/// `x + y`, the same value and representation as `num-rational`'s `x + y`.
///
/// When both operands are reduced word-size fractions the sum is computed
/// with the word-size kernel of [`Rational`]; other operands with positive
/// denominators follow `num-rational`'s formulas with [`gcd_bigint`] and the
/// same final reduction, so any input (also an unreduced `new_raw` value)
/// gives the same result as `x + y`.
///
/// ```
/// use exact_algebra::rational::add_big_rationals;
/// use num_rational::BigRational;
///
/// let (x, y) = (BigRational::new(1.into(), 6.into()), BigRational::new(1.into(), 3.into()));
/// assert_eq!(add_big_rationals(&x, &y), &x + &y);
/// ```
pub fn add_big_rationals(x: &BigRational, y: &BigRational) -> BigRational {
    if let (Some((a, b)), Some((c, d))) = (canonical_inline_parts(x), canonical_inline_parts(y)) {
        if let Some(sum) = add_inline(i128::from(a), b, i128::from(c), d) {
            return sum.into_big_rational();
        }
    }
    if let Some((a, b, c, d)) = positive_denominator_parts(x, y) {
        if b == d {
            return reduce_like_num_rational(a + c, b.clone());
        }
        let divisor = gcd_bigint(b, d);
        let b_reduced = divide_exact(b, &divisor);
        return reduce_like_num_rational(
            a * divide_exact(d, &divisor) + c * &b_reduced,
            b_reduced * d,
        );
    }
    x + y
}

/// `x - y`, the same value and representation as `num-rational`'s `x - y`
/// (word-size kernel as in [`add_big_rationals`]).
pub fn subtract_big_rationals(x: &BigRational, y: &BigRational) -> BigRational {
    if let (Some((a, b)), Some((c, d))) = (canonical_inline_parts(x), canonical_inline_parts(y)) {
        if let Some(difference) = add_inline(i128::from(a), b, -i128::from(c), d) {
            return difference.into_big_rational();
        }
    }
    if let Some((a, b, c, d)) = positive_denominator_parts(x, y) {
        if b == d {
            return reduce_like_num_rational(a - c, b.clone());
        }
        let divisor = gcd_bigint(b, d);
        let b_reduced = divide_exact(b, &divisor);
        return reduce_like_num_rational(
            a * divide_exact(d, &divisor) - c * &b_reduced,
            b_reduced * d,
        );
    }
    x - y
}

/// `x * y`, the same value and representation as `num-rational`'s `x * y`
/// (word-size kernel as in [`add_big_rationals`]).
pub fn multiply_big_rationals(x: &BigRational, y: &BigRational) -> BigRational {
    if let (Some((a, b)), Some((c, d))) = (canonical_inline_parts(x), canonical_inline_parts(y)) {
        return mul_inline(a, b, c, d).into_big_rational();
    }
    if let Some((a, b, c, d)) = positive_denominator_parts(x, y) {
        let first = gcd_bigint(a, d);
        let second = gcd_bigint(b, c);
        return reduce_like_num_rational(
            divide_exact(a, &first) * divide_exact(c, &second),
            divide_exact(b, &second) * divide_exact(d, &first),
        );
    }
    x * y
}

/// `x / y`, the same value and representation as `num-rational`'s `x / y`
/// (word-size kernel as in [`add_big_rationals`]).
///
/// # Panics
///
/// When `y` is zero, with the operator's message.
///
/// ```
/// use exact_algebra::rational::divide_big_rationals;
/// use num_rational::BigRational;
///
/// let (x, y) = (BigRational::new(3.into(), 4.into()), BigRational::new((-9).into(), 2.into()));
/// assert_eq!(divide_big_rationals(&x, &y), &x / &y);
/// ```
pub fn divide_big_rationals(x: &BigRational, y: &BigRational) -> BigRational {
    if let (Some((a, b)), Some((c, d))) = (canonical_inline_parts(x), canonical_inline_parts(y)) {
        if c != 0 {
            return div_inline(a, b, c, d).into_big_rational();
        }
    }
    if let Some((a, b, c, d)) = positive_denominator_parts(x, y) {
        if !c.is_zero() {
            let first = gcd_bigint(a, c);
            let second = gcd_bigint(b, d);
            return reduce_like_num_rational(
                divide_exact(a, &first) * divide_exact(d, &second),
                divide_exact(b, &second) * divide_exact(c, &first),
            );
        }
    }
    x / y
}

/// `numerator / denominator` reduced: the same value and representation as
/// `BigRational::new(numerator, denominator)`, with the word-size gcds of
/// [`gcd_bigint`].
///
/// # Panics
///
/// When `denominator` is zero, like `BigRational::new`.
///
/// ```
/// use exact_algebra::rational::reduced_big_rational;
/// use num_bigint::BigInt;
/// use num_rational::BigRational;
///
/// let (n, d) = (BigInt::from(-12), BigInt::from(-18));
/// assert_eq!(reduced_big_rational(n.clone(), d.clone()), BigRational::new(n, d));
/// ```
pub fn reduced_big_rational(numerator: BigInt, denominator: BigInt) -> BigRational {
    if denominator.is_zero() {
        return BigRational::new(numerator, denominator);
    }
    if let (Some(n), Some(d)) = (numerator.to_i64(), denominator.to_i64()) {
        return Rational::from_i64_fraction(n, d).into_big_rational();
    }
    reduce_like_num_rational(numerator, denominator)
}

/// The nonnegative least common multiple of two integers, `0` when either
/// is zero: the same value as `num_integer::Integer::lcm`, with the gcd of
/// [`gcd_bigint`] and word-size arithmetic for word-size operands.
///
/// ```
/// use exact_algebra::rational::lcm_bigint;
/// use num_bigint::BigInt;
///
/// assert_eq!(lcm_bigint(&BigInt::from(-4), &BigInt::from(6)), BigInt::from(12));
/// assert_eq!(lcm_bigint(&BigInt::from(0), &BigInt::from(6)), BigInt::from(0));
/// ```
pub fn lcm_bigint(a: &BigInt, b: &BigInt) -> BigInt {
    if a.is_zero() || b.is_zero() {
        return BigInt::zero();
    }
    let (x, y) = (a.magnitude(), b.magnitude());
    if let (Some(x), Some(y)) = (x.to_u64(), y.to_u64()) {
        return BigInt::from(u128::from(x / gcd_u64(x, y)) * u128::from(y));
    }
    if x.is_one() {
        return BigInt::from_biguint(Sign::Plus, y.clone());
    }
    if y.is_one() {
        return BigInt::from_biguint(Sign::Plus, x.clone());
    }
    let divisor = gcd::gcd_biguint(x, y);
    BigInt::from_biguint(Sign::Plus, x / divisor * y)
}

/// The positive least common multiple of the denominators of `values`, `1`
/// for no values: the fold of `num_integer::Integer::lcm` over the
/// denominators, accumulated in a machine word while it fits.
///
/// ```
/// use exact_algebra::rational::least_common_denominator;
/// use num_bigint::BigInt;
/// use num_rational::BigRational;
///
/// let q = |n: i64, d: i64| BigRational::new(n.into(), d.into());
/// assert_eq!(least_common_denominator(&[q(1, 4), q(5, 6), q(2, 1)]), BigInt::from(12));
/// ```
pub fn least_common_denominator<'a>(values: impl IntoIterator<Item = &'a BigRational>) -> BigInt {
    let mut values = values.into_iter();
    let mut word_scale = 1u64;
    for value in values.by_ref() {
        let denominator = value.denom().magnitude();
        if denominator.is_one() {
            continue;
        }
        let next = denominator.to_u64().and_then(|denominator| {
            (word_scale / gcd_u64(word_scale, denominator)).checked_mul(denominator)
        });
        match next {
            Some(next) => word_scale = next,
            None => {
                let mut scale = lcm_bigint(&BigInt::from(word_scale), value.denom());
                for value in values {
                    if !value.denom().magnitude().is_one() {
                        scale = lcm_bigint(&scale, value.denom());
                    }
                }
                return scale;
            }
        }
    }
    BigInt::from(word_scale)
}

/// `(scale, integers)` with `scale` the [`least_common_denominator`] of
/// `values` and `integers[i] = scale * values[i]`: the same result as
/// `crate::vec_poly::clear_denominators_with_scale` (canonical inputs,
/// positive denominators), with word-size arithmetic while the scale fits.
///
/// ```
/// use exact_algebra::rational::clear_big_rational_denominators_with_scale;
/// use num_bigint::BigInt;
/// use num_rational::BigRational;
///
/// let q = |n: i64, d: i64| BigRational::new(n.into(), d.into());
/// let (scale, integers) = clear_big_rational_denominators_with_scale(&[q(1, 2), q(-1, 3)]);
/// assert_eq!(scale, BigInt::from(6));
/// assert_eq!(integers, vec![BigInt::from(3), BigInt::from(-2)]);
/// ```
pub fn clear_big_rational_denominators_with_scale<'a, I>(values: I) -> (BigInt, Vec<BigInt>)
where
    I: IntoIterator<Item = &'a BigRational>,
    I::IntoIter: Clone,
{
    clear_with_unit_scale_policy(values.into_iter(), false)
}

pub(crate) fn clear_with_unit_scale_policy<'a>(
    values: impl Iterator<Item = &'a BigRational> + Clone,
    keep_unit_scale_numerators: bool,
) -> (BigInt, Vec<BigInt>) {
    let scale = least_common_denominator(values.clone());
    let integers = if keep_unit_scale_numerators && scale.is_one() {
        values.map(|value| value.numer().clone()).collect()
    } else {
        scale_to_integers(values, &scale)
    };
    (scale, integers)
}

/// `scale * value` for every value, for a positive multiple `scale` of
/// every denominator (word-size arithmetic while `scale` fits).
fn scale_to_integers<'a>(
    values: impl Iterator<Item = &'a BigRational>,
    scale: &BigInt,
) -> Vec<BigInt> {
    if let Some(word_scale) = scale.to_u64() {
        values
            .map(|value| {
                let factor = match value.denom().to_u64() {
                    Some(1) if word_scale == 1 => return value.numer().clone(),
                    Some(1) => return value.numer() * word_scale,
                    Some(denominator) => word_scale / denominator,
                    // A negative (non-canonical) denominator.
                    None => return value.numer() * (scale / value.denom()),
                };
                match value.numer().to_i64() {
                    Some(numerator) => BigInt::from(i128::from(numerator) * i128::from(factor)),
                    None => value.numer() * factor,
                }
            })
            .collect()
    } else {
        values
            .map(|value| {
                if value.denom().is_one() {
                    value.numer() * scale
                } else {
                    value.numer() * (scale / value.denom())
                }
            })
            .collect()
    }
}

/// The numerators and denominators of `x` and `y` when both denominators
/// are positive.
#[inline]
fn positive_denominator_parts<'a>(
    x: &'a BigRational,
    y: &'a BigRational,
) -> Option<(&'a BigInt, &'a BigInt, &'a BigInt, &'a BigInt)> {
    (x.denom().sign() == Sign::Plus && y.denom().sign() == Sign::Plus)
        .then(|| (x.numer(), x.denom(), y.numer(), y.denom()))
}

/// The reduced fraction `numerator / denominator` (nonzero denominator)
/// in the form `num-rational`'s `Ratio::new` returns: divided by the gcd,
/// with a positive denominator, and zero as `0/1`.
fn reduce_like_num_rational(numerator: BigInt, denominator: BigInt) -> BigRational {
    if numerator.is_zero() {
        return BigRational::new_raw(BigInt::zero(), BigInt::one());
    }
    let divisor = gcd_bigint(&numerator, &denominator);
    let (numerator, denominator) = if divisor.is_one() {
        (numerator, denominator)
    } else {
        (numerator / &divisor, denominator / divisor)
    };
    if denominator.sign() == Sign::Minus {
        BigRational::new_raw(-numerator, -denominator)
    } else {
        BigRational::new_raw(numerator, denominator)
    }
}

// ---------------------------------------------------------------------------
// Word-size kernels.  Operands are reduced with positive denominators and
// numerators of absolute value at most 2^63 (so `-i64::MIN` is allowed).
// ---------------------------------------------------------------------------

/// `a/b + c/d`, or `None` when the numerator leaves the `i128` range.
#[inline]
fn add_inline(a: i128, b: u64, c: i128, d: u64) -> Option<Rational> {
    if b == d {
        let sum = a + c;
        if b == 1 {
            return Some(from_reduced_wide(sum, 1));
        }
        let divisor = gcd_u64((sum.unsigned_abs() % u128::from(b)) as u64, b);
        return Some(from_reduced_wide(
            sum / i128::from(divisor),
            u128::from(b / divisor),
        ));
    }
    let divisor = gcd_u64(b, d);
    if divisor == 1 {
        let numerator = (a * i128::from(d)).checked_add(c * i128::from(b))?;
        return Some(from_reduced_wide(numerator, u128::from(b) * u128::from(d)));
    }
    let (b_reduced, d_reduced) = (b / divisor, d / divisor);
    let numerator = (a * i128::from(d_reduced)).checked_add(c * i128::from(b_reduced))?;
    if numerator == 0 {
        return Some(Rational::zero());
    }
    let second = gcd_u64(
        (numerator.unsigned_abs() % u128::from(divisor)) as u64,
        divisor,
    );
    Some(from_reduced_wide(
        numerator / i128::from(second),
        u128::from(b_reduced) * u128::from(d / second),
    ))
}

/// `a/b * c/d`; the reduced product always fits the `i128`/`u128` range.
#[inline]
fn mul_inline(a: i64, b: u64, c: i64, d: u64) -> Rational {
    if a == 0 || c == 0 {
        return Rational::zero();
    }
    if b == 1 && d == 1 {
        return from_reduced_wide(i128::from(a) * i128::from(c), 1);
    }
    let first = gcd_u64(a.unsigned_abs(), d);
    let second = gcd_u64(c.unsigned_abs(), b);
    let numerator = (i128::from(a) / i128::from(first)) * (i128::from(c) / i128::from(second));
    let denominator = u128::from(b / second) * u128::from(d / first);
    from_reduced_wide(numerator, denominator)
}

/// `(a/b) / (c/d)` with `c != 0`.
#[inline]
fn div_inline(a: i64, b: u64, c: i64, d: u64) -> Rational {
    if a == 0 {
        return Rational::zero();
    }
    let c_magnitude = c.unsigned_abs();
    let first = gcd_u64(a.unsigned_abs(), c_magnitude);
    let second = gcd_u64(b, d);
    let numerator = (i128::from(a) / i128::from(first)) * i128::from(d / second);
    let denominator = u128::from(b / second) * u128::from(c_magnitude / first);
    from_reduced_wide(if c < 0 { -numerator } else { numerator }, denominator)
}

// ---------------------------------------------------------------------------
// Arbitrary-precision kernels on reduced parts with positive denominators.
// ---------------------------------------------------------------------------

fn add_big(a: &BigInt, b: &BigInt, c: &BigInt, d: &BigInt) -> Rational {
    if b == d {
        let sum = a + c;
        if b.is_one() {
            return from_reduced_big(sum, BigInt::one());
        }
        let divisor = gcd_bigint(&sum, b);
        if divisor.is_one() {
            return from_reduced_big(sum, b.clone());
        }
        return from_reduced_big(sum / &divisor, b / divisor);
    }
    let divisor = gcd_bigint(b, d);
    if divisor.is_one() {
        return from_reduced_big(a * d + c * b, b * d);
    }
    let (b_reduced, d_reduced) = (b / &divisor, d / &divisor);
    let numerator = a * &d_reduced + c * &b_reduced;
    if numerator.is_zero() {
        return Rational::zero();
    }
    let second = gcd_bigint(&numerator, &divisor);
    if second.is_one() {
        from_reduced_big(numerator, b_reduced * d)
    } else {
        from_reduced_big(numerator / &second, b_reduced * (d / second))
    }
}

/// `x / divisor`, skipping the division by one.
fn divide_exact(x: &BigInt, divisor: &BigInt) -> BigInt {
    if divisor.is_one() {
        x.clone()
    } else {
        x / divisor
    }
}

fn mul_big(a: &BigInt, b: &BigInt, c: &BigInt, d: &BigInt) -> Rational {
    if a.is_zero() || c.is_zero() {
        return Rational::zero();
    }
    let first = gcd_bigint(a, d);
    let second = gcd_bigint(c, b);
    from_reduced_big(
        divide_exact(a, &first) * divide_exact(c, &second),
        divide_exact(b, &second) * divide_exact(d, &first),
    )
}

fn div_big(a: &BigInt, b: &BigInt, c: &BigInt, d: &BigInt) -> Rational {
    assert!(!c.is_zero(), "division by zero");
    if a.is_zero() {
        return Rational::zero();
    }
    let first = gcd_bigint(a, c);
    let second = gcd_bigint(b, d);
    let numerator = divide_exact(a, &first) * divide_exact(d, &second);
    let denominator = divide_exact(b, &second) * divide_exact(c, &first);
    if denominator.sign() == Sign::Minus {
        from_reduced_big(-numerator, -denominator)
    } else {
        from_reduced_big(numerator, denominator)
    }
}

// ---------------------------------------------------------------------------
// Dispatch.
// ---------------------------------------------------------------------------

fn add_rational(x: &Rational, y: &Rational) -> Rational {
    if let (
        Inline {
            numerator: a,
            denominator: b,
        },
        Inline {
            numerator: c,
            denominator: d,
        },
    ) = (&x.0, &y.0)
    {
        if let Some(sum) = add_inline(i128::from(*a), *b, i128::from(*c), *d) {
            return sum;
        }
    } else if y.is_zero() {
        return x.clone();
    } else if x.is_zero() {
        return y.clone();
    }
    let ((a, b), (c, d)) = (x.big_parts(), y.big_parts());
    add_big(&a, &b, &c, &d)
}

fn sub_rational(x: &Rational, y: &Rational) -> Rational {
    if let (
        Inline {
            numerator: a,
            denominator: b,
        },
        Inline {
            numerator: c,
            denominator: d,
        },
    ) = (&x.0, &y.0)
    {
        if let Some(difference) = add_inline(i128::from(*a), *b, -i128::from(*c), *d) {
            return difference;
        }
    } else if y.is_zero() {
        return x.clone();
    }
    let ((a, b), (c, d)) = (x.big_parts(), y.big_parts());
    add_big(&a, &b, &-c.as_ref(), &d)
}

fn mul_rational(x: &Rational, y: &Rational) -> Rational {
    if let (
        Inline {
            numerator: a,
            denominator: b,
        },
        Inline {
            numerator: c,
            denominator: d,
        },
    ) = (&x.0, &y.0)
    {
        return mul_inline(*a, *b, *c, *d);
    }
    if x.is_zero() || y.is_zero() {
        return Rational::zero();
    }
    let ((a, b), (c, d)) = (x.big_parts(), y.big_parts());
    mul_big(&a, &b, &c, &d)
}

fn div_rational(x: &Rational, y: &Rational) -> Rational {
    if let (
        Inline {
            numerator: a,
            denominator: b,
        },
        Inline {
            numerator: c,
            denominator: d,
        },
    ) = (&x.0, &y.0)
    {
        assert!(*c != 0, "division by zero");
        return div_inline(*a, *b, *c, *d);
    }
    let ((a, b), (c, d)) = (x.big_parts(), y.big_parts());
    div_big(&a, &b, &c, &d)
}

fn neg_rational(x: &Rational) -> Rational {
    match &x.0 {
        Inline {
            numerator,
            denominator,
        } => from_reduced_wide(-i128::from(*numerator), u128::from(*denominator)),
        Boxed(value) => {
            let value = -(**value).clone();
            from_reduced_big(value.numer().clone(), value.denom().clone())
        }
    }
}

// ---------------------------------------------------------------------------
// Operator traits.
// ---------------------------------------------------------------------------

macro_rules! forward_binary_operator {
    ($trait:ident, $method:ident, $assign_trait:ident, $assign_method:ident, $kernel:ident) => {
        impl $trait<&Rational> for &Rational {
            type Output = Rational;
            #[inline]
            fn $method(self, other: &Rational) -> Rational {
                $kernel(self, other)
            }
        }
        impl $trait<Rational> for &Rational {
            type Output = Rational;
            #[inline]
            fn $method(self, other: Rational) -> Rational {
                $kernel(self, &other)
            }
        }
        impl $trait<&Rational> for Rational {
            type Output = Rational;
            #[inline]
            fn $method(self, other: &Rational) -> Rational {
                $kernel(&self, other)
            }
        }
        impl $trait<Rational> for Rational {
            type Output = Rational;
            #[inline]
            fn $method(self, other: Rational) -> Rational {
                $kernel(&self, &other)
            }
        }
        impl $assign_trait<&Rational> for Rational {
            #[inline]
            fn $assign_method(&mut self, other: &Rational) {
                *self = $kernel(self, other);
            }
        }
        impl $assign_trait<Rational> for Rational {
            #[inline]
            fn $assign_method(&mut self, other: Rational) {
                *self = $kernel(self, &other);
            }
        }
    };
}

forward_binary_operator!(Add, add, AddAssign, add_assign, add_rational);
forward_binary_operator!(Sub, sub, SubAssign, sub_assign, sub_rational);
forward_binary_operator!(Mul, mul, MulAssign, mul_assign, mul_rational);
forward_binary_operator!(Div, div, DivAssign, div_assign, div_rational);
forward_binary_operator!(Rem, rem, RemAssign, rem_assign, rem_rational);

/// The remainder of the truncated division, as `num_rational::Ratio`'s `%`.
fn rem_rational(x: &Rational, y: &Rational) -> Rational {
    Rational::from(x.to_big_rational() % y.to_big_rational())
}

impl Neg for Rational {
    type Output = Rational;
    #[inline]
    fn neg(self) -> Rational {
        neg_rational(&self)
    }
}

impl Neg for &Rational {
    type Output = Rational;
    #[inline]
    fn neg(self) -> Rational {
        neg_rational(self)
    }
}

impl Sum for Rational {
    fn sum<I: Iterator<Item = Rational>>(iter: I) -> Self {
        iter.fold(Rational::zero(), |sum, value| sum + value)
    }
}

impl<'a> Sum<&'a Rational> for Rational {
    fn sum<I: Iterator<Item = &'a Rational>>(iter: I) -> Self {
        iter.fold(Rational::zero(), |sum, value| sum + value)
    }
}

impl Product for Rational {
    fn product<I: Iterator<Item = Rational>>(iter: I) -> Self {
        iter.fold(Rational::one(), |product, value| product * value)
    }
}

impl<'a> Product<&'a Rational> for Rational {
    fn product<I: Iterator<Item = &'a Rational>>(iter: I) -> Self {
        iter.fold(Rational::one(), |product, value| product * value)
    }
}

// ---------------------------------------------------------------------------
// Order, numeric traits and conversions.
// ---------------------------------------------------------------------------

impl Ord for Rational {
    fn cmp(&self, other: &Self) -> Ordering {
        if let (
            Inline {
                numerator: a,
                denominator: b,
            },
            Inline {
                numerator: c,
                denominator: d,
            },
        ) = (&self.0, &other.0)
        {
            if b == d {
                return a.cmp(c);
            }
            return (i128::from(*a) * i128::from(*d)).cmp(&(i128::from(*c) * i128::from(*b)));
        }
        let ((a, b), (c, d)) = (self.big_parts(), other.big_parts());
        (a.as_ref() * d.as_ref()).cmp(&(c.as_ref() * b.as_ref()))
    }
}

impl PartialOrd for Rational {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Default for Rational {
    fn default() -> Self {
        Rational::zero()
    }
}

impl Zero for Rational {
    #[inline]
    fn zero() -> Self {
        inline(0, 1)
    }
    #[inline]
    fn is_zero(&self) -> bool {
        matches!(self.0, Inline { numerator: 0, .. })
    }
}

impl One for Rational {
    #[inline]
    fn one() -> Self {
        inline(1, 1)
    }
    #[inline]
    fn is_one(&self) -> bool {
        matches!(
            self.0,
            Inline {
                numerator: 1,
                denominator: 1
            }
        )
    }
}

impl Num for Rational {
    type FromStrRadixErr = ParseRatioError;

    fn from_str_radix(text: &str, radix: u32) -> Result<Self, ParseRatioError> {
        BigRational::from_str_radix(text, radix).map(Rational::from)
    }
}

impl Signed for Rational {
    fn abs(&self) -> Self {
        if self.is_negative() {
            -self
        } else {
            self.clone()
        }
    }

    fn abs_sub(&self, other: &Self) -> Self {
        if self <= other {
            Rational::zero()
        } else {
            self - other
        }
    }

    fn signum(&self) -> Self {
        if self.is_positive() {
            Rational::one()
        } else if self.is_negative() {
            Rational::from_i64(-1)
        } else {
            Rational::zero()
        }
    }

    fn is_positive(&self) -> bool {
        match &self.0 {
            Inline { numerator, .. } => *numerator > 0,
            Boxed(value) => value.is_positive(),
        }
    }

    fn is_negative(&self) -> bool {
        match &self.0 {
            Inline { numerator, .. } => *numerator < 0,
            Boxed(value) => value.is_negative(),
        }
    }
}

macro_rules! from_machine_integer {
    ($($t:ty),*) => {$(
        impl From<$t> for Rational {
            #[inline]
            fn from(value: $t) -> Self {
                from_reduced_wide(i128::from(value), 1)
            }
        }
    )*};
}

from_machine_integer!(i8, i16, i32, i64, u8, u16, u32, u64);

impl From<usize> for Rational {
    fn from(value: usize) -> Self {
        match u64::try_from(value) {
            Ok(value) => Rational::from(value),
            Err(_) => Rational::from_integer(BigInt::from(value)),
        }
    }
}

impl From<i128> for Rational {
    fn from(value: i128) -> Self {
        from_reduced_wide(value, 1)
    }
}

impl From<BigInt> for Rational {
    fn from(value: BigInt) -> Self {
        Rational::from_integer(value)
    }
}

impl From<&BigInt> for Rational {
    fn from(value: &BigInt) -> Self {
        match value.to_i64() {
            Some(value) => inline(value, 1),
            None => Rational::from_integer(value.clone()),
        }
    }
}

impl From<&BigRational> for Rational {
    fn from(value: &BigRational) -> Self {
        let (numerator, denominator) = (value.numer(), value.denom());
        if denominator.sign() != Sign::Plus {
            return Rational::new(numerator.clone(), denominator.clone());
        }
        if let (Some(numerator), Some(denominator)) = (numerator.to_i64(), denominator.to_u64()) {
            let divisor = gcd_u64(numerator.unsigned_abs(), denominator);
            return from_reduced_wide(
                i128::from(numerator) / i128::from(divisor),
                u128::from(denominator / divisor),
            );
        }
        from_reduced_big(numerator.clone(), denominator.clone())
    }
}

impl From<BigRational> for Rational {
    fn from(value: BigRational) -> Self {
        if value.denom().sign() != Sign::Plus
            || (value.numer().to_i64().is_some() && value.denom().to_u64().is_some())
        {
            return Rational::from(&value);
        }
        let (numerator, denominator) = value.into_raw();
        from_reduced_big(numerator, denominator)
    }
}

impl From<Rational> for BigRational {
    fn from(value: Rational) -> Self {
        value.into_big_rational()
    }
}

impl From<&Rational> for BigRational {
    fn from(value: &Rational) -> Self {
        value.to_big_rational()
    }
}

impl ToPrimitive for Rational {
    fn to_i64(&self) -> Option<i64> {
        match &self.0 {
            Inline {
                numerator,
                denominator,
            } => (*denominator == 1).then_some(*numerator),
            Boxed(_) => None,
        }
    }

    fn to_u64(&self) -> Option<u64> {
        self.to_i64().and_then(|value| u64::try_from(value).ok())
    }

    fn to_f64(&self) -> Option<f64> {
        self.to_big_rational().to_f64()
    }
}

impl FromStr for Rational {
    type Err = ParseRatioError;

    /// Parses `numerator/denominator` or `numerator` exactly as
    /// `BigRational::from_str`.
    fn from_str(text: &str) -> Result<Self, ParseRatioError> {
        BigRational::from_str(text).map(Rational::from)
    }
}

impl fmt::Display for Rational {
    /// The same text as `BigRational`'s `Display`: `n` for integers and
    /// `n/d` otherwise, with the formatter's width, fill and sign flags
    /// applied to the whole fraction.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.0 {
            Inline {
                numerator,
                denominator,
            } => {
                let plain = f.width().is_none() && !f.sign_plus() && !f.sign_aware_zero_pad();
                if plain {
                    return if *denominator == 1 {
                        write!(f, "{numerator}")
                    } else {
                        write!(f, "{numerator}/{denominator}")
                    };
                }
                let text = if *denominator == 1 {
                    format!("{numerator}")
                } else {
                    format!("{numerator}/{denominator}")
                };
                match text.strip_prefix('-') {
                    Some(magnitude) => f.pad_integral(false, "", magnitude),
                    None => f.pad_integral(true, "", &text),
                }
            }
            Boxed(value) => fmt::Display::fmt(value, f),
        }
    }
}

impl fmt::Debug for Rational {
    /// The same text as `BigRational`'s derived `Debug`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.0 {
            Inline {
                numerator,
                denominator,
            } => f
                .debug_struct("Ratio")
                .field("numer", &BigInt::from(*numerator))
                .field("denom", &BigInt::from(*denominator))
                .finish(),
            Boxed(value) => fmt::Debug::fmt(value, f),
        }
    }
}

#[cfg(test)]
mod checked_power_tests {
    use super::*;
    #[test]
    fn powers_at_domain_boundaries() {
        let q = BigRational::new((-2).into(), 3.into());
        assert_eq!(
            checked_power(&q, -3),
            Some(BigRational::new((-27).into(), 8.into()))
        );
        assert_eq!(
            checked_power(&BigRational::zero(), 0),
            Some(BigRational::one())
        );
        assert_eq!(
            checked_power(&BigRational::zero(), 1),
            Some(BigRational::zero())
        );
        assert_eq!(checked_power(&BigRational::zero(), -1), None);
        let unit = -BigRational::one();
        assert_eq!(
            checked_power(&unit, i64::from(u32::MAX)),
            Some(unit.clone())
        );
        assert_eq!(checked_power(&unit, i64::from(u32::MAX) + 1), None);
        assert_eq!(checked_power(&unit, i64::MIN), None);
    }
}
