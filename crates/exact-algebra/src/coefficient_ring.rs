//! The coefficient-ring contract of the coefficient-vector kernel
//! [`crate::vec_poly`]: [`CoeffRing`] with its implementations for `i64`,
//! `i128`, `BigInt`, `Ratio<BigInt>`, `Ratio<i64>` and
//! [`crate::rational::Rational`].
//!
//! Polytool re-exports the trait as `polytool::CoeffRing` (with its
//! `Polynomial<C>` type and the field extension `FieldRing`); crates below
//! Polytool use it from here.

use num_bigint::BigInt;
use num_traits::ToPrimitive;
use std::fmt;
use std::ops::{Add, Mul, Neg, Sub};

/// Trait for polynomial coefficients. Any commutative ring with identity.
///
/// Besides the required constants, the trait has borrowing arithmetic hooks
/// ([`add_ref`](Self::add_ref), [`mul_ref`](Self::mul_ref),
/// [`add_mul_assign`](Self::add_mul_assign), ...) with clone-based defaults.
/// [`crate::vec_poly`] and the arithmetic of Polytool's `Polynomial` use them.
///
/// # Overflow
///
/// The implementations for the fixed-width types `i64`, `i128` and
/// `Ratio<i64>` use checked arithmetic in these hooks and **panic on
/// overflow** (in both debug and release builds) instead of wrapping.  Use
/// `BigInt` or `Ratio<BigInt>` coefficients when values may grow without
/// bound. Direct uses of the by-value operators retain the type's own semantics:
/// for primitive integers, their overflow behavior depends on the build profile.
pub trait CoeffRing:
    Clone
    + Eq
    + fmt::Debug
    + fmt::Display
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Neg<Output = Self>
    + Sized
{
    /// The additive identity (0).
    fn zero() -> Self;
    /// The multiplicative identity (1).
    fn one() -> Self;
    /// Whether this element is 0.
    fn is_zero(&self) -> bool;
    /// Embed an integer.
    fn from_i64(n: i64) -> Self;

    /// Embed an arbitrary-precision integer into this ring.
    ///
    /// Bounded coefficient rings use the checked default conversion. Exact
    /// arbitrary-precision rings override this method.
    ///
    /// # Panics
    ///
    /// The default implementation panics if `n` does not fit in an `i64`.
    fn from_bigint(n: &BigInt) -> Self {
        Self::from_i64(
            n.to_i64()
                .expect("integer coefficient does not fit in this coefficient ring"),
        )
    }

    /// The element `-1`, computed as `0 - 1`.
    fn minus_one() -> Self {
        Self::zero() - Self::one()
    }

    /// Exact division by a nonzero integer. Required for power-sum basis
    /// conversions which involve 1/z_μ factors.
    ///
    /// For integer types (i64, BigInt) the division must be exact; rational types
    /// always represent the quotient.
    ///
    /// # Panics
    ///
    /// Panics if `divisor` is zero, or, for the integer rings, if the division is
    /// not exact.
    fn exact_div_i64(&self, divisor: i64) -> Self;

    /// Exact division by an arbitrary-precision integer. The default converts
    /// the divisor to `i64` (see [`CoeffRing::exact_div_i64`]).
    ///
    /// # Panics
    ///
    /// Panics if `divisor` does not fit in an `i64` (default implementation), is
    /// zero, or, for the integer rings, does not divide `self` exactly.
    fn exact_div_bigint(&self, divisor: &BigInt) -> Self {
        self.exact_div_i64(
            divisor
                .to_i64()
                .expect("integer divisor does not fit in this coefficient ring"),
        )
    }

    // -- Borrowing arithmetic hooks --
    //
    // The coefficient-vector routines in `crate::vec_poly` and the arithmetic
    // of `Polynomial<C>` go through these methods.  The defaults clone and use
    // the by-value operators.  Implementations override them to avoid clones
    // (`BigInt`, `BigRational`) or to turn silent wrap-around into a panic
    // (`i64`, `i128`, `Ratio<i64>`).

    /// `self + other` without consuming either operand.
    fn add_ref(&self, other: &Self) -> Self {
        self.clone() + other.clone()
    }
    /// `self - other` without consuming either operand.
    fn sub_ref(&self, other: &Self) -> Self {
        self.clone() - other.clone()
    }
    /// `self * other` without consuming either operand.
    fn mul_ref(&self, other: &Self) -> Self {
        self.clone() * other.clone()
    }
    /// `-self` without consuming the operand.
    fn neg_ref(&self) -> Self {
        -self.clone()
    }
    /// `self += other`.
    fn add_assign_ref(&mut self, other: &Self) {
        *self = self.add_ref(other);
    }
    /// `self -= other`.
    fn sub_assign_ref(&mut self, other: &Self) {
        *self = self.sub_ref(other);
    }
    /// `self += a * b`.
    fn add_mul_assign(&mut self, a: &Self, b: &Self) {
        let product = a.mul_ref(b);
        self.add_assign_ref(&product);
    }

    /// The product of two nonempty coefficient vectors (ascending), of
    /// length `a.len() + b.len() - 1`, without trimming.  The default is the
    /// schoolbook loop; `BigInt` and `Ratio<BigInt>` override it with exact
    /// faster routes (a word-size accumulator, Kronecker substitution, one
    /// common denominator) that return the same coefficients.
    /// [`crate::vec_poly::mul`] calls it after trimming both factors.
    fn polynomial_product(a: &[Self], b: &[Self]) -> Vec<Self> {
        schoolbook_product(a, b)
    }
}

/// The schoolbook product of two nonempty slices (no trimming), the default of
/// [`CoeffRing::polynomial_product`].
pub(crate) fn schoolbook_product<C: CoeffRing>(a: &[C], b: &[C]) -> Vec<C> {
    let mut r = vec![C::zero(); a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        if x.is_zero() {
            continue;
        }
        for (j, y) in b.iter().enumerate() {
            if !y.is_zero() {
                r[i + j].add_mul_assign(x, y);
            }
        }
    }
    r
}

// -- CoeffRing impls for standard types --

/// Implements `CoeffRing` for a primitive signed integer type.  All arithmetic
/// hooks use checked operations and panic on overflow instead of wrapping.
macro_rules! impl_checked_int_coeff_ring {
    ($t:ty) => {
        impl CoeffRing for $t {
            fn zero() -> Self {
                0
            }
            fn one() -> Self {
                1
            }
            fn is_zero(&self) -> bool {
                *self == 0
            }
            fn from_i64(n: i64) -> Self {
                n.into()
            }
            fn from_bigint(n: &BigInt) -> Self {
                Self::try_from(n)
                    .ok()
                    .expect("integer coefficient does not fit in this coefficient ring")
            }
            fn exact_div_i64(&self, divisor: i64) -> Self {
                let d = Self::from(divisor);
                assert!(d != 0, "division by zero");
                assert!(
                    self % d == 0,
                    "inexact division: {} / {} (power-sum conversions require rational coefficients)",
                    self, divisor
                );
                self / d
            }
            fn add_ref(&self, other: &Self) -> Self {
                self.checked_add(*other)
                    .unwrap_or_else(|| overflow_panic(stringify!($t), "addition"))
            }
            fn sub_ref(&self, other: &Self) -> Self {
                self.checked_sub(*other)
                    .unwrap_or_else(|| overflow_panic(stringify!($t), "subtraction"))
            }
            fn mul_ref(&self, other: &Self) -> Self {
                self.checked_mul(*other)
                    .unwrap_or_else(|| overflow_panic(stringify!($t), "multiplication"))
            }
            fn neg_ref(&self) -> Self {
                self.checked_neg()
                    .unwrap_or_else(|| overflow_panic(stringify!($t), "negation"))
            }
        }
    };
}

#[cold]
#[track_caller]
fn overflow_panic(type_name: &str, operation: &str) -> ! {
    panic!("{type_name} overflow in polynomial coefficient {operation}; use BigInt coefficients")
}

impl_checked_int_coeff_ring!(i64);
impl_checked_int_coeff_ring!(i128);

impl CoeffRing for num_bigint::BigInt {
    fn zero() -> Self {
        num_bigint::BigInt::from(0)
    }
    fn one() -> Self {
        num_bigint::BigInt::from(1)
    }
    fn is_zero(&self) -> bool {
        num_traits::Zero::is_zero(self)
    }
    fn from_i64(n: i64) -> Self {
        num_bigint::BigInt::from(n)
    }
    fn from_bigint(n: &BigInt) -> Self {
        n.clone()
    }
    fn exact_div_i64(&self, divisor: i64) -> Self {
        let d = BigInt::from(divisor);
        let (q, r) = num_integer::Integer::div_rem(self, &d);
        assert!(
            r == BigInt::from(0),
            "inexact division: {} / {} (power-sum conversions require rational coefficients)",
            self,
            divisor
        );
        q
    }
    fn exact_div_bigint(&self, divisor: &BigInt) -> Self {
        let (q, r) = num_integer::Integer::div_rem(self, divisor);
        assert!(r == BigInt::from(0), "inexact arbitrary-precision division");
        q
    }
    fn add_ref(&self, other: &Self) -> Self {
        self + other
    }
    fn sub_ref(&self, other: &Self) -> Self {
        self - other
    }
    fn mul_ref(&self, other: &Self) -> Self {
        self * other
    }
    fn neg_ref(&self) -> Self {
        -self
    }
    fn add_assign_ref(&mut self, other: &Self) {
        *self += other;
    }
    fn sub_assign_ref(&mut self, other: &Self) {
        *self -= other;
    }
    fn add_mul_assign(&mut self, a: &Self, b: &Self) {
        *self += a * b;
    }
    fn polynomial_product(a: &[Self], b: &[Self]) -> Vec<Self> {
        crate::polynomial_product::integer_polynomial_product(a, b)
    }
}

impl CoeffRing for num_rational::Ratio<num_bigint::BigInt> {
    fn zero() -> Self {
        num_rational::Ratio::from_integer(num_bigint::BigInt::from(0))
    }
    fn one() -> Self {
        num_rational::Ratio::from_integer(num_bigint::BigInt::from(1))
    }
    fn is_zero(&self) -> bool {
        num_traits::Zero::is_zero(self.numer())
    }
    fn from_i64(n: i64) -> Self {
        num_rational::Ratio::from_integer(num_bigint::BigInt::from(n))
    }
    fn from_bigint(n: &BigInt) -> Self {
        num_rational::Ratio::from_integer(n.clone())
    }
    fn exact_div_i64(&self, divisor: i64) -> Self {
        self.clone() / num_rational::Ratio::from_integer(BigInt::from(divisor))
    }
    fn exact_div_bigint(&self, divisor: &BigInt) -> Self {
        self.clone() / num_rational::Ratio::from_integer(divisor.clone())
    }
    // Sums, differences and products of word-size operands use the
    // word-size kernels of `crate::rational` (native gcds); the
    // results are the same reduced fractions as with the operators.
    fn add_ref(&self, other: &Self) -> Self {
        crate::rational::add_big_rationals(self, other)
    }
    fn sub_ref(&self, other: &Self) -> Self {
        crate::rational::subtract_big_rationals(self, other)
    }
    fn mul_ref(&self, other: &Self) -> Self {
        crate::rational::multiply_big_rationals(self, other)
    }
    fn neg_ref(&self) -> Self {
        -self
    }
    fn add_assign_ref(&mut self, other: &Self) {
        *self = crate::rational::add_big_rationals(self, other);
    }
    fn sub_assign_ref(&mut self, other: &Self) {
        *self = crate::rational::subtract_big_rationals(self, other);
    }
    fn add_mul_assign(&mut self, a: &Self, b: &Self) {
        let product = crate::rational::multiply_big_rationals(a, b);
        *self = crate::rational::add_big_rationals(self, &product);
    }
    fn polynomial_product(a: &[Self], b: &[Self]) -> Vec<Self> {
        crate::polynomial_product::rational_polynomial_product(a, b)
    }
}

/// The inline-small exact rational of `exact-algebra`: the same values and
/// text as `Ratio<BigInt>`, with word-size arithmetic for small entries.
impl CoeffRing for crate::rational::Rational {
    fn zero() -> Self {
        num_traits::Zero::zero()
    }
    fn one() -> Self {
        num_traits::One::one()
    }
    fn is_zero(&self) -> bool {
        num_traits::Zero::is_zero(self)
    }
    fn from_i64(n: i64) -> Self {
        crate::rational::Rational::from_i64(n)
    }
    fn from_bigint(n: &BigInt) -> Self {
        Self::from(n)
    }
    fn exact_div_i64(&self, divisor: i64) -> Self {
        self / &Self::from_i64(divisor)
    }
    fn exact_div_bigint(&self, divisor: &BigInt) -> Self {
        self / &Self::from(divisor)
    }
    fn add_ref(&self, other: &Self) -> Self {
        self + other
    }
    fn sub_ref(&self, other: &Self) -> Self {
        self - other
    }
    fn mul_ref(&self, other: &Self) -> Self {
        self * other
    }
    fn neg_ref(&self) -> Self {
        -self
    }
    fn add_assign_ref(&mut self, other: &Self) {
        *self += other;
    }
    fn sub_assign_ref(&mut self, other: &Self) {
        *self -= other;
    }
    fn add_mul_assign(&mut self, a: &Self, b: &Self) {
        *self += a * b;
    }
}

impl CoeffRing for num_rational::Ratio<i64> {
    fn zero() -> Self {
        num_rational::Ratio::new(0, 1)
    }
    fn one() -> Self {
        num_rational::Ratio::new(1, 1)
    }
    fn is_zero(&self) -> bool {
        *self.numer() == 0
    }
    fn from_i64(n: i64) -> Self {
        num_rational::Ratio::from_integer(n)
    }
    fn exact_div_i64(&self, divisor: i64) -> Self {
        *self / num_rational::Ratio::from_integer(divisor)
    }
    fn add_ref(&self, other: &Self) -> Self {
        num_traits::CheckedAdd::checked_add(self, other)
            .unwrap_or_else(|| overflow_panic("Ratio<i64>", "addition"))
    }
    fn sub_ref(&self, other: &Self) -> Self {
        num_traits::CheckedSub::checked_sub(self, other)
            .unwrap_or_else(|| overflow_panic("Ratio<i64>", "subtraction"))
    }
    fn mul_ref(&self, other: &Self) -> Self {
        num_traits::CheckedMul::checked_mul(self, other)
            .unwrap_or_else(|| overflow_panic("Ratio<i64>", "multiplication"))
    }
    fn neg_ref(&self) -> Self {
        let numer = self
            .numer()
            .checked_neg()
            .unwrap_or_else(|| overflow_panic("Ratio<i64>", "negation"));
        num_rational::Ratio::new_raw(numer, *self.denom())
    }
}

/// Coefficients forming a field under exact division by nonzero elements.
/// Implement explicitly for fields; truncating integer division is unsuitable.
pub trait FieldRing: CoeffRing + std::ops::Div<Output = Self> {
    /// Divide by a nonzero field element.
    fn field_div(self, other: Self) -> Self {
        self / other
    }

    /// Monic gcd of ascending coefficient slices, when a specialized kernel is available.
    /// The caller uses the field Euclidean algorithm for `None`.
    fn specialized_polynomial_gcd(_a: &[Self], _b: &[Self]) -> Option<Vec<Self>> {
        None
    }

    /// Quotient and remainder for ascending coefficient slices and a nonzero divisor.
    /// The caller uses field long division for `None`.
    fn specialized_polynomial_div_rem(_a: &[Self], _b: &[Self]) -> Option<(Vec<Self>, Vec<Self>)> {
        None
    }

    /// Integer coefficients proportional to the input for a specialized squarefree test.
    /// The caller uses the field gcd with the derivative for `None`.
    fn clear_denominators_for_root_test(_a: &[Self]) -> Option<Vec<BigInt>> {
        None
    }
}

impl FieldRing for num_rational::Ratio<i64> {}

impl FieldRing for num_rational::BigRational {
    fn field_div(self, other: Self) -> Self {
        crate::rational::divide_big_rationals(&self, &other)
    }
    fn specialized_polynomial_gcd(a: &[Self], b: &[Self]) -> Option<Vec<Self>> {
        Some(crate::integer_polynomial::rational_gcd(a, b))
    }
    fn specialized_polynomial_div_rem(a: &[Self], b: &[Self]) -> Option<(Vec<Self>, Vec<Self>)> {
        Some(crate::integer_polynomial::rational_division_with_remainder(
            a, b,
        ))
    }
    fn clear_denominators_for_root_test(a: &[Self]) -> Option<Vec<BigInt>> {
        Some(crate::vec_poly::clear_denominators(a))
    }
}

impl FieldRing for crate::rational::Rational {
    fn specialized_polynomial_gcd(a: &[Self], b: &[Self]) -> Option<Vec<Self>> {
        let gcd =
            crate::integer_polynomial::rational_gcd(&to_big_rationals(a), &to_big_rationals(b));
        Some(gcd.into_iter().map(Self::from).collect())
    }
    fn specialized_polynomial_div_rem(a: &[Self], b: &[Self]) -> Option<(Vec<Self>, Vec<Self>)> {
        let (q, r) = crate::integer_polynomial::rational_division_with_remainder(
            &to_big_rationals(a),
            &to_big_rationals(b),
        );
        Some((
            q.into_iter().map(Self::from).collect(),
            r.into_iter().map(Self::from).collect(),
        ))
    }
    fn clear_denominators_for_root_test(a: &[Self]) -> Option<Vec<BigInt>> {
        Some(crate::rational::clear_denominators(a))
    }
}

fn to_big_rationals(values: &[crate::rational::Rational]) -> Vec<num_rational::BigRational> {
    values.iter().map(Into::into).collect()
}
