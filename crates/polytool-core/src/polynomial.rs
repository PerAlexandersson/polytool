//! Dense univariate polynomial with generic coefficients.
//!
//! `Polynomial<C>` stores coefficients in ascending degree order: `coeffs[i]` is
//! the coefficient of t^i.  Trailing zeros are stripped automatically.
//!
//! Ring arithmetic, derivatives, powers, evaluation, and reversal delegate to
//! [`crate::vec_poly`], so fixed-width coefficient types (`i64`, `i128`,
//! `Ratio<i64>`) panic on overflow instead of wrapping; see [`CoeffRing`].

use crate::vec_poly;
use std::fmt;
use std::ops::{Add, Mul, Neg, Sub};

/// Trait for polynomial coefficients. Any commutative ring with identity.
///
/// Besides the required constants, the trait has borrowing arithmetic hooks
/// ([`add_ref`](Self::add_ref), [`mul_ref`](Self::mul_ref),
/// [`add_mul_assign`](Self::add_mul_assign), ...) with clone-based defaults.
/// [`crate::vec_poly`] and the arithmetic of [`Polynomial`] use them.
///
/// # Overflow
///
/// The implementations for the fixed-width types `i64`, `i128` and
/// `Ratio<i64>` use checked arithmetic in these hooks and **panic on
/// overflow** (in both debug and release builds) instead of wrapping.  Use
/// `BigInt` or `Ratio<BigInt>` coefficients when values may grow without
/// bound.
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
fn schoolbook_product<C: CoeffRing>(a: &[C], b: &[C]) -> Vec<C> {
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
        exact_algebra::polynomial_product::integer_polynomial_product(a, b)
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
    // Sums, differences and products of word-size operands use the
    // word-size kernels of `exact_algebra::rational` (native gcds); the
    // results are the same reduced fractions as with the operators.
    fn add_ref(&self, other: &Self) -> Self {
        exact_algebra::rational::add_big_rationals(self, other)
    }
    fn sub_ref(&self, other: &Self) -> Self {
        exact_algebra::rational::subtract_big_rationals(self, other)
    }
    fn mul_ref(&self, other: &Self) -> Self {
        exact_algebra::rational::multiply_big_rationals(self, other)
    }
    fn neg_ref(&self) -> Self {
        -self
    }
    fn add_assign_ref(&mut self, other: &Self) {
        *self = exact_algebra::rational::add_big_rationals(self, other);
    }
    fn sub_assign_ref(&mut self, other: &Self) {
        *self = exact_algebra::rational::subtract_big_rationals(self, other);
    }
    fn add_mul_assign(&mut self, a: &Self, b: &Self) {
        let product = exact_algebra::rational::multiply_big_rationals(a, b);
        *self = exact_algebra::rational::add_big_rationals(self, &product);
    }
    fn polynomial_product(a: &[Self], b: &[Self]) -> Vec<Self> {
        exact_algebra::polynomial_product::rational_polynomial_product(a, b)
    }
}

/// The inline-small exact rational of `exact-algebra`: the same values and
/// text as `Ratio<BigInt>`, with word-size arithmetic for small entries.
impl CoeffRing for exact_algebra::rational::Rational {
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
        exact_algebra::rational::Rational::from_i64(n)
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

// -- FieldRing trait and impls --

/// Trait for coefficient types that form a field (supports exact division).
///
/// Extends [`CoeffRing`] with division, enabling polynomial GCD, exact division,
/// and related algorithms that require inverting leading coefficients.
pub trait FieldRing: CoeffRing {
    /// Exact division.
    ///
    /// # Panics
    ///
    /// Panics if `other` is zero.
    fn field_div(self, other: Self) -> Self;

    /// The monic greatest common divisor of two polynomials; zero only when
    /// both inputs are zero.  [`Polynomial::gcd`] calls it.  The default is
    /// the Euclidean algorithm ([`Polynomial::euclidean_gcd`]);
    /// arbitrary-precision rationals override it with the modular integer
    /// gcd, which returns the same polynomial without the coefficient growth
    /// of rational remainders.
    fn polynomial_gcd(a: &Polynomial<Self>, b: &Polynomial<Self>) -> Polynomial<Self> {
        a.euclidean_gcd(b)
    }

    /// Division with remainder, `a = q b + r` with `deg r < deg b`, called by
    /// [`Polynomial::div_rem`] (`b` nonzero).  The default is long division
    /// ([`Polynomial::long_division`]); arbitrary-precision rationals override
    /// it with integer pseudo-division over one common denominator
    /// (`exact_algebra::integer_polynomial::rational_division_with_remainder`),
    /// which returns the same quotient and remainder.
    fn polynomial_div_rem(
        a: &Polynomial<Self>,
        b: &Polynomial<Self>,
    ) -> (Polynomial<Self>, Polynomial<Self>) {
        a.long_division(b)
    }

    /// Test simple roots of ascending coefficients, with a field-specific backend.
    /// Zero returns false; nonzero constants return true. The default uses
    /// a Euclidean gcd; arbitrary-precision rationals use integer subresultants.
    fn polynomial_has_simple_roots(coefficients: &[Self]) -> bool {
        let p = Polynomial::new(coefficients.to_vec());
        if p.is_zero() {
            return false;
        }
        let derivative = p.derivative();
        derivative.is_zero() || p.gcd(&derivative).degree() == Some(0)
    }
}

impl FieldRing for num_rational::Ratio<num_bigint::BigInt> {
    fn field_div(self, other: Self) -> Self {
        exact_algebra::rational::divide_big_rationals(&self, &other)
    }

    fn polynomial_gcd(a: &Polynomial<Self>, b: &Polynomial<Self>) -> Polynomial<Self> {
        Polynomial::new(exact_algebra::integer_polynomial::rational_gcd(
            a.coeffs(),
            b.coeffs(),
        ))
    }

    fn polynomial_div_rem(
        a: &Polynomial<Self>,
        b: &Polynomial<Self>,
    ) -> (Polynomial<Self>, Polynomial<Self>) {
        let (q, r) = exact_algebra::integer_polynomial::rational_division_with_remainder(
            a.coeffs(),
            b.coeffs(),
        );
        (Polynomial::new(q), Polynomial::new(r))
    }

    fn polynomial_has_simple_roots(coefficients: &[Self]) -> bool {
        crate::real_rootedness::has_simple_roots_bigint_coeffs(
            &crate::vec_poly::clear_denominators(coefficients),
        )
    }
}

impl FieldRing for num_rational::Ratio<i64> {
    fn field_div(self, other: Self) -> Self {
        self / other
    }
}

/// Polynomial gcd, division and the simple-roots test go through the
/// `Ratio<BigInt>` routes (integer kernels without rational coefficient
/// growth) and return the same polynomials.
impl FieldRing for exact_algebra::rational::Rational {
    fn field_div(self, other: Self) -> Self {
        self / other
    }

    fn polynomial_gcd(a: &Polynomial<Self>, b: &Polynomial<Self>) -> Polynomial<Self> {
        let gcd = exact_algebra::integer_polynomial::rational_gcd(
            &to_big_rationals(a.coeffs()),
            &to_big_rationals(b.coeffs()),
        );
        Polynomial::new(gcd.into_iter().map(Self::from).collect())
    }

    fn polynomial_div_rem(
        a: &Polynomial<Self>,
        b: &Polynomial<Self>,
    ) -> (Polynomial<Self>, Polynomial<Self>) {
        let (q, r) = exact_algebra::integer_polynomial::rational_division_with_remainder(
            &to_big_rationals(a.coeffs()),
            &to_big_rationals(b.coeffs()),
        );
        (
            Polynomial::new(q.into_iter().map(Self::from).collect()),
            Polynomial::new(r.into_iter().map(Self::from).collect()),
        )
    }

    fn polynomial_has_simple_roots(coefficients: &[Self]) -> bool {
        crate::real_rootedness::has_simple_roots_bigint_coeffs(
            &exact_algebra::rational::clear_denominators(coefficients),
        )
    }
}

fn to_big_rationals(
    values: &[exact_algebra::rational::Rational],
) -> Vec<num_rational::BigRational> {
    values.iter().map(Into::into).collect()
}

// ---------------------------------------------------------------------------
// Polynomial type
// ---------------------------------------------------------------------------

/// A dense univariate polynomial over a coefficient ring C.
///
/// Coefficients are stored in ascending order: `coeffs[i]` = coefficient of t^i.
/// The zero polynomial has an empty coefficient vector.
#[derive(Debug, Clone, Eq)]
pub struct Polynomial<C: CoeffRing> {
    coeffs: Vec<C>,
}

impl<C: CoeffRing> Polynomial<C> {
    /// Create a polynomial from coefficients in ascending degree order.
    /// Strips trailing zeros.
    pub fn new(coeffs: Vec<C>) -> Self {
        let mut p = Polynomial { coeffs };
        p.strip_trailing_zeros();
        p
    }

    /// The zero polynomial.
    pub fn zero() -> Self {
        Polynomial { coeffs: vec![] }
    }

    /// The constant polynomial 1.
    pub fn one() -> Self {
        Polynomial {
            coeffs: vec![C::one()],
        }
    }

    /// The variable t (= 0 + 1*t).
    pub fn variable() -> Self {
        Polynomial {
            coeffs: vec![C::zero(), C::one()],
        }
    }

    /// A constant polynomial.
    pub fn constant(c: C) -> Self {
        if c.is_zero() {
            Self::zero()
        } else {
            Polynomial { coeffs: vec![c] }
        }
    }

    /// A monomial c * t^k.
    pub fn monomial(c: C, k: usize) -> Self {
        if c.is_zero() {
            return Self::zero();
        }
        let mut coeffs = vec![C::zero(); k + 1];
        coeffs[k] = c;
        Polynomial { coeffs }
    }

    /// Construct from i64 coefficients.
    pub fn from_i64_coeffs(coeffs: &[i64]) -> Self {
        Self::new(coeffs.iter().map(|&c| C::from_i64(c)).collect())
    }

    // -- Accessors --

    /// The coefficient vector (ascending order, no trailing zeros).
    pub fn coeffs(&self) -> &[C] {
        &self.coeffs
    }

    /// Coefficient of t^k. Returns 0 if k > degree.
    pub fn coeff(&self, k: usize) -> C {
        if k < self.coeffs.len() {
            self.coeffs[k].clone()
        } else {
            C::zero()
        }
    }

    /// The degree, or None for the zero polynomial.
    pub fn degree(&self) -> Option<usize> {
        if self.coeffs.is_empty() {
            None
        } else {
            Some(self.coeffs.len() - 1)
        }
    }

    /// Whether this is the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    /// The leading coefficient, or None for zero.
    pub fn leading_coefficient(&self) -> Option<C> {
        self.coeffs.last().cloned()
    }

    // -- Operations --

    /// Multiply by a scalar.
    pub fn scale(&self, c: &C) -> Self {
        Self::new(vec_poly::scale(&self.coeffs, c))
    }

    /// Formal derivative dp/dt.
    pub fn derivative(&self) -> Self {
        Self::new(vec_poly::derivative(&self.coeffs))
    }

    /// The power `self^e`, by repeated squaring (`p^0 = 1`).
    pub fn pow(&self, e: usize) -> Self {
        Self::new(vec_poly::pow(&self.coeffs, e))
    }

    /// k-th derivative.
    pub fn nth_derivative(&self, k: usize) -> Self {
        let mut p = self.clone();
        for _ in 0..k {
            p = p.derivative();
        }
        p
    }

    /// Evaluate at a point.
    pub fn evaluate(&self, x: &C) -> C {
        vec_poly::evaluate(&self.coeffs, x)
    }

    /// Shift: return p(t + a).
    pub fn shift(&self, a: &C) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let n = self.coeffs.len();
        // Taylor expansion: p(t+a) = Σ p^(k)(a)/k! * t^k
        // We use the matrix method: iterate on coefficients.
        let mut result = self.coeffs.clone();
        for i in (0..n - 1).rev() {
            // result[j] += a * result[j+1] for j = i..n-1
            for j in i..n - 1 {
                let step = a.mul_ref(&result[j + 1]);
                result[j] = result[j].add_ref(&step);
            }
        }
        Self::new(result)
    }

    /// Reciprocal polynomial: t^d p(1/t), i.e., reverse the coefficient vector.
    ///
    /// If p(t) = a_0 + a_1 t + ... + a_d t^d, then the reciprocal is
    /// a_d + a_{d-1} t + ... + a_0 t^d.
    ///
    /// Note: if p has a zero constant term (divisible by t), the reciprocal
    /// has lower degree since trailing zeros are stripped.
    pub fn reverse(&self) -> Self {
        Self::new(vec_poly::reciprocal(&self.coeffs))
    }

    /// Reciprocal polynomial with respect to a prescribed degree bound.
    ///
    /// For a polynomial of degree at most `n`, this returns
    ///
    /// ```text
    /// I_n(p)(t) = t^n p(1/t).
    /// ```
    ///
    /// Returns `None` if `self` has degree greater than `n`.
    pub fn reverse_with_degree(&self, n: usize) -> Option<Self> {
        vec_poly::reverse(&self.coeffs, n).map(Self::new)
    }

    /// Dilate: return p(c*t), replacing t with c*t.
    ///
    /// The coefficient of t^k becomes `coeffs[k] * c^k`.
    pub fn dilate(&self, c: &C) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        // `c^i` is formed only for indices that occur, so a power one past
        // the degree cannot overflow on its own.
        let mut power: Option<C> = None;
        let coeffs: Vec<C> = self
            .coeffs
            .iter()
            .map(|a| {
                let next = match &power {
                    None => C::one(),
                    Some(previous) => previous.mul_ref(c),
                };
                let result = a.mul_ref(&next);
                power = Some(next);
                result
            })
            .collect();
        Self::new(coeffs)
    }

    /// The even Hermite--Biehler part `E`, defined by
    ///
    /// ```text
    /// p(t) = E(t^2) + t O(t^2).
    /// ```
    ///
    /// This returns the polynomial `E`.
    pub fn even_part(&self) -> Self {
        Self::new(self.coeffs.iter().step_by(2).cloned().collect())
    }

    /// The odd Hermite--Biehler part `O`, defined by
    ///
    /// ```text
    /// p(t) = E(t^2) + t O(t^2).
    /// ```
    ///
    /// This returns the polynomial `O`.
    pub fn odd_part(&self) -> Self {
        Self::new(self.coeffs.iter().skip(1).step_by(2).cloned().collect())
    }

    /// Return the Hermite--Biehler decomposition `(E, O)` where
    ///
    /// ```text
    /// p(t) = E(t^2) + t O(t^2).
    /// ```
    pub fn hermite_biehler_decomposition(&self) -> (Self, Self) {
        (self.even_part(), self.odd_part())
    }

    /// Reconstruct a polynomial from its even and odd Hermite--Biehler parts.
    ///
    /// If `p(t) = E(t^2) + t O(t^2)`, then
    /// `Polynomial::from_even_odd_parts(&E, &O) = p`.
    pub fn from_even_odd_parts(even: &Self, odd: &Self) -> Self {
        if even.is_zero() && odd.is_zero() {
            return Self::zero();
        }

        let len = even
            .coeffs
            .len()
            .saturating_mul(2)
            .max(odd.coeffs.len() * 2 + 1);
        let mut coeffs = vec![C::zero(); len];
        for (i, c) in even.coeffs.iter().enumerate() {
            coeffs[2 * i] = c.clone();
        }
        for (i, c) in odd.coeffs.iter().enumerate() {
            coeffs[2 * i + 1] = c.clone();
        }
        Self::new(coeffs)
    }

    /// Check if the polynomial is palindromic (symmetric coefficients).
    ///
    /// A polynomial p(t) of degree d is palindromic if a_i = a_{d-i} for all i,
    /// equivalently t^d p(1/t) = p(t).
    pub fn is_palindromic(&self) -> bool {
        let n = self.coeffs.len();
        for i in 0..n / 2 {
            if self.coeffs[i] != self.coeffs[n - 1 - i] {
                return false;
            }
        }
        true
    }

    /// Stapledon decomposition with respect to a degree bound `n`.
    ///
    /// For a polynomial `p(t)` of degree at most `n`, this returns the unique pair
    /// `(a(t), b(t))` such that
    ///
    /// ```text
    /// p(t) = a(t) + t b(t),
    /// ```
    ///
    /// where `a(t)` is symmetric with center `n/2` and `b(t)` is symmetric with
    /// center `(n-1)/2`.
    ///
    /// Returns `None` if `self` has degree greater than `n`.
    pub fn stapledon_decomposition(&self, n: usize) -> Option<(Self, Self)> {
        let reciprocal = self.reverse_with_degree(n)?;

        let mut a_numerator = vec![C::zero(); n + 2];
        a_numerator[0] = self.coeff(0);
        for (i, coeff) in a_numerator.iter_mut().enumerate().take(n + 1).skip(1) {
            *coeff = self.coeff(i).sub_ref(&reciprocal.coeff(i - 1));
        }
        a_numerator[n + 1] = self.coeff(0).neg_ref();

        let a = Self::exact_divide_by_one_minus_x(&a_numerator);
        let b = Self::exact_divide_by_one_minus_x(
            &(0..=n)
                .map(|i| reciprocal.coeff(i).sub_ref(&self.coeff(i)))
                .collect::<Vec<_>>(),
        );

        Some((a, b))
    }

    fn exact_divide_by_one_minus_x(numerator: &[C]) -> Self {
        if numerator.len() <= 1 {
            return Self::zero();
        }

        let mut quotient = Vec::with_capacity(numerator.len() - 1);
        let mut running = numerator[0].clone();
        quotient.push(running.clone());

        for coeff in numerator
            .iter()
            .skip(1)
            .take(numerator.len().saturating_sub(2))
        {
            running = running.add_ref(coeff);
            quotient.push(running.clone());
        }

        debug_assert_eq!(
            numerator.last().unwrap().add_ref(&running),
            C::zero(),
            "numerator should be divisible by 1 - t",
        );

        Self::new(quotient)
    }

    fn strip_trailing_zeros(&mut self) {
        while self.coeffs.last().is_some_and(|c| c.is_zero()) {
            self.coeffs.pop();
        }
    }
}

// ---------------------------------------------------------------------------
// Arithmetic
// ---------------------------------------------------------------------------

impl<C: CoeffRing> PartialEq for Polynomial<C> {
    fn eq(&self, other: &Self) -> bool {
        self.coeffs == other.coeffs
    }
}

impl<C: CoeffRing> Add for Polynomial<C> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(vec_poly::add(&self.coeffs, &rhs.coeffs))
    }
}

impl<C: CoeffRing> Sub for Polynomial<C> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(vec_poly::sub(&self.coeffs, &rhs.coeffs))
    }
}

impl<C: CoeffRing> Neg for Polynomial<C> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(vec_poly::neg(&self.coeffs))
    }
}

impl<C: CoeffRing> Mul for Polynomial<C> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(vec_poly::mul(&self.coeffs, &rhs.coeffs))
    }
}

// Implement CoeffRing for Polynomial<C> so polynomials can be used as
// symmetric function coefficients (e.g. for Hall-Littlewood).
impl<C: CoeffRing> CoeffRing for Polynomial<C> {
    fn zero() -> Self {
        Polynomial::zero()
    }
    fn one() -> Self {
        Polynomial::one()
    }
    fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }
    fn from_i64(n: i64) -> Self {
        Polynomial::constant(C::from_i64(n))
    }
}

// ---------------------------------------------------------------------------
// Field-dependent operations (GCD, division, monic)
// ---------------------------------------------------------------------------

impl<C: FieldRing> Polynomial<C> {
    /// Polynomial long division. Returns `(quotient, remainder)` such that
    /// `self = quotient * divisor + remainder` with `deg(remainder) < deg(divisor)`.
    ///
    /// # Panics
    ///
    /// Panics if `divisor` is zero.
    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        C::polynomial_div_rem(self, divisor)
    }

    /// Schoolbook long division over the field, the default of
    /// [`FieldRing::polynomial_div_rem`]; same contract as [`Self::div_rem`].
    ///
    /// # Panics
    ///
    /// Panics if `divisor` is zero.
    pub fn long_division(&self, divisor: &Self) -> (Self, Self) {
        assert!(!divisor.is_zero(), "division by zero polynomial");
        if self.is_zero() {
            return (Self::zero(), Self::zero());
        }
        let dd = divisor.degree().unwrap();
        let mut rem = self.coeffs.clone();
        let lc_d = divisor.leading_coefficient().unwrap();
        let max_quot_deg = if self.coeffs.len() > dd {
            self.coeffs.len() - 1 - dd
        } else {
            return (Self::zero(), self.clone());
        };
        let mut quot = vec![C::zero(); max_quot_deg + 1];

        while rem.len() > dd {
            let lc_rem = rem.last().cloned().unwrap_or_else(C::zero);
            if lc_rem.is_zero() {
                rem.pop();
                continue;
            }
            let shift = rem.len() - 1 - dd;
            let q = lc_rem.field_div(lc_d.clone());
            quot[shift] = q.clone();
            for (j, c) in divisor.coeffs.iter().enumerate() {
                rem[shift + j] = rem[shift + j].sub_ref(&q.mul_ref(c));
            }
            rem.pop(); // leading term is now zero
        }
        // Handle rem.len() == dd + 1 (same degree as divisor)
        // Actually the loop condition rem.len() > dd handles this: if rem has
        // dd+1 elements, its degree is dd, and we can still divide once.
        // But rem.len() > dd means rem.len() >= dd+1, so degree >= dd. Correct.
        (Self::new(quot), Self::new(rem))
    }

    /// Polynomial GCD. Returns a monic polynomial.
    ///
    /// Returns zero only if both inputs are zero.  The algorithm is chosen by
    /// the coefficient field ([`FieldRing::polynomial_gcd`]): Euclid in
    /// general, the modular integer gcd over `Ratio<BigInt>`.
    pub fn gcd(&self, other: &Self) -> Self {
        C::polynomial_gcd(self, other)
    }

    /// The monic gcd by the Euclidean algorithm over the coefficient field
    /// (the default of [`FieldRing::polynomial_gcd`] and the test oracle for
    /// its overrides).
    pub fn euclidean_gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let (_, rem) = a.div_rem(&b);
            a = b;
            b = rem;
        }
        a.make_monic()
    }

    /// Return the squarefree part `p / gcd(p, p')`.
    ///
    /// This removes repeated roots while preserving the overall scaling of `p`.
    /// For nonzero constants, this returns the constant itself.
    pub fn squarefree_part(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let dp = self.derivative();
        if dp.is_zero() {
            return self.clone();
        }
        let g = self.gcd(&dp);
        if g.degree() == Some(0) || g.is_zero() {
            self.clone()
        } else {
            self.exact_div(&g)
        }
    }

    /// Alias for [`Self::squarefree_part`].
    pub fn make_squarefree(&self) -> Self {
        self.squarefree_part()
    }

    /// Check whether all roots are simple.
    ///
    /// Returns `false` for the zero polynomial, and `true` for nonzero constants.
    pub fn has_simple_roots(&self) -> bool {
        C::polynomial_has_simple_roots(&self.coeffs)
    }

    /// Check whether the polynomial has a repeated root.
    pub fn has_repeated_roots(&self) -> bool {
        !self.is_zero() && !self.has_simple_roots()
    }

    /// Exact division: `self / divisor`, assuming the division is exact.
    ///
    /// # Panics
    ///
    /// Panics if `divisor` is zero or does not divide `self` exactly.
    pub fn exact_div(&self, divisor: &Self) -> Self {
        let (q, r) = self.div_rem(divisor);
        assert!(r.is_zero(), "exact_div: nonzero remainder");
        q
    }

    /// Return a monic version of this polynomial (leading coefficient = 1).
    ///
    /// Returns zero for the zero polynomial.
    pub fn make_monic(&self) -> Self {
        match self.leading_coefficient() {
            None => Self::zero(),
            Some(lc) => {
                if lc == C::one() {
                    return self.clone();
                }
                Self::new(
                    self.coeffs
                        .iter()
                        .map(|c| c.clone().field_div(lc.clone()))
                        .collect(),
                )
            }
        }
    }

    /// Lagrange interpolation: construct the unique polynomial of degree < n
    /// passing through the points (x_0, y_0), ..., (x_{n-1}, y_{n-1}).
    ///
    /// Uses Newton's divided differences for numerical stability, then converts
    /// to standard (monomial) form.
    ///
    /// # Panics
    ///
    /// Panics if `points` and `values` have different lengths, or if any two
    /// points coincide.
    pub fn lagrange_interpolation(points: &[C], values: &[C]) -> Self {
        let n = points.len();
        assert_eq!(n, values.len(), "points and values must have same length");
        if n == 0 {
            return Self::zero();
        }
        if n == 1 {
            return Self::constant(values[0].clone());
        }

        // Newton's divided differences
        let mut dd = values.to_vec();
        for j in 1..n {
            for i in (j..n).rev() {
                let num = dd[i].sub_ref(&dd[i - 1]);
                let den = points[i].sub_ref(&points[i - j]);
                dd[i] = num.field_div(den);
            }
        }

        // Convert Newton form to standard form.
        // Newton form: dd[0] + dd[1]*(t - p[0]) + dd[2]*(t - p[0])*(t - p[1]) + ...
        // Build from highest coefficient down using Horner-like expansion.
        let mut poly = vec![C::zero(); n];
        poly[0] = dd[n - 1].clone();
        for i in (0..n - 1).rev() {
            // poly ← poly * (t - points[i]) + dd[i]
            let mut new_poly = vec![C::zero(); n];
            for j in (0..n).rev() {
                if j > 0 {
                    new_poly[j].add_assign_ref(&poly[j - 1]);
                }
                new_poly[j].sub_assign_ref(&points[i].mul_ref(&poly[j]));
            }
            new_poly[0].add_assign_ref(&dd[i]);
            poly = new_poly;
        }

        Self::new(poly)
    }
}

// ---------------------------------------------------------------------------
// Display
// ---------------------------------------------------------------------------

impl<C: CoeffRing> fmt::Display for Polynomial<C> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_zero() {
            return write!(f, "0");
        }
        let mut terms = Vec::new();
        for (i, c) in self.coeffs.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            let one = C::one();
            let minus_one = -C::one();
            let term = match (c == &one, c == &minus_one, i) {
                (_, _, 0) => format!("{}", c),
                (true, _, 1) => "t".to_string(),
                (_, true, 1) => "-t".to_string(),
                (_, _, 1) => format!("{}t", c),
                (true, _, e) => format!("t^{}", e),
                (_, true, e) => format!("-t^{}", e),
                (_, _, e) => format!("{}t^{}", c, e),
            };
            terms.push(term);
        }
        if terms.is_empty() {
            return write!(f, "0");
        }
        let mut result = terms[0].clone();
        for term in &terms[1..] {
            if let Some(rest) = term.strip_prefix('-') {
                result.push_str(" - ");
                result.push_str(rest);
            } else {
                result.push_str(" + ");
                result.push_str(term);
            }
        }
        write!(f, "{}", result)
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use num_rational::BigRational;

    #[test]
    #[should_panic(expected = "i64 overflow")]
    fn shift_panics_on_i64_overflow() {
        let _ = Polynomial::<i64>::from_i64_coeffs(&[0, 0, 0, 0, 1]).shift(&(1 << 16));
    }

    #[test]
    #[should_panic(expected = "i64 overflow")]
    fn dilate_panics_on_i64_overflow() {
        let _ = Polynomial::<i64>::from_i64_coeffs(&[0, 0, 1]).dilate(&(1 << 32));
    }

    #[test]
    fn dilate_does_not_overflow_past_the_degree() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 1]).dilate(&(1 << 32));
        assert_eq!(p, Polynomial::<i64>::from_i64_coeffs(&[1, 1 << 32]));
    }

    #[test]
    #[should_panic(expected = "i64 overflow")]
    fn stapledon_decomposition_panics_on_i64_overflow() {
        let _ = Polynomial::<i64>::from_i64_coeffs(&[i64::MIN, 1]).stapledon_decomposition(1);
    }

    #[test]
    #[should_panic(expected = "Ratio<i64> overflow")]
    fn long_division_panics_on_i64_overflow() {
        use num_rational::Ratio;
        let r = |n: i64| Ratio::from_integer(n);
        let dividend = Polynomial::new(vec![r(0), r(0), r(1 << 40)]);
        let divisor = Polynomial::new(vec![r(1 << 40), r(1)]);
        let _ = dividend.long_division(&divisor);
    }

    #[test]
    fn inline_rational_coefficients_match_big_rational_coefficients() {
        use exact_algebra::rational::Rational;
        let q = |n: i64, d: i64| BigRational::new(n.into(), d.into());
        let large = BigRational::from_integer(num_bigint::BigInt::from(i64::MAX)) * q(3, 1);
        let polynomials: Vec<Vec<BigRational>> = vec![
            vec![q(1, 2), q(-3, 4), q(1, 1)],
            vec![q(-1, 1), q(0, 1), q(1, 1)],
            vec![large.clone(), q(1, 3), q(0, 1), q(-7, 5)],
            vec![q(1, 1), q(2, 1), q(1, 1)],
            vec![q(0, 1), q(i64::MIN, 3), large],
            vec![q(5, 7)],
        ];
        let fast = |p: &[BigRational]| -> Polynomial<Rational> {
            Polynomial::new(p.iter().map(Rational::from).collect())
        };
        let back = |p: &Polynomial<Rational>| -> Vec<BigRational> {
            p.coeffs().iter().map(BigRational::from).collect()
        };
        for a in &polynomials {
            let (big_a, fast_a) = (Polynomial::new(a.clone()), fast(a));
            assert_eq!(back(&fast_a.derivative()), big_a.derivative().coeffs());
            assert_eq!(back(&fast_a.pow(3)), big_a.pow(3).coeffs());
            assert_eq!(
                Rational::from(big_a.evaluate(&q(-2, 3))),
                fast_a.evaluate(&Rational::from_i64_fraction(-2, 3))
            );
            assert_eq!(fast_a.has_simple_roots(), big_a.has_simple_roots());
            assert_eq!(fast_a.to_string(), big_a.to_string());
            for b in &polynomials {
                let (big_b, fast_b) = (Polynomial::new(b.clone()), fast(b));
                assert_eq!(
                    back(&(fast_a.clone() * fast_b.clone())),
                    (big_a.clone() * big_b.clone()).coeffs()
                );
                assert_eq!(
                    back(&(fast_a.clone() - fast_b.clone())),
                    (big_a.clone() - big_b.clone()).coeffs()
                );
                assert_eq!(back(&fast_a.gcd(&fast_b)), big_a.gcd(&big_b).coeffs());
                let (quotient, remainder) = fast_a.div_rem(&fast_b);
                let (big_quotient, big_remainder) = big_a.div_rem(&big_b);
                assert_eq!(back(&quotient), big_quotient.coeffs());
                assert_eq!(back(&remainder), big_remainder.coeffs());
            }
        }
    }

    #[test]
    fn test_basic_ops() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 2, 1]); // 1 + 2t + t^2
        let q = Polynomial::<i64>::from_i64_coeffs(&[1, 1]); // 1 + t
        assert_eq!(p.degree(), Some(2));
        assert_eq!(q.degree(), Some(1));
        assert_eq!(p.coeff(0), 1);
        assert_eq!(p.coeff(1), 2);
        assert_eq!(p.coeff(5), 0);
    }

    #[test]
    fn test_add_sub() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 2, 3]);
        let q = Polynomial::<i64>::from_i64_coeffs(&[0, 1, -3, 4]);
        let sum = p.clone() + q.clone();
        assert_eq!(sum, Polynomial::from_i64_coeffs(&[1, 3, 0, 4]));
        let diff = p - q;
        assert_eq!(diff, Polynomial::from_i64_coeffs(&[1, 1, 6, -4]));
    }

    #[test]
    fn test_mul() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 1]); // 1 + t
        let q = p.clone() * p.clone(); // (1+t)^2 = 1 + 2t + t^2
        assert_eq!(q, Polynomial::from_i64_coeffs(&[1, 2, 1]));
    }

    #[test]
    fn test_derivative() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[3, 0, 5, 2]); // 3 + 5t^2 + 2t^3
        let dp = p.derivative(); // 10t + 6t^2
        assert_eq!(dp, Polynomial::from_i64_coeffs(&[0, 10, 6]));
    }

    #[test]
    fn test_nth_derivative() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 3, 3, 1]); // (1+t)^3
        assert_eq!(p.nth_derivative(3), Polynomial::from_i64_coeffs(&[6]));
        assert_eq!(p.nth_derivative(4), Polynomial::zero());
    }

    #[test]
    fn test_evaluate() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 2, 1]); // (1+t)^2
        assert_eq!(p.evaluate(&0), 1);
        assert_eq!(p.evaluate(&1), 4);
        assert_eq!(p.evaluate(&(-1)), 0);
    }

    #[test]
    fn test_display() {
        assert_eq!(
            format!("{}", Polynomial::<i64>::from_i64_coeffs(&[1, 2, 1])),
            "1 + 2t + t^2"
        );
        assert_eq!(
            format!("{}", Polynomial::<i64>::from_i64_coeffs(&[0, -1, 0, 3])),
            "-t + 3t^3"
        );
        assert_eq!(format!("{}", Polynomial::<i64>::zero()), "0");
    }

    #[test]
    fn test_zero_arithmetic() {
        let z = Polynomial::<i64>::zero();
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 2]);
        assert_eq!(z.clone() + p.clone(), p);
        assert_eq!(z.clone() * p.clone(), z);
        assert!(z.is_zero());
    }

    #[test]
    fn test_polynomial_is_coeff_ring() {
        // Polynomial<i64> implements CoeffRing, so Polynomial<Polynomial<i64>> works
        let inner = Polynomial::<i64>::from_i64_coeffs(&[1, 1]); // 1 + t
        let outer = Polynomial::constant(inner); // constant polynomial whose value is (1+t)
        assert_eq!(outer.degree(), Some(0));
    }

    #[test]
    fn test_shift() {
        // p(t) = t^2, p(t+1) = (t+1)^2 = 1 + 2t + t^2
        let p = Polynomial::<i64>::from_i64_coeffs(&[0, 0, 1]);
        let shifted = p.shift(&1);
        assert_eq!(shifted, Polynomial::from_i64_coeffs(&[1, 2, 1]));
    }

    #[test]
    fn test_reverse() {
        // 1 + 2t + 3t^2 -> 3 + 2t + t^2
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 2, 3]);
        assert_eq!(p.reverse(), Polynomial::from_i64_coeffs(&[3, 2, 1]));

        // t + 2t^2 -> 2 + t (trailing zero stripped)
        let p = Polynomial::<i64>::from_i64_coeffs(&[0, 1, 2]);
        assert_eq!(p.reverse(), Polynomial::from_i64_coeffs(&[2, 1]));

        assert_eq!(Polynomial::<i64>::zero().reverse(), Polynomial::zero());
    }

    #[test]
    fn test_reverse_with_degree() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 2, 3]);
        assert_eq!(
            p.reverse_with_degree(4),
            Some(Polynomial::from_i64_coeffs(&[0, 0, 3, 2, 1])),
        );
        assert_eq!(p.reverse_with_degree(1), None);
    }

    #[test]
    fn test_dilate() {
        // (1 + t) dilated by 2 -> 1 + 2t
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 1]);
        assert_eq!(p.dilate(&2), Polynomial::from_i64_coeffs(&[1, 2]));

        // (1 + t^2) dilated by 3 -> 1 + 9t^2
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 0, 1]);
        assert_eq!(p.dilate(&3), Polynomial::from_i64_coeffs(&[1, 0, 9]));
    }

    #[test]
    fn test_hermite_biehler_decomposition() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 2, 3, 4, 5]);
        let (even, odd) = p.hermite_biehler_decomposition();
        assert_eq!(even, Polynomial::from_i64_coeffs(&[1, 3, 5]));
        assert_eq!(odd, Polynomial::from_i64_coeffs(&[2, 4]));
        assert_eq!(Polynomial::from_even_odd_parts(&even, &odd), p);
    }

    #[test]
    fn test_hermite_biehler_decomposition_zero_and_odd_only() {
        let z = Polynomial::<i64>::zero();
        let (even, odd) = z.hermite_biehler_decomposition();
        assert_eq!(even, Polynomial::zero());
        assert_eq!(odd, Polynomial::zero());

        let p = Polynomial::<i64>::from_i64_coeffs(&[0, 2, 0, 4]);
        let (even, odd) = p.hermite_biehler_decomposition();
        assert_eq!(even, Polynomial::zero());
        assert_eq!(odd, Polynomial::from_i64_coeffs(&[2, 4]));
        assert_eq!(Polynomial::from_even_odd_parts(&even, &odd), p);
    }

    #[test]
    fn test_is_palindromic() {
        assert!(Polynomial::<i64>::from_i64_coeffs(&[1, 2, 1]).is_palindromic());
        assert!(Polynomial::<i64>::from_i64_coeffs(&[1, 11, 11, 1]).is_palindromic());
        assert!(Polynomial::<i64>::from_i64_coeffs(&[1]).is_palindromic());
        assert!(Polynomial::<i64>::zero().is_palindromic());
        assert!(!Polynomial::<i64>::from_i64_coeffs(&[1, 2, 3]).is_palindromic());
    }

    #[test]
    fn test_stapledon_decomposition() {
        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 2, 3]);
        let (a, b) = p.stapledon_decomposition(2).unwrap();
        assert_eq!(a, Polynomial::from_i64_coeffs(&[1, 0, 1]));
        assert_eq!(b, Polynomial::from_i64_coeffs(&[2, 2]));
    }

    #[test]
    fn test_stapledon_decomposition_zero_and_palindromic() {
        let zero = Polynomial::<i64>::zero();
        assert_eq!(
            zero.stapledon_decomposition(4),
            Some((Polynomial::zero(), Polynomial::zero())),
        );

        let p = Polynomial::<i64>::from_i64_coeffs(&[1, 3, 3, 1]);
        let (a, b) = p.stapledon_decomposition(3).unwrap();
        assert_eq!(a, p);
        assert_eq!(b, Polynomial::zero());
    }

    // -- FieldRing tests (using Ratio<i64>) --

    type Q = num_rational::Ratio<i64>;

    fn q_poly(coeffs: &[i64]) -> Polynomial<Q> {
        Polynomial::new(coeffs.iter().map(|&c| Q::from_integer(c)).collect())
    }

    #[test]
    fn test_div_rem() {
        // (t^2 - 1) / (t - 1) = (t + 1) remainder 0
        let f = q_poly(&[-1, 0, 1]);
        let g = q_poly(&[-1, 1]);
        let (q, r) = f.div_rem(&g);
        assert_eq!(q, q_poly(&[1, 1]));
        assert!(r.is_zero());

        // (t^2 + t + 1) / (t + 1) = t, remainder 1
        let f = q_poly(&[1, 1, 1]);
        let g = q_poly(&[1, 1]);
        let (q, r) = f.div_rem(&g);
        assert_eq!(q, q_poly(&[0, 1]));
        assert_eq!(r, q_poly(&[1]));
    }

    #[test]
    fn rational_div_rem_equals_long_division() {
        use num_bigint::BigInt;
        use num_rational::BigRational;
        let mut state = 0x6469_7672u64;
        let mut next = move || {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        };
        for round in 0..300 {
            let mut poly = |len: usize| -> Polynomial<BigRational> {
                Polynomial::new(
                    (0..len)
                        .map(|_| {
                            let n = (next() % 2001) as i64 - 1000;
                            let d = 1 + (next() % 9) as i64;
                            BigRational::new(BigInt::from(n), BigInt::from(d))
                        })
                        .collect(),
                )
            };
            let a = poly(1 + round % 15);
            let b = poly(1 + round % 7);
            if b.is_zero() {
                continue;
            }
            assert_eq!(a.div_rem(&b), a.long_division(&b), "round {round}");
        }
    }

    #[test]
    fn test_gcd() {
        // gcd((t-1)(t-2), (t-1)(t-3)) = (t-1) (monic)
        let f = q_poly(&[2, -3, 1]); // (t-1)(t-2)
        let g = q_poly(&[3, -4, 1]); // (t-1)(t-3)
        let d = f.gcd(&g);
        assert_eq!(d, q_poly(&[-1, 1])); // t - 1
    }

    #[test]
    fn test_gcd_coprime() {
        // gcd(t-1, t-2) = 1
        let f = q_poly(&[-1, 1]);
        let g = q_poly(&[-2, 1]);
        let d = f.gcd(&g);
        assert_eq!(d, q_poly(&[1])); // constant 1
    }

    fn lcg_rational_polynomial(state: &mut u64, degree: usize) -> Polynomial<BigRational> {
        let mut next = |bound: i64| {
            *state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((*state >> 33) as i64) % bound
        };
        let mut coeffs: Vec<BigRational> = (0..=degree)
            .map(|_| BigRational::new(next(41).into(), (1 + next(7).abs()).into()))
            .collect();
        coeffs[degree] = BigRational::from_integer(1.into());
        Polynomial::new(coeffs)
    }

    #[test]
    fn rational_gcd_agrees_with_euclid() {
        let mut state = 12345u64;
        let zero = Polynomial::<BigRational>::zero();
        for round in 0..60 {
            let common = lcg_rational_polynomial(&mut state, round % 5);
            let a = lcg_rational_polynomial(&mut state, round % 7) * common.clone();
            let b = lcg_rational_polynomial(&mut state, (round + 3) % 6) * common;
            for (x, y) in [(&a, &b), (&a, &zero), (&zero, &b), (&zero, &zero)] {
                assert_eq!(x.gcd(y), x.euclidean_gcd(y), "round {round}");
            }
        }
        let constant = Polynomial::<BigRational>::new(vec![BigRational::from_integer(3.into())]);
        let one = Polynomial::<BigRational>::one();
        assert_eq!(constant.gcd(&one), one);
        assert_eq!(constant.gcd(&zero), one);
        assert!(zero.gcd(&zero).is_zero());
    }

    /// Timing note (`cargo test --release -p polytool --lib
    /// polynomial::tests::timing_rational_gcd -- --ignored --nocapture`).
    #[test]
    #[ignore]
    fn timing_rational_gcd() {
        use std::time::Instant;
        let mut state = 99u64;
        for degree in [20usize, 50] {
            let common = lcg_rational_polynomial(&mut state, degree / 4);
            let a = lcg_rational_polynomial(&mut state, degree) * common.clone();
            let b = lcg_rational_polynomial(&mut state, degree) * common;
            let start = Instant::now();
            let fast = a.gcd(&b);
            let fast_time = start.elapsed().as_secs_f64();
            let start = Instant::now();
            let slow = a.euclidean_gcd(&b);
            let slow_time = start.elapsed().as_secs_f64();
            assert_eq!(fast, slow);
            println!("degree {degree}: modular {fast_time:.4} s, Euclid {slow_time:.4} s");
        }
    }

    #[test]
    fn test_exact_div() {
        // (t-1)(t-2)(t-3) / (t-2) = (t-1)(t-3)
        let f = q_poly(&[-6, 11, -6, 1]);
        let g = q_poly(&[-2, 1]);
        let q = f.exact_div(&g);
        assert_eq!(q, q_poly(&[3, -4, 1]));
    }

    #[test]
    fn test_make_monic() {
        // 2 + 4t -> 1/2 + t  (divide all by lc=4)
        let p = q_poly(&[2, 4]);
        let m = p.make_monic();
        assert_eq!(m.leading_coefficient(), Some(Q::from_integer(1)));
        assert_eq!(m.coeff(0), Q::new(1, 2));

        // already monic
        let p = q_poly(&[-1, 1]);
        assert_eq!(p.make_monic(), p);
    }

    #[test]
    fn test_squarefree_part_and_simple_roots() {
        let repeated = q_poly(&[1, 2, 1]); // (1+t)^2
        assert!(!repeated.has_simple_roots());
        assert!(repeated.has_repeated_roots());
        assert_eq!(repeated.squarefree_part(), q_poly(&[1, 1]));
        assert_eq!(repeated.make_squarefree(), q_poly(&[1, 1]));

        let simple = q_poly(&[1, 0, -1]); // 1 - t^2
        assert!(simple.has_simple_roots());
        assert!(!simple.has_repeated_roots());
        assert_eq!(simple.squarefree_part(), simple);
    }

    #[test]
    fn test_squarefree_part_zero_and_constant() {
        let zero = Polynomial::<Q>::zero();
        assert!(!zero.has_simple_roots());
        assert_eq!(zero.squarefree_part(), zero);

        let constant = q_poly(&[7]);
        assert!(constant.has_simple_roots());
        assert_eq!(constant.squarefree_part(), constant);
    }

    #[test]
    fn test_lagrange_interpolation() {
        // Interpolate through (0,1), (1,3), (2,7) → should give 1 + t + t^2
        let pts: Vec<Q> = vec![Q::from_integer(0), Q::from_integer(1), Q::from_integer(2)];
        let vals: Vec<Q> = vec![Q::from_integer(1), Q::from_integer(3), Q::from_integer(7)];
        let p = Polynomial::lagrange_interpolation(&pts, &vals);
        assert_eq!(p.evaluate(&Q::from_integer(0)), Q::from_integer(1));
        assert_eq!(p.evaluate(&Q::from_integer(1)), Q::from_integer(3));
        assert_eq!(p.evaluate(&Q::from_integer(2)), Q::from_integer(7));
        assert_eq!(p.degree(), Some(2));
        // 1 + t + t^2
        assert_eq!(p.coeff(0), Q::from_integer(1));
        assert_eq!(p.coeff(1), Q::from_integer(1));
        assert_eq!(p.coeff(2), Q::from_integer(1));
    }

    #[test]
    fn test_lagrange_linear() {
        // Two points: (1, 5), (3, 11) → 2 + 3t
        let pts: Vec<Q> = vec![Q::from_integer(1), Q::from_integer(3)];
        let vals: Vec<Q> = vec![Q::from_integer(5), Q::from_integer(11)];
        let p = Polynomial::lagrange_interpolation(&pts, &vals);
        assert_eq!(p, q_poly(&[2, 3]));
    }

    #[test]
    fn test_lagrange_constant() {
        let pts: Vec<Q> = vec![Q::from_integer(42)];
        let vals: Vec<Q> = vec![Q::from_integer(7)];
        let p = Polynomial::lagrange_interpolation(&pts, &vals);
        assert_eq!(p, q_poly(&[7]));
    }
}
