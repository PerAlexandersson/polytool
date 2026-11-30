//! Exact real-root enclosures with multiplicities, and exact interval tests.
//!
//! [`isolate_real_roots_rational_coeffs`] isolates the distinct real roots of a
//! polynomial with rational coefficients by rational (dyadic) intervals, using
//! the exact Sturm bisection of [`exact_real_roots::isolate_real_roots_bigint_coeffs`],
//! and attaches to every root its exact multiplicity from Yun's square-free
//! factorization over `Q`.  The result also records the degree, the valuation
//! (multiplicity of the root `0`) and the number of real roots counted with
//! multiplicity, so real-rootedness is decided exactly.
//!
//! [`RealInterval`] is an interval of the real line with rational or infinite
//! endpoints, each open or closed (rays are intervals with one infinite end).
//! [`RealRootIsolation::all_real_roots_in`] and
//! [`RealRootIsolation::real_rooted_in`] decide exactly whether every real root
//! (respectively every root, all of them real) lies in such an interval; roots
//! on an endpoint are located exactly, never by a floating-point comparison.
//!
//! Conventions: coefficients are in ascending degree order.  The zero
//! polynomial has no degree, no roots, and is treated as real-rooted (as in
//! [`crate::is_real_rooted_bigint_coeffs`]); interval predicates hold for it
//! vacuously.  A nonzero constant is real-rooted with no roots.
//!
//! An enclosure with `lower == upper` is an exact rational root.  Otherwise
//! exactly one distinct root lies in the open interval `(lower, upper)` and
//! neither endpoint is a root; neighbouring enclosures never overlap.  The
//! rational midpoint of an enclosure is only a representative: it is neither
//! a root nor a certified bound (contrast [`super::approximate_real_roots`], which returns
//! such midpoints).

use super::Q;
use crate::polynomial::Polynomial;
use crate::BigRational;
use exact_algebra::rational::reduced_big_rational;
use exact_real_roots::{isolate_real_roots_bigint_coeffs, DyadicRational, IsolatedRealRoot};
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};
use std::cmp::Ordering;
use std::fmt;

/// One distinct real root, enclosed exactly, with its multiplicity.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RealRootEnclosure {
    /// Lower endpoint.  Equal to `upper` exactly when the root is this rational.
    pub lower: BigRational,
    /// Upper endpoint.  When `lower < upper` neither endpoint is a root and the
    /// root lies in the open interval `(lower, upper)`.
    pub upper: BigRational,
    /// Multiplicity of the root (at least 1).
    pub multiplicity: usize,
}

impl RealRootEnclosure {
    /// Whether the root is the rational `lower == upper`.
    pub fn is_exact(&self) -> bool {
        self.lower == self.upper
    }
}

/// An interval of the real line with rational or infinite endpoints.
///
/// `lower = None` is `-infinity` and `upper = None` is `+infinity`; infinite
/// ends are always open, whatever the `*_closed` flag says.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RealInterval {
    /// Lower endpoint; `None` means `-infinity`.
    pub lower: Option<BigRational>,
    /// Whether a finite lower endpoint belongs to the interval.
    pub lower_closed: bool,
    /// Upper endpoint; `None` means `+infinity`.
    pub upper: Option<BigRational>,
    /// Whether a finite upper endpoint belongs to the interval.
    pub upper_closed: bool,
}

impl RealInterval {
    /// The closed interval `[lower, upper]`.
    pub fn closed(lower: BigRational, upper: BigRational) -> Self {
        Self {
            lower: Some(lower),
            lower_closed: true,
            upper: Some(upper),
            upper_closed: true,
        }
    }

    /// The closed ray `(-infinity, upper]`.
    pub fn at_most(upper: BigRational) -> Self {
        Self {
            lower: None,
            lower_closed: false,
            upper: Some(upper),
            upper_closed: true,
        }
    }

    /// The closed ray `[lower, +infinity)`.
    pub fn at_least(lower: BigRational) -> Self {
        Self {
            lower: Some(lower),
            lower_closed: true,
            upper: None,
            upper_closed: false,
        }
    }

    /// The whole real line.
    pub fn whole_line() -> Self {
        Self {
            lower: None,
            lower_closed: false,
            upper: None,
            upper_closed: false,
        }
    }

    /// The single point `[point, point]`.
    pub fn point(point: BigRational) -> Self {
        Self::closed(point.clone(), point)
    }

    /// Whether the interval contains no point.
    pub fn is_empty(&self) -> bool {
        match (&self.lower, &self.upper) {
            (Some(a), Some(b)) => match a.cmp(b) {
                Ordering::Greater => true,
                Ordering::Equal => !(self.lower_closed && self.upper_closed),
                Ordering::Less => false,
            },
            _ => false,
        }
    }

    /// Whether `x` lies in the interval.
    pub fn contains(&self, x: &BigRational) -> bool {
        let above = match &self.lower {
            None => true,
            Some(a) => x > a || (self.lower_closed && x == a),
        };
        let below = match &self.upper {
            None => true,
            Some(b) => x < b || (self.upper_closed && x == b),
        };
        above && below
    }

    /// Whether the interval is contained in `other` (an empty interval is
    /// contained in everything).
    pub fn is_subset_of(&self, other: &Self) -> bool {
        self.is_empty() || other.contains_interval_bounds(self)
    }

    /// Endpoint containment without the empty-interval special case, for
    /// certificate checks that compare recorded bounds literally.
    pub(crate) fn contains_interval_bounds(&self, inner: &Self) -> bool {
        let lower_ok = match (&self.lower, &inner.lower) {
            (None, _) => true,
            (Some(_), None) => false,
            (Some(b), Some(a)) => a > b || (a == b && (self.lower_closed || !inner.lower_closed)),
        };
        let upper_ok = match (&self.upper, &inner.upper) {
            (None, _) => true,
            (Some(_), None) => false,
            (Some(b), Some(a)) => a < b || (a == b && (self.upper_closed || !inner.upper_closed)),
        };
        lower_ok && upper_ok
    }

    /// The smallest interval containing both intervals.
    pub fn hull(&self, other: &Self) -> Self {
        if self.is_empty() {
            return other.clone();
        }
        if other.is_empty() {
            return self.clone();
        }
        let (lower, lower_closed) = match (&self.lower, &other.lower) {
            (None, _) | (_, None) => (None, false),
            (Some(a), Some(b)) => match a.cmp(b) {
                Ordering::Less => (Some(a.clone()), self.lower_closed),
                Ordering::Greater => (Some(b.clone()), other.lower_closed),
                Ordering::Equal => (Some(a.clone()), self.lower_closed || other.lower_closed),
            },
        };
        let (upper, upper_closed) = match (&self.upper, &other.upper) {
            (None, _) | (_, None) => (None, false),
            (Some(a), Some(b)) => match a.cmp(b) {
                Ordering::Greater => (Some(a.clone()), self.upper_closed),
                Ordering::Less => (Some(b.clone()), other.upper_closed),
                Ordering::Equal => (Some(a.clone()), self.upper_closed || other.upper_closed),
            },
        };
        Self {
            lower_closed: lower_closed && lower.is_some(),
            lower,
            upper_closed: upper_closed && upper.is_some(),
            upper,
        }
    }
}

impl fmt::Display for RealInterval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match &self.lower {
            None => write!(f, "(-inf")?,
            Some(a) => write!(f, "{}{a}", if self.lower_closed { '[' } else { '(' })?,
        }
        match &self.upper {
            None => write!(f, ", +inf)"),
            Some(b) => write!(f, ", {b}{}", if self.upper_closed { ']' } else { ')' }),
        }
    }
}

/// Exact isolation of the real roots of one polynomial.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RealRootIsolation {
    /// Degree; `None` for the zero polynomial.
    pub degree: Option<usize>,
    /// Multiplicity of the root `0` (the valuation); `0` for the zero polynomial.
    pub valuation: usize,
    /// Number of real roots counted with multiplicity.
    pub real_root_count: usize,
    /// The distinct real roots in increasing order.
    pub roots: Vec<RealRootEnclosure>,
    /// Monic square-free part (`[1]` for constants, empty for zero); used for
    /// exact comparisons of roots with rational points.
    squarefree: Vec<Q>,
}

impl RealRootIsolation {
    /// Whether the polynomial is zero.
    pub fn is_zero_polynomial(&self) -> bool {
        self.degree.is_none()
    }

    /// Whether every root is real (vacuously true for zero and constants).
    pub fn is_real_rooted(&self) -> bool {
        self.degree.is_none_or(|d| d == self.real_root_count)
    }

    /// Exact position of a distinct root relative to the rational `point`.
    pub fn compare_root(&self, root: &RealRootEnclosure, point: &BigRational) -> Ordering {
        if root.is_exact() {
            return root.lower.cmp(point);
        }
        if point <= &root.lower {
            return Ordering::Greater;
        }
        if point >= &root.upper {
            return Ordering::Less;
        }
        let at_point = sign(&evaluate(&self.squarefree, point));
        if at_point == 0 {
            return Ordering::Equal;
        }
        if sign(&evaluate(&self.squarefree, &root.lower)) != at_point {
            Ordering::Less
        } else {
            Ordering::Greater
        }
    }

    /// Whether the distinct root lies in `interval` (decided exactly).
    pub fn root_in(&self, root: &RealRootEnclosure, interval: &RealInterval) -> bool {
        let above = match &interval.lower {
            None => true,
            Some(a) => match self.compare_root(root, a) {
                Ordering::Greater => true,
                Ordering::Equal => interval.lower_closed,
                Ordering::Less => false,
            },
        };
        let below = match &interval.upper {
            None => true,
            Some(b) => match self.compare_root(root, b) {
                Ordering::Less => true,
                Ordering::Equal => interval.upper_closed,
                Ordering::Greater => false,
            },
        };
        above && below
    }

    /// Whether every real root lies in `interval` (no claim about non-real
    /// roots; vacuous for the zero polynomial and constants).
    pub fn all_real_roots_in(&self, interval: &RealInterval) -> bool {
        self.roots.iter().all(|root| self.root_in(root, interval))
    }

    /// Whether the polynomial is real-rooted with every root in `interval`
    /// (vacuous for the zero polynomial and nonzero constants).
    pub fn real_rooted_in(&self, interval: &RealInterval) -> bool {
        self.is_real_rooted() && self.all_real_roots_in(interval)
    }

    /// The smallest closed interval with rational endpoints containing every
    /// enclosure, or `None` without real roots.
    pub fn enclosure_hull(&self) -> Option<RealInterval> {
        let first = self.roots.first()?;
        let last = self.roots.last()?;
        Some(RealInterval::closed(
            first.lower.clone(),
            last.upper.clone(),
        ))
    }

    /// Shrink every non-exact enclosure by exact bisection until its width is
    /// at most `max_width`; a midpoint that is a root becomes an exact root.
    ///
    /// # Panics
    ///
    /// Panics if `max_width` is not positive.
    pub fn refine(&mut self, max_width: &BigRational) {
        assert!(max_width.is_positive(), "max_width must be positive");
        let (scaled, _) = scaled_integer_coefficients(&self.squarefree);
        for root in &mut self.roots {
            refine_root_integer(&scaled, root, max_width);
        }
    }

    /// Reference implementation of [`Self::refine`] with rational midpoints.
    #[cfg(test)]
    fn refine_reference(&mut self, max_width: &BigRational) {
        assert!(max_width.is_positive(), "max_width must be positive");
        let two = Q::from_integer(BigInt::from(2));
        for root in &mut self.roots {
            let mut lower_sign = sign(&evaluate(&self.squarefree, &root.lower));
            while !root.is_exact() && &(&root.upper - &root.lower) > max_width {
                let middle = (&root.lower + &root.upper) / &two;
                let middle_sign = sign(&evaluate(&self.squarefree, &middle));
                if middle_sign == 0 {
                    root.lower = middle.clone();
                    root.upper = middle;
                } else if middle_sign != lower_sign {
                    root.upper = middle;
                } else {
                    root.lower = middle;
                    lower_sign = middle_sign;
                }
            }
        }
    }
}

/// Integer coefficients of a positive multiple of `p` (ascending) and the multiplier.
fn scaled_integer_coefficients(p: &[Q]) -> (Vec<BigInt>, BigInt) {
    let (multiplier, scaled) = crate::vec_poly::clear_denominators_with_scale(p);
    (scaled, multiplier)
}

/// Sign of `p(n / (d0 * 2^k))` for the integer coefficients `p`, by exact
/// homogeneous Horner evaluation (positive scalings dropped).
fn sign_at_dyadic_scale(p: &[BigInt], n: &BigInt, k: u64) -> i8 {
    let degree = p.len() - 1;
    let mut acc = p[degree].clone();
    for (offset, c) in p[..degree].iter().rev().enumerate() {
        // Coefficient index i = degree - 1 - offset; exponent of the scale is degree - i.
        let power = (offset + 1) as u64;
        acc = acc * n + (c << (k * power) as usize);
    }
    if acc.is_positive() {
        1
    } else if acc.is_negative() {
        -1
    } else {
        0
    }
}

/// Sign of `p(x)` for integer coefficients `p` (ascending) at a rational
/// `x = n / d` (`d > 0`), by exact homogeneous Horner evaluation of
/// `d^degree p(n / d)`.
fn sign_at_rational(p: &[BigInt], x: &Q) -> i8 {
    let Some((leading, lower)) = p.split_last() else {
        return 0;
    };
    let (numerator, denominator) = (x.numer(), x.denom());
    let mut accumulator = leading.clone();
    let mut denominator_power = BigInt::one();
    for c in lower.iter().rev() {
        denominator_power *= denominator;
        accumulator = accumulator * numerator + c * &denominator_power;
    }
    if accumulator.is_positive() {
        1
    } else if accumulator.is_negative() {
        -1
    } else {
        0
    }
}

/// Bisect one enclosure with integer endpoints over the common denominator
/// `d0 * 2^k`; `p` holds the integer coefficients already multiplied by
/// `d0^(degree - i)`.
fn refine_root_integer(p: &[BigInt], root: &mut RealRootEnclosure, max_width: &BigRational) {
    if root.is_exact() {
        return;
    }
    let d0 = exact_algebra::rational::lcm_bigint(root.lower.denom(), root.upper.denom());
    let mut lower = root.lower.numer() * (&d0 / root.lower.denom());
    let mut upper = root.upper.numer() * (&d0 / root.upper.denom());
    // Coefficients scaled by d0^(degree - i) so that p(x) ~ sum c_i n^i 2^(k (deg - i)).
    let degree = p.len() - 1;
    let mut d_power = BigInt::one();
    let mut scaled = p.to_vec();
    for i in (0..degree).rev() {
        d_power *= &d0;
        scaled[i] = &scaled[i] * &d_power;
    }
    let mut k: u64 = 0;
    let mut lower_sign = sign_at_dyadic_scale(&scaled, &lower, 0);
    let mut exact: Option<BigInt> = None;
    // Width test: (upper - lower) / (d0 2^k) > num / den.
    let (width_num, width_den) = (max_width.numer(), max_width.denom());
    while (&upper - &lower) * width_den > (width_num * &d0) << (k as usize) {
        // Move to denominator d0 * 2^(k+1): endpoints double, the midpoint is lower + upper.
        let middle = &lower + &upper;
        lower <<= 1usize;
        upper <<= 1usize;
        k += 1;
        let middle_sign = sign_at_dyadic_scale(&scaled, &middle, k);
        if middle_sign == 0 {
            exact = Some(middle);
            break;
        } else if middle_sign != lower_sign {
            upper = middle;
        } else {
            lower = middle;
            lower_sign = middle_sign;
        }
    }
    let denominator = d0 << (k as usize);
    if let Some(m) = exact {
        let value = reduced_big_rational(m, denominator);
        root.lower = value.clone();
        root.upper = value;
    } else {
        root.lower = reduced_big_rational(lower, denominator.clone());
        root.upper = reduced_big_rational(upper, denominator);
    }
}

fn sign(value: &Q) -> i8 {
    if value.is_positive() {
        1
    } else if value.is_negative() {
        -1
    } else {
        0
    }
}

fn evaluate(p: &[Q], x: &Q) -> Q {
    p.iter().rev().fold(Q::zero(), |acc, c| {
        exact_algebra::rational::add_big_rationals(
            &exact_algebra::rational::multiply_big_rationals(&acc, x),
            c,
        )
    })
}

fn dyadic(value: &DyadicRational) -> Q {
    reduced_big_rational(value.numerator().clone(), value.denominator())
}

/// Yun's square-free factorization: `factors[i]` is the monic product of the
/// distinct irreducible factors of multiplicity exactly `i + 1`.
fn squarefree_factors(p: &Polynomial<Q>) -> Vec<Polynomial<Q>> {
    let derivative = p.derivative();
    let common = p.gcd(&derivative);
    let mut c = p.exact_div(&common);
    let mut d = derivative.exact_div(&common) - c.derivative();
    let mut factors = Vec::new();
    while c.degree().is_some_and(|degree| degree > 0) {
        let a = c.gcd(&d);
        c = c.exact_div(&a);
        d = d.exact_div(&a) - c.derivative();
        factors.push(a);
    }
    factors
}

/// Enclosures are refined to width at most `1/DEFAULT_WIDTH_DENOMINATOR` by default.
const DEFAULT_WIDTH_DENOMINATOR: i64 = 1024;

/// Isolate the real roots of a polynomial with rational coefficients
/// (ascending order) exactly, with multiplicities.
///
/// Every enclosure is refined by exact bisection to width at most `1/1024`
/// (use [`RealRootIsolation::refine`] for narrower ones).  The root `0`, and
/// a root equal to the simplest rational of its enclosure (for example an
/// integer or `-1/2`), are reported exactly; other rational roots may keep an
/// open enclosure.
///
/// ```
/// use num_bigint::BigInt;
/// use num_rational::Ratio;
/// use polytool::real_rootedness::{isolate_real_roots_rational_coeffs, RealInterval};
///
/// let q = |n: i64| Ratio::from_integer(BigInt::from(n));
/// // x (x + 1)^2 (x^2 - 2): roots -sqrt 2, -1 (double), 0, sqrt 2.
/// let p = [q(0), q(-2), q(-4), q(-1), q(2), q(1)];
/// let iso = isolate_real_roots_rational_coeffs(&p);
/// assert!(iso.is_real_rooted());
/// assert_eq!(iso.valuation, 1);
/// assert_eq!(iso.roots.len(), 4);
/// assert_eq!(iso.roots[1].multiplicity, 2);
/// assert!(iso.real_rooted_in(&RealInterval::closed(q(-2), q(2))));
/// assert!(!iso.real_rooted_in(&RealInterval::closed(q(-1), q(2))));
/// ```
pub fn isolate_real_roots_rational_coeffs(coeffs: &[BigRational]) -> RealRootIsolation {
    let polynomial = Polynomial::new(coeffs.to_vec());
    let Some(degree) = polynomial.degree() else {
        return RealRootIsolation {
            degree: None,
            valuation: 0,
            real_root_count: 0,
            roots: Vec::new(),
            squarefree: Vec::new(),
        };
    };
    let valuation = polynomial
        .coeffs()
        .iter()
        .position(|c| !c.is_zero())
        .expect("nonzero polynomial");
    if degree == 0 {
        return RealRootIsolation {
            degree: Some(0),
            valuation,
            real_root_count: 0,
            roots: Vec::new(),
            squarefree: vec![Q::one()],
        };
    }
    let factors = squarefree_factors(&polynomial);
    let squarefree = factors
        .iter()
        .fold(Polynomial::one(), |acc, f| acc * f.clone());
    let isolated =
        isolate_real_roots_bigint_coeffs(&crate::vec_poly::clear_denominators(polynomial.coeffs()));
    // Positive integer multiples of the factors: their signs at a rational
    // point come from integer homogeneous Horner, without rational gcds.
    let integer_factors: Vec<Vec<BigInt>> = factors
        .iter()
        .map(|factor| scaled_integer_coefficients(factor.coeffs()).0)
        .collect();
    let mut roots = Vec::with_capacity(isolated.len());
    for root in isolated {
        let (mut lower, mut upper) = match &root {
            IsolatedRealRoot::Exact(r) => (dyadic(r), dyadic(r)),
            IsolatedRealRoot::Interval { lower, upper } => (dyadic(lower), dyadic(upper)),
        };
        // The root 0 (valuation > 0) is reported exactly.
        if valuation > 0 && lower.is_negative() && upper.is_positive() {
            lower = Q::zero();
            upper = Q::zero();
        }
        let multiplicity = integer_factors
            .iter()
            .position(|factor| {
                if lower == upper {
                    sign_at_rational(factor, &lower) == 0
                } else {
                    sign_at_rational(factor, &lower) != sign_at_rational(factor, &upper)
                }
            })
            .map(|i| i + 1)
            .expect("every distinct root belongs to one square-free factor");
        roots.push(RealRootEnclosure {
            lower,
            upper,
            multiplicity,
        });
    }
    let mut isolation = RealRootIsolation {
        degree: Some(degree),
        valuation,
        real_root_count: roots.iter().map(|r| r.multiplicity).sum(),
        roots,
        squarefree: squarefree.coeffs().to_vec(),
    };
    isolation.refine(&Q::new(
        BigInt::one(),
        BigInt::from(DEFAULT_WIDTH_DENOMINATOR),
    ));
    // A simple rational root (such as -1 or -1/2) is reported exactly.
    let (integer_squarefree, _) = scaled_integer_coefficients(&isolation.squarefree);
    for root in &mut isolation.roots {
        if !root.is_exact() {
            let candidate = simplest_rational_between(&root.lower, &root.upper);
            if sign_at_rational(&integer_squarefree, &candidate) == 0 {
                root.lower = candidate.clone();
                root.upper = candidate;
            }
        }
    }
    isolation
}

/// Deprecated name of [`isolate_real_roots_rational_coeffs`].
#[deprecated(
    since = "0.6.0",
    note = "renamed to `isolate_real_roots_rational_coeffs`"
)]
pub fn isolate_real_roots_exact(coeffs: &[BigRational]) -> RealRootIsolation {
    isolate_real_roots_rational_coeffs(coeffs)
}

/// The rational with the smallest denominator in `[lower, upper]` (`lower <= upper`),
/// by continued fractions.
///
/// The recursion `floor + 1 / simplest(1 / (upper - floor), 1 / (lower - floor))`
/// runs on unreduced integer pairs and collects the partial quotients; the
/// result is rebuilt from its continued fraction, whose convergents are
/// already in lowest terms, so no gcd is computed.
fn simplest_rational_between(lower: &Q, upper: &Q) -> Q {
    use num_integer::Integer;
    let (mut lower_numerator, mut lower_denominator) =
        (lower.numer().clone(), lower.denom().clone());
    let (mut upper_numerator, mut upper_denominator) =
        (upper.numer().clone(), upper.denom().clone());
    let mut quotients = Vec::new();
    let last = loop {
        let (floor, remainder) = lower_numerator.div_mod_floor(&lower_denominator);
        if remainder.is_zero() {
            break floor;
        }
        let next = &floor + 1u8;
        if &next * &upper_denominator <= upper_numerator {
            break next;
        }
        // Reciprocals of upper - floor and lower - floor (positive denominators).
        let reciprocal_lower = (
            upper_denominator.clone(),
            upper_numerator - &floor * &upper_denominator,
        );
        (upper_numerator, upper_denominator) = (lower_denominator, remainder);
        (lower_numerator, lower_denominator) = reciprocal_lower;
        quotients.push(floor);
    };
    let (mut numerator, mut denominator) = (last, BigInt::one());
    for quotient in quotients.iter().rev() {
        let next = quotient * &numerator + denominator;
        denominator = numerator;
        numerator = next;
    }
    Q::new_raw(numerator, denominator)
}

/// The former rational recursion of [`simplest_rational_between`], kept as
/// the test oracle.
#[cfg(test)]
fn simplest_rational_between_oracle(lower: &Q, upper: &Q) -> Q {
    let floor = lower.floor();
    if &floor == lower || floor.clone() + Q::one() <= *upper {
        return if &floor == lower {
            floor
        } else {
            floor + Q::one()
        };
    }
    // Same integer part, lower not an integer: recurse on the reciprocals.
    let inner =
        simplest_rational_between_oracle(&(upper - &floor).recip(), &(lower - &floor).recip());
    floor + inner.recip()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64) -> Q {
        Q::from_integer(BigInt::from(n))
    }

    fn r(n: i64, d: i64) -> Q {
        Q::new(BigInt::from(n), BigInt::from(d))
    }

    fn poly(coeffs: &[i64]) -> Vec<Q> {
        coeffs.iter().map(|&c| q(c)).collect()
    }

    #[test]
    fn zero_constant_and_valuation_conventions() {
        let zero = isolate_real_roots_rational_coeffs(&[]);
        assert!(zero.is_zero_polynomial() && zero.is_real_rooted());
        assert!(zero.real_rooted_in(&RealInterval::point(q(5))));
        let monomial = isolate_real_roots_rational_coeffs(&poly(&[0, 0, 3]));
        assert_eq!(monomial.degree, Some(2));
        assert_eq!(monomial.valuation, 2);
        assert_eq!(monomial.roots.len(), 1);
        assert_eq!(monomial.roots[0].multiplicity, 2);
        assert!(monomial.roots[0].is_exact());
        let c = isolate_real_roots_rational_coeffs(&poly(&[7]));
        assert!(c.is_real_rooted() && c.roots.is_empty() && c.valuation == 0);
    }

    #[test]
    fn repeated_and_endpoint_roots() {
        // (x + 1)^3 x^2 (2x + 1): roots -1 (3), -1/2, 0 (2).
        let p = vec_mul(&[&[1, 3, 3, 1], &[0, 0, 1], &[1, 2]]);
        let iso = isolate_real_roots_rational_coeffs(&poly(&p));
        assert!(iso.is_real_rooted());
        assert_eq!(iso.real_root_count, 6);
        let multiplicities: Vec<_> = iso.roots.iter().map(|r| r.multiplicity).collect();
        assert_eq!(multiplicities, vec![3, 1, 2]);
        assert!(iso.roots.iter().all(RealRootEnclosure::is_exact));
        assert_eq!(iso.roots[1].lower, r(-1, 2));
        assert!(iso.real_rooted_in(&RealInterval::closed(q(-1), q(0))));
        let half_open = RealInterval {
            lower: Some(q(-1)),
            lower_closed: false,
            upper: Some(q(0)),
            upper_closed: true,
        };
        assert!(!iso.real_rooted_in(&half_open));
        assert!(iso.real_rooted_in(&RealInterval::at_most(q(0))));
        assert!(!iso.real_rooted_in(&RealInterval::at_most(r(-1, 3))));
        let mut refined = iso.clone();
        refined.refine(&r(1, 1000));
        assert!(refined
            .roots
            .iter()
            .all(|e| &e.upper - &e.lower <= r(1, 1000)));
    }

    #[test]
    fn irrational_roots_compare_exactly_with_points() {
        // x^2 - 2: compare with 1.414 and 1.415.
        let iso = isolate_real_roots_rational_coeffs(&poly(&[-2, 0, 1]));
        let root = &iso.roots[1];
        assert_eq!(iso.compare_root(root, &r(1414, 1000)), Ordering::Greater);
        assert_eq!(iso.compare_root(root, &r(1415, 1000)), Ordering::Less);
        assert!(!iso.all_real_roots_in(&RealInterval::closed(r(-1414, 1000), q(2))));
        // 1 + x + x^2: no real roots; real roots vacuously in any interval but
        // not real-rooted.
        let complex = isolate_real_roots_rational_coeffs(&poly(&[1, 1, 1]));
        assert!(complex.all_real_roots_in(&RealInterval::point(q(0))));
        assert!(!complex.is_real_rooted());
    }

    #[test]
    fn simplest_rationals_match_the_rational_recursion() {
        let mut state = 0x5EED_E501u64;
        let mut next = |bound: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % bound
        };
        for round in 0..3_000u32 {
            let scale = BigInt::from(1 + next(1 << 20)).pow(1 + round % 4);
            let a = BigInt::from(next(1 << 31) as i64 - (1 << 30)) * BigInt::from(1 + next(1000));
            let b = &a + BigInt::from(next([1, 3, 1 << 20][round as usize % 3]));
            let (lower, upper) = (Q::new(a, scale.clone()), Q::new(b, scale + next(3)));
            let (lower, upper) = if lower <= upper {
                (lower, upper)
            } else {
                (upper, lower)
            };
            let fast = simplest_rational_between(&lower, &upper);
            let oracle = simplest_rational_between_oracle(&lower, &upper);
            assert_eq!(fast.numer(), oracle.numer(), "{lower} {upper}");
            assert_eq!(fast.denom(), oracle.denom(), "{lower} {upper}");
        }
    }

    #[test]
    fn simplest_rationals() {
        assert_eq!(
            simplest_rational_between(&r(-2049, 2048), &r(-4095, 4096)),
            q(-1)
        );
        assert_eq!(simplest_rational_between(&r(3, 10), &r(4, 10)), r(1, 3));
        assert_eq!(simplest_rational_between(&r(-4, 10), &r(-3, 10)), r(-1, 3));
        assert_eq!(simplest_rational_between(&r(5, 2), &r(5, 2)), r(5, 2));
    }

    #[test]
    fn interval_algebra() {
        let a = RealInterval::closed(q(-1), q(0));
        let ray = RealInterval::at_most(q(0));
        assert!(a.is_subset_of(&ray) && !ray.is_subset_of(&a));
        assert_eq!(a.hull(&RealInterval::point(q(2))).to_string(), "[-1, 2]");
        assert_eq!(ray.to_string(), "(-inf, 0]");
        assert!(RealInterval {
            lower: Some(q(0)),
            lower_closed: false,
            upper: Some(q(0)),
            upper_closed: true
        }
        .is_empty());
    }

    #[test]
    fn whole_line_is_the_top_element_of_the_interval_lattice() {
        let line = RealInterval::whole_line();
        assert!(line.lower.is_none() && line.upper.is_none());
        assert!(!line.is_empty());
        assert_eq!(line.to_string(), "(-inf, +inf)");
        // Contains every sample point and every other interval; only itself contains it.
        let others = [
            RealInterval::closed(q(-3), q(5)),
            RealInterval::at_most(q(0)),
            RealInterval::at_least(r(1, 2)),
            RealInterval::point(q(7)),
            RealInterval::whole_line(),
        ];
        for x in [q(-1000), r(-1, 3), q(0), r(22, 7), q(10_000)] {
            assert!(line.contains(&x));
        }
        for other in &others {
            assert!(other.is_subset_of(&line));
            // hull with the whole line is the whole line, in either order.
            assert_eq!(line.hull(other), line);
            assert_eq!(other.hull(&line), line);
            assert_eq!(
                other.is_subset_of(&line) && line.is_subset_of(other),
                other == &line
            );
        }
        // Every real root of any polynomial lies in the whole line, so the
        // real-rootedness test relative to it is plain real-rootedness.
        let rooted = isolate_real_roots_rational_coeffs(&poly(&[-6, 11, -6, 1]));
        assert!(rooted.real_rooted_in(&line));
        let complex = isolate_real_roots_rational_coeffs(&poly(&[1, 0, 1]));
        assert!(!complex.real_rooted_in(&line));
        assert!(complex.all_real_roots_in(&line));
    }

    fn vec_mul(factors: &[&[i64]]) -> Vec<i64> {
        factors
            .iter()
            .fold(vec![1], |acc, f| crate::vec_poly::mul(&acc, f))
    }

    fn next(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        *state >> 33
    }

    fn product(factors: &[Vec<Q>]) -> Vec<Q> {
        let mut acc = vec![Q::one()];
        for f in factors {
            let mut out = vec![Q::zero(); acc.len() + f.len() - 1];
            for (i, a) in acc.iter().enumerate() {
                for (j, b) in f.iter().enumerate() {
                    out[i + j] += a * b;
                }
            }
            acc = out;
        }
        out_trim(acc)
    }

    fn out_trim(mut v: Vec<Q>) -> Vec<Q> {
        while v.last().is_some_and(|c| c.is_zero()) {
            v.pop();
        }
        v
    }

    fn assert_refinement_matches(coeffs: &[Q], widths: &[Q]) {
        let base = isolate_real_roots_rational_coeffs(coeffs);
        for width in widths {
            let mut fast = base.clone();
            let mut slow = base.clone();
            fast.refine(width);
            slow.refine_reference(width);
            assert_eq!(fast, slow, "coeffs {coeffs:?} width {width}");
            let mut again = fast.clone();
            again.refine(width);
            assert_eq!(again, fast);
        }
    }

    #[test]
    fn integer_refinement_matches_rational_reference() {
        let mut state = 12345u64;
        let widths = [
            r(1, 1 << 10),
            r(1, 1 << 20),
            Q::new(BigInt::one(), BigInt::one() << 64usize),
            r(3, 7),
        ];
        for case in 0..60 {
            let degree = 2 + (next(&mut state) % 9) as usize;
            let mut factors = Vec::new();
            for _ in 0..degree {
                let a = (next(&mut state) % 41) as i64 - 20;
                let d = 1 + (next(&mut state) % 6) as i64;
                // Linear factors, close roots (a/d and a/d + 1/1000), repeated roots.
                factors.push(vec![r(-a, d), q(1)]);
                if case % 3 == 0 {
                    factors.push(vec![r(-a * 1000 - 1, d * 1000), q(1)]);
                }
                if case % 4 == 0 {
                    factors.push(vec![r(-a, d), q(1)]);
                }
            }
            if case % 5 == 0 {
                // An irreducible quadratic factor and a rational scale.
                factors.push(vec![q(-2), q(0), q(1)]);
                factors.push(vec![r(5, 3)]);
            }
            if case % 7 == 0 {
                factors.push(
                    vec![q(3), r(1 << 20, 1)]
                        .into_iter()
                        .map(|c| c * q(1_000_003))
                        .collect(),
                );
            }
            assert_refinement_matches(&product(&factors), &widths);
        }
    }

    #[test]
    fn integer_refinement_matches_on_large_degree_and_coefficients() {
        let mut state = 99u64;
        let factors: Vec<Vec<Q>> = (0..24)
            .map(|_| {
                let a = (next(&mut state) % 2001) as i64 - 1000;
                vec![r(-a, 17), q(1)]
            })
            .collect();
        assert_refinement_matches(
            &product(&factors),
            &[
                r(1, 1 << 30),
                Q::new(BigInt::one(), BigInt::one() << 200usize),
            ],
        );
        // x^3 - 2 and x^5 - x - 1 style irrational roots to many bits.
        assert_refinement_matches(
            &poly(&[-2, 0, 0, 1]),
            &[Q::new(BigInt::one(), BigInt::one() << 300usize)],
        );
        assert_refinement_matches(&poly(&[-1, -1, 0, 0, 0, 1]), &[r(1, 1 << 40)]);
    }

    #[test]
    fn integer_signs_at_rational_points_match_rational_evaluation() {
        let mut state = 0x5EEDu64;
        let mut next = move |bound: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % bound
        };
        for _ in 0..400 {
            let degree = 1 + next(6) as usize;
            let factor: Vec<Q> = (0..=degree)
                .map(|_| r(next(41) as i64 - 20, 1 + next(6) as i64))
                .collect();
            if factor.last().is_some_and(Zero::is_zero) {
                continue;
            }
            let (integer, _) = scaled_integer_coefficients(&factor);
            let mut points = vec![q(0), q(1), q(-1), r(1, 2), r(-3, 4)];
            points.push(r(next(2_001) as i64 - 1_000, 1 << next(30)));
            points.push(r(next(21) as i64 - 10, 1 + next(9) as i64));
            for x in &points {
                assert_eq!(
                    sign_at_rational(&integer, x),
                    sign(&evaluate(&factor, x)),
                    "{factor:?} at {x}"
                );
            }
        }
        assert_eq!(sign_at_rational(&[], &q(3)), 0);
    }
}
