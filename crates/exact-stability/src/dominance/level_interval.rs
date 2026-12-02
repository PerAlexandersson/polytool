//! Exact levels at which a real rational polynomial has only real preimages.

use super::univariate as poly;
use crate::BigRational as Q;
use exact_algebra::integer_polynomial::resultant;
use exact_real_roots::{isolate_real_roots_bigint_coeffs, DyadicRational, IsolatedRealRoot};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};
use std::cmp::Ordering;

/// A real root, represented exactly. Comparisons use the represented value.
#[derive(Clone, Debug)]
pub enum RealAlgebraicNumber {
    /// An exact rational value.
    Rational(Q),
    /// The unique root in an open interval with non-root endpoints.
    Isolated {
        /// Ascending primitive squarefree polynomial with positive leading coefficient.
        polynomial: Vec<BigInt>,
        /// Strict lower bound.
        lower: Q,
        /// Strict upper bound.
        upper: Q,
    },
}

// Homogenized Horner evaluation. The positive denominator power does not
// affect the sign, and intermediate steps need no rational reductions.
fn sign_at(p: &[BigInt], x: &Q) -> Ordering {
    let Some((leading, tail)) = p.split_last() else {
        return Ordering::Equal;
    };
    let mut value = leading.clone();
    let mut denominator_power = BigInt::one();
    for coefficient in tail.iter().rev() {
        denominator_power *= x.denom();
        value = value * x.numer() + coefficient * &denominator_power;
    }
    value.cmp(&BigInt::zero())
}

// The isolating root is simple, so its left and right signs are opposite.
// The caller has already checked that x lies strictly inside the interval.
fn compare_in_interval(p: &[BigInt], lower: &Q, x: &Q) -> Ordering {
    let sign = sign_at(p, x);
    if sign.is_eq() {
        Ordering::Equal
    } else if sign == sign_at(p, lower) {
        Ordering::Greater
    } else {
        Ordering::Less
    }
}

impl RealAlgebraicNumber {
    fn bounds(&self) -> (&Q, &Q) {
        match self {
            Self::Rational(r) => (r, r),
            Self::Isolated { lower, upper, .. } => (lower, upper),
        }
    }

    /// The sign of this value minus a rational, as an ordering.
    pub fn compare_rational(&self, c: &Q) -> Ordering {
        match self {
            Self::Rational(r) => r.cmp(c),
            Self::Isolated { lower, .. } if c <= lower => Ordering::Greater,
            Self::Isolated { upper, .. } if c >= upper => Ordering::Less,
            Self::Isolated {
                polynomial, lower, ..
            } => compare_in_interval(polynomial, lower, c),
        }
    }

    /// Bisect an isolating interval once, retaining the exact represented value.
    pub fn refine(&mut self) {
        if let Self::Isolated {
            polynomial,
            lower,
            upper,
        } = self
        {
            let middle = (&*lower + &*upper) / BigInt::from(2);
            match compare_in_interval(polynomial, lower, &middle) {
                Ordering::Less => *upper = middle,
                Ordering::Equal => *self = Self::Rational(middle),
                Ordering::Greater => *lower = middle,
            }
        }
    }
}

impl Ord for RealAlgebraicNumber {
    fn cmp(&self, other: &Self) -> Ordering {
        let (p, q) = match (self, other) {
            (_, Self::Rational(c)) => return self.compare_rational(c),
            (Self::Rational(c), _) => return other.compare_rational(c).reverse(),
            (Self::Isolated { polynomial: p, .. }, Self::Isolated { polynomial: q, .. }) => (p, q),
        };
        let (l, u) = self.bounds();
        let (v, w) = other.bounds();
        if u <= v {
            return Ordering::Less;
        }
        if w <= l {
            return Ordering::Greater;
        }
        // Each interval contains one simple root. A sign change of their gcd
        // on the intersection therefore identifies exactly the shared root.
        let common = exact_algebra::integer_polynomial::gcd(p, q);
        if sign_at(&common, l.max(v)) != sign_at(&common, u.min(w)) {
            return Ordering::Equal;
        }
        let (mut a, mut b) = (self.clone(), other.clone());
        loop {
            a.refine();
            b.refine();
            if a.bounds().1 <= b.bounds().0 {
                return Ordering::Less;
            }
            if b.bounds().1 <= a.bounds().0 {
                return Ordering::Greater;
            }
        }
    }
}

impl PartialOrd for RealAlgebraicNumber {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for RealAlgebraicNumber {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for RealAlgebraicNumber {}

/// The real levels for which every preimage is real, including multiplicities.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum RealLevelInterval {
    /// The entire real line.
    Everything,
    /// No admissible level.
    Empty,
    /// Closed lower bound.
    AtLeast(RealAlgebraicNumber),
    /// Closed upper bound.
    AtMost(RealAlgebraicNumber),
    /// Bounded closed interval, possibly a singleton.
    Closed {
        /// Least admissible level.
        lower: RealAlgebraicNumber,
        /// Greatest admissible level.
        upper: RealAlgebraicNumber,
    },
}

impl RealLevelInterval {
    /// Decide membership exactly, including either endpoint.
    pub fn contains_rational(&self, r: &Q) -> bool {
        match self {
            Self::Everything => true,
            Self::Empty => false,
            Self::AtLeast(l) => l.compare_rational(r).is_le(),
            Self::AtMost(u) => u.compare_rational(r).is_ge(),
            Self::Closed { lower, upper } => {
                lower.compare_rational(r).is_le() && upper.compare_rational(r).is_ge()
            }
        }
    }
}

fn rational(d: &DyadicRational) -> Q {
    Q::new(d.numerator().clone(), d.denominator())
}

fn real_roots(p: &[Q]) -> Vec<RealAlgebraicNumber> {
    let polynomial = poly::to_primitive_integer(&poly::squarefree_part(p));
    if let [constant, linear] = polynomial.as_slice() {
        return vec![RealAlgebraicNumber::Rational(Q::new(
            -constant,
            linear.clone(),
        ))];
    }
    isolate_real_roots_bigint_coeffs(&polynomial)
        .into_iter()
        .map(|root| {
            let (lower, upper) = match root {
                IsolatedRealRoot::Exact(d) => return RealAlgebraicNumber::Rational(rational(&d)),
                IsolatedRealRoot::Interval { lower, upper } => (rational(&lower), rational(&upper)),
            };
            let leading = polynomial.last().expect("nonconstant polynomial");
            let mut root = RealAlgebraicNumber::Isolated {
                polynomial: polynomial.clone(),
                lower,
                upper,
            };
            // Any rational root is an integer multiple of 1/leading. Refine
            // until there is at most one such lattice point strictly inside.
            loop {
                let (l, u) = root.bounds();
                let first = (l * leading).floor().to_integer() + BigInt::one();
                let last = (u * leading).ceil().to_integer() - BigInt::one();
                if first >= last {
                    if first == last {
                        let candidate = Q::new(first, leading.clone());
                        if root.compare_rational(&candidate).is_eq() {
                            return RealAlgebraicNumber::Rational(candidate);
                        }
                    }
                    return root;
                }
                root.refine();
            }
        })
        .collect()
}

// The resultant in the level has degree deg(phi'). Sample at consecutive
// integers with a fixed denominator clearing, then use Newton interpolation.
fn critical_values(phi: &[Q], derivative: &[Q]) -> Vec<RealAlgebraicNumber> {
    let denominator = phi.iter().fold(BigInt::one(), |d, c| d.lcm(c.denom()));
    let mut shifted: Vec<_> = phi
        .iter()
        .map(|c| (c * &denominator).to_integer())
        .collect();
    let critical = poly::to_primitive_integer(derivative);
    let mut differences: Vec<_> = (0..critical.len())
        .map(|_| {
            let value = resultant(&critical, &shifted);
            shifted[0] -= &denominator;
            value
        })
        .collect();
    let mut interpolated = Vec::new();
    let mut basis = vec![Q::one()];
    for j in 0..critical.len() {
        interpolated = poly::add(
            &interpolated,
            &poly::scale(&basis, &Q::from_integer(differences[0].clone())),
        );
        if differences.len() == 1 {
            break;
        }
        differences = differences.windows(2).map(|w| &w[1] - &w[0]).collect();
        let factor = Q::new(1.into(), (j + 1).into());
        basis = poly::multiply(&basis, &[-Q::from_integer(j.into()) * &factor, factor]);
    }
    real_roots(&interpolated)
}

fn value_at_critical_point(
    phi: &[Q],
    derivative: &[Q],
    mut point: RealAlgebraicNumber,
    values: &[RealAlgebraicNumber],
) -> RealAlgebraicNumber {
    loop {
        if let RealAlgebraicNumber::Rational(x) = &point {
            return RealAlgebraicNumber::Rational(poly::evaluate(phi, x));
        }
        let (l, u) = point.bounds();
        let midpoint = (l + u) / BigInt::from(2);
        // The mean value theorem bounds the image on the entire current interval.
        let error = (&midpoint - l) * poly::absolute_value_bound(derivative, &l.abs().max(u.abs()));
        let center = poly::evaluate(phi, &midpoint);
        let (low, high) = (&center - &error, center + error);
        let mut possible = values
            .iter()
            .filter(|v| v.compare_rational(&low).is_ge() && v.compare_rational(&high).is_le());
        let first = possible
            .next()
            .expect("the enclosure contains a critical value");
        if possible.next().is_none() {
            return first.clone();
        }
        point.refine();
    }
}

/// Compute the intersection of the alternating critical-value half-lines of `phi`.
/// A repeated critical point forces equality at its critical value.
///
/// # Panics
///
/// The input must have positive degree.
pub fn real_rooted_level_interval(phi: &[Q]) -> RealLevelInterval {
    use RealLevelInterval::*;
    let m = poly::degree(phi)
        .filter(|&m| m >= 1)
        .expect("positive-degree level polynomial");
    let phi = &phi[..=m];
    if m == 1 {
        return Everything;
    }
    let derivative = poly::derivative(phi);
    if poly::has_nonreal_root(&derivative) {
        return Empty;
    }
    let repeated = poly::gcd(&derivative, &poly::derivative(&derivative));
    if repeated.len() > 1 {
        let (_, remainder) = poly::divide_with_remainder(phi, &poly::squarefree_part(&repeated));
        if remainder.len() > 1 || poly::has_nonreal_root(&poly::subtract(phi, &remainder)) {
            return Empty;
        }
        let value = RealAlgebraicNumber::Rational(remainder.first().cloned().unwrap_or_default());
        return Closed {
            lower: value.clone(),
            upper: value,
        };
    }
    let mut values = None;
    let (mut lower, mut upper): (Option<RealAlgebraicNumber>, Option<RealAlgebraicNumber>) =
        (None, None);
    for (index, point) in real_roots(&derivative).into_iter().enumerate() {
        let value = match point {
            RealAlgebraicNumber::Rational(x) => {
                RealAlgebraicNumber::Rational(poly::evaluate(phi, &x))
            }
            _ => value_at_critical_point(
                phi,
                &derivative,
                point,
                values.get_or_insert_with(|| critical_values(phi, &derivative)),
            ),
        };
        // For zero-based index j the required sign is sign(a)*(-1)^(m-j-1).
        if ((m - index - 1) % 2 == 0) == phi[m].is_positive() {
            upper = Some(match upper {
                Some(u) => u.min(value),
                None => value,
            });
        } else {
            lower = Some(match lower {
                Some(l) => l.max(value),
                None => value,
            });
        }
    }
    match (lower, upper) {
        (Some(l), Some(u)) if l > u => Empty,
        (Some(lower), Some(upper)) => Closed { lower, upper },
        (Some(l), None) => AtLeast(l),
        (None, Some(u)) => AtMost(u),
        (None, None) => Everything,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use RealAlgebraicNumber::Rational;
    use RealLevelInterval::*;
    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }
    fn poly(c: &[i64]) -> Vec<Q> {
        c.iter().map(|&n| q(n)).collect()
    }
    fn closed(l: i64, u: i64) -> RealLevelInterval {
        Closed {
            lower: Rational(q(l)),
            upper: Rational(q(u)),
        }
    }

    #[test]
    fn elementary_and_repeated_levels() {
        for (c, expected) in [
            (vec![0, 1], Everything),
            (vec![0, 0, 1], AtLeast(Rational(q(0)))),
            (vec![0, 0, -1], AtMost(Rational(q(0)))),
            (vec![0, -3, 0, 1], closed(-2, 2)),
            (vec![0, 0, 0, 1], closed(0, 0)),
            (vec![0, 1, 0, 1], Empty),
            // Two irrational critical points share the rational minimum.
            (vec![4, 0, -4, 0, 1], closed(0, 4)),
            // All four critical points are simple and real, but the leftmost
            // maximum is strictly below the rightmost minimum.
            (vec![0, 540, 0, -65, 0, 3], Empty),
            // Two repeated critical points force different levels.
            (vec![0, 0, 0, 10, -15, 6], Empty),
            // The unique forced level at zero has two nonreal preimages.
            (vec![0, 0, 0, 240, -105, 12], Empty),
        ] {
            assert_eq!(real_rooted_level_interval(&poly(&c)), expected);
        }
        // The isolator must recognize non-dyadic rational levels, including
        // one obtained as the image of irrational critical points.
        let phi = poly::add(&poly(&[4, 0, -4, 0, 1]), &[q(1) / q(3)]);
        let Closed {
            lower: Rational(l),
            upper: Rational(u),
        } = real_rooted_level_interval(&phi)
        else {
            panic!("rational endpoints")
        };
        assert_eq!((l, u), (q(1) / q(3), q(13) / q(3)));
    }

    #[test]
    fn irrational_quartic_endpoints_and_ordering() {
        let phi = poly(&[0, 4, -6, 0, 1]);
        let Closed { lower, upper } = real_rooted_level_interval(&phi) else {
            panic!("bounded interval")
        };
        // At a critical point c, c³−3c+1=0 and the value is 3c−3c².
        // Eliminating c gives v³+18v²+27v−27, irreducible modulo 2.
        let expected = poly(&[-27, 27, 18, 1]);
        for (value, l, u) in [(&lower, -3, -2), (&upper, 0, 1)] {
            let RealAlgebraicNumber::Isolated { polynomial, .. } = value else {
                panic!("irrational endpoint")
            };
            assert_eq!(poly::from_integer(polynomial), expected);
            assert!(value.compare_rational(&q(l)).is_gt() && value.compare_rational(&q(u)).is_lt());
            let mut refined = value.clone();
            refined.refine();
            assert_eq!(&refined, value);
            assert!(refined.bounds().1 - refined.bounds().0 < value.bounds().1 - value.bounds().0);
        }
        let other_polynomial = poly::multiply(&expected, &poly(&[5, 1]));
        let same = RealAlgebraicNumber::Isolated {
            polynomial: poly::to_primitive_integer(&other_polynomial),
            lower: q(-3),
            upper: q(-2),
        };
        assert_eq!(lower, same);
        assert!(lower < upper);
        let sqrt = |constant: i64| RealAlgebraicNumber::Isolated {
            polynomial: poly::to_primitive_integer(&poly(&[-constant, 0, 1])),
            lower: q(1),
            upper: q(2),
        };
        assert!(sqrt(2) < sqrt(3));
    }

    #[test]
    fn randomized_rational_levels_match_exact_root_counts() {
        let mut state = 701_u64;
        let mut next = || {
            state = state * 48271 % 2147483647;
            (state % 9) as i64 - 4
        };
        for j in 0..72 {
            let degree = 2 + j % 5;
            let mut phi: Vec<_> = (0..degree)
                .map(|_| q(next()) / q(next().abs() + 1))
                .collect();
            phi.push(q(if j % 2 == 0 { 1 } else { -2 }));
            let interval = real_rooted_level_interval(&phi);
            for k in -8..=8 {
                let r = q(k) / q(2);
                let fiber = poly::squarefree_part(&poly::subtract(&phi, std::slice::from_ref(&r)));
                assert_eq!(
                    interval.contains_rational(&r),
                    poly::count_distinct_real_roots(&fiber) == fiber.len() - 1,
                    "phi={phi:?}, r={r}"
                );
            }
        }
    }
}
