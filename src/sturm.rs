//! Sturm chains for real root isolation of polynomials with rational coefficients.
//!
//! [`SturmChain`] is built from the square-free part of an integer polynomial
//! (`i64` or `BigInt` coefficients in ascending order) as the primitive integer
//! Sturm chain of `exact-real-roots` (modular square-free part, pseudo-remainders
//! with positive multipliers), and supports exact root counting on intervals
//! ([`SturmChain::count_roots_in`], [`SturmChain::count_real_roots`]) and
//! isolation of the real roots by rational intervals
//! ([`SturmChain::isolate_roots`]).  Repeated roots are counted once.  This is
//! the slower route for real-rootedness; the default exact tests live in
//! [`crate::real_rootedness`] and [`crate::root_count`].

use crate::BigRational;
use exact_algebra::rational::{add_big_rationals, divide_big_rationals, subtract_big_rationals};
use num_bigint::BigInt;
use num_traits::{One, Signed};

type Q = BigRational;

// ---------------------------------------------------------------------------
// Sturm chain
// ---------------------------------------------------------------------------

/// A Sturm chain for counting and isolating real roots of a square-free polynomial.
///
/// Built from the square-free part of the input, so multiple roots of the input
/// are counted once. The chain polynomials are primitive integer polynomials, each a
/// positive multiple of the Euclidean Sturm chain over `Q`
/// ([`exact_real_roots::primitive_sturm_chain_bigint_coeffs`]); signs at rational
/// points are evaluated exactly.
pub struct SturmChain {
    /// The chain, ascending coefficients; `integer_chain[0]` is the primitive
    /// square-free part with positive leading coefficient.
    integer_chain: Vec<Vec<BigInt>>,
}

impl SturmChain {
    /// Build a Sturm chain from a polynomial (given as i64 coefficients, ascending order).
    ///
    /// The polynomial is automatically made square-free.
    pub fn from_i64_coeffs(coeffs: &[i64]) -> Self {
        let coeffs: Vec<BigInt> = coeffs.iter().map(|&c| BigInt::from(c)).collect();
        Self::from_bigint_coeffs(&coeffs)
    }

    /// Build a Sturm chain from a polynomial with `BigInt` coefficients
    /// in ascending order.
    ///
    /// The polynomial is automatically made square-free.
    pub fn from_bigint_coeffs(coeffs: &[BigInt]) -> Self {
        SturmChain {
            integer_chain: exact_real_roots::primitive_sturm_chain_bigint_coeffs(coeffs),
        }
    }

    /// The sign of the `index`-th chain polynomial at `x`: the sign of the
    /// integer `d^m P(n / d)` for `x = n / d` (`d > 0`) and the integer
    /// multiple `P` of degree `m`.
    fn sign_at(&self, index: usize, x: &Q) -> i8 {
        let p = &self.integer_chain[index];
        let Some(degree) = p.len().checked_sub(1) else {
            return 0;
        };
        let value = crate::vec_poly::evaluate_homogeneous(p, x.numer(), x.denom(), degree)
            .expect("the nominal degree is the degree");
        match value.sign() {
            num_bigint::Sign::Plus => 1,
            num_bigint::Sign::Minus => -1,
            num_bigint::Sign::NoSign => 0,
        }
    }

    /// Count sign changes in the Sturm chain evaluated at x.
    fn sign_changes_at(&self, x: &Q) -> usize {
        let signs: Vec<i8> = (0..self.integer_chain.len())
            .map(|index| self.sign_at(index, x))
            .collect();

        let mut changes = 0;
        let mut prev = 0i8;
        for &s in &signs {
            if s == 0 {
                continue;
            }
            if prev != 0 && prev != s {
                changes += 1;
            }
            prev = s;
        }
        changes
    }

    /// Count distinct real roots in the open interval (a, b).
    ///
    /// Roots at the endpoints are not counted.  Expects `a <= b`; the result is not
    /// meaningful otherwise.
    pub fn count_roots_in(&self, a: &BigRational, b: &BigRational) -> usize {
        let sa = self.sign_changes_at(a);
        let sb = self.sign_changes_at(b);
        let mut count = sa.saturating_sub(sb);
        // Sturm's theorem counts roots in (a, b]. Subtract root at b if present.
        if count > 0 && self.sign_at(0, b) == 0 {
            count -= 1;
        }
        count
    }

    /// Total number of distinct real roots (the zero polynomial has none).
    pub fn count_real_roots(&self) -> usize {
        let bound = self.root_bound();
        let neg = -bound.clone();
        self.count_roots_in(&neg, &bound)
    }

    /// A Cauchy bound `max(1, 1 + max_i |c_i / c_d|)` on the absolute value of any root
    /// (scale invariant, so it equals the bound of the monic square-free part).
    fn root_bound(&self) -> Q {
        let p = &self.integer_chain[0];
        if p.len() <= 1 {
            return Q::one();
        }
        let leading = p[p.len() - 1].abs();
        let largest = p.iter().map(Signed::abs).max().expect("nonempty");
        add_big_rationals(&Q::new(largest, leading), &Q::one())
    }

    /// Degree of the square-free polynomial in this chain.
    pub fn square_free_degree(&self) -> usize {
        self.integer_chain[0].len().saturating_sub(1)
    }

    /// Find all real roots as isolating intervals, refined to width ≤ epsilon.
    /// Returns a vector of (lo, hi) pairs in increasing order.
    ///
    /// Each pair contains exactly one distinct root: in the open interval
    /// `(lo, hi)`, or `lo == hi` when the root is found exactly (a bisection
    /// midpoint).
    ///
    /// # Panics
    ///
    /// Panics if `epsilon` is not positive.
    pub fn isolate_roots(&self, epsilon: &BigRational) -> Vec<(BigRational, BigRational)> {
        assert!(
            epsilon.is_positive(),
            "root isolation epsilon must be positive"
        );
        let bound = self.root_bound();
        let neg_bound = -bound.clone();
        self.isolate_in(&neg_bound, &bound, epsilon)
    }

    fn isolate_in(&self, a: &Q, b: &Q, epsilon: &Q) -> Vec<(Q, Q)> {
        let count = self.count_roots_in(a, b); // open interval (a, b)
        if count == 0 {
            return vec![];
        }
        if count == 1 {
            // Refine this interval by bisection
            let mut lo = a.clone();
            let mut hi = b.clone();
            while subtract_big_rationals(&hi, &lo) > *epsilon {
                let mid = midpoint(&lo, &hi);
                // If mid is an exact root, return it
                if self.sign_at(0, &mid) == 0 {
                    return vec![(mid.clone(), mid.clone())];
                }
                let left = self.count_roots_in(&lo, &mid);
                if left == 1 {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            return vec![(lo, hi)];
        }
        // Multiple roots: bisect and recurse.
        let mid = midpoint(a, b);
        let mut roots = self.isolate_in(a, &mid, epsilon);
        // Check if mid itself is a root (it's excluded from both open sub-intervals).
        if self.sign_at(0, &mid) == 0 {
            roots.push((mid.clone(), mid.clone()));
        }
        roots.extend(self.isolate_in(&mid, b, epsilon));
        roots
    }
}

/// `(a + b) / 2`.
fn midpoint(a: &Q, b: &Q) -> Q {
    divide_big_rationals(&add_big_rationals(a, b), &Q::from_integer(BigInt::from(2)))
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use num_traits::Zero;

    /// The Euclidean Sturm chain over `Q` of the square-free part, normalized to a
    /// positive leading coefficient (a global sign flip changes no sign count): the
    /// oracle.
    fn rational_chain(coefficients: &[BigInt]) -> Vec<crate::Polynomial<Q>> {
        let mut p =
            crate::Polynomial::new(coefficients.iter().cloned().map(Q::from_integer).collect())
                .squarefree_part();
        if p.coeffs().last().is_some_and(Signed::is_negative) {
            p = -p;
        }
        let mut chain = vec![p.clone(), p.derivative()];
        if p.degree().unwrap_or(0) == 0 {
            return vec![p];
        }
        loop {
            let n = chain.len();
            let (_, remainder) = chain[n - 2].div_rem(&chain[n - 1]);
            if remainder.coeffs().is_empty() {
                return chain;
            }
            chain.push(-remainder);
        }
    }

    /// The sign of a chain polynomial at `x` by rational evaluation.
    fn rational_sign(p: &crate::Polynomial<Q>, x: &Q) -> i8 {
        let value = p.evaluate(x);
        if value.is_positive() {
            1
        } else if value.is_negative() {
            -1
        } else {
            0
        }
    }

    #[test]
    fn integer_chain_signs_match_rational_evaluation() {
        let mut state = 0x5EED_5701u64;
        let mut next = |bound: i64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 33) as i64) % bound
        };
        for round in 0..60 {
            let degree = 1 + round % 9;
            let mut coefficients: Vec<BigInt> = (0..=degree)
                .map(|_| {
                    BigInt::from(next(41) - 20) * BigInt::from(next(1 << 20)).pow(round as u32 % 3)
                })
                .collect();
            if coefficients[degree].is_zero() {
                coefficients[degree] = BigInt::one();
            }
            // Rational roots make exact hits at bisection midpoints.
            if round % 3 == 0 {
                coefficients =
                    crate::vec_poly::mul(&coefficients, &[BigInt::from(-1), BigInt::from(2)]);
            }
            let chain = SturmChain::from_bigint_coeffs(&coefficients);
            let oracle = rational_chain(&coefficients);
            assert_eq!(oracle.len(), chain.integer_chain.len(), "round {round}");
            let mut points: Vec<Q> = (-12..=12).map(|k| Q::new(k.into(), 4.into())).collect();
            points.extend((0..20).map(|_| {
                Q::new(next(2001).into(), (1 + next(97)).into()) - Q::from_integer(10.into())
            }));
            points.push(chain.root_bound());
            points.push(-chain.root_bound());
            for x in &points {
                for (index, p) in oracle.iter().enumerate() {
                    assert_eq!(
                        chain.sign_at(index, x),
                        rational_sign(p, x),
                        "round {round}"
                    );
                }
            }
            let epsilon = Q::new(1.into(), 1_000.into());
            let roots = chain.isolate_roots(&epsilon);
            assert_eq!(roots.len(), chain.count_real_roots());
            for (lo, hi) in &roots {
                assert!(lo <= hi);
                if lo == hi {
                    assert_eq!(rational_sign(&oracle[0], lo), 0);
                }
            }
        }
    }

    #[test]
    fn test_count_roots_real_rooted() {
        // (1 + t)^3 = 1 + 3t + 3t^2 + t^3: square-free = 1+t, 1 real root
        let sc = SturmChain::from_i64_coeffs(&[1, 3, 3, 1]);
        assert_eq!(sc.count_real_roots(), 1);
    }

    #[test]
    fn test_count_roots_distinct() {
        // (t-1)(t-2)(t-3) = -6 + 11t - 6t^2 + t^3
        let sc = SturmChain::from_i64_coeffs(&[-6, 11, -6, 1]);
        assert_eq!(sc.count_real_roots(), 3);
    }

    #[test]
    fn test_count_roots_complex() {
        // t^2 + 1: no real roots
        let sc = SturmChain::from_i64_coeffs(&[1, 0, 1]);
        assert_eq!(sc.count_real_roots(), 0);
    }

    #[test]
    fn test_isolate_roots() {
        // (t-1)(t+2) = -2 + t + t^2... no: (t-1)(t+2) = t^2 + t - 2
        let sc = SturmChain::from_i64_coeffs(&[-2, 1, 1]);
        let eps = Q::new(BigInt::from(1), BigInt::from(1000));
        let roots = sc.isolate_roots(&eps);
        assert_eq!(roots.len(), 2);
        // Roots should be near -2 and 1
        let (lo0, _hi0) = &roots[0];
        assert!(lo0 < &Q::from_integer(BigInt::from(-1)));
        let (_lo1, hi1) = &roots[1];
        assert!(hi1 > &Q::from_integer(BigInt::from(0)));
    }

    #[test]
    #[should_panic(expected = "root isolation epsilon must be positive")]
    fn test_isolate_roots_rejects_zero_epsilon() {
        let sc = SturmChain::from_i64_coeffs(&[-2, 1, 1]);
        sc.isolate_roots(&Q::zero());
    }

    #[test]
    #[should_panic(expected = "root isolation epsilon must be positive")]
    fn test_isolate_roots_rejects_negative_epsilon() {
        let sc = SturmChain::from_i64_coeffs(&[-2, 1, 1]);
        sc.isolate_roots(&Q::from_integer(BigInt::from(-1)));
    }

    #[test]
    fn test_square_free() {
        // (1+t)^2 = 1 + 2t + t^2, square-free = 1+t
        assert_eq!(
            SturmChain::from_i64_coeffs(&[1, 2, 1]).square_free_degree(),
            1
        );
        assert_eq!(SturmChain::from_i64_coeffs(&[]).square_free_degree(), 0);
        assert_eq!(SturmChain::from_i64_coeffs(&[]).count_real_roots(), 0);
    }
}
