//! Structural dominance for composed pencils `A(t) − φ(x) B(t)`.

use super::univariate as poly;
use crate::{
    check_univariate_stability, BigRational as Q, GaussianRational as G, RootCounts,
    StabilityRegion,
};
use exact_real_roots::count_positive_roots_prs_bigint_coeffs;
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};
use std::collections::VecDeque;

/// A hypothesis of the requested degree-gap construction failed.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum DegreeGapInapplicable {
    /// The denominator polynomial B is zero.
    ZeroDenominator,
    /// A is zero or its degree exceeds that of B by less than two.
    InsufficientDegreeGap,
    /// The composition polynomial has degree below two.
    CompositionDegreeTooSmall,
    /// The quadratic extension of the theorem requires an even gap.
    QuadraticRequiresEvenGap,
    /// The leading sign of the quadratic must equal that of lc(A)/lc(B).
    QuadraticLeadingSignMismatch,
    /// Explicit rational-level witness extraction requires an even gap.
    OddGapForWitness,
}

/// Rational hypotheses of the winding and lifting theorem. For an odd gap
/// this certifies existence of distinct dominant ties at unbounded nonreal
/// parameters without selecting a parameter or a pair of roots.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct DegreeGapCertificate {
    /// Degree of A minus degree of B.
    pub gap: usize,
    /// Least integer radius above one satisfying the two tail and Wronskian bounds.
    pub outer_radius: BigInt,
    /// Uniform upper bound T₀ for |A/B| on the circle of the outer radius.
    pub circle_quotient_bound: Q,
    /// Radius s > 1 bounding all roots of φ′.
    pub critical_point_bound: Q,
    /// Cφ bounding the absolute values of all critical values of φ.
    pub critical_value_bound: Q,
    /// Chosen T strictly larger than T₀ and Cφ.
    pub level_magnitude: Q,
}

fn leading_magnitude(p: &[Q], r: &Q) -> Q {
    p[p.len() - 1].abs() * num_traits::pow(r.clone(), p.len() - 1)
}

fn tail_bound(p: &[Q], r: &Q) -> Q {
    poly::absolute_value_bound(&p[..p.len() - 1], r)
}

fn least_radius(a: &[Q], b: &[Q], wronskian: &[Q]) -> BigInt {
    let bound = poly::cauchy_root_bound(wronskian);
    let valid = |radius: &BigInt| {
        let r = Q::from_integer(radius.clone());
        r > bound
            && [a, b]
                .iter()
                .all(|p| tail_bound(p, &r) * BigInt::from(4) < leading_magnitude(p, &r))
    };
    // Each normalized tail decreases with r. Bracket by doubling, then
    // bisect in the integers so a valid radius between powers of two is kept.
    let mut low = BigInt::one();
    let mut high = BigInt::from(2);
    while !valid(&high) {
        low = high;
        high = &low * 2;
    }
    while &high - &low > BigInt::one() {
        let mid = (&low + &high) / 2;
        if valid(&mid) {
            high = mid;
        } else {
            low = mid;
        }
    }
    high
}

/// Construct a rational degree-gap certificate for unbounded nonreal dominant ties.
///
/// The tail bounds keep A/B close to its leading monomial outside the circle.
/// The Wronskian bound makes the outer roots simple. For degree at least
/// three, Rouché and winding give a tie on every sufficiently large level
/// circle, and the critical-value bound gives it a nonreal preimage. For a
/// quadratic with matching sign and even gap, use the opposite real level.
pub fn degree_gap_certificate(
    a: &[Q],
    b: &[Q],
    phi: &[Q],
) -> Result<DegreeGapCertificate, DegreeGapInapplicable> {
    use DegreeGapInapplicable::*;
    let e = poly::degree(b).ok_or(ZeroDenominator)?;
    let d = poly::degree(a).ok_or(InsufficientDegreeGap)?;
    let gap = d.saturating_sub(e);
    if gap < 2 {
        return Err(InsufficientDegreeGap);
    }
    let m = poly::degree(phi).unwrap_or(0);
    if m < 2 {
        return Err(CompositionDegreeTooSmall);
    }
    let (a, b) = (&a[..=d], &b[..=e]);
    if m == 2 {
        if gap % 2 == 1 {
            return Err(QuadraticRequiresEvenGap);
        }
        if phi[m].signum() != a[d].signum() * b[e].signum() {
            return Err(QuadraticLeadingSignMismatch);
        }
    }
    let wronskian = poly::subtract(
        &poly::multiply(&poly::derivative(a), b),
        &poly::multiply(a, &poly::derivative(b)),
    );
    let outer_radius = least_radius(a, b, &wronskian);
    let r = Q::from_integer(outer_radius.clone());
    let circle_quotient_bound =
        poly::absolute_value_bound(a, &r) / (leading_magnitude(b, &r) - tail_bound(b, &r));
    let critical_point_bound =
        poly::cauchy_root_bound(&poly::derivative(phi)).max(Q::from_integer(2.into()));
    let critical_value_bound = poly::absolute_value_bound(phi, &critical_point_bound);
    let level_magnitude = (&circle_quotient_bound).max(&critical_value_bound) + Q::one();
    Ok(DegreeGapCertificate {
        gap,
        outer_radius,
        circle_quotient_bound,
        critical_point_bound,
        critical_value_bound,
        level_magnitude,
    })
}

impl DegreeGapCertificate {
    /// Recompute all hypotheses, the minimal outer radius, and every stored bound.
    pub fn verify(&self, a: &[Q], b: &[Q], phi: &[Q]) -> bool {
        degree_gap_certificate(a, b, phi).as_ref() == Ok(self)
    }
}

/// A rational level and one of its nonreal preimages, specified by a disk.
/// At that preimage the characteristic polynomial is precisely A − yB.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct EvenGapWitness {
    /// Rational bounds and outer radius for A − yB.
    pub certificate: DegreeGapCertificate,
    /// Signed rational level y.
    pub level: Q,
    /// Ascending coefficients of φ(X) − y.
    pub preimage_polynomial: Vec<Q>,
    /// Gaussian-rational center of the preimage disk.
    pub disk_center: G,
    /// Positive radius strictly below the center's imaginary part.
    pub disk_radius: Q,
}

fn disk_counts(p: &[G], center: &G, radius: &Q) -> RootCounts {
    let disk = StabilityRegion::CenteredDisk {
        center: center.clone(),
        radius: radius.clone(),
    };
    check_univariate_stability(p, &disk)
        .expect("positive disk radius")
        .counts
        .expect("positive-degree polynomial")
}

fn gaussian(p: &[Q]) -> Vec<G> {
    p.iter().cloned().map(G::from).collect()
}

fn upper_isolating_disk(p: &[Q]) -> (G, Q) {
    // Each closed square lies strictly inside the disk of twice its
    // half-width. Discard squares whose enclosing disk is empty. Breadth
    // first subdivision reaches a simple upper root even when other squares
    // contain real roots or a root falls on a subdivision line.
    let bound = poly::cauchy_root_bound(p);
    let mut squares = VecDeque::from([(G::new(Q::zero(), bound.clone()), bound)]);
    let p = gaussian(p);
    while let Some((center, half_width)) = squares.pop_front() {
        let radius = &half_width * BigInt::from(2);
        let counts = disk_counts(&p, &center, &radius);
        if counts.inside == 0 {
            continue;
        }
        if center.imaginary > radius && counts.inside == 1 && counts.boundary == 0 {
            return (center, radius);
        }
        let offset = half_width / BigInt::from(2);
        for x in [&center.real - &offset, &center.real + &offset] {
            for y in [&center.imaginary + &offset, &center.imaginary - &offset] {
                squares.push_back((G::new(x.clone(), y), offset.clone()));
            }
        }
    }
    unreachable!("the initial square contains a simple upper-half-plane root")
}

fn opposite_level(a: &[Q], b: &[Q], magnitude: &Q) -> Q {
    -poly::leading_coefficient(a).signum() * poly::leading_coefficient(b).signum() * magnitude
}

/// Produce a nonreal algebraic parameter with a distinct dominant conjugate pair.
pub fn even_gap_witness(
    a: &[Q],
    b: &[Q],
    phi: &[Q],
) -> Result<EvenGapWitness, DegreeGapInapplicable> {
    let certificate = degree_gap_certificate(a, b, phi)?;
    if certificate.gap % 2 != 0 {
        return Err(DegreeGapInapplicable::OddGapForWitness);
    }
    let level = opposite_level(a, b, &certificate.level_magnitude);
    let preimage_polynomial = poly::subtract(phi, std::slice::from_ref(&level));
    let (disk_center, disk_radius) = upper_isolating_disk(&preimage_polynomial);
    Ok(EvenGapWitness {
        certificate,
        level,
        preimage_polynomial,
        disk_center,
        disk_radius,
    })
}

impl EvenGapWitness {
    /// Check the composition identity and independently count roots of both
    /// specializations. The preimage disk must be wholly above the real axis
    /// and isolate one root with no boundary roots. A − yB must have a root
    /// strictly outside the outer circle and no real roots on either closed
    /// outer ray. Any maximal root and its conjugate then form a distinct tie.
    pub fn verify(&self, a: &[Q], b: &[Q], phi: &[Q]) -> bool {
        if !self.certificate.verify(a, b, phi)
            || self.certificate.gap % 2 != 0
            || self.level != opposite_level(a, b, &self.certificate.level_magnitude)
            || self.preimage_polynomial != poly::subtract(phi, std::slice::from_ref(&self.level))
            || !self.disk_radius.is_positive()
            || self.disk_center.imaginary <= self.disk_radius
        {
            return false;
        }
        let counts = disk_counts(
            &gaussian(&self.preimage_polynomial),
            &self.disk_center,
            &self.disk_radius,
        );
        if counts.inside != 1 || counts.boundary != 0 {
            return false;
        }
        let p = poly::subtract(a, &poly::scale(b, &self.level));
        let r = Q::from_integer(self.certificate.outer_radius.clone());
        let outer = disk_counts(&gaussian(&p), &G::zero(), &r);
        if outer.inside + outer.boundary >= p.len() - 1 {
            return false;
        }
        [Q::one(), -Q::one()].into_iter().all(|sign| {
            let ray = poly::compose(&p, &[&sign * &r, sign]);
            !ray[0].is_zero()
                && count_positive_roots_prs_bigint_coeffs(&poly::to_primitive_integer(&ray)) == 0
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn p(c: &[i64]) -> Vec<Q> {
        c.iter().map(|&n| Q::from_integer(n.into())).collect()
    }

    #[test]
    fn odd_gap_existence_and_minimal_radius() {
        let (a, b, phi) = (p(&[0, 0, 1, 1]), p(&[1]), p(&[0, 0, 0, 1]));
        let cert = degree_gap_certificate(&a, &b, &phi).unwrap();
        assert_eq!(cert.outer_radius, BigInt::from(5));
        assert_eq!(cert.circle_quotient_bound, Q::from_integer(150.into()));
        assert!(cert.verify(&a, &b, &phi));
        assert_eq!(
            even_gap_witness(&a, &b, &phi),
            Err(DegreeGapInapplicable::OddGapForWitness)
        );
        let mut bad = cert;
        bad.critical_value_bound += Q::one();
        assert!(!bad.verify(&a, &b, &phi));
        let cube = p(&[0, 0, 0, 1]);
        assert!(degree_gap_certificate(&cube, &b, &cube)
            .unwrap()
            .verify(&cube, &b, &cube));
    }

    #[test]
    fn even_gaps_and_common_factors() {
        let common = p(&[-1, 1]);
        for (a, b, phi) in [
            (p(&[0, 0, 0, 0, 1]), p(&[1]), p(&[0, 0, 0, 1])),
            (
                poly::multiply(&common, &p(&[0, 0, 1])),
                common,
                p(&[0, 0, 1]),
            ),
            (p(&[0, 0, -1]), p(&[1]), p(&[1, 2, -1])),
        ] {
            let w = even_gap_witness(&a, &b, &phi).unwrap();
            assert!(w.verify(&a, &b, &phi));
            let mut bad = w.clone();
            bad.preimage_polynomial[0] += Q::one();
            assert!(!bad.verify(&a, &b, &phi));
            let mut bad = w.clone();
            bad.disk_center.real +=
                poly::cauchy_root_bound(&w.preimage_polynomial) * BigInt::from(4);
            assert!(!bad.verify(&a, &b, &phi));
            let mut bad = w;
            bad.disk_radius = bad.disk_center.imaginary.clone();
            assert!(!bad.verify(&a, &b, &phi));
        }
    }

    #[test]
    fn inapplicable_inputs_and_counterexamples() {
        use DegreeGapInapplicable::*;
        for (a, b, phi, reason) in [
            (
                p(&[1, 0, 1]),
                p(&[0, 1]),
                p(&[0, -3, 0, 1]),
                InsufficientDegreeGap,
            ),
            (
                p(&[-1, -1, 1]),
                p(&[-1]),
                p(&[0, 0, 1]),
                QuadraticLeadingSignMismatch,
            ),
            (
                p(&[0, 0, 0, 1]),
                p(&[1]),
                p(&[0, 0, 1]),
                QuadraticRequiresEvenGap,
            ),
            (
                p(&[0, 0, 1]),
                p(&[1]),
                p(&[0, 1]),
                CompositionDegreeTooSmall,
            ),
            (p(&[0, 0, 1]), p(&[0, 0]), p(&[0, 0, 1]), ZeroDenominator),
            (p(&[]), p(&[1]), p(&[0, 0, 1]), InsufficientDegreeGap),
        ] {
            assert_eq!(degree_gap_certificate(&a, &b, &phi), Err(reason.clone()));
            assert_eq!(even_gap_witness(&a, &b, &phi), Err(reason));
        }
    }
}
