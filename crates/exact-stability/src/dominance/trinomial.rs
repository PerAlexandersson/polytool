//! Sufficient dominant-tie certificates from rotational symmetry and trinomials.
//!
//! For `P = t^d + B(x)t^m + C(x)`, `d >= 3`, `0 < m < d` and
//! `gcd(d, m) = 1`, put `F = B^d - (-1)^(d(m+1)) C^(d-m)`. Every nonreal
//! zero of `F` at which `C` is nonzero gives two distinct dominant roots.
//! The test is sufficient: no such zero means that the other compilers must
//! still run. These are spectral certificates; they do not check BKW
//! amplitudes or exclude fixed root-of-unity ratios.

use super::univariate as u;
use super::CharacteristicPolynomial;
use crate::parametric::{ConstructionError, ConstructionLimits};
use crate::{BigRational as Q, GaussianRational as G};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Zero};

/// A sufficient certificate for a nonreal parameter with distinct dominant
/// roots of a trinomial.
///
/// Let `k = degree - middle_degree`, `a = (-1)^(degree*middle_degree)`, and
/// `D = -a B`. At every recorded parameter, `D^degree = C^k != 0`.
/// The Bezout relation supplies `sigma = C^bezout_degree D^bezout_gap`, so
/// `sigma^degree = C`, `sigma^k = D`, and
/// `P(x, sigma*s) = C(x) (s^degree - a*s^middle_degree + 1)`.
///
/// The reference polynomial has a distinct conjugate dominant pair. When
/// `degree` is even it has no real roots. When `degree` is odd it has just
/// one real root, in `(-1, 0)`, and the product of all root moduli is one,
/// so a dominant root is nonreal. It is squarefree: a repeated root would
/// simultaneously have `|s|^k = middle_degree/degree < 1` and
/// `|s|^middle_degree = degree/k > 1`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TrinomialCertificate {
    /// Degree `d` in the characteristic variable, after structural zeros.
    pub degree: usize,
    /// Middle characteristic exponent `m`.
    pub middle_degree: usize,
    /// Ascending coefficients of `F = B^d - (-1)^(d(m+1)) C^(d-m)`.
    /// The empty vector represents the identically zero polynomial.
    pub equation: Vec<Q>,
    /// Monic squarefree part of `F` with all factors vanishing at a zero of
    /// `C` removed. It has a nonreal root. Empty only when `F` is identically
    /// zero, in which case `parameter` supplies a witness.
    pub parameter_factor: Vec<Q>,
    /// Integer `u` in `d*u + (d-m)*v = 1`.
    pub bezout_degree: BigInt,
    /// Integer `v` in `d*u + (d-m)*v = 1`.
    pub bezout_gap: BigInt,
    /// A nonreal Gaussian-rational parameter with `C(x) != 0`, supplied
    /// exactly when `F` is identically zero. Otherwise the certificate is
    /// existential over the nonreal roots of `parameter_factor`.
    pub parameter: Option<G>,
}

impl TrinomialCertificate {
    /// Recompute the exact certificate from its characteristic polynomial.
    /// No solver or floating-point root approximation is used.
    pub fn verify(&self, polynomial: &CharacteristicPolynomial) -> bool {
        let reduced = polynomial.without_structural_zero_roots();
        trinomial_certificate(
            &reduced,
            &ConstructionLimits {
                maximum_terms: usize::MAX,
            },
            &|| false,
        )
        .is_ok_and(|certificate| certificate.as_ref() == Some(self))
    }
}

/// Gcd of the characteristic exponents with nonzero coefficients. Apply
/// after structural zeros have been removed; an order greater than one
/// yields full equal-modulus root orbits at every parameter.
pub(super) fn rotational_order(polynomial: &CharacteristicPolynomial) -> usize {
    polynomial
        .t_coefficients()
        .iter()
        .enumerate()
        .filter(|(_, c)| !c.is_empty())
        .fold(0, |order, (exponent, _)| order.gcd(&exponent))
}

fn checkpoint(expired: &dyn Fn() -> bool) -> Result<(), ConstructionError> {
    if expired() {
        Err(ConstructionError::TimeLimitExceeded)
    } else {
        Ok(())
    }
}

fn check_polynomial(
    p: &[Q],
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<(), ConstructionError> {
    checkpoint(expired)?;
    let terms = p.iter().filter(|c| !c.is_zero()).count();
    if terms > limits.maximum_terms {
        Err(ConstructionError::TermLimitExceeded {
            terms,
            limit: limits.maximum_terms,
        })
    } else {
        Ok(())
    }
}

fn power(
    p: &[Q],
    mut exponent: usize,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<Vec<Q>, ConstructionError> {
    let mut result = vec![Q::one()];
    let mut base = p.to_vec();
    while exponent > 0 {
        checkpoint(expired)?;
        if exponent & 1 == 1 {
            result = u::multiply(&result, &base);
            check_polynomial(&result, limits, expired)?;
        }
        exponent >>= 1;
        if exponent > 0 {
            base = u::multiply(&base, &base);
            check_polynomial(&base, limits, expired)?;
        }
    }
    Ok(result)
}

fn gaussian_value(p: &[Q], x: &G) -> G {
    p.iter().rev().fold(G::zero(), |value, c| {
        value.multiply(x).add(&G::from(c.clone()))
    })
}

/// Attempt the sufficient trinomial certificate. Oversized dense
/// univariate representations are skipped before construction; this does
/// not assert a verdict and allows the general compiler to continue.
pub(super) fn trinomial_certificate(
    polynomial: &CharacteristicPolynomial,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<Option<TrinomialCertificate>, ConstructionError> {
    checkpoint(expired)?;
    let d = polynomial.degree();
    let p = polynomial.t_coefficients();
    if d < 3 || p[0].is_empty() {
        return Ok(None);
    }
    let mut middle = (1..d).filter(|&j| !p[j].is_empty());
    let Some(m) = middle.next() else {
        return Ok(None);
    };
    if middle.next().is_some() || d.gcd(&m) != 1 {
        return Ok(None);
    }
    let k = d - m;
    let (b, c) = (&p[m], &p[0]);
    // The existing scalar helpers use dense coefficient vectors. Avoid
    // allocating more slots than the symbolic term budget for this optional
    // shortcut, even for sparse high-degree input.
    let Some(bound_b) = u::degree(b).unwrap_or(0).checked_mul(d) else {
        return Ok(None);
    };
    let Some(bound_c) = u::degree(c).unwrap_or(0).checked_mul(k) else {
        return Ok(None);
    };
    if bound_b.max(bound_c) >= limits.maximum_terms {
        return Ok(None);
    }
    check_polynomial(b, limits, expired)?;
    check_polynomial(c, limits, expired)?;
    let b_power = power(b, d, limits, expired)?;
    let c_power = power(c, k, limits, expired)?;
    let equation = if d % 2 == 1 && m % 2 == 0 {
        u::add(&b_power, &c_power)
    } else {
        u::subtract(&b_power, &c_power)
    };
    check_polynomial(&equation, limits, expired)?;
    let (parameter_factor, parameter) = if equation.is_empty() {
        // A nonzero degree-n polynomial cannot vanish at all n+1 distinct
        // points i, 2i, ..., (n+1)i. Check the actual value at each point.
        let mut witness = None;
        for j in 1..=c.len() {
            checkpoint(expired)?;
            let x = G::new(Q::zero(), Q::from_integer(j.into()));
            if !gaussian_value(c, &x).is_zero() {
                witness = Some(x);
                break;
            }
        }
        (Vec::new(), witness)
    } else {
        let squarefree = u::squarefree_part(&equation);
        checkpoint(expired)?;
        let common = u::gcd(&squarefree, c);
        checkpoint(expired)?;
        let factor = u::divide_exact(&squarefree, &common).expect("gcd divides squarefree part");
        check_polynomial(&factor, limits, expired)?;
        // `factor` is already squarefree, so no second gcd is necessary.
        let has_nonreal = u::degree(&factor).unwrap_or(0) > u::count_distinct_real_roots(&factor);
        checkpoint(expired)?;
        if !has_nonreal {
            return Ok(None);
        }
        (factor, None)
    };
    let bezout = BigInt::from(d).extended_gcd(&BigInt::from(k));
    Ok(Some(TrinomialCertificate {
        degree: d,
        middle_degree: m,
        equation,
        parameter_factor,
        bezout_degree: bezout.x,
        bezout_gap: bezout.y,
        parameter,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dominance::{
        analyze_dominance, DominanceCompiler, DominanceFailureEvidence, DominanceOptions,
        DominanceOutcome,
    };

    fn polynomial(rows: &[&[i64]]) -> CharacteristicPolynomial {
        CharacteristicPolynomial::from_integer_coefficients(
            &rows.iter().map(|r| r.to_vec()).collect::<Vec<_>>(),
        )
        .unwrap()
    }

    fn certificate(p: &CharacteristicPolynomial) -> TrinomialCertificate {
        let analysis = analyze_dominance(p, &Default::default(), &|| false).unwrap();
        let DominanceOutcome::NonrealDominanceFailure(DominanceFailureEvidence::Trinomial(c)) =
            analysis.outcome
        else {
            panic!(
                "expected a trinomial certificate, got {:?}",
                analysis.outcome
            );
        };
        assert!(c.verify(p));
        assert_eq!(
            BigInt::from(c.degree) * &c.bezout_degree
                + BigInt::from(c.degree - c.middle_degree) * &c.bezout_gap,
            BigInt::one()
        );
        *c
    }

    #[test]
    fn rotational_prepass_handles_the_quartic_timeout_and_zero_factors() {
        // t^4 - x t^2 - 1, and its product with t: nonzero roots occur in ± pairs.
        for rows in [
            vec![vec![-1], vec![], vec![0, -1], vec![], vec![1]],
            vec![vec![], vec![-1], vec![], vec![0, -1], vec![], vec![1]],
        ] {
            let p = CharacteristicPolynomial::from_integer_coefficients(&rows).unwrap();
            let analysis = analyze_dominance(&p, &Default::default(), &|| false).unwrap();
            assert_eq!(
                analysis.outcome,
                DominanceOutcome::NonrealDominanceFailure(
                    DominanceFailureEvidence::RotationalSymmetry { exponent_gcd: 2 }
                )
            );
        }
        // Forced compilers still construct formulas, preserving comparison routes.
        let p = polynomial(&[&[-1], &[], &[0, -1], &[], &[1]]);
        let result = analyze_dominance(
            &p,
            &DominanceOptions {
                compiler: DominanceCompiler::Radial,
                ..Default::default()
            },
            &|| true,
        );
        assert_eq!(result, Err(ConstructionError::TimeLimitExceeded));
    }

    #[test]
    fn trinomial_timeouts_reduce_to_small_univariate_equations() {
        for d in [5, 8] {
            let mut rows = vec![Vec::new(); d + 1];
            rows[0] = vec![-1];
            rows[d - 1] = vec![0, -1];
            rows[d] = vec![1];
            let p = CharacteristicPolynomial::from_integer_coefficients(&rows).unwrap();
            let c = certificate(&p);
            let mut expected = vec![Q::zero(); d + 1];
            expected[0] = Q::one();
            expected[d] = Q::one();
            assert_eq!(c.parameter_factor, expected);
            assert!(c.parameter.is_none());
        }
        // t^3 - x^2 t - x: F = -x^2(x^4+1); x=0 must be removed.
        let p = polynomial(&[&[0, -1], &[0, 0, -1], &[], &[1]]);
        let c = certificate(&p);
        assert_eq!(
            c.parameter_factor,
            u::from_integer(&[1.into(), 0.into(), 0.into(), 0.into(), 1.into()])
        );
    }

    #[test]
    fn saturation_and_degree_guards_do_not_create_false_certificates() {
        // (t-x)^2(t+2x): F = -31 x^6, but C=2x^3 vanishes at its only zero.
        // For nonreal x the root -2x is the unique simple dominant root.
        let p = polynomial(&[&[0, 0, 0, 2], &[0, 0, -3], &[], &[1]]);
        assert_eq!(
            trinomial_certificate(&p, &Default::default(), &|| false).unwrap(),
            None
        );
        // The quadratic Chebyshev pencil is outside the d >= 3 theorem.
        let p = polynomial(&[&[1], &[0, -1], &[1]]);
        assert_eq!(
            trinomial_certificate(&p, &Default::default(), &|| false).unwrap(),
            None
        );
    }

    #[test]
    fn identically_zero_equation_checks_a_nonvanishing_parameter() {
        // B=(x^2+1)^2, C=(x^2+1)^3. F is zero identically, but C(i)=0.
        let p = polynomial(&[&[1, 0, 3, 0, 3, 0, 1], &[1, 0, 2, 0, 1], &[], &[1]]);
        let c = trinomial_certificate(&p, &Default::default(), &|| false)
            .unwrap()
            .unwrap();
        assert!(c.equation.is_empty());
        assert!(c.parameter_factor.is_empty());
        assert_eq!(
            c.parameter,
            Some(G::new(Q::zero(), Q::from_integer(2.into())))
        );
        assert!(c.verify(&p));
    }

    #[test]
    fn optional_prepass_obeys_cancellation_and_skips_oversized_dense_vectors() {
        let p = polynomial(&[&[1], &[0, -1], &[], &[1]]);
        assert_eq!(
            trinomial_certificate(&p, &Default::default(), &|| true),
            Err(ConstructionError::TimeLimitExceeded)
        );
        assert_eq!(
            trinomial_certificate(&p, &ConstructionLimits { maximum_terms: 2 }, &|| false).unwrap(),
            None
        );
    }
}
