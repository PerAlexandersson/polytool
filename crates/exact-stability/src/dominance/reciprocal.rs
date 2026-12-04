//! Invert the parameter and scale every characteristic root by one common factor.
//!
//! For a monic polynomial `P(x,t) = sum c_j(x)t^j` of degree `d`, choose
//! `k = max_{j<d} ceil(deg(c_j)/(d-j))`. Then
//! `Q(z,s) = z^(kd) P(1/z, s/z^k)` is again monic with polynomial
//! coefficients. On the nonreal domain, `x = 1/z` is a bijection and every
//! root is scaled by the same nonzero number `z^k`. Dominant-root ties and
//! multiplicities are therefore preserved. The excluded value `z = 0` is
//! real and introduces no exceptional nonreal case.
//!
//! [`reciprocal_parameter_transform`] exposes this exact transformation.
//! The automatic dominance prepass only applies the existing degree-gap
//! theorem to a pencil revealed by the transformation; it does not recurse
//! into formula construction or search for an isolating witness disk.

use super::bivariate::{recognize_pencil, Pencil};
use super::degree_gap::{
    degree_gap_certificate, even_gap_witness, DegreeGapCertificate, EvenGapWitness,
};
use super::univariate as u;
use super::CharacteristicPolynomial;
use crate::parametric::{ConstructionError, ConstructionLimits};
use crate::BigRational as Q;
use num_traits::Zero;

/// A monic polynomial obtained by reciprocal parameter and uniform root scaling.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReciprocalParameterTransform {
    /// Nonnegative exponent `k` in `s = z^k t`, with `x = 1/z`.
    pub root_scaling: usize,
    /// `Q(z,s) = z^(kd) P(1/z, s/z^k)`. Its coefficient slots use the
    /// ordinary [`CharacteristicPolynomial`] variable conventions.
    pub polynomial: CharacteristicPolynomial,
}

fn checkpoint(expired: &dyn Fn() -> bool) -> Result<(), ConstructionError> {
    if expired() {
        Err(ConstructionError::TimeLimitExceeded)
    } else {
        Ok(())
    }
}

/// Invert the parameter and choose the least integral uniform root scaling
/// that keeps every coefficient polynomial.
///
/// The returned polynomial satisfies
/// `Q(z,s) = z^(kd) P(1/z, s/z^k)` whenever `z != 0`. Its coefficient of
/// `s^j` is the reversal of `c_j` in degree `k(d-j)`; zero coefficients
/// remain empty vectors. The transformed polynomial is monic of degree `d`.
///
/// This optional construction returns `Ok(None)` for a degree-zero input
/// exposed by removing structural zeros, or before allocating if its total
/// dense coefficient slots exceed `limits.maximum_terms` or a size calculation
/// overflows. Skipping gives no mathematical verdict.
/// Cancellation returns [`ConstructionError::TimeLimitExceeded`].
pub fn reciprocal_parameter_transform(
    polynomial: &CharacteristicPolynomial,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<Option<ReciprocalParameterTransform>, ConstructionError> {
    checkpoint(expired)?;
    let d = polynomial.degree();
    if d == 0 {
        return Ok(None);
    }
    let coefficients = polynomial.t_coefficients();
    let k = coefficients[..d]
        .iter()
        .enumerate()
        .filter_map(|(j, c)| u::degree(c).map(|degree| degree.div_ceil(d - j)))
        .max()
        .unwrap_or(0);
    let mut shapes = Vec::with_capacity(d + 1);
    let mut total_slots = 0usize;
    for (j, c) in coefficients.iter().enumerate() {
        checkpoint(expired)?;
        let Some(valuation) = c.iter().position(|v| !v.is_zero()) else {
            shapes.push((0, 0));
            continue;
        };
        let Some(reversal_degree) = k.checked_mul(d - j) else {
            return Ok(None);
        };
        let Some(slots) = reversal_degree
            .checked_sub(valuation)
            .and_then(|degree| degree.checked_add(1))
        else {
            return Ok(None);
        };
        let Some(total) = total_slots.checked_add(slots) else {
            return Ok(None);
        };
        if total > limits.maximum_terms {
            return Ok(None);
        }
        total_slots = total;
        shapes.push((reversal_degree, slots));
    }
    let mut transformed = Vec::with_capacity(d + 1);
    for (c, (reversal_degree, slots)) in coefficients.iter().zip(shapes) {
        checkpoint(expired)?;
        let mut reversed = vec![Q::zero(); slots];
        for (power, coefficient) in c.iter().enumerate() {
            if !coefficient.is_zero() {
                reversed[reversal_degree - power] = coefficient.clone();
            }
        }
        transformed.push(reversed);
    }
    Ok(Some(ReciprocalParameterTransform {
        root_scaling: k,
        polynomial: CharacteristicPolynomial::new(transformed)
            .expect("coefficient reversal preserves the monic leading coefficient"),
    }))
}

/// A degree-gap certificate for the transformed polynomial, transferred back
/// through reciprocal parameter and uniform root scaling.
///
/// The degree-gap theorem gives nonreal parameters `z` with distinct dominant
/// roots of `transformed_polynomial`. For each such `z`, `x = 1/z` is
/// nonreal, and division of every root by `z^root_scaling` preserves its
/// multiplicity and every modulus comparison.
///
/// For an even gap the certificate carries an explicit [`EvenGapWitness`]:
/// an isolated nonreal root `z` of `φ(z) − y`, so `x = 1/z`. This is always
/// the case when `deg φ = 2`, where the degree-gap theorem itself requires an
/// even gap; the existential quadratic case is then never relied on. An odd
/// gap (with `deg φ ≥ 3`) is certified existentially.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReciprocalParameterCertificate {
    /// Exponent `k` of the uniform characteristic-root scaling.
    pub root_scaling: usize,
    /// The monic transformed polynomial, after any structural zero factors
    /// of the original polynomial have been removed.
    pub transformed_polynomial: CharacteristicPolynomial,
    /// Recognized representation `A(s) - phi(z) B(s)` of the transformation.
    pub pencil: Pencil,
    /// Rational bounds and hypotheses for the transformed pencil.
    pub certificate: DegreeGapCertificate,
    /// The explicit witness, present exactly when the gap is even.
    pub even_gap_witness: Option<EvenGapWitness>,
}

impl ReciprocalParameterCertificate {
    /// Check the exact transformation, pencil recognition, and degree-gap
    /// certificate against the original input. No solver is used.
    pub fn verify(&self, polynomial: &CharacteristicPolynomial) -> bool {
        let reduced = polynomial.without_structural_zero_roots();
        let Ok(Some(transformation)) = reciprocal_parameter_transform(
            &reduced,
            &ConstructionLimits {
                maximum_terms: usize::MAX,
            },
            &|| false,
        ) else {
            return false;
        };
        transformation.root_scaling == self.root_scaling
            && transformation.polynomial == self.transformed_polynomial
            && recognize_pencil(self.transformed_polynomial.t_coefficients()).as_ref()
                == Some(&self.pencil)
            && self
                .certificate
                .verify(&self.pencil.a, &self.pencil.b, &self.pencil.phi)
            && match &self.even_gap_witness {
                Some(witness) => {
                    self.certificate.gap % 2 == 0
                        && witness.certificate == self.certificate
                        && witness.verify(&self.pencil.a, &self.pencil.b, &self.pencil.phi)
                }
                None => self.certificate.gap % 2 == 1,
            }
    }
}

pub(super) fn reciprocal_parameter_certificate(
    polynomial: &CharacteristicPolynomial,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<Option<ReciprocalParameterCertificate>, ConstructionError> {
    let Some(transformation) = reciprocal_parameter_transform(polynomial, limits, expired)? else {
        return Ok(None);
    };
    let Some(pencil) = recognize_pencil(transformation.polynomial.t_coefficients()) else {
        return Ok(None);
    };
    checkpoint(expired)?;
    let Ok(certificate) = degree_gap_certificate(&pencil.a, &pencil.b, &pencil.phi) else {
        return Ok(None);
    };
    checkpoint(expired)?;
    // An even gap (always the case for deg φ = 2) gets the explicit witness,
    // as in the pencil route of `analyze_dominance`.
    let even_gap_witness = if certificate.gap % 2 == 0 {
        let witness = even_gap_witness(&pencil.a, &pencil.b, &pencil.phi)
            .expect("an even-gap certificate admits an explicit witness");
        checkpoint(expired)?;
        Some(witness)
    } else {
        None
    };
    Ok(Some(ReciprocalParameterCertificate {
        root_scaling: transformation.root_scaling,
        transformed_polynomial: transformation.polynomial,
        pencil,
        certificate,
        even_gap_witness,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dominance::{analyze_dominance, DominanceFailureEvidence, DominanceOutcome};
    use crate::GaussianRational as G;

    fn polynomial(rows: &[&[i64]]) -> CharacteristicPolynomial {
        CharacteristicPolynomial::from_integer_coefficients(
            &rows.iter().map(|r| r.to_vec()).collect::<Vec<_>>(),
        )
        .unwrap()
    }

    fn g(real: i64, imaginary: i64) -> G {
        G::new(
            Q::from_integer(real.into()),
            Q::from_integer(imaginary.into()),
        )
    }

    fn power(value: &G, exponent: usize) -> G {
        (0..exponent).fold(G::one(), |result, _| result.multiply(value))
    }

    fn evaluate(p: &CharacteristicPolynomial, x: &G, t: &G) -> G {
        p.t_coefficients()
            .iter()
            .rev()
            .fold(G::zero(), |result, c| {
                let coefficient = c.iter().rev().fold(G::zero(), |value, coefficient| {
                    value.multiply(x).add(&G::from(coefficient.clone()))
                });
                result.multiply(t).add(&coefficient)
            })
    }

    #[test]
    fn nonpencil_cubic_reduces_to_composed_constant_term_pencil() {
        // P=t^3-x t^2+x^2 t-1 transforms to Q=s^3-s^2+s-z^3.
        let p = polynomial(&[&[-1], &[0, 0, 1], &[0, -1], &[1]]);
        assert!(recognize_pencil(p.t_coefficients()).is_none());
        let transformation = reciprocal_parameter_transform(&p, &Default::default(), &|| false)
            .unwrap()
            .unwrap();
        assert_eq!(transformation.root_scaling, 1);
        assert_eq!(
            transformation.polynomial,
            polynomial(&[&[0, 0, 0, -1], &[1], &[-1], &[1]])
        );
        let analysis = analyze_dominance(&p, &Default::default(), &|| false).unwrap();
        let DominanceOutcome::NonrealDominanceFailure(
            DominanceFailureEvidence::ReciprocalParameter(certificate),
        ) = analysis.outcome
        else {
            panic!("expected a reciprocal degree-gap certificate");
        };
        assert_eq!(certificate.certificate.gap, 3);
        assert_eq!(
            certificate.pencil.phi,
            u::from_integer(&[0.into(), 0.into(), 0.into(), 1.into()])
        );
        assert!(certificate.verify(&p));
        let mut tampered = (*certificate).clone();
        tampered.root_scaling += 1;
        assert!(!tampered.verify(&p));
        let pure_power = polynomial(&[&[], &[], &[], &[1]]);
        assert!(!certificate.verify(&pure_power));
        assert_eq!(
            reciprocal_parameter_transform(
                &pure_power.without_structural_zero_roots(),
                &Default::default(),
                &|| false
            )
            .unwrap(),
            None
        );
        // Structural zero roots do not change the transfer of a positive-radius tie.
        let with_zero = polynomial(&[&[], &[-1], &[0, 0, 1], &[0, -1], &[1]]);
        assert!(certificate.verify(&with_zero));
    }

    #[test]
    fn quadratic_composition_uses_the_explicit_even_gap_witness() {
        // P = t^4 + x t^3 + x^3 t - x^2 is no pencil; with x = 1/z, s = z t it
        // becomes Q = s^4 + s^3 + s - z^2, a pencil with phi = z^2 and gap 4.
        // The existential quadratic case of the degree-gap theorem is not used.
        let p = polynomial(&[&[0, 0, -1], &[0, 0, 0, 1], &[], &[0, 1], &[1]]);
        assert!(recognize_pencil(p.t_coefficients()).is_none());
        let analysis = analyze_dominance(&p, &Default::default(), &|| false).unwrap();
        let DominanceOutcome::NonrealDominanceFailure(
            DominanceFailureEvidence::ReciprocalParameter(certificate),
        ) = analysis.outcome
        else {
            panic!(
                "expected a reciprocal certificate, got {:?}",
                analysis.outcome
            );
        };
        assert_eq!(u::degree(&certificate.pencil.phi), Some(2));
        assert_eq!(certificate.certificate.gap, 4);
        let witness = certificate
            .even_gap_witness
            .as_ref()
            .expect("deg phi = 2 must carry the explicit witness");
        assert!(witness.disk_center.imaginary > witness.disk_radius);
        assert!(certificate.verify(&p));
        let mut without_witness = (*certificate).clone();
        without_witness.even_gap_witness = None;
        assert!(!without_witness.verify(&p));
    }

    #[test]
    fn reciprocal_identity_holds_at_exact_gaussian_points() {
        // Exercise both k=1 and a least admissible scaling k=3.
        for (p, expected_scaling) in [
            (polynomial(&[&[-1], &[0, 0, 1], &[0, -1], &[1]]), 1),
            (
                polynomial(&[&[0, 1, 0, 0, 0, 1], &[2, 0, 0, 0, 1], &[0, 0, 0, 1], &[1]]),
                3,
            ),
        ] {
            let transformation = reciprocal_parameter_transform(&p, &Default::default(), &|| false)
                .unwrap()
                .unwrap();
            assert_eq!(transformation.root_scaling, expected_scaling);
            for z in [g(1, 1), g(-2, 3)] {
                let x = G::one().checked_divide(&z).unwrap();
                let root_scale = power(&z, transformation.root_scaling);
                for s in [g(2, -1), g(-1, 2)] {
                    let t = s.checked_divide(&root_scale).unwrap();
                    let expected = power(&z, transformation.root_scaling * p.degree())
                        .multiply(&evaluate(&p, &x, &t));
                    assert_eq!(evaluate(&transformation.polynomial, &z, &s), expected);
                }
            }
        }
    }

    #[test]
    fn inapplicable_transform_and_resource_limits_do_not_assert_a_verdict() {
        // Chebyshev: the transformed quadratic composition has the wrong
        // sign for the degree-gap theorem, so no certificate is returned.
        let safe = polynomial(&[&[1], &[0, -1], &[1]]);
        assert_eq!(
            reciprocal_parameter_certificate(&safe, &Default::default(), &|| false).unwrap(),
            None
        );
        let p = polynomial(&[&[-1], &[0, 0, 1], &[0, -1], &[1]]);
        assert_eq!(
            reciprocal_parameter_transform(&p, &ConstructionLimits { maximum_terms: 3 }, &|| false)
                .unwrap(),
            None
        );
        assert_eq!(
            reciprocal_parameter_transform(&p, &Default::default(), &|| true),
            Err(ConstructionError::TimeLimitExceeded)
        );
    }
}
