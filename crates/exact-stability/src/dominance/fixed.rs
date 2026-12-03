//! Exact dominance decision for one polynomial with Gaussian-rational
//! coefficients.
//!
//! For `f` of degree `n ≥ 1` the full Schur–Cohn determinant is
//! `M(R) = |c_n|^{2n} Π_{i,j} (R − λ_i conj(λ_j))`. Its largest real root is
//! `ρ²`, `ρ` the largest root modulus, and the multiplicity there is
//! `Σ_ν m_ν²` over the distinct dominant roots with multiplicities `m_ν`.
//! Hence `f` has a unique simple dominant root exactly when `ρ²` is a simple
//! root of `M`. Real roots are isolated by integer Sturm bisection.

use super::level_interval::RealAlgebraicNumber;
use super::univariate as u;
use crate::parametric::schur::{radial_leading_minors, SchurVariables};
use crate::parametric::{ConstructionLimits, SparseGaussianPolynomial, SparseIntegerPolynomial};
use crate::{BigRational as Q, GaussianRational as G};
use exact_real_roots::{isolate_real_roots_bigint_coeffs, DyadicRational, IsolatedRealRoot};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};

/// Exact dominance data of one polynomial.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FixedPolynomialDominance {
    /// The conjugate-product polynomial `M(R)` divided by its leading
    /// coefficient (ascending, monic, degree `n²`).
    pub conjugate_product: Vec<Q>,
    /// Multiplicity of `ρ²` in `M`, that is `Σ_ν m_ν²`.
    pub dominant_multiplicity: usize,
}

impl FixedPolynomialDominance {
    /// Whether exactly one simple root has maximal modulus.
    pub fn has_unique_simple_dominant_root(&self) -> bool {
        self.dominant_multiplicity == 1
    }
}

fn dyadic(value: &DyadicRational) -> Q {
    Q::new(value.numerator().clone(), value.denominator())
}

/// Whether the largest real root of the nonzero polynomial `s` is a root of
/// `q`. Returns `None` when `s` has no real root.
pub fn largest_real_root_is_root_of(s: &[Q], q: &[Q]) -> Option<bool> {
    let squarefree = u::squarefree_part(s);
    let roots = isolate_real_roots_bigint_coeffs(&u::to_primitive_integer(&squarefree));
    let largest = roots.last()?;
    Some(match largest {
        IsolatedRealRoot::Exact(root) => u::evaluate(q, &dyadic(root)).is_zero(),
        IsolatedRealRoot::Interval { lower, upper } => {
            let common = u::gcd(&squarefree, q);
            if u::degree(&common).unwrap_or(0) == 0 {
                false
            } else {
                // The interval holds exactly one (simple) root of the squarefree
                // `s`; the divisor `common` vanishes there iff it changes sign.
                let left = u::evaluate(&common, &dyadic(lower));
                let right = u::evaluate(&common, &dyadic(upper));
                (left * right).is_negative()
            }
        }
    })
}

/// The largest real root of a nonzero polynomial, isolated exactly.
pub fn largest_real_root(p: &[Q]) -> Option<RealAlgebraicNumber> {
    let squarefree = u::to_primitive_integer(&u::squarefree_part(p));
    let roots = isolate_real_roots_bigint_coeffs(&squarefree);
    Some(match roots.last()? {
        IsolatedRealRoot::Exact(root) => RealAlgebraicNumber::Rational(dyadic(root)),
        IsolatedRealRoot::Interval { lower, upper } => RealAlgebraicNumber::Isolated {
            polynomial: squarefree,
            lower: dyadic(lower),
            upper: dyadic(upper),
        },
    })
}

/// Gaussian-integer polynomial coefficients with the same roots (common
/// denominator cleared).
pub fn gaussian_integer_coefficients(coefficients: &[G]) -> Vec<SparseGaussianPolynomial> {
    let denominator = coefficients.iter().fold(BigInt::one(), |d, c| {
        d.lcm(c.real.denom()).lcm(c.imaginary.denom())
    });
    coefficients
        .iter()
        .map(|c| {
            let real = (&c.real * Q::from_integer(denominator.clone())).to_integer();
            let imaginary = (&c.imaginary * Q::from_integer(denominator.clone())).to_integer();
            SparseGaussianPolynomial::new(
                SparseIntegerPolynomial::constant(real),
                SparseIntegerPolynomial::constant(imaginary),
            )
        })
        .collect()
}

/// Decide unique simple dominance of a nonconstant polynomial exactly.
///
/// Returns `None` for the zero polynomial or a nonzero constant.
pub fn fixed_polynomial_dominance(coefficients: &[G]) -> Option<FixedPolynomialDominance> {
    let mut coefficients = coefficients.to_vec();
    while coefficients.last().is_some_and(G::is_zero) {
        coefficients.pop();
    }
    if coefficients.len() < 2 {
        return None;
    }
    let symbolic = gaussian_integer_coefficients(&coefficients);
    let variables = SchurVariables {
        squared_radius: 0,
        perturbation: 1,
    };
    let minors = radial_leading_minors(
        &symbolic,
        variables,
        &ConstructionLimits {
            maximum_terms: usize::MAX,
        },
        &|| false,
    )
    .expect("constant coefficients have a nonzero leading minor");
    let full = minors.last().expect("positive degree");
    let mut conjugate_product = vec![Q::zero(); full.degree_in(0) as usize + 1];
    for (exponents, c) in full.terms() {
        conjugate_product[exponents[0] as usize] = Q::from_integer(c.clone());
    }
    let conjugate_product = u::monic(&conjugate_product);
    let mut dominant_multiplicity = 0;
    let mut derivative = conjugate_product.clone();
    while !derivative.is_empty()
        && largest_real_root_is_root_of(&conjugate_product, &derivative)
            .expect("ρ² is a real root of M")
    {
        dominant_multiplicity += 1;
        derivative = u::derivative(&derivative);
    }
    Some(FixedPolynomialDominance {
        conjugate_product,
        dominant_multiplicity,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(a: i64, b: i64) -> G {
        G::new(Q::from_integer(a.into()), Q::from_integer(b.into()))
    }

    fn from_roots(roots: &[G]) -> Vec<G> {
        let mut p = vec![G::one()];
        for root in roots {
            let mut next = vec![G::zero(); p.len() + 1];
            for (i, c) in p.iter().enumerate() {
                next[i] = next[i].subtract(&c.multiply(root));
                next[i + 1] = next[i + 1].add(c);
            }
            p = next;
        }
        p
    }

    #[test]
    fn multiplicities_of_the_largest_conjugate_product() {
        let cases: Vec<(Vec<G>, usize)> = vec![
            (vec![g(2, 0), g(1, 0)], 1),
            (vec![g(1, 0), g(0, 1)], 2),
            (vec![g(1, 0), g(1, 0)], 4),
            (vec![g(0, 0), g(0, 0)], 4),
            (vec![g(3, 4), g(5, 0), g(1, 1)], 2),
            (vec![g(3, 4), g(5, 0), g(-5, 0), g(1, 0)], 3),
            (vec![g(2, 0), g(1, 0), g(1, 0)], 1),
            (vec![g(1, 0), g(-1, 0), g(-1, 0)], 5),
        ];
        for (roots, expected) in cases {
            let dominance = fixed_polynomial_dominance(&from_roots(&roots)).unwrap();
            assert_eq!(dominance.dominant_multiplicity, expected, "{roots:?}");
            assert_eq!(dominance.has_unique_simple_dominant_root(), expected == 1);
        }
        // Rational coefficients: (t - 1/2)(t + 1/2) ties.
        let half = G::new(Q::new(1.into(), 2.into()), Q::zero());
        let tie = from_roots(&[half.clone(), half.scale(&-Q::one())]);
        assert_eq!(
            fixed_polynomial_dominance(&tie)
                .unwrap()
                .dominant_multiplicity,
            2
        );
    }
}
