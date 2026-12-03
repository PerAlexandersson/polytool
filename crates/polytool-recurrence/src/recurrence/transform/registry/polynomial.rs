//! Bivariate polynomial operations and transformation gauges.

use super::*;

// ---------------------------------------------------------------------------
// Bivariate helpers: `[n power][x power]`, zero is the empty vector
// ---------------------------------------------------------------------------

pub(in crate::recurrence::transform) fn bp_trim(coeffs: Vec<Vec<Q>>) -> BivarPoly {
    BivarPoly { coeffs }.normalized()
}

pub(in crate::recurrence::transform) fn bp_from(b: &BivarPoly) -> BivarPoly {
    b.clone().normalized()
}

pub(in crate::recurrence::transform) fn bp_to_bivar(p: BivarPoly) -> BivarPoly {
    BivarPoly::from_coefficients_normalized(p.coeffs)
}

pub(in crate::recurrence::transform) fn bp_is_zero(p: &BivarPoly) -> bool {
    p.is_zero()
}

pub(in crate::recurrence::transform) fn bp_constant(c: Q) -> BivarPoly {
    bp_trim(vec![vec![c]])
}

pub(in crate::recurrence::transform) fn bp_add(a: &BivarPoly, b: &BivarPoly) -> BivarPoly {
    a.add(b).normalized()
}

pub(in crate::recurrence::transform) fn bp_scale(p: &BivarPoly, s: &Q) -> BivarPoly {
    bp_trim(p.coeffs.iter().map(|row| vec_poly::scale(row, s)).collect())
}

pub(in crate::recurrence::transform) fn bp_mul(a: &BivarPoly, b: &BivarPoly) -> BivarPoly {
    if bp_is_zero(a) || bp_is_zero(b) {
        return BivarPoly::default();
    }
    let mut result: Vec<Vec<Q>> = vec![Vec::new(); a.coeffs.len() + b.coeffs.len() - 1];
    for (i, left) in a.coeffs.iter().enumerate() {
        for (j, right) in b.coeffs.iter().enumerate() {
            result[i + j] = vec_poly::add(&result[i + j], &vec_poly::mul(left, right));
        }
    }
    bp_trim(result)
}

pub(in crate::recurrence::transform) fn bp_mul_x(p: &BivarPoly, poly: &[Q]) -> BivarPoly {
    bp_trim(
        p.coeffs
            .iter()
            .map(|row| vec_poly::mul(row, poly))
            .collect(),
    )
}

pub(in crate::recurrence::transform) fn bp_dx(p: &BivarPoly) -> BivarPoly {
    bp_trim(
        p.coeffs
            .iter()
            .map(|row| vec_poly::derivative(row))
            .collect(),
    )
}

/// `c0 + c1 n`.
pub(in crate::recurrence::transform) fn bp_affine_index(c0: Q, c1: Q) -> BivarPoly {
    bp_trim(vec![vec![c0], vec![c1]])
}

pub(in crate::recurrence::transform) fn bp_x_degree(p: &BivarPoly) -> Option<usize> {
    p.coeffs
        .iter()
        .filter_map(|row| vec_poly::degree(row))
        .max()
}

pub(in crate::recurrence::transform) fn bp_div_linear(
    p: &BivarPoly,
    lambda: &[Q],
) -> Option<BivarPoly> {
    let root = -(&lambda[0] / &lambda[1]);
    let inverse_lead = lambda[1].recip();
    p.coeffs
        .iter()
        .map(|row| {
            vec_poly::exact_div_by_t_minus(row, &root)
                .map(|quotient| vec_poly::scale(&quotient, &inverse_lead))
        })
        .collect::<Option<Vec<_>>>()
        .map(bp_trim)
}

pub(super) fn bp_is_constant(p: &BivarPoly) -> Option<Q> {
    if bp_is_zero(p) {
        return None;
    }
    let tail_zero = p.coeffs.iter().enumerate().all(|(i, row)| {
        row.iter()
            .enumerate()
            .all(|(j, c)| (i == 0 && j == 0) || c.is_zero())
    });
    tail_zero.then(|| p.coeffs[0][0].clone())
}

/// `sum c_(i,j) n^i num^j den^(D - j)` with `D` the `x`-degree of `c`.
pub(in crate::recurrence::transform) fn bp_homogenize(
    p: &BivarPoly,
    numerator: &[Q],
    denominator: &[Q],
) -> (BivarPoly, usize) {
    let degree = bp_x_degree(p).unwrap_or(0);
    let numerator_powers = (0..=degree)
        .map(|j| vec_poly::pow(numerator, j))
        .collect::<Vec<_>>();
    let denominator_powers = (0..=degree)
        .map(|j| vec_poly::pow(denominator, j))
        .collect::<Vec<_>>();
    let result = p
        .coeffs
        .iter()
        .map(|row| {
            let mut sum = vec![Q::zero()];
            for (j, coefficient) in row.iter().enumerate() {
                if coefficient.is_zero() {
                    continue;
                }
                let basis = vec_poly::mul(&numerator_powers[j], &denominator_powers[degree - j]);
                sum = vec_poly::add(&sum, &vec_poly::scale(&basis, coefficient));
            }
            sum
        })
        .collect();
    (bp_trim(result), degree)
}

// ---------------------------------------------------------------------------
// Scalar transport
// ---------------------------------------------------------------------------

/// A scalar gauge `Q_n(x) = lambda(x)^(w + h n) P_n(phi(x))` with
/// `phi = num/den`: the linear form `lambda`, the homogenization and the
/// exponents used by the scalar transport (additive terms, clearing and
/// normalization), and the chain rule
/// `P^(k)(phi) = kappa^k lambda^(alpha_k) T_k[Q]`,
/// `alpha_0 = -(w + h n)`, `alpha_(k+1) = alpha_k + sigma`,
/// `T_(k+1) = lambda T_k' + alpha_k lambda' T_k` of the componentwise
/// vector transport (module `transform::vector_transport`).
pub(in crate::recurrence::transform) struct Gauge {
    pub(in crate::recurrence::transform) numerator: Vec<Q>,
    pub(in crate::recurrence::transform) denominator: Vec<Q>,
    /// Exponent of `lambda` contributed by `den^D`: 1 for Möbius (`den = lambda`), 0 otherwise.
    pub(in crate::recurrence::transform) tau: i64,
    pub(in crate::recurrence::transform) lambda: [Q; 2],
    pub(in crate::recurrence::transform) weight_constant: i64,
    pub(in crate::recurrence::transform) step: i64,
    pub(in crate::recurrence::transform) sigma: i64,
    pub(in crate::recurrence::transform) kappa: Q,
}

impl Gauge {
    pub(in crate::recurrence::transform) fn monomial(power: i64) -> Self {
        Self {
            numerator: vec![q(0), q(1)],
            denominator: vec![q(1)],
            tau: 0,
            lambda: [q(0), q(1)],
            weight_constant: power,
            step: 0,
            sigma: -1,
            kappa: q(1),
        }
    }

    pub(in crate::recurrence::transform) fn mobius(
        a: Q,
        b: Q,
        c: Q,
        e: Q,
        weight_constant: i64,
        step: i64,
    ) -> Self {
        let delta = &a * &e - &b * &c;
        Self {
            numerator: vec_poly::trim(&[b, a]),
            denominator: vec_poly::trim(&[e.clone(), c.clone()]),
            tau: 1,
            lambda: [e, c],
            weight_constant,
            step,
            sigma: 1,
            kappa: delta.recip(),
        }
    }

    pub(in crate::recurrence::transform) fn lambda_is_constant(&self) -> bool {
        self.lambda[1].is_zero()
    }
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(in crate::recurrence::transform) enum PieceKey {
    Lhs,
    Term {
        offset: usize,
        derivative: usize,
        alternating: bool,
    },
    Inhomogeneous,
}

pub(in crate::recurrence::transform) fn checked(value: Option<i64>) -> Result<i64, TransformError> {
    value.ok_or_else(|| TransformError::Limit("exponent overflow".into()))
}
