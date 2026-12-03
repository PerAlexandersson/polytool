//! Polynomial Schur–Cohn matrices and their leading principal minors.
//!
//! For `f(t) = Σ_{j=0}^n c_j t^j` with `c_n ≠ 0` and `r > 0`, put
//! `q_r(z) = f(rz)`. The Hermitian Schur–Cohn matrix `H(r)` of `q_r` is
//! positive definite exactly when every root of `f` has modulus `< r`. With
//! `R = r²`,
//!
//! ```text
//! G_ij(R) = Σ_{ℓ=0}^{min(i,j)} [ conj(c_{n-i+ℓ}) c_{n-j+ℓ} R^{n+ℓ}
//!                               - c_{i-ℓ} conj(c_{j-ℓ}) R^{i+j-ℓ} ]
//! ```
//!
//! satisfies `G(R) = diag(r^i) H(r) diag(r^i)`, so the leading minors are
//! `D_k(R) = det G_k(R) / R^{k(k-1)/2}`, polynomials of degree `kn` in `R`
//! with leading coefficient `|c_n|^{2k}`. The full determinant is
//! `D_n(R) = Π_{i,j} (R - λ_i conj(λ_j))` times `|c_n|^{2n}`.
//!
//! The minors are computed in one unpivoted fraction-free (Bareiss) run with
//! `R` kept as an indeterminate; every division is an exact polynomial
//! division checked to leave no remainder, so the identities survive every
//! later specialization, including points where a pivot vanishes.
//!
//! The first-order variant uses `L(R) = 2R G'(R) − JG(R) − G(R)J` with
//! `J = diag(0, …, n−1)` and returns the `ε`-coefficients `E_{k,j}` of
//! `det(G_k + εL_k) / R^{k(k-1)/2}`.

use super::complex::SparseGaussianPolynomial as Gp;
use super::polynomial::SparseIntegerPolynomial as P;
use super::{ConstructionError, ConstructionLimits};
use num_bigint::BigInt;

/// Variable slots used by the Schur constructions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SchurVariables {
    /// Slot of the squared radius `R`.
    pub squared_radius: usize,
    /// Slot of the perturbation `ε` (first-order variant only).
    pub perturbation: usize,
}

/// The polynomial Schur matrix `G(R)` (order `n = deg f`).
///
/// `coefficients` are ascending; the last one must be nonzero as a
/// polynomial. It must not involve the squared-radius slot.
pub fn schur_matrix(coefficients: &[Gp], squared_radius: usize) -> Vec<Vec<Gp>> {
    let n = coefficients.len() - 1;
    let mut matrix = vec![vec![Gp::zero(); n]; n];
    for i in 0..n {
        for j in i..n {
            let mut entry = Gp::zero();
            for l in 0..=i.min(j) {
                let high = coefficients[n - i + l]
                    .conjugate()
                    .multiply(&coefficients[n - j + l])
                    .multiply_by_variable_power(squared_radius, (n + l) as u32);
                let low = coefficients[i - l]
                    .multiply(&coefficients[j - l].conjugate())
                    .multiply_by_variable_power(squared_radius, (i + j - l) as u32);
                entry = entry.add(&high).subtract(&low);
            }
            if i != j {
                matrix[j][i] = entry.conjugate();
            }
            matrix[i][j] = entry;
        }
    }
    matrix
}

/// Leading principal minors of a Hermitian polynomial matrix by unpivoted
/// Bareiss elimination, using Hermitian symmetry.
///
/// Returns `det` of each leading `k × k` block, `k = 1, …, order`.
pub fn hermitian_leading_minors(
    mut matrix: Vec<Vec<Gp>>,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<Vec<P>, ConstructionError> {
    let n = matrix.len();
    let mut minors = Vec::with_capacity(n);
    let mut previous = P::one();
    for k in 0..n {
        if expired() {
            return Err(ConstructionError::TimeLimitExceeded);
        }
        let pivot = matrix[k][k].clone();
        if !pivot.imaginary.is_zero() {
            return Err(ConstructionError::NonHermitianPivot { size: k + 1 });
        }
        let pivot = pivot.real;
        limits.check(&pivot)?;
        minors.push(pivot.clone());
        if k + 1 == n {
            break;
        }
        if pivot.is_zero() {
            return Err(ConstructionError::SingularLeadingMinor { size: k + 1 });
        }
        for i in k + 1..n {
            for j in i..n {
                if expired() {
                    return Err(ConstructionError::TimeLimitExceeded);
                }
                let numerator = matrix[i][j]
                    .multiply_real(&pivot)
                    .subtract(&matrix[i][k].multiply(&matrix[k][j]));
                let entry = numerator
                    .divide_exact_by_real(&previous)
                    .ok_or(ConstructionError::InexactDivision)?;
                limits.check(&entry.real)?;
                limits.check(&entry.imaginary)?;
                if i != j {
                    matrix[j][i] = entry.conjugate();
                }
                matrix[i][j] = entry;
            }
        }
        previous = pivot;
    }
    Ok(minors)
}

/// Radial leading minors `D_1(R), …, D_n(R)` of `f`.
pub fn radial_leading_minors(
    coefficients: &[Gp],
    variables: SchurVariables,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<Vec<P>, ConstructionError> {
    let matrix = schur_matrix(coefficients, variables.squared_radius);
    let minors = hermitian_leading_minors(matrix, limits, expired)?;
    remove_radial_monomials(minors, variables.squared_radius)
}

/// First-order coefficient rows `E_{k,0}, …, E_{k,k}` for `k = 1, …, n`.
pub fn first_order_minor_rows(
    coefficients: &[Gp],
    variables: SchurVariables,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<Vec<Vec<P>>, ConstructionError> {
    let r = variables.squared_radius;
    let g = schur_matrix(coefficients, r);
    let n = g.len();
    let mut perturbed = vec![vec![Gp::zero(); n]; n];
    for i in 0..n {
        for j in 0..n {
            let derivative_term = g[i][j]
                .derivative(r)
                .multiply_by_variable_power(r, 1)
                .scale(&BigInt::from(2));
            let l = derivative_term.subtract(&g[i][j].scale(&BigInt::from(i + j)));
            perturbed[i][j] = g[i][j].add(&l.multiply_by_variable_power(variables.perturbation, 1));
        }
    }
    let minors = hermitian_leading_minors(perturbed, limits, expired)?;
    let minors = remove_radial_monomials(minors, r)?;
    Ok(minors
        .into_iter()
        .enumerate()
        .map(|(index, minor)| {
            let mut row = minor.coefficients_in(variables.perturbation);
            row.resize(index + 2, P::zero());
            row
        })
        .collect())
}

fn remove_radial_monomials(minors: Vec<P>, r: usize) -> Result<Vec<P>, ConstructionError> {
    minors
        .into_iter()
        .enumerate()
        .map(|(index, minor)| {
            let k = index as u32 + 1;
            minor
                .divide_exact(&P::variable_power(r, k * (k - 1) / 2))
                .ok_or(ConstructionError::InexactDivision)
        })
        .collect()
}
