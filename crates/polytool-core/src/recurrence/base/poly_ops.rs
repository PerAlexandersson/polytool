//! Exact univariate and bivariate coefficient-vector helpers shared by the
//! recurrence finders, verifiers and generators.

use super::*;
use exact_algebra::rational::{add_big_rationals, multiply_big_rationals, subtract_big_rationals};
use num_integer::Integer;
use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

/// Convert an `i64` coefficient vector to exact rational coefficients.
pub(super) fn i64_poly_to_rational(coeffs: &[i64]) -> Vec<BigRational> {
    coeffs
        .iter()
        .map(|&c| BigRational::from_integer(BigInt::from(c)))
        .collect()
}

#[doc(hidden)]
pub fn i64_polys_to_rational(polys: &[Vec<i64>]) -> Vec<Vec<BigRational>> {
    polys.iter().map(|p| i64_poly_to_rational(p)).collect()
}

#[doc(hidden)]
pub fn rational_zero_poly() -> Vec<BigRational> {
    vec![BigRational::zero()]
}

/// d-th derivative of a polynomial given as a rational coefficient vector.
#[doc(hidden)]
pub fn poly_nth_derivative_rational(coeffs: &[BigRational], d: usize) -> Vec<BigRational> {
    let mut result = coeffs.to_vec();
    for _ in 0..d {
        result = poly_derivative_once_rational(&result);
    }
    if result.is_empty() {
        rational_zero_poly()
    } else {
        result
    }
}

#[doc(hidden)]
pub fn poly_derivative_once_rational(coeffs: &[BigRational]) -> Vec<BigRational> {
    if coeffs.len() <= 1 {
        return rational_zero_poly();
    }
    coeffs[1..]
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let factor = BigInt::from(i + 1);
            if c.denom().is_one() {
                BigRational::from_integer(c.numer() * factor)
            } else if factor.is_one() {
                c.clone()
            } else {
                exact_algebra::rational::reduced_big_rational(c.numer() * factor, c.denom().clone())
            }
        })
        .collect()
}

/// Coefficient of t^k (0 when k is out of range).
#[doc(hidden)]
pub fn poly_coeff_rational(coeffs: &[BigRational], k: usize) -> BigRational {
    if k < coeffs.len() {
        coeffs[k].clone()
    } else {
        BigRational::zero()
    }
}

#[doc(hidden)]
pub fn poly_coeff_nonzero_rational(coeffs: &[BigRational], k: usize) -> bool {
    coeffs.get(k).is_some_and(|coeff| !coeff.is_zero())
}

/// Degree of a polynomial (returns 0 for the zero polynomial).
#[doc(hidden)]
pub fn poly_degree_rational(coeffs: &[BigRational]) -> usize {
    crate::vec_poly::degree(coeffs).unwrap_or(0)
}

pub(super) fn trim_poly_rational(mut coeffs: Vec<BigRational>) -> Vec<BigRational> {
    crate::vec_poly::trim_in_place(&mut coeffs);
    coeffs
}

#[doc(hidden)]
pub fn poly_is_zero_rational(coeffs: &[BigRational]) -> bool {
    coeffs.iter().all(|c| c.is_zero())
}

#[doc(hidden)]
pub fn poly_add_scaled_assign(
    target: &mut Vec<BigRational>,
    source: &[BigRational],
    scale: &BigRational,
) {
    if scale.is_zero() || poly_is_zero_rational(source) {
        return;
    }
    if target.len() < source.len() {
        target.resize(source.len(), BigRational::zero());
    }
    for (idx, coeff) in source.iter().enumerate() {
        if !coeff.is_zero() {
            target[idx] = add_big_rationals(&target[idx], &multiply_big_rationals(coeff, scale));
        }
    }
}

pub(super) fn poly_add_signed_assign(
    target: &mut Vec<BigRational>,
    source: &[BigRational],
    subtract: bool,
) {
    if poly_is_zero_rational(source) {
        return;
    }
    if target.len() < source.len() {
        target.resize(source.len(), BigRational::zero());
    }
    for (idx, coeff) in source.iter().enumerate() {
        if coeff.is_zero() {
            continue;
        }
        if subtract {
            target[idx] = subtract_big_rationals(&target[idx], coeff);
        } else {
            target[idx] = add_big_rationals(&target[idx], coeff);
        }
    }
}

pub(super) fn poly_add_bivar_eval_signed_assign(
    target: &mut Vec<BigRational>,
    poly: &BivarPoly,
    n_powers: &[BigRational],
    subtract: bool,
) {
    let width = poly.coeffs.iter().map(Vec::len).max().unwrap_or(0);
    if width == 0 {
        return;
    }
    if target.len() < width {
        target.resize(width, BigRational::zero());
    }
    for (i, row) in poly.coeffs.iter().enumerate() {
        let n_power = n_powers
            .get(i)
            .expect("bivariate evaluation requires enough powers of n");
        if n_power.is_zero() {
            continue;
        }
        for (j, coeff) in row.iter().enumerate() {
            if coeff.is_zero() {
                continue;
            }
            let value = multiply_big_rationals(coeff, n_power);
            if subtract {
                target[j] = subtract_big_rationals(&target[j], &value);
            } else {
                target[j] = add_big_rationals(&target[j], &value);
            }
        }
    }
}

pub(super) fn poly_add_bivar_eval_times_poly_signed_assign(
    target: &mut Vec<BigRational>,
    coeff_poly: &BivarPoly,
    n_powers: &[BigRational],
    source: &[BigRational],
    subtract: bool,
) {
    if poly_is_zero_rational(source) {
        return;
    }
    let width = coeff_poly.coeffs.iter().map(Vec::len).max().unwrap_or(0);
    if width == 0 {
        return;
    }
    let needed_len = width + source.len() - 1;
    if target.len() < needed_len {
        target.resize(needed_len, BigRational::zero());
    }

    for (i, row) in coeff_poly.coeffs.iter().enumerate() {
        let n_power = n_powers
            .get(i)
            .expect("bivariate evaluation requires enough powers of n");
        if n_power.is_zero() {
            continue;
        }
        for (j, coeff) in row.iter().enumerate() {
            if coeff.is_zero() {
                continue;
            }
            let scale = multiply_big_rationals(coeff, n_power);
            if scale.is_zero() {
                continue;
            }
            for (k, source_coeff) in source.iter().enumerate() {
                if source_coeff.is_zero() {
                    continue;
                }
                let value = multiply_big_rationals(&scale, source_coeff);
                if subtract {
                    target[j + k] = subtract_big_rationals(&target[j + k], &value);
                } else {
                    target[j + k] = add_big_rationals(&target[j + k], &value);
                }
            }
        }
    }
}

#[doc(hidden)]
pub fn poly_mul_rational(lhs: &[BigRational], rhs: &[BigRational]) -> Vec<BigRational> {
    if poly_is_zero_rational(lhs) || poly_is_zero_rational(rhs) {
        return rational_zero_poly();
    }
    let mut result = vec![BigRational::zero(); lhs.len() + rhs.len() - 1];
    for (i, a) in lhs.iter().enumerate() {
        if a.is_zero() {
            continue;
        }
        for (j, b) in rhs.iter().enumerate() {
            if !b.is_zero() {
                result[i + j] = add_big_rationals(&result[i + j], &multiply_big_rationals(a, b));
            }
        }
    }
    trim_poly_rational(result)
}

pub(super) fn poly_div_exact_rational(
    numerator: &[BigRational],
    denominator: &[BigRational],
) -> Result<Vec<BigRational>, RecurrenceEvaluationError> {
    let denominator = trim_poly_rational(denominator.to_vec());
    if poly_is_zero_rational(&denominator) {
        return Err(RecurrenceEvaluationError::ZeroDenominator);
    }

    let mut remainder = trim_poly_rational(numerator.to_vec());
    if poly_is_zero_rational(&remainder) {
        return Ok(rational_zero_poly());
    }

    let denom_deg = poly_degree_rational(&denominator);
    let denom_lc = denominator[denom_deg].clone();
    let mut quotient =
        vec![BigRational::zero(); poly_degree_rational(&remainder).saturating_sub(denom_deg) + 1];

    while !poly_is_zero_rational(&remainder) && poly_degree_rational(&remainder) >= denom_deg {
        let rem_deg = poly_degree_rational(&remainder);
        let shift = rem_deg - denom_deg;
        let factor = exact_algebra::rational::divide_big_rationals(&remainder[rem_deg], &denom_lc);
        quotient[shift] = add_big_rationals(&quotient[shift], &factor);
        for (idx, denom_coeff) in denominator.iter().enumerate().take(denom_deg + 1) {
            let target = idx + shift;
            remainder[target] = subtract_big_rationals(
                &remainder[target],
                &multiply_big_rationals(&factor, denom_coeff),
            );
        }
        remainder = trim_poly_rational(remainder);
    }

    if poly_is_zero_rational(&remainder) {
        Ok(trim_poly_rational(quotient))
    } else {
        Err(RecurrenceEvaluationError::NonPolynomialQuotient)
    }
}

#[doc(hidden)]
pub fn bivar_eval_n(poly: &BivarPoly, n: usize) -> Vec<BigRational> {
    bivar_eval_n_with_powers(poly, &rational_index_powers(n, bivar_n_degree(poly)))
}

fn bivar_eval_n_with_powers(poly: &BivarPoly, n_powers: &[BigRational]) -> Vec<BigRational> {
    let width = poly.coeffs.iter().map(Vec::len).max().unwrap_or(0);
    if width == 0 {
        return rational_zero_poly();
    }
    let mut result = vec![BigRational::zero(); width];
    for (i, row) in poly.coeffs.iter().enumerate() {
        let n_power = n_powers
            .get(i)
            .expect("bivariate evaluation requires enough powers of n");
        for (j, coeff) in row.iter().enumerate() {
            if !coeff.is_zero() {
                result[j] = add_big_rationals(&result[j], &multiply_big_rationals(coeff, n_power));
            }
        }
    }
    trim_poly_rational(result)
}

fn bivar_n_degree(poly: &BivarPoly) -> usize {
    poly.coeffs.len().saturating_sub(1)
}

pub(super) fn recurrence_n_degree(rec: &Recurrence) -> usize {
    let mut degree = rec.denominator.as_ref().map_or(0, bivar_n_degree);
    for term in &rec.terms {
        degree = degree.max(bivar_n_degree(&term.coeff));
    }
    if let Some(inhomogeneous) = &rec.inhomogeneous {
        degree = degree.max(bivar_n_degree(inhomogeneous));
    }
    degree
}

// ---------------------------------------------------------------------------
// Integer polynomials over one common denominator
// ---------------------------------------------------------------------------

/// Remove trailing zero coefficients (the zero polynomial becomes empty).
fn strip_integer_poly(coeffs: &mut Vec<BigInt>) {
    while coeffs.last().is_some_and(Zero::is_zero) {
        coeffs.pop();
    }
}

/// A rational polynomial stored as integer numerators over one positive
/// denominator, `numerators[i] / denominator` being the coefficient of `t^i`.
///
/// Canonical form: `numerators` has no trailing zeros (the zero polynomial is
/// empty), `denominator > 0`, and the gcd of `denominator` with every
/// numerator is one, so the denominator is the least common multiple of the
/// reduced coefficient denominators (one for an integral polynomial).
#[derive(Debug, Clone, PartialEq, Eq)]
#[doc(hidden)]
pub struct IntegerRowPolynomial {
    numerators: Vec<BigInt>,
    denominator: BigInt,
}

impl IntegerRowPolynomial {
    /// Clear the denominators of a rational coefficient vector.
    #[doc(hidden)]
    pub fn from_rational(coeffs: &[BigRational]) -> Self {
        let mut denominator = exact_algebra::rational::least_common_denominator(coeffs);
        let mut numerators: Vec<BigInt> = if denominator.is_one() {
            coeffs.iter().map(|coeff| coeff.numer().clone()).collect()
        } else {
            coeffs
                .iter()
                .map(|coeff| {
                    if coeff.is_zero() {
                        BigInt::zero()
                    } else {
                        coeff.numer() * (&denominator / coeff.denom())
                    }
                })
                .collect()
        };
        strip_integer_poly(&mut numerators);
        if numerators.is_empty() {
            denominator = BigInt::one();
        }
        Self {
            numerators,
            denominator,
        }
    }

    /// The canonical form of `numerators / denominator` (`denominator != 0`).
    #[doc(hidden)]
    pub fn from_scaled(mut numerators: Vec<BigInt>, mut denominator: BigInt) -> Self {
        debug_assert!(!denominator.is_zero());
        strip_integer_poly(&mut numerators);
        if numerators.is_empty() {
            return Self {
                numerators,
                denominator: BigInt::one(),
            };
        }
        if denominator.is_negative() {
            denominator = -denominator;
            for coeff in &mut numerators {
                *coeff = -std::mem::take(coeff);
            }
        }
        if !denominator.is_one() {
            let mut common = denominator.clone();
            for coeff in &numerators {
                if common.is_one() {
                    break;
                }
                if !coeff.is_zero() {
                    common = exact_algebra::rational::gcd_bigint(&common, coeff);
                }
            }
            if !common.is_one() {
                for coeff in &mut numerators {
                    *coeff = &*coeff / &common;
                }
                denominator /= common;
            }
        }
        Self {
            numerators,
            denominator,
        }
    }

    /// Integer numerators, without trailing zeros.
    #[doc(hidden)]
    pub fn numerators(&self) -> &[BigInt] {
        &self.numerators
    }

    /// The positive common denominator.
    #[doc(hidden)]
    pub fn denominator(&self) -> &BigInt {
        &self.denominator
    }

    /// Reduced rational coefficients, trimmed with `[0]` for the zero
    /// polynomial (the form of [`trim_poly_rational`]).
    #[doc(hidden)]
    pub fn to_rational(&self) -> Vec<BigRational> {
        if self.numerators.is_empty() {
            return rational_zero_poly();
        }
        if self.denominator.is_one() {
            return self
                .numerators
                .iter()
                .map(|coeff| BigRational::from_integer(coeff.clone()))
                .collect();
        }
        self.numerators
            .iter()
            .map(|coeff| {
                if coeff.is_zero() {
                    BigRational::zero()
                } else {
                    exact_algebra::rational::reduced_big_rational(
                        coeff.clone(),
                        self.denominator.clone(),
                    )
                }
            })
            .collect()
    }
}

/// The `d`-th derivative of an integer polynomial (stripped; empty for zero).
#[doc(hidden)]
pub fn integer_poly_nth_derivative(coeffs: &[BigInt], d: usize) -> Vec<BigInt> {
    if d == 0 {
        return coeffs.to_vec();
    }
    if coeffs.len() <= d {
        return Vec::new();
    }
    let mut result: Vec<BigInt> = coeffs[d..]
        .iter()
        .enumerate()
        .map(|(i, coeff)| {
            if coeff.is_zero() {
                return BigInt::zero();
            }
            // (i + d)! / i! as a product of machine words.
            let mut value = coeff.clone();
            let mut factor: u64 = 1;
            for k in 1..=d {
                let next = (i + k) as u64;
                match factor.checked_mul(next) {
                    Some(product) => factor = product,
                    None => {
                        value *= factor;
                        factor = next;
                    }
                }
            }
            if factor != 1 {
                value *= factor;
            }
            value
        })
        .collect();
    strip_integer_poly(&mut result);
    result
}

/// A bivariate polynomial `coeffs / denominator` in `(n, t)` with integer
/// `coeffs[i][j]` (the coefficient of `n^i t^j`) and a positive denominator.
#[derive(Debug, Clone)]
#[doc(hidden)]
pub struct ClearedBivariatePolynomial {
    coeffs: Vec<Vec<BigInt>>,
    denominator: BigInt,
}

impl ClearedBivariatePolynomial {
    /// Clear all denominators of `poly` at once.
    #[doc(hidden)]
    pub fn from_bivariate(poly: &BivarPoly) -> Self {
        let mut denominator = BigInt::one();
        for coeff in poly.coeffs.iter().flatten() {
            if !coeff.denom().is_one() && !coeff.is_zero() {
                denominator = denominator.lcm(coeff.denom());
            }
        }
        let coeffs = poly
            .coeffs
            .iter()
            .map(|row| {
                let mut row: Vec<BigInt> = row
                    .iter()
                    .map(|coeff| {
                        if coeff.is_zero() {
                            BigInt::zero()
                        } else if denominator.is_one() {
                            coeff.numer().clone()
                        } else {
                            coeff.numer() * (&denominator / coeff.denom())
                        }
                    })
                    .collect();
                strip_integer_poly(&mut row);
                row
            })
            .collect();
        Self {
            coeffs,
            denominator,
        }
    }

    /// Largest power of `n` stored.
    #[doc(hidden)]
    pub fn n_degree(&self) -> usize {
        self.coeffs.len().saturating_sub(1)
    }

    /// The positive denominator.
    #[doc(hidden)]
    pub fn denominator(&self) -> &BigInt {
        &self.denominator
    }

    /// Integer numerator polynomial in `t` at a fixed index, given the powers
    /// `n^0, n^1, ...` (stripped; empty for zero).
    #[doc(hidden)]
    pub fn evaluate_numerator(&self, n_powers: &[BigInt]) -> Vec<BigInt> {
        let width = self.coeffs.iter().map(Vec::len).max().unwrap_or(0);
        let mut result = vec![BigInt::zero(); width];
        for (row, n_power) in self.coeffs.iter().zip(n_powers) {
            if n_power.is_zero() {
                continue;
            }
            for (target, coeff) in result.iter_mut().zip(row) {
                if !coeff.is_zero() {
                    if n_power.is_one() {
                        *target += coeff;
                    } else {
                        *target += coeff * n_power;
                    }
                }
            }
        }
        strip_integer_poly(&mut result);
        result
    }
}

/// The powers `n^0, ..., n^max_power` as integers.
#[doc(hidden)]
pub fn integer_index_powers(n: usize, max_power: usize) -> Vec<BigInt> {
    let base = BigInt::from(n);
    let mut powers = Vec::with_capacity(max_power + 1);
    let mut current = BigInt::one();
    for _ in 0..max_power {
        let next = &current * &base;
        powers.push(current);
        current = next;
    }
    powers.push(current);
    powers
}

/// Exact division in `Q[t]` of integer polynomials.
///
/// `numerator` and the nonzero `divisor` are stripped integer coefficient
/// vectors.  Returns `(quotient, scale)` with integer `quotient`, positive
/// `scale` and `scale * numerator = quotient * divisor`, or `None` when the
/// divisor does not divide the numerator over the rationals.  The long
/// division stays in the integers: the partial remainder and quotient are
/// multiplied by the smallest factor that makes the next leading-coefficient
/// division exact, so a divisor with leading coefficient `±1` never scales.
#[doc(hidden)]
pub fn integer_poly_divide_over_rationals(
    numerator: &[BigInt],
    divisor: &[BigInt],
) -> Option<(Vec<BigInt>, BigInt)> {
    debug_assert!(divisor.last().is_some_and(|lead| !lead.is_zero()));
    let mut scale = BigInt::one();
    if numerator.is_empty() {
        return Some((Vec::new(), scale));
    }
    if numerator.len() < divisor.len() {
        return None;
    }
    let divisor_degree = divisor.len() - 1;
    let lead = &divisor[divisor_degree];
    let mut remainder = numerator.to_vec();
    let mut quotient = vec![BigInt::zero(); remainder.len() - divisor_degree];
    for top in (divisor_degree..remainder.len()).rev() {
        if remainder[top].is_zero() {
            continue;
        }
        let shift = top - divisor_degree;
        let (mut factor, rest) = remainder[top].div_rem(lead);
        if !rest.is_zero() {
            let multiplier = (lead / remainder[top].gcd(lead)).abs();
            for coeff in &mut remainder[..=top] {
                *coeff *= &multiplier;
            }
            for coeff in &mut quotient[shift + 1..] {
                *coeff *= &multiplier;
            }
            scale *= &multiplier;
            factor = &remainder[top] / lead;
        }
        for (target, divisor_coeff) in remainder[shift..top].iter_mut().zip(divisor) {
            if !divisor_coeff.is_zero() {
                *target -= &factor * divisor_coeff;
            }
        }
        remainder[top] = BigInt::zero();
        quotient[shift] = factor;
    }
    if remainder.iter().all(Zero::is_zero) {
        strip_integer_poly(&mut quotient);
        Some((quotient, scale))
    } else {
        None
    }
}

/// `[1, n, n^2, ..., n^max_power]` as exact rationals.
#[doc(hidden)]
pub fn rational_index_powers(n: usize, max_power: usize) -> Vec<BigRational> {
    let base = BigInt::from(n);
    let mut powers = Vec::with_capacity(max_power + 1);
    let mut current = BigInt::one();
    for _ in 0..=max_power {
        powers.push(BigRational::from_integer(current.clone()));
        current *= &base;
    }
    powers
}

/// The derivatives `P, P', ..., P^(max_diff_deg)` of every row.
#[doc(hidden)]
pub fn rational_derivatives_up_to(
    polys: &[Vec<BigRational>],
    max_diff_deg: usize,
) -> Vec<Vec<Vec<BigRational>>> {
    polys
        .iter()
        .map(|p| {
            let mut derivatives = Vec::with_capacity(max_diff_deg + 1);
            derivatives.push(p.clone());
            for d in 1..=max_diff_deg {
                let next = poly_derivative_once_rational(&derivatives[d - 1]);
                derivatives.push(next);
            }
            derivatives
        })
        .collect()
}
