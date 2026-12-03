use num_bigint::BigInt;
use num_traits::{One, Zero};

use super::arithmetic::{
    add_q, derivative_q, div_rem_q, exact_div_q, monic_q, mul_q, scale_q, sub_q, trim_q, Q,
};
use super::univariate::factor_rational;
use super::{MonicBivariateFactor, PolynomialFactorizationError};
use crate::numeric::binomial_bigint;
use crate::{vec_poly, Polynomial};
use exact_algebra::integer_polynomial::rational_gcd;

use crate::recurrence::BivarPoly;
type Series = Vec<Vec<Q>>;

pub(super) fn factor(
    coefficients: &[Vec<Q>],
    budget: usize,
) -> Result<Vec<MonicBivariateFactor>, PolynomialFactorizationError> {
    let input = normalize_input(coefficients)?.coeffs;
    if input.len() == 1 {
        return Ok(Vec::new());
    }
    let radical = squarefree_part_in_first_variable(&input)?.coeffs;
    if radical.len() == input.len() {
        return factor_squarefree(&input, budget);
    }
    let mut remaining = input;
    let mut factors = Vec::new();
    for factor in factor_squarefree(&radical, budget)? {
        let mut multiplicity = 0;
        loop {
            let (quotient, remainder) = bivariate_div_rem(&remaining, &factor.coefficients);
            if !remainder.coeffs.is_empty() {
                break;
            }
            remaining = quotient.coeffs;
            multiplicity += 1;
        }
        factors.push(MonicBivariateFactor {
            coefficients: factor.coefficients,
            multiplicity,
        });
    }
    // The interpolated radical is a true divisor; if it missed a factor (all
    // sampled points degenerate), the cofactor is not 1 and the input is
    // reported as unsupported rather than factored incompletely.
    if remaining != [vec![Q::one()]] || factors.iter().any(|factor| factor.multiplicity == 0) {
        return Err(PolynomialFactorizationError::NoGoodSpecialization);
    }
    Ok(factors)
}

/// The monic squarefree part of `input` in its first variable, `input`
/// divided by `gcd(input, d input / ds)` over `Q(x)`.
///
/// For all but finitely many `x0`, the radical of `input(s, x0)` has the
/// largest degree and equals the specialization of the radical, whose
/// coefficients lie in `Q[x]` (a monic divisor of a monic polynomial over the
/// integrally closed `Q[x]`) with `x`-degree at most that of `input`.  The
/// radical is interpolated from such points and checked to divide `input`.
fn squarefree_part_in_first_variable(
    input: &[Vec<Q>],
) -> Result<BivarPoly, PolynomialFactorizationError> {
    let x_degree = input
        .iter()
        .map(|row| row.len().saturating_sub(1))
        .max()
        .unwrap_or(0);
    let needed = x_degree + 1;
    let mut best_degree = 0;
    let mut samples: Vec<(Q, Vec<Q>)> = Vec::new();
    for point in specialization_points().take(2 * needed + 16) {
        let value = evaluate_at_x(input, &point);
        let common = rational_gcd(&value, &derivative_q(&value));
        let radical = monic_q(&exact_div_q(&value, &common));
        let degree = radical.len() - 1;
        if degree > best_degree {
            best_degree = degree;
            samples.clear();
        }
        if degree == best_degree {
            samples.push((Q::from_integer(point), radical));
        }
    }
    if samples.len() < needed {
        return Err(PolynomialFactorizationError::NoGoodSpecialization);
    }
    samples.truncate(needed);
    let points = samples
        .iter()
        .map(|(point, _)| point.clone())
        .collect::<Vec<_>>();
    let radical = (0..=best_degree)
        .map(|s_degree| {
            let values = samples
                .iter()
                .map(|(_, radical)| radical.get(s_degree).cloned().unwrap_or_else(Q::zero))
                .collect::<Vec<_>>();
            trim_q(
                Polynomial::lagrange_interpolation(&points, &values)
                    .coeffs()
                    .to_vec(),
            )
        })
        .collect::<Vec<_>>();
    if !bivariate_div_rem(input, &radical).1.coeffs.is_empty() {
        return Err(PolynomialFactorizationError::NoGoodSpecialization);
    }
    Ok(BivarPoly { coeffs: radical })
}

/// Factor a monic, squarefree-in-`s` bivariate polynomial.
fn factor_squarefree(
    input: &[Vec<Q>],
    budget: usize,
) -> Result<Vec<MonicBivariateFactor>, PolynomialFactorizationError> {
    let input = input.to_vec();
    let x_degree = input
        .iter()
        .map(|row| row.len().saturating_sub(1))
        .max()
        .unwrap_or(0);
    let mut selected_specialization = None;
    for specialization in specialization_points().take(64) {
        let value = evaluate_at_x(&input, &specialization);
        let factorization = factor_rational(&value, budget)?;
        if factorization
            .factors
            .iter()
            .any(|(_, multiplicity)| *multiplicity != 1)
        {
            continue;
        }
        selected_specialization = Some((specialization, factorization));
        break;
    }
    let (x0, factorization) =
        selected_specialization.ok_or(PolynomialFactorizationError::NoGoodSpecialization)?;
    let base_factors = factorization
        .factors
        .iter()
        .map(|(factor, _)| {
            let leading = factor
                .last()
                .expect("nonconstant univariate factor")
                .clone();
            factor
                .iter()
                .map(|coefficient| Q::new(coefficient.clone(), leading.clone()))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let target = shifted_target(&input, &x0, x_degree);
    let lifted = lift_factorization(&base_factors, &target, x_degree);
    recombine(&input, &lifted, &x0, x_degree, budget)
}

fn normalize_input(coefficients: &[Vec<Q>]) -> Result<BivarPoly, PolynomialFactorizationError> {
    let result = BivarPoly {
        coeffs: coefficients.to_vec(),
    }
    .normalized();
    if result.coeffs.is_empty() {
        return Err(PolynomialFactorizationError::ZeroPolynomial);
    }
    if result.coeffs.last() != Some(&vec![Q::one()]) {
        return Err(PolynomialFactorizationError::NotMonicInFirstVariable);
    }
    Ok(result)
}

fn specialization_points() -> impl Iterator<Item = BigInt> {
    std::iter::once(BigInt::zero()).chain((1usize..).flat_map(|magnitude| {
        let magnitude = BigInt::from(magnitude);
        [magnitude.clone(), -magnitude].into_iter()
    }))
}

fn evaluate_at_x(input: &[Vec<Q>], x: &BigInt) -> Vec<Q> {
    let x = Q::from_integer(x.clone());
    input
        .iter()
        .map(|row| vec_poly::evaluate(row, &x))
        .collect()
}

fn shifted_target(input: &[Vec<Q>], x0: &BigInt, degree: usize) -> Vec<Vec<Q>> {
    let x0 = Q::from_integer(x0.clone());
    let mut target = vec![Vec::new(); degree + 1];
    for (s_degree, row) in input.iter().enumerate() {
        for (t_degree, target_row) in target.iter_mut().enumerate().take(degree + 1) {
            let coefficient = row
                .iter()
                .enumerate()
                .skip(t_degree)
                .map(|(x_degree, value)| {
                    value
                        * binomial_bigint(x_degree, t_degree)
                        * x0.clone().pow((x_degree - t_degree) as i32)
                })
                .fold(Q::zero(), |sum, value| sum + value);
            if !coefficient.is_zero() {
                if target_row.len() <= s_degree {
                    target_row.resize(s_degree + 1, Q::zero());
                }
                target_row[s_degree] = coefficient;
            }
        }
    }
    target.into_iter().map(trim_q).collect()
}

fn inverse_mod_q(value: &[Q], modulus: &[Q]) -> Vec<Q> {
    let mut old_r = trim_q(value.to_vec());
    let mut r = trim_q(modulus.to_vec());
    let mut old_s = vec![Q::one()];
    let mut s = Vec::new();
    while !r.is_empty() {
        let (quotient, remainder) = div_rem_q(&old_r, &r);
        old_r = r;
        r = remainder;
        let next_s = sub_q(&old_s, &mul_q(&quotient, &s));
        old_s = s;
        s = next_s;
    }
    assert_eq!(old_r.len(), 1, "specialized factors are not coprime");
    scale_q(&old_s, &(Q::one() / &old_r[0]))
}

fn remainder_mod_q(value: &[Q], modulus: &[Q]) -> Vec<Q> {
    div_rem_q(value, modulus).1
}

fn series_product_coefficient(factors: &[Series], degree: usize) -> Vec<Q> {
    let mut result = vec![Vec::new(); degree + 1];
    result[0] = vec![Q::one()];
    for factor in factors {
        let mut next = vec![Vec::new(); degree + 1];
        for left_degree in 0..=degree {
            for right_degree in 0..=degree - left_degree {
                let product = mul_q(&result[left_degree], &factor[right_degree]);
                next[left_degree + right_degree] =
                    add_q(&next[left_degree + right_degree], &product);
            }
        }
        result = next;
    }
    result[degree].clone()
}

fn lift_factorization(base: &[Vec<Q>], target: &[Vec<Q>], degree: usize) -> Vec<Series> {
    let inverses = base
        .iter()
        .enumerate()
        .map(|(index, factor)| {
            let cofactor = base
                .iter()
                .enumerate()
                .filter(|(other, _)| *other != index)
                .fold(vec![Q::one()], |product, (_, other)| mul_q(&product, other));
            inverse_mod_q(&cofactor, factor)
        })
        .collect::<Vec<_>>();
    let mut lifted = base
        .iter()
        .map(|factor| {
            let mut series = vec![Vec::new(); degree + 1];
            series[0] = factor.clone();
            series
        })
        .collect::<Vec<_>>();
    for t_degree in 1..=degree {
        let current = series_product_coefficient(&lifted, t_degree);
        let error = sub_q(&target[t_degree], &current);
        for index in 0..lifted.len() {
            let correction = remainder_mod_q(&mul_q(&error, &inverses[index]), &base[index]);
            lifted[index][t_degree] = correction;
        }
    }
    lifted
}

fn series_product(factors: &[Series], degree: usize) -> Series {
    (0..=degree)
        .map(|t_degree| series_product_coefficient(factors, t_degree))
        .collect()
}

fn series_to_bivariate(series: &[Vec<Q>], x0: &BigInt) -> BivarPoly {
    let x0 = Q::from_integer(x0.clone());
    let s_degree = series.iter().map(|row| row.len()).max().unwrap_or(0);
    let mut result = vec![Vec::new(); s_degree];
    for (t_degree, row) in series.iter().enumerate() {
        for (s_degree, coefficient) in row.iter().enumerate() {
            if coefficient.is_zero() {
                continue;
            }
            let result_row = &mut result[s_degree];
            if result_row.len() < t_degree + 1 {
                result_row.resize(t_degree + 1, Q::zero());
            }
            for (x_degree, result_coefficient) in
                result_row.iter_mut().enumerate().take(t_degree + 1)
            {
                let term = coefficient
                    * binomial_bigint(t_degree, x_degree)
                    * (-x0.clone()).pow((t_degree - x_degree) as i32);
                *result_coefficient += term;
            }
        }
    }
    BivarPoly {
        coeffs: result.into_iter().map(trim_q).collect(),
    }
}

fn bivariate_div_rem(dividend: &[Vec<Q>], divisor: &[Vec<Q>]) -> (BivarPoly, BivarPoly) {
    let divisor_degree = divisor.len() - 1;
    let mut remainder = dividend.to_vec();
    let mut quotient = vec![Vec::new(); dividend.len().saturating_sub(divisor_degree)];
    while remainder.len() >= divisor.len() && !remainder.is_empty() {
        let shift = remainder.len() - divisor.len();
        let coefficient = remainder.last().cloned().unwrap_or_default();
        if quotient.len() <= shift {
            quotient.resize(shift + 1, Vec::new());
        }
        quotient[shift] = add_q(&quotient[shift], &coefficient);
        for (index, divisor_row) in divisor.iter().enumerate() {
            let product = mul_q(&coefficient, divisor_row);
            remainder[index + shift] = sub_q(&remainder[index + shift], &product);
        }
        while remainder.last().is_some_and(Vec::is_empty) {
            remainder.pop();
        }
    }
    (
        BivarPoly {
            coeffs: quotient.into_iter().map(trim_q).collect(),
        },
        BivarPoly { coeffs: remainder },
    )
}

#[allow(clippy::too_many_arguments)]
fn find_bivariate_divisor_subset(
    factors: &[Series],
    remainder: &[Vec<Q>],
    degree: usize,
    subset_size: usize,
    start: usize,
    selected: &mut Vec<usize>,
    x0: &BigInt,
    budget: usize,
    trials: &mut usize,
) -> Result<Option<(Series, BivarPoly, Vec<usize>)>, PolynomialFactorizationError> {
    if selected.len() == subset_size {
        if *trials >= budget {
            return Err(PolynomialFactorizationError::RecombinationBudgetExceeded {
                limit: budget,
            });
        }
        *trials += 1;
        let chosen = selected
            .iter()
            .map(|index| factors[*index].clone())
            .collect::<Vec<_>>();
        let candidate_series = series_product(&chosen, degree);
        let candidate = series_to_bivariate(&candidate_series, x0);
        let (quotient, remainder_of_division) = bivariate_div_rem(remainder, &candidate.coeffs);
        if remainder_of_division.coeffs.is_empty() {
            return Ok(Some((candidate_series, quotient, selected.clone())));
        }
        return Ok(None);
    }
    let needed = subset_size - selected.len();
    let last_start = factors.len().saturating_sub(needed);
    for index in start..=last_start {
        selected.push(index);
        if let Some(found) = find_bivariate_divisor_subset(
            factors,
            remainder,
            degree,
            subset_size,
            index + 1,
            selected,
            x0,
            budget,
            trials,
        )? {
            selected.pop();
            return Ok(Some(found));
        }
        selected.pop();
    }
    Ok(None)
}

fn recombine(
    input: &[Vec<Q>],
    lifted: &[Series],
    x0: &BigInt,
    degree: usize,
    budget: usize,
) -> Result<Vec<MonicBivariateFactor>, PolynomialFactorizationError> {
    let mut active = lifted.to_vec();
    let mut remainder = input.to_vec();
    let mut trials = 0usize;
    let mut factors = Vec::new();
    while !active.is_empty() {
        let mut found = None;
        let mut selected = Vec::new();
        for subset_size in 1..=active.len() / 2 {
            if let Some(candidate) = find_bivariate_divisor_subset(
                &active,
                &remainder,
                degree,
                subset_size,
                0,
                &mut selected,
                x0,
                budget,
                &mut trials,
            )? {
                found = Some(candidate);
                break;
            }
        }
        if let Some((candidate_series, quotient, selected_indices)) = found {
            let candidate = series_to_bivariate(&candidate_series, x0);
            factors.push(MonicBivariateFactor {
                coefficients: candidate.coeffs,
                multiplicity: 1,
            });
            for index in selected_indices.into_iter().rev() {
                active.remove(index);
            }
            remainder = quotient.coeffs;
        } else {
            factors.push(MonicBivariateFactor {
                coefficients: remainder.clone(),
                multiplicity: 1,
            });
            active.clear();
        }
    }
    factors.sort_by(|left, right| {
        let left_key = (
            left.coefficients.len().saturating_sub(1),
            left.coefficients
                .iter()
                .map(|row| row.len().saturating_sub(1))
                .max()
                .unwrap_or(0),
            &left.coefficients,
        );
        let right_key = (
            right.coefficients.len().saturating_sub(1),
            right
                .coefficients
                .iter()
                .map(|row| row.len().saturating_sub(1))
                .max()
                .unwrap_or(0),
            &right.coefficients,
        );
        left_key.cmp(&right_key)
    });
    Ok(factors)
}
