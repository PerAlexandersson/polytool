//! Polynomials in `ℚ[x][t]`: Euclid over `ℚ(x)`, squarefree support with a
//! multiplicity marker, discriminants and rank-one (pencil) recognition.
//!
//! A polynomial is a vector of `t`-coefficients, each an ascending rational
//! polynomial in `x` (see [`super::univariate`]); trailing zero
//! `t`-coefficients are removed.

use super::univariate as u;
use crate::BigRational as Q;
use num_traits::{One, Zero};

/// `t`-coefficients of a polynomial in `ℚ[x][t]`.
pub type BivariatePolynomial = Vec<Vec<Q>>;

/// Remove trailing zero `t`-coefficients (and trailing zeros in `x`).
pub fn trim(p: &mut BivariatePolynomial) {
    for c in p.iter_mut() {
        u::trim(c);
    }
    while p.last().is_some_and(Vec::is_empty) {
        p.pop();
    }
}

/// Degree in `t`; `None` for zero.
pub fn t_degree(p: &[Vec<Q>]) -> Option<usize> {
    p.iter().rposition(|c| !c.is_empty())
}

/// Derivative in `t`.
pub fn t_derivative(p: &[Vec<Q>]) -> BivariatePolynomial {
    let mut result: BivariatePolynomial = p
        .iter()
        .enumerate()
        .skip(1)
        .map(|(j, c)| u::scale(c, &Q::from_integer(j.into())))
        .collect();
    trim(&mut result);
    result
}

/// Gcd in `ℚ[x]` of all `t`-coefficients (monic; zero for zero).
pub fn content(p: &[Vec<Q>]) -> Vec<Q> {
    p.iter().fold(Vec::new(), |g, c| u::gcd(&g, c))
}

fn divide_content(p: &[Vec<Q>]) -> BivariatePolynomial {
    let c = content(p);
    let mut result: BivariatePolynomial = p
        .iter()
        .map(|coefficient| u::divide_exact(coefficient, &c).expect("content divides"))
        .collect();
    trim(&mut result);
    result
}

/// Pseudo-remainder of `a` by `b` in `t` (`lc(b)^k a = q b + r`).
fn pseudo_remainder(a: &[Vec<Q>], b: &[Vec<Q>]) -> BivariatePolynomial {
    let mut remainder: BivariatePolynomial = a.to_vec();
    trim(&mut remainder);
    let db = t_degree(b).expect("nonzero divisor");
    let leading = &b[db];
    while let Some(dr) = t_degree(&remainder) {
        if dr < db {
            break;
        }
        let factor = remainder[dr].clone();
        for c in remainder.iter_mut() {
            *c = u::multiply(c, leading);
        }
        for (j, c) in b.iter().enumerate() {
            let product = u::multiply(c, &factor);
            remainder[dr - db + j] = u::subtract(&remainder[dr - db + j], &product);
        }
        trim(&mut remainder);
    }
    remainder
}

/// Primitive gcd over `ℚ(x)` of two polynomials (primitive PRS), scaled so
/// that its leading `t`-coefficient is monic in `x`.
pub fn t_gcd(a: &[Vec<Q>], b: &[Vec<Q>]) -> BivariatePolynomial {
    let mut first = divide_content(a);
    let mut second = divide_content(b);
    if t_degree(&first).is_none() {
        return normalize(second);
    }
    if t_degree(&second).is_none() {
        return normalize(first);
    }
    if t_degree(&first) < t_degree(&second) {
        std::mem::swap(&mut first, &mut second);
    }
    loop {
        let remainder = pseudo_remainder(&first, &second);
        if t_degree(&remainder).is_none() {
            return normalize(second);
        }
        first = second;
        second = divide_content(&remainder);
    }
}

fn normalize(p: BivariatePolynomial) -> BivariatePolynomial {
    let Some(d) = t_degree(&p) else {
        return p;
    };
    let lead = u::leading_coefficient(&p[d]).recip();
    let mut result: BivariatePolynomial = p.iter().map(|c| u::scale(c, &lead)).collect();
    trim(&mut result);
    result
}

/// Exact quotient by a divisor whose leading `t`-coefficient is a nonzero
/// rational constant; `None` when the division is not exact.
pub fn t_divide_exact(a: &[Vec<Q>], b: &[Vec<Q>]) -> Option<BivariatePolynomial> {
    let db = t_degree(b)?;
    if b[db].len() != 1 {
        return None;
    }
    let inverse = b[db][0].recip();
    let mut remainder: BivariatePolynomial = a.to_vec();
    trim(&mut remainder);
    let Some(da) = t_degree(&remainder) else {
        return Some(Vec::new());
    };
    if da < db {
        return None;
    }
    let mut quotient = vec![Vec::new(); da - db + 1];
    for shift in (0..=da - db).rev() {
        let factor = u::scale(&remainder[shift + db], &inverse);
        if factor.is_empty() {
            continue;
        }
        for (j, c) in b.iter().enumerate() {
            let product = u::multiply(c, &factor);
            remainder[shift + j] = u::subtract(&remainder[shift + j], &product);
        }
        quotient[shift] = factor;
    }
    trim(&mut remainder);
    if !remainder.is_empty() {
        return None;
    }
    trim(&mut quotient);
    Some(quotient)
}

/// Squarefree support `Q = P / gcd(P, P_t)` and marker
/// `V = g / gcd(g, g_t)` (`V = 1` when `g` is constant), for monic `P`.
///
/// At every specialization `P` and `Q` have the same roots, and a root is
/// repeated in `P` exactly when it is repeated in `Q` or a root of `V`.
pub fn squarefree_support_and_marker(p: &[Vec<Q>]) -> (BivariatePolynomial, BivariatePolynomial) {
    let g = t_gcd(p, &t_derivative(p));
    let one = vec![vec![Q::one()]];
    if t_degree(&g).unwrap_or(0) == 0 {
        return (p.to_vec(), one);
    }
    let support = t_divide_exact(p, &g).expect("monic gcd divides");
    let h = t_gcd(&g, &t_derivative(&g));
    let marker = if t_degree(&h).unwrap_or(0) == 0 {
        g
    } else {
        t_divide_exact(&g, &h).expect("monic gcd divides")
    };
    (support, marker)
}

/// Value at a rational `x`, as an ascending univariate polynomial in `t`.
pub fn specialize(p: &[Vec<Q>], x: &Q) -> Vec<Q> {
    u::trimmed(&p.iter().map(|c| u::evaluate(c, x)).collect::<Vec<_>>())
}

/// Resultant of two univariate polynomials over `ℚ` (Sylvester determinant).
pub fn resultant(a: &[Q], b: &[Q]) -> Q {
    let (Some(m), Some(n)) = (u::degree(a), u::degree(b)) else {
        return Q::zero();
    };
    let (alpha, a) = exact_algebra::rational::clear_big_rational_denominators_with_scale(&a[..=m]);
    let (beta, b) = exact_algebra::rational::clear_big_rational_denominators_with_scale(&b[..=n]);
    // The Sylvester matrix has n rows from a and m rows from b.
    Q::new(
        exact_algebra::integer_polynomial::resultant(&a, &b),
        num_traits::pow(alpha, n) * num_traits::pow(beta, m),
    )
}

/// `Res_t(P, P_t)` as a polynomial in `x`, by evaluation at `x = 0, 1, …`
/// and interpolation. For monic `P` it vanishes exactly at the parameters
/// where `P(x, ·)` has a repeated root.
pub fn discriminant_in_x(p: &[Vec<Q>]) -> Vec<Q> {
    let d = t_degree(p).unwrap_or(0);
    let m = p.iter().filter_map(|c| u::degree(c)).max().unwrap_or(0);
    // Each Sylvester entry has x-degree <= m and the determinant has order 2d - 1.
    let bound = (2 * d).saturating_sub(1) * m;
    let points: Vec<Q> = (0..=bound).map(|i| Q::from_integer(i.into())).collect();
    let values: Vec<Q> = points
        .iter()
        .map(|x| {
            let f = specialize(p, x);
            resultant(&f, &u::derivative(&f))
        })
        .collect();
    interpolate(&points, &values)
}

/// Lagrange interpolation through distinct points.
pub fn interpolate(points: &[Q], values: &[Q]) -> Vec<Q> {
    let mut result = Vec::new();
    for (i, (xi, yi)) in points.iter().zip(values).enumerate() {
        if yi.is_zero() {
            continue;
        }
        let mut basis = vec![Q::one()];
        let mut denominator = Q::one();
        for (j, xj) in points.iter().enumerate() {
            if i != j {
                basis = u::multiply(&basis, &[-xj.clone(), Q::one()]);
                denominator *= xi - xj;
            }
        }
        result = u::add(&result, &u::scale(&basis, &(yi / denominator)));
    }
    result
}

/// Coefficient of `x^power`, as an ascending polynomial in `t`.
pub fn x_power_column(p: &[Vec<Q>], power: usize) -> Vec<Q> {
    u::trimmed(
        &p.iter()
            .map(|c| c.get(power).cloned().unwrap_or_else(Q::zero))
            .collect::<Vec<_>>(),
    )
}

/// The fixed factor `G(t)`: the monic gcd in `ℚ[t]` of the coefficients of all
/// powers of `x`. Its roots are roots of `P(x, ·)` for every `x`.
pub fn fixed_factor(p: &[Vec<Q>]) -> Vec<Q> {
    let x_degree = p.iter().filter_map(|c| u::degree(c)).max().unwrap_or(0);
    (0..=x_degree).fold(Vec::new(), |g, power| u::gcd(&g, &x_power_column(p, power)))
}

/// `P / G(t)` for a fixed factor `G` of every `x`-power coefficient.
pub fn divide_by_fixed_factor(p: &[Vec<Q>], g: &[Q]) -> BivariatePolynomial {
    let x_degree = p.iter().filter_map(|c| u::degree(c)).max().unwrap_or(0);
    let mut result: BivariatePolynomial = Vec::new();
    for power in 0..=x_degree {
        let column = u::divide_exact(&x_power_column(p, power), g).expect("fixed factor divides");
        for (j, c) in column.iter().enumerate() {
            if result.len() <= j {
                result.resize(j + 1, Vec::new());
            }
            if result[j].len() <= power {
                result[j].resize(power + 1, Q::zero());
            }
            result[j][power] = c.clone();
        }
    }
    trim(&mut result);
    result
}

/// `P = A(t) − φ(x)·B(t)` with `φ(0) = 0`, recognized from the coefficients of
/// the powers of `x`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Pencil {
    /// `A(t) = P(0, t)`, ascending in `t`.
    pub a: Vec<Q>,
    /// `B(t)`, ascending, with leading coefficient one.
    pub b: Vec<Q>,
    /// `φ(x)`, ascending, `φ(0) = 0`, positive degree.
    pub phi: Vec<Q>,
}

/// Recognize `P = A − φ(x)B` by a rank-one test on the `x`-power coefficients.
pub fn recognize_pencil(p: &[Vec<Q>]) -> Option<Pencil> {
    let x_degree = p.iter().filter_map(|c| u::degree(c)).max()?;
    if x_degree == 0 {
        return None;
    }
    let column = |power: usize| -> Vec<Q> {
        u::trimmed(
            &p.iter()
                .map(|c| c.get(power).cloned().unwrap_or_else(Q::zero))
                .collect::<Vec<_>>(),
        )
    };
    let a = column(0);
    let mut b: Option<Vec<Q>> = None;
    let mut phi = vec![Q::zero(); x_degree + 1];
    for power in 1..=x_degree {
        let c = column(power);
        if c.is_empty() {
            continue;
        }
        let reference = b.get_or_insert_with(|| u::monic(&c));
        // c must equal λ·reference.
        let lambda = u::leading_coefficient(&c);
        if u::degree(&c) != u::degree(reference) || u::scale(reference, &lambda) != c {
            return None;
        }
        phi[power] = -lambda;
    }
    u::trim(&mut phi);
    Some(Pencil { a, b: b?, phi })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sylvester_resultant(a: &[Q], b: &[Q]) -> Q {
        let (Some(m), Some(n)) = (u::degree(a), u::degree(b)) else {
            return Q::zero();
        };
        let size = m + n;
        if size == 0 {
            return Q::one();
        }
        let mut matrix = vec![vec![Q::zero(); size]; size];
        for row in 0..n {
            for (j, c) in a.iter().enumerate().take(m + 1) {
                matrix[row][row + m - j] = c.clone();
            }
        }
        for row in 0..m {
            for (j, c) in b.iter().enumerate().take(n + 1) {
                matrix[n + row][row + n - j] = c.clone();
            }
        }
        determinant(matrix)
    }

    fn determinant(mut matrix: Vec<Vec<Q>>) -> Q {
        let n = matrix.len();
        let mut result = Q::one();
        for column in 0..n {
            let Some(pivot) = (column..n).find(|&r| !matrix[r][column].is_zero()) else {
                return Q::zero();
            };
            if pivot != column {
                matrix.swap(pivot, column);
                result = -result;
            }
            let value = matrix[column][column].clone();
            result *= &value;
            for row in column + 1..n {
                let factor = &matrix[row][column] / &value;
                if factor.is_zero() {
                    continue;
                }
                for k in column..n {
                    let delta = &factor * &matrix[column][k];
                    matrix[row][k] -= delta;
                }
            }
        }
        result
    }

    #[test]
    fn rational_resultants_match_sylvester_determinants() {
        let mut seed = 0x5eed_u64;
        let mut coefficient = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let numerator = ((seed >> 32) % 17) as i64 - 8;
            let denominator = 1 + ((seed >> 48) % 7);
            Q::new(numerator.into(), denominator.into())
        };
        for m in 0..=7 {
            for n in 0..=7 {
                let mut a: Vec<_> = (0..m).map(|_| coefficient()).collect();
                let mut b: Vec<_> = (0..n).map(|_| coefficient()).collect();
                for _ in 0..2 {
                    assert_eq!(
                        resultant(&a, &b),
                        sylvester_resultant(&a, &b),
                        "{a:?}, {b:?}"
                    );
                    a.push(Q::zero());
                    b.push(Q::zero());
                }
                assert_eq!(resultant(&a, &a), sylvester_resultant(&a, &a));
            }
        }
    }

    fn bivariate(rows: &[&[i64]]) -> BivariatePolynomial {
        let mut p: BivariatePolynomial = rows
            .iter()
            .map(|r| r.iter().map(|&v| Q::from_integer(v.into())).collect())
            .collect();
        trim(&mut p);
        p
    }

    #[test]
    fn squarefree_marker_discriminant_and_pencils() {
        // (t - x)^2 (t - 1) = t^3 - (2x+1) t^2 + (x^2+2x) t - x^2
        let p = bivariate(&[&[0, 0, -1], &[0, 2, 1], &[-1, -2], &[1]]);
        let (support, marker) = squarefree_support_and_marker(&p);
        // Q = (t - x)(t - 1) = t^2 - (x+1) t + x, V = t - x.
        assert_eq!(support, bivariate(&[&[0, 1], &[-1, -1], &[1]]));
        assert_eq!(marker, bivariate(&[&[0, -1], &[1]]));
        // disc of t^2 - (x+1)t + x is (x-1)^2.
        let disc = discriminant_in_x(&support);
        assert_eq!(
            u::monic(&disc),
            vec![Q::one(), -Q::from_integer(2.into()), Q::one()]
        );
        // t^2 - x t + 1 is the pencil A = t^2 + 1, B = t, φ = x.
        let pencil = recognize_pencil(&bivariate(&[&[1], &[0, -1], &[1]])).unwrap();
        assert_eq!(pencil.b, vec![Q::zero(), Q::one()]);
        assert_eq!(pencil.phi, vec![Q::zero(), Q::one()]);
        // (t - x)(t - 1) is a pencil: t^2 - t - x(t - 1).
        assert!(recognize_pencil(&support).is_some());
        // (t - x)(t - 2x) is not: x t and x^2 columns differ.
        assert!(recognize_pencil(&bivariate(&[&[0, 0, 2], &[0, -3], &[1]])).is_none());
    }
}
