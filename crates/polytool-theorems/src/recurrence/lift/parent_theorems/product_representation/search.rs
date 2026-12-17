//! The bounded search of the product representation: exact rows of the
//! defining family propose ratio relations `D_r(n, x) P_n = N_r(n, x) P_(n-1)`
//! on the residue classes `r = n mod m`, and the lag-`k` product rule
//! `B_r(n) P_n = A_r(n, x) P_(n-k)` is computed from them exactly.
//!
//! Nothing here proves anything: a candidate is a proposal that the
//! hypotheses of the parent module then decide for every index.  The search
//! rejects cheaply: no row of the last three divisible by the row one or two
//! steps before, reduced ratios `P_n / P_(n-1)` whose degrees are not
//! constant on a class, a fitted relation that fails a held-out row, or a
//! product quotient that is not a polynomial in `x` of degree at most two.

use super::*;
use crate::linalg::{rational_kernel_with_certificate, RationalKernelLimits};

/// A polynomial in `n` and `x` as its `x`-columns: entry `j` is the
/// coefficient of `x^j`, a polynomial in `n` (ascending, without trailing
/// zeros, empty for zero); no trailing zero columns.
pub(super) type Columns = Vec<Vec<Q>>;

/// Largest `x`-degree of a ratio numerator or denominator, and of a
/// multiplier `A_r`.
const MAXIMUM_X_DEGREE: usize = 2;
/// Largest `n`-degree of the coefficients of a fitted ratio relation.
const MAXIMUM_INDEX_DEGREE: usize = 4;
/// Rows of every class that the fit does not use and that must satisfy the
/// fitted relation.
const CHECK_ROWS: usize = 2;
/// Fewest fitted rows of a class.
const MINIMUM_FIT_ROWS: usize = 3;
/// Rows generated after the seed rows for the search.
pub(super) const ROWS_AFTER_SEEDS: usize = 20;

const KERNEL_LIMITS: RationalKernelLimits = RationalKernelLimits {
    max_entries: 1 << 16,
    max_operations: 1 << 26,
    max_coefficient_bits: 1 << 14,
};

/// A proposed product representation (module documentation of the parent
/// module): every vector is indexed by the residue `r = n mod modulus`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct ProductRepresentation {
    pub(super) modulus: usize,
    pub(super) lag: usize,
    pub(super) ratio_start: usize,
    pub(super) ratio_numerators: Vec<Columns>,
    pub(super) ratio_denominators: Vec<Columns>,
    pub(super) scalars: Vec<Vec<Q>>,
    pub(super) multipliers: Vec<Columns>,
}

// ---------------------------------------------------------------------------
// Polynomials in n and x
// ---------------------------------------------------------------------------

/// `p` without trailing zeros (empty for zero).
pub(super) fn tidy(mut p: Vec<Q>) -> Vec<Q> {
    vec_poly::strip_trailing_zeros(&mut p);
    p
}

fn tidy_columns(mut columns: Columns) -> Columns {
    for column in &mut columns {
        vec_poly::strip_trailing_zeros(column);
    }
    while columns.last().is_some_and(Vec::is_empty) {
        columns.pop();
    }
    columns
}

fn index_mul(a: &[Q], b: &[Q]) -> Vec<Q> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    tidy(vec_poly::mul(a, b))
}

pub(super) fn columns_mul(a: &Columns, b: &Columns) -> Columns {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut product = vec![Vec::new(); a.len() + b.len() - 1];
    for (i, left) in a.iter().enumerate() {
        for (j, right) in b.iter().enumerate() {
            let term = index_mul(left, right);
            if !term.is_empty() {
                product[i + j] = tidy(vec_poly::add(&product[i + j], &term));
            }
        }
    }
    tidy_columns(product)
}

pub(super) fn columns_add(a: &Columns, b: &Columns) -> Columns {
    let width = a.len().max(b.len());
    let column = |c: &Columns, j: usize| c.get(j).cloned().unwrap_or_default();
    tidy_columns(
        (0..width)
            .map(|j| tidy(vec_poly::add(&column(a, j), &column(b, j))))
            .collect(),
    )
}

pub(super) fn columns_scale(a: &Columns, factor: &[Q]) -> Columns {
    tidy_columns(a.iter().map(|column| index_mul(column, factor)).collect())
}

/// `n -> n + shift`.
pub(super) fn columns_shift(a: &Columns, shift: i64) -> Columns {
    let map = [Q::from_integer(BigInt::from(shift)), Q::one()];
    tidy_columns(
        a.iter()
            .map(|column| {
                if column.is_empty() {
                    Vec::new()
                } else {
                    tidy(vec_poly::compose(column, &map))
                }
            })
            .collect(),
    )
}

/// The polynomial in `x` at the index `n` (empty for zero).
pub(super) fn columns_at(a: &Columns, n: usize) -> Vec<Q> {
    let n = Q::from_integer(BigInt::from(n));
    tidy(
        a.iter()
            .map(|column| vec_poly::evaluate(column, &n))
            .collect(),
    )
}

/// The `x`-degree, `None` for zero.
pub(super) fn columns_x_degree(a: &Columns) -> Option<usize> {
    a.len().checked_sub(1)
}

/// `sum_j a_j(n)^2`, positive exactly where `a(n, .)` is not the zero
/// polynomial.
pub(super) fn sum_of_squares(a: &Columns) -> Vec<Q> {
    a.iter().fold(Vec::new(), |sum, column| {
        tidy(vec_poly::add(&sum, &index_mul(column, column)))
    })
}

pub(super) fn columns_from_bivariate(b: &Bivariate) -> Columns {
    tidy_columns((0..x_width(b)).map(|j| x_column(b, j)).collect())
}

/// `[i][j]` = the coefficient of `n^i x^j`.
pub(super) fn bivariate_from_columns(a: &Columns) -> Bivariate {
    let height = a.iter().map(Vec::len).max().unwrap_or(0).max(1);
    let width = a.len().max(1);
    let mut b = vec![vec![Q::zero(); width]; height];
    for (j, column) in a.iter().enumerate() {
        for (i, c) in column.iter().enumerate() {
            b[i][j] = c.clone();
        }
    }
    b
}

/// Exact quotient in `x` over `Q[n]`: `(B, A)` with `B(n) num = A(n, x) den`,
/// `B` monic and `B` and the coefficients of `A` without a common factor,
/// when `den` divides `num` in `Q(n)[x]`.
fn exact_x_quotient(numerator: &Columns, denominator: &Columns) -> Option<(Vec<Q>, Columns)> {
    let dv = columns_x_degree(denominator)?;
    let lead = denominator[dv].clone();
    let mut remainder = numerator.clone();
    let mut quotient: Columns = Vec::new();
    let mut scalar = vec![Q::one()];
    while let Some(top) = columns_x_degree(&remainder).filter(|&top| top >= dv) {
        let coefficient = remainder[top].clone();
        let mut monomial = vec![Vec::new(); top - dv + 1];
        monomial[top - dv] = coefficient;
        remainder = columns_add(
            &columns_scale(&remainder, &lead),
            &columns_scale(&columns_mul(&monomial, denominator), &[-Q::one()]),
        );
        quotient = columns_add(&columns_scale(&quotient, &lead), &monomial);
        scalar = index_mul(&scalar, &lead);
    }
    if !remainder.is_empty() || quotient.is_empty() {
        return None;
    }
    let content = quotient
        .iter()
        .filter(|column| !column.is_empty())
        .fold(crate::Polynomial::new(scalar.clone()), |g, column| {
            g.gcd(&crate::Polynomial::new(column.clone()))
        });
    let divide = |p: &[Q]| -> Option<Vec<Q>> {
        if p.is_empty() {
            return Some(Vec::new());
        }
        let (q, r) = crate::Polynomial::new(p.to_vec()).div_rem(&content);
        r.is_zero().then(|| q.coeffs().to_vec())
    };
    let scalar = divide(&scalar)?;
    let quotient = tidy_columns(quotient.iter().map(|c| divide(c)).collect::<Option<_>>()?);
    let lead = scalar.last()?.recip();
    Some((
        tidy(vec_poly::scale(&scalar, &lead)),
        columns_scale(&quotient, &[lead]),
    ))
}

// ---------------------------------------------------------------------------
// The search
// ---------------------------------------------------------------------------

/// The rows `rows[i] = P_(first_index + i)` (tidy), the index range of the
/// search and the reduced ratio degrees, computed on demand.
struct SearchRows<'a> {
    rows: &'a [Vec<Q>],
    first_index: usize,
    degrees: Vec<Option<Option<(usize, usize)>>>,
}

impl<'a> SearchRows<'a> {
    fn row(&self, n: usize) -> &'a [Q] {
        &self.rows[n - self.first_index]
    }

    fn last(&self) -> usize {
        self.first_index + self.rows.len() - 1
    }

    /// `(deg N, deg D)` of `P_n / P_(n-1) = N / D` in lowest terms, `None`
    /// when a row is zero.
    fn ratio_degrees(&mut self, n: usize) -> Option<(usize, usize)> {
        let slot = n - self.first_index;
        if let Some(known) = self.degrees[slot] {
            return known;
        }
        let (current, previous) = (self.row(n), self.row(n - 1));
        let degrees = (!current.is_empty() && !previous.is_empty()).then(|| {
            let g = crate::Polynomial::new(current.to_vec())
                .gcd(&crate::Polynomial::new(previous.to_vec()));
            let gcd_degree = g.degree().unwrap_or(0);
            (
                current.len() - 1 - gcd_degree,
                previous.len() - 1 - gcd_degree,
            )
        });
        self.degrees[slot] = Some(degrees);
        degrees
    }
}

/// Whether `P_(n-k)` divides `P_n` with a quotient of degree at most
/// `2 k` for the last three rows, for `k = 1` or `k = 2`: necessary for a
/// product rule of lag at most two with multipliers of degree at most two.
fn divisibility_prefilter(rows: &SearchRows<'_>) -> bool {
    let last = rows.last();
    (1..=2).any(|lag| {
        last >= rows.first_index + lag + 2
            && (last - 2..=last).all(|n| {
                let (current, previous) = (rows.row(n), rows.row(n - lag));
                if current.is_empty()
                    || previous.is_empty()
                    || current.len() > previous.len() + 2 * lag
                {
                    return false;
                }
                let (_, remainder) = crate::Polynomial::new(current.to_vec())
                    .div_rem(&crate::Polynomial::new(previous.to_vec()));
                remainder.is_zero()
            })
    })
}

/// Find a product representation of the rows `rows[i] = P_(first_index + i)`
/// with ratio relations from `base + delay`, `delay <= maximum_delay`
/// (the first found: modulus `1` before `2`, then the smallest delay).
pub(super) fn find_product_representation(
    rows: &[Vec<Q>],
    first_index: usize,
    base: usize,
    maximum_delay: usize,
) -> Option<ProductRepresentation> {
    let mut search = SearchRows {
        rows,
        first_index,
        degrees: vec![None; rows.len()],
    };
    if rows.len() < 2 || base <= first_index || !divisibility_prefilter(&search) {
        return None;
    }
    let last = search.last();
    for modulus in 1..=MAXIMUM_PRODUCT_REPRESENTATION_MODULUS {
        for delay in 0..=maximum_delay {
            let start = base + delay;
            if start > last {
                break;
            }
            if let Some(found) = representation_from(&mut search, modulus, start) {
                return Some(found);
            }
        }
    }
    None
}

fn representation_from(
    search: &mut SearchRows<'_>,
    modulus: usize,
    start: usize,
) -> Option<ProductRepresentation> {
    let last = search.last();
    let mut numerators = Vec::with_capacity(modulus);
    let mut denominators = Vec::with_capacity(modulus);
    for residue in 0..modulus {
        let class: Vec<usize> = (start..=last).filter(|n| n % modulus == residue).collect();
        if class.len() < MINIMUM_FIT_ROWS + CHECK_ROWS {
            return None;
        }
        let degrees = search.ratio_degrees(class[0])?;
        if degrees.0 > MAXIMUM_X_DEGREE || degrees.1 > MAXIMUM_X_DEGREE {
            return None;
        }
        for &n in &class[1..] {
            if search.ratio_degrees(n)? != degrees {
                return None;
            }
        }
        let (numerator, denominator) = fit_ratio(search, &class, degrees)?;
        numerators.push(numerator);
        denominators.push(denominator);
    }
    let lag = if denominators.iter().all(|d| d.len() == 1) {
        1
    } else {
        2
    };
    let mut scalars = Vec::with_capacity(modulus);
    let mut multipliers = Vec::with_capacity(modulus);
    for residue in 0..modulus {
        let previous = (residue + modulus - 1) % modulus;
        let (numerator, denominator) = if lag == 1 {
            (numerators[residue].clone(), denominators[residue].clone())
        } else {
            (
                columns_mul(
                    &numerators[residue],
                    &columns_shift(&numerators[previous], -1),
                ),
                columns_mul(
                    &denominators[residue],
                    &columns_shift(&denominators[previous], -1),
                ),
            )
        };
        let (scalar, multiplier) = exact_x_quotient(&numerator, &denominator)?;
        if columns_x_degree(&multiplier)? > MAXIMUM_X_DEGREE {
            return None;
        }
        scalars.push(scalar);
        multipliers.push(multiplier);
    }
    Some(ProductRepresentation {
        modulus,
        lag,
        ratio_start: start,
        ratio_numerators: numerators,
        ratio_denominators: denominators,
        scalars,
        multipliers,
    })
}

/// Whether `D(n) P_n = N(n) P_(n-1)` with `D(n, .)` not zero.
pub(super) fn ratio_holds(
    numerator: &Columns,
    denominator: &Columns,
    current: &[Q],
    previous: &[Q],
    n: usize,
) -> bool {
    let d = columns_at(denominator, n);
    if d.is_empty() {
        return false;
    }
    index_mul(&d, current) == index_mul(&columns_at(numerator, n), previous)
}

/// Fit `D(n, x) P_n = N(n, x) P_(n-1)` with `deg_x N = degrees.0`,
/// `deg_x D = degrees.1` and the smallest `n`-degree that gives a
/// one-dimensional solution space, on the class rows except the last
/// [`CHECK_ROWS`], which must then satisfy it too.
fn fit_ratio(
    search: &SearchRows<'_>,
    class: &[usize],
    (numerator_degree, denominator_degree): (usize, usize),
) -> Option<(Columns, Columns)> {
    let (fit, check) = class.split_at(class.len() - CHECK_ROWS);
    for index_degree in 0..=MAXIMUM_INDEX_DEGREE {
        let width = index_degree + 1;
        let denominator_unknowns = (denominator_degree + 1) * width;
        let unknowns = denominator_unknowns + (numerator_degree + 1) * width;
        let mut matrix: Vec<Vec<Q>> = Vec::new();
        for &n in fit {
            let (current, previous) = (search.row(n), search.row(n - 1));
            let powers: Vec<Q> = (0..width)
                .map(|a| Q::from_integer(BigInt::from(n).pow(a as u32)))
                .collect();
            let top =
                (current.len() - 1 + denominator_degree).max(previous.len() - 1 + numerator_degree);
            for t in 0..=top {
                let mut equation = vec![Q::zero(); unknowns];
                for i in 0..=denominator_degree.min(t) {
                    if let Some(c) = current.get(t - i) {
                        for (a, power) in powers.iter().enumerate() {
                            equation[i * width + a] = c * power;
                        }
                    }
                }
                for i in 0..=numerator_degree.min(t) {
                    if let Some(c) = previous.get(t - i) {
                        for (a, power) in powers.iter().enumerate() {
                            equation[denominator_unknowns + i * width + a] = -(c * power);
                        }
                    }
                }
                matrix.push(equation);
            }
        }
        if matrix.len() < unknowns {
            return None;
        }
        let kernel = rational_kernel_with_certificate(&matrix, unknowns, KERNEL_LIMITS).ok()?;
        match kernel.basis.len() {
            0 => continue,
            1 => {}
            _ => return None,
        }
        let vector = primitive_integer_vector(&kernel.basis[0], denominator_unknowns);
        let split = |part: &[Q], degree: usize| -> Columns {
            tidy_columns(
                (0..=degree)
                    .map(|i| tidy(part[i * width..(i + 1) * width].to_vec()))
                    .collect(),
            )
        };
        let denominator = split(&vector[..denominator_unknowns], denominator_degree);
        let numerator = split(&vector[denominator_unknowns..], numerator_degree);
        if check.iter().all(|&n| {
            ratio_holds(
                &numerator,
                &denominator,
                search.row(n),
                search.row(n - 1),
                n,
            )
        }) {
            return Some((numerator, denominator));
        }
    }
    None
}

/// `v` scaled to coprime integers, with the last nonzero entry of the
/// denominator part (the first `denominator_unknowns` entries) positive.
fn primitive_integer_vector(v: &[Q], denominator_unknowns: usize) -> Vec<Q> {
    let lcm = v.iter().fold(BigInt::one(), |l, c| l.lcm(c.denom()));
    let integers: Vec<BigInt> = v.iter().map(|c| (c * &lcm).to_integer()).collect();
    let gcd = integers.iter().fold(BigInt::zero(), |g, c| g.gcd(c));
    let sign_negative = integers[..denominator_unknowns]
        .iter()
        .rev()
        .find(|c| !c.is_zero())
        .is_some_and(Signed::is_negative);
    let divisor = if sign_negative { -gcd } else { gcd };
    integers
        .into_iter()
        .map(|c| Q::from_integer(c / &divisor))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(v: i64) -> Q {
        Q::from_integer(BigInt::from(v))
    }

    #[test]
    fn exact_quotient_cancels_the_x_denominator() {
        // ((n^2 - n) x^2 - 1)/(-(n - 1) x) * (-(n - 1) x) = (n^2 - n) x^2 - 1.
        let numerator: Columns = vec![vec![q(-1)], vec![], vec![q(0), q(-1), q(1)]];
        let denominator: Columns = vec![vec![], vec![q(1), q(-1)]];
        let product_numerator = columns_mul(&numerator, &denominator);
        let (scalar, multiplier) = exact_x_quotient(&product_numerator, &denominator).unwrap();
        assert_eq!(scalar, vec![q(1)]);
        assert_eq!(multiplier, numerator);
        // x^2 + 1 is not divisible by x.
        assert!(exact_x_quotient(
            &vec![vec![q(1)], vec![], vec![q(1)]],
            &vec![vec![], vec![q(1)]]
        )
        .is_none());
    }

    #[test]
    fn shifts_and_evaluations_agree() {
        let a: Columns = vec![vec![q(1), q(2)], vec![q(0), q(0), q(3)]];
        let shifted = columns_shift(&a, -1);
        for n in 1..6usize {
            assert_eq!(columns_at(&shifted, n), columns_at(&a, n - 1));
        }
        assert_eq!(columns_from_bivariate(&bivariate_from_columns(&a)), a);
    }
}
