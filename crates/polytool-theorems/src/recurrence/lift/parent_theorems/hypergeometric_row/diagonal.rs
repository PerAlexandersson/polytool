//! Recover two polynomial factors of the coefficient ratio from the edges
//! of the rows. The fit only proposes A and B. Substitution into the supplied
//! rule proves the identity in Q[n,k], including both support boundaries.
//! See doc/jacobi-products.md for the strict interlacing argument.

use super::*;
use crate::polynomial::Polynomial;
use crate::vec_poly::evaluate;

const MAX_DEGREE: usize = 12;
const MAX_LAG: usize = 3;
const MAX_DERIVATIVE: usize = 12;
const MAX_INDEX_DEGREE: usize = 32;

fn int(n: usize) -> Q {
    Q::from_integer(n.into())
}

// In degree m, c[m-1]/c[m] = A(m)/B(1) and c[1]/c[0] = B(m)/A(1).
// Normalize B(1)=1 and interpolate after dividing both values by m.
fn recover(rows: &[Vec<Q>], initial: usize) -> Option<(Vec<Q>, Vec<Q>)> {
    let mut points = Vec::new();
    let mut right = Vec::new();
    let mut left = Vec::new();
    for (i, p) in rows.iter().enumerate() {
        let m = initial.checked_add(i)?;
        if p.len() != m + 1 || p[0].is_zero() || p[m].is_zero() {
            return None;
        }
        if m > 0 {
            let t = int(m);
            right.push(&p[m - 1] / &p[m] / &t);
            left.push(&p[1] / &p[0] / &t);
            points.push(t);
        }
    }
    let fit = |values: &[Q]| {
        let p = Polynomial::lagrange_interpolation(
            points.get(..MAX_DEGREE)?,
            values.get(..MAX_DEGREE)?,
        );
        if p.coeffs().is_empty()
            || !points
                .iter()
                .zip(values)
                .skip(MAX_DEGREE)
                .all(|(m, value)| evaluate(p.coeffs(), m) == *value)
        {
            return None;
        }
        // All roots of p are real and strictly less than 1. This includes
        // repeated or irrational roots and needs no factorization over Q.
        let shifted = vec_poly::compose(p.coeffs(), &[Q::one(), Q::one()]);
        (shifted.iter().all(Signed::is_positive) && is_real_rooted_rational(p.coeffs()))
            .then(|| vec_poly::shift(p.coeffs()))
    };
    let a = fit(&right)?;
    let b = vec_poly::scale(&fit(&left)?, &evaluate(&a, &Q::one()));
    // Two linear factors alone give a power of a linear polynomial.
    if (a.len() == 2 && b.len() == 2) || evaluate(&b, &Q::one()) != Q::one() {
        return None;
    }
    // This includes every supplied seed, even when some are redundant.
    for (i, row) in rows.iter().enumerate() {
        let m = initial + i;
        if (1..=m)
            .any(|k| &row[k] * evaluate(&a, &int(k)) != &row[k - 1] * evaluate(&b, &int(m + 1 - k)))
        {
            return None;
        }
    }
    Some((a, b))
}

// p(t) p(t-1) ... p(t-j+1) for every 0 <= j <= lag.
fn falling_products(p: &[Q], t: &Biv, lag: usize) -> Vec<Biv> {
    let mut out = vec![Biv::one()];
    for j in 0..lag {
        let arg = t.subtract(&Biv::constant(int(j)));
        let factor = p.iter().rev().fold(Biv::zero(), |s, c| {
            s.multiply(&arg).add(&Biv::constant(c.clone()))
        });
        out.push(out[j].multiply(&factor));
    }
    out
}

// A term x^(d+j) D^d P_(n-h) reads coefficient k-j of the earlier
// row with multiplier (k-j) falling d. Its contribution after removing
// the common factorials is multiplied by A_[j](k) B_[h-j](M-k).
fn contributions(shape: &RecurrenceShape, a: &[Q], b: &[Q], m: &Biv, lag: usize) -> Vec<Biv> {
    let k = Biv::monomial(0, 1, Q::one());
    let left = falling_products(a, &k, lag);
    let right = falling_products(b, &m.subtract(&k), lag);
    let mut sums = vec![Biv::zero(); lag + 1];
    for (&(h, d), coeff) in &shape.terms {
        for j in 0..=h {
            let column = x_column(coeff, d + j);
            if column.is_empty() {
                continue;
            }
            let mut term = Biv::from_index_polynomial(&column);
            for s in j..j + d {
                term = term.multiply(&k.subtract(&Biv::constant(int(s))));
            }
            sums[h] = sums[h].add(&term.multiply(&left[j]).multiply(&right[h - j]));
        }
    }
    sums
}

pub(super) fn try_report(
    report: &RealRootednessTheoremReport,
    shape: &RecurrenceShape,
    first: usize,
    seed_count: usize,
    rows: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Option<RealRootednessTheoremReport> {
    let lag = shape.terms.keys().map(|&(h, _)| h).max()?;
    if lag > MAX_LAG
        || lag > seed_count
        || shape.denominator.len() > MAX_INDEX_DEGREE + 1
        || shape.terms.iter().any(|(&(h, d), p)| {
            h == 0
                || d > MAX_DERIVATIVE
                || p.len() > MAX_INDEX_DEGREE + 1
                || x_degree(p).is_some_and(|e| e > d + h)
                || (0..d).any(|e| !x_column(p, e).is_empty())
        })
    {
        return None;
    }
    let region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: false,
    };
    if options
        .root_region
        .as_ref()
        .is_some_and(|r| !requested_region_contains(r, &region))
    {
        return None;
    }
    let initial = rows.first()?.len().checked_sub(1)?;
    let (a, b) = recover(rows, initial)?;
    let start = first.checked_add(seed_count)?;
    let ratio_start = start - lag + 1;
    // rho(n) = c[n,0]/c[n-1,0]. For a one-step rule it is known exactly.
    let rho = if lag == 1 {
        let constant = x_column(shape.terms.get(&(1, 0))?, 0);
        // The left-hand factor is checked separately, including any
        // exceptional indices removed by this simplification.
        if constant == shape.denominator {
            IndexFunction::constant(Q::one())
        } else {
            IndexFunction::new(constant, shape.denominator.clone())
        }
    } else {
        let pairs: Vec<_> = rows[seed_count - lag..]
            .windows(2)
            .enumerate()
            .map(|(i, w)| (ratio_start + i, &w[1][0] / &w[0][0]))
            .collect();
        let ratio = super::super::three_term::fit_index_rational_function(&pairs)?;
        if !pairs.iter().all(|(n, q)| ratio.at(*n).as_ref() == Some(q)) {
            return None;
        }
        ratio
    };
    let offset = int(initial) - int(first);
    let m = Biv::from_index_polynomial(&[offset.clone(), Q::one()]);
    let sums = contributions(shape, &a, &b, &m, lag);
    // C_n = c[n,0] prod_{j=1}^M B(j). Accumulate the recurrence residual
    // divided by C_(n-h), clearing a denominator at each step.
    let mut residual = Biv::from_index_polynomial(&shape.denominator);
    let mut common = Biv::one();
    let scale = times(
        &rho,
        &IndexFunction::polynomial(vec_poly::compose(&b, &[offset, Q::one()])),
    );
    for (i, sum) in sums.iter().skip(1).enumerate() {
        let step = scale.shifted(-(i as i64));
        common = common.multiply(&Biv::from_index_polynomial(&step.denominator));
        residual = residual
            .multiply(&Biv::from_index_polynomial(&step.numerator))
            .subtract(&common.multiply(sum));
    }
    if !residual.is_zero() {
        return None;
    }
    let mut report = report.clone();
    report.reference = "Fixed multipliers and reversal (doc/jacobi-products.md, Recovering two polynomial factors)".into();
    report.normal_form = format!(
        "A(k) [x^k] P_n = B(M+1-k) [x^(k-1)] P_n for 1 <= k <= M, M = {}, A(t) = {}, B(t) = {}",
        format_index_polynomial(&m.variable_coefficient(0), "n"),
        format_index_polynomial(&a, "t"),
        format_index_polynomial(&b, "t")
    );
    report
        .hypotheses
        .extend(denominator_hypothesis(&shape.denominator, start));
    report.hypotheses.push(sign_hypothesis(
        "constant_term_ratio",
        "the proposed ratio of consecutive constant terms is defined and nonzero",
        "rho(n)",
        &rho,
        ratio_start,
        IndexSignCondition::Nonzero,
    ));
    report.hypotheses.push(exact_hypothesis(
        "diagonal_multipliers",
        "A(t)/t and B(t)/t have positive leading coefficients and only real zeros below 1",
        Ok("exact real-root counts and positive coefficients after substituting t+1, with at least one nonconstant factor".into()),
    ));
    report.hypotheses.push(exact_hypothesis(
        "diagonal_identity",
        if lag == 1 {
            "for the two coefficient multipliers U, V, U(n,k) B(M-k) + V(n,k) A(k) = f(n) rho(n) B(M)"
        } else {
            "the coefficient ratio and row scales satisfy the supplied recurrence identically"
        },
        Ok(format!(
            "zero residual in Q[n,k] after clearing factorials and denominators, \
             support 0 <= k <= M, seed rows checked from n = {first} through n = {}",
            start - 1
        )),
    ));
    Some(report.finish(RealRootednessTheoremConclusion {
        first_index: first,
        zero_residue_classes: None,
        interlacing_from: Some(first + 1),
        interlacing: Some(RowInterlacing::Strict),
        simple_roots: true,
        root_region: Some(RootInterval::from_real(&region)),
        statement: format!(
            "Every row from index {first} has simple negative zeros and strictly interlaces \
             the next row by fixed multipliers and reversal."
        ),
    }))
}
