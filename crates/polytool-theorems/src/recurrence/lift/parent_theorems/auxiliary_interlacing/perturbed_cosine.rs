//! Even binomial sections with a multiple of the geometric sum removed.
//! See doc/perturbed-cosine.md.

use super::*;
use crate::numeric::binomial_bigrational as choose;
use crate::recurrence::implicit::algebra::Biv;
use crate::vec_poly::scale;

// Both orders and scales are free. The first pair of squared linear
// factors kills the geometric sum and the squared quadratic kills
// the two exponential terms, each with a weight affine in the index.
fn matches_rule(shape: &RecurrenceShape, c: &Q, r: &Q) -> bool {
    let z = Biv::monomial(1, 0, r.clone());
    let x = Biv::monomial(0, 1, c.clone());
    let one = Biv::one();
    let quadratic = one
        .subtract(&one.add(&x).multiply(&z).scale(&int(2)))
        .add(&one.subtract(&x).multiply(&z).power(2));
    let denominator = one
        .subtract(&z)
        .multiply(&one.subtract(&x.multiply(&z)))
        .multiply(&quadratic)
        .power(2);
    denominator
        .rows()
        .iter()
        .enumerate()
        .skip(1)
        .all(|(lag, row)| {
            let Some(term) = shape.terms.get(&(lag, 0)) else {
                return false;
            };
            x_degree(term) == row.len().checked_sub(1)
                && row.iter().enumerate().all(|(j, a)| {
                    let column = x_column(term, j);
                    if a.is_zero() {
                        column.is_empty()
                    } else {
                        column == scale(&shape.denominator, &(-a))
                    }
                })
        })
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    _rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    if seeds.len() < 8 || shape.terms.len() != 8 {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    let degree = seeds[0].len().checked_sub(1)?;
    if degree.checked_add(seeds.len())? > 65
        || seeds.iter().enumerate().any(|(i, row)| {
            row.len() != degree + i + 1 || row[0].is_zero() || row[degree + i].is_zero()
        })
    {
        return None;
    }
    let factor = &seeds[0][0];
    let r = &seeds[1][0] / factor;
    let c = seeds[1].last()? / (seeds[0].last()? * &r);
    if !c.is_positive() || !matches_rule(shape, &c, &r) {
        return None;
    }
    // [x] p_n = m + (m-1)(a+bn), m=binomial(2n,2) for n>=2.
    let weight = |n: usize| {
        let row = &seeds[n - degree];
        let m = int(n * (2 * n - 1));
        (&row[1] / (&row[0] * &c) - &m) / (m - Q::one())
    };
    let n = degree.max(2);
    let initial = weight(n);
    let slope = weight(n + 1) - &initial;
    let intercept = initial - int(n) * &slope;
    if slope.is_negative() || intercept.is_negative() {
        return None;
    }
    let mut row_scale = factor.clone();
    for (i, row) in seeds.iter().enumerate() {
        let n = degree + i;
        let w = &intercept + int(n) * &slope;
        let mut power = row_scale.clone();
        for (k, v) in row.iter().enumerate() {
            let coeff = (Q::one() + &w) * choose(2 * n, 2 * k) - &w;
            if &power * coeff != *v {
                return None;
            }
            power *= &c;
        }
        row_scale *= &r;
    }
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "even_binomial_geometric",
        "the order-eight recurrence annihilates both components with affine row weights",
        Ok(format!(
            "verified all eight lag multipliers and {} supplied rows exactly",
            seeds.len()
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "cosine_extrema",
        "the geometric sum cannot change the signs at the cosine extrema",
        Ok(format!(
            "nonnegative weights w_n={intercept}+({slope})n, consecutive signs \
            alternate at angles j pi/(2n)"
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "cosine_interlacing",
        "the change in normalized weight preserves alternation at the zeros of the previous row",
        Ok(
            "h_n=w_n/(1+w_n), 0 <= h_(n+1)-h_n <= (1-h_n)/n for n >= 1. \
            At interior zeros the relative error is at most 1/2+1/(2 sqrt(3)) < 1"
                .into(),
        ),
    ));
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::PerturbedCosine {
            first_degree: degree,
            intercept: intercept.to_string(),
            slope: slope.to_string(),
            scale: factor.to_string(),
            argument_scale: c.to_string(),
            row_ratio: r.to_string(),
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+j) = ({factor}) ({r})^j p_n({c}x), n={degree}+j, p_n(x)=sum_k \
            ((1+w_n) binom(2n,2k)-w_n) x^k, w_n={intercept}+({slope})n \
            (doc/perturbed-cosine.md)"
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: Some(first + 1),
            interlacing: Some(RowInterlacing::Strict),
            simple_roots: true,
            root_region: Some(RootInterval::from_real(&RealInterval {
                lower: None,
                lower_closed: false,
                upper: Some(Q::zero()),
                upper_closed: false,
            })),
            statement: format!(
                "For j >= 0, P_({first}+j) has {degree} + j simple negative roots and \
                strictly interlaces the next row."
            ),
        },
    })
}
