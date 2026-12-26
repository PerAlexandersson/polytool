//! Diagonal rows of a rising factorial triangle. A change of coefficient
//! weights gives an interlacing pair. See doc/diagonal-stirling.md.

use super::*;
use crate::vec_poly::scale;

const MAX_DEGREE: usize = 64;

// The only monomial of a derivative term of order j is x^(j+1).
fn column(shape: &RecurrenceShape, lag: usize, order: usize) -> Option<Vec<Q>> {
    let p = shape.terms.get(&(lag, order))?;
    if x_degree(p) != Some(order + 1) || (0..=order).any(|i| !x_column(p, i).is_empty()) {
        return None;
    }
    Some(x_column(p, order + 1))
}

// Generate the elementary symmetric functions e_k(b,...,b+length-1).
// Each coefficient occurs in degree n=length+k-1 of the row sequence.
// This checks shifted starts independently of the differential rule.
fn check_rows(seeds: &[Vec<Q>], degree: usize, b: &Q, c: &Q, r: &Q, factor: &Q) -> bool {
    let last = degree + seeds.len() - 1;
    let mut expected: Vec<_> = (degree..=last).map(|n| vec![Q::zero(); n + 1]).collect();
    let mut e = vec![Q::one()];
    for length in 1..=last + 1 {
        let term = b + int(length - 1);
        e.push(Q::zero());
        for k in (1..=length).rev() {
            let change = &term * &e[k - 1];
            e[k] -= change;
        }
        for (k, v) in e.iter().enumerate() {
            let n = length + k - 1;
            if (degree..=last).contains(&n) {
                expected[n - degree][length - 1] = v.clone();
            }
        }
    }
    let mut row_scale = factor.clone();
    for (row, reference) in seeds.iter().zip(expected) {
        let mut power = row_scale.clone();
        for (x, y) in row.iter().zip(reference) {
            if x != &(y * &power) {
                return false;
            }
            power *= c;
        }
        row_scale *= r;
    }
    true
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    _rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    if seeds.len() < 2 || shape.terms.len() != 3 {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    let degree = seeds[0].len().checked_sub(1)?;
    if degree.checked_add(seeds.len() - 1)? > MAX_DEGREE
        || seeds
            .iter()
            .enumerate()
            .any(|(i, row)| row.len() != degree + i + 1 || row[degree + i].is_zero())
    {
        return None;
    }
    let a = column(shape, 1, 0)?;
    let u = column(shape, 2, 0)?;
    let v = column(shape, 2, 1)?;
    let r = -v.last()? / a.last()?;
    let c = a.last()? / (shape.denominator.last()? * &r);
    let b = u.last()? / v.last()? - Q::one();
    if !b.is_positive()
        || !c.is_positive()
        || a != scale(&shape.denominator, &(&c * &r))
        || v != scale(&a, &(-&r))
        || u != scale(&v, &(&b + Q::one()))
    {
        return None;
    }
    let factor = seeds[0].last()? / c.pow(degree as i32);
    if !check_rows(seeds, degree, &b, &c, &r, &factor) {
        return None;
    }
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "stirling_diagonal",
        "the initial rows are diagonals of the signed factorial triangle and both \
            lag operators match",
        Ok(format!(
            "verified all three multipliers and {} supplied rows, b={b} > 0",
            seeds.len()
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "laguerre_multiplier",
        "the rising-factorial weights give an interlacing pair and the reversed \
            Laguerre multiplier removes the weights",
        Ok(
            "degree floor(m/2), Laguerre parameter b+m-floor(m/2)-1 > -1, followed by \
            x times the ratio at -1/x"
                .into(),
        ),
    ));
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::DiagonalStirling {
            first_degree: degree,
            parameter: b.to_string(),
            scale: factor.to_string(),
            argument_scale: c.to_string(),
            row_ratio: r.to_string(),
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+j) = ({factor}) ({r})^j p_n({c}x), n={degree}+j, p_0=1, \
            p_1=x-b, p_n=x p_(n-1)-x(b+1+xD)p_(n-2), b={b} \
            (doc/diagonal-stirling.md)"
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: Some(first + 1),
            interlacing: Some(RowInterlacing::Weak),
            simple_roots: false,
            root_region: Some(RootInterval::from_real(&RealInterval {
                lower: Some(Q::zero()),
                lower_closed: true,
                upper: None,
                upper_closed: false,
            })),
            statement: format!(
                "For j >= 0, P_({first}+j) has only nonnegative roots, with multiplicity \
                floor(({degree}+j)/2) at zero. Consecutive rows interlace weakly."
            ),
        },
    })
}
