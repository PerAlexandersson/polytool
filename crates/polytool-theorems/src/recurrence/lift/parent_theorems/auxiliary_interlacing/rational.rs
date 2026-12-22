//! Divide out the factor 1-z of a cubic denominator. The quadratic
//! factor gives an even binomial section or a Chebyshev sequence.
//! See doc/rational-interlacing.md for the two sign arguments.

use super::*;
use crate::vec_poly::{add, mul, scale};

// Require the entire multiplier to equal the proposed polynomial in x
// times the scalar denominator d(n). This also rules out extra derivatives.
fn matches_rule(shape: &RecurrenceShape, lags: &[Vec<Q>; 3]) -> bool {
    shape.terms.len() == 3
        && lags.iter().enumerate().all(|(i, expected)| {
            let Some(term) = shape.terms.get(&(i + 1, 0)) else {
                return false;
            };
            x_width(term) == expected.len()
                && expected.iter().enumerate().all(|(j, coefficient)| {
                    x_column(term, j) == scale(&shape.denominator, coefficient)
                })
        })
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    _rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let [p, q, r, ..] = seeds else { return None };
    if shape.terms.len() != 3 || p.len() != 1 || p[0].is_zero() || !(1..=2).contains(&q.len()) {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    let tail = q.len() == 1;
    let lag = if tail { 2 } else { 1 };
    let c = x_column(shape.terms.get(&(lag, 0))?, 1).last()? / shape.denominator.last()?;
    if !c.is_positive() {
        return None;
    }
    let lags = if tail {
        [vec![int(3)], vec![-int(3), c.clone()], vec![Q::one(), -&c]]
    } else {
        [vec![int(3), c.clone()], vec![-int(3), -&c], vec![Q::one()]]
    };
    if !matches_rule(shape, &lags) {
        return None;
    }
    let mut region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: false,
    };
    let (certificate, normal_form, statement) = if tail {
        let k = &p[0];
        if q[0] != int(3) * k || *r != vec![int(6) * k, k * &c] {
            return None;
        }
        (
            AuxiliaryInterlacingCertificate::EvenBinomialTail {
                c: c.to_string(),
                scale: k.to_string(),
            },
            format!("P_({first}+n) = {k} sum_j binom(n+2,2j+2) ({c} x)^j"),
            format!(
                "For n >= 0, P_({first}+n) has floor(n/2) simple negative roots. \
                     Consecutive rows alternate strictly whenever the later row is nonconstant."
            ),
        )
    } else {
        // P_(first+n) = K (2 T_n(1 + c x/2) - level).
        let k = &q[1] / &c;
        if k.is_zero() || q[0] != p[0] || *r != vec![p[0].clone(), int(4) * &q[1], &c * &q[1]] {
            return None;
        }
        let level = int(2) - &p[0] / &k;
        if level.abs() >= int(2) {
            return None;
        }
        let lower = -int(4) / &c;
        region.lower = Some(lower.clone());
        (
            AuxiliaryInterlacingCertificate::ChebyshevLevel {
                c: c.to_string(),
                level: level.to_string(),
                scale: k.to_string(),
            },
            format!("P_({first}+n) = {k} (2 T_n(1 + {c} x/2) - ({level}))"),
            format!("For n >= 0, P_({first}+n) has n simple roots in ({lower}, 0)."),
        )
    };
    // Use the cancelled rule even if the input's scalar denominator
    // vanishes at an index in the prescribed prefix.
    for rows in seeds.windows(4) {
        let next = lags
            .iter()
            .zip(rows[..3].iter().rev())
            .fold(vec![Q::zero()], |sum, (a, row)| add(&sum, &mul(a, row)));
        if rows[3] != next {
            return None;
        }
    }
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "rational_identity",
        "the cubic denominator and all seeds agree with the recovered family",
        Ok(format!(
            "verified all three multipliers and {} rows exactly, c = {c} > 0",
            seeds.len()
        )),
    ));
    Some(Proof {
        certificate,
        hypotheses,
        normal_form,
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: tail.then_some(first + 2),
            // Strict in the report schema requires a degree increase.
            interlacing: tail.then_some(RowInterlacing::Weak),
            simple_roots: true,
            root_region: Some(RootInterval::from_real(&region)),
            statement,
        },
    })
}
