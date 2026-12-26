//! Recover Eulerian rows perturbed by binomial powers or geometric sums.
//! See doc/eulerian-residual.md and doc/eulerian-geometric.md.

use super::*;
use crate::vec_poly::{add, derivative, mul, scale, sub};

const MAX_DEGREE: usize = 64;

// The true row index n may differ from the input index by a constant.
// Compare the complete operator after clearing n-2 and the input
// denominator. The lag multipliers include geometric row scaling.
fn operators(shape: &RecurrenceShape, shift: Q, r: &Q, c: &Q) -> bool {
    if shape.terms.len() == 6 {
        return geometric_operators(shape, shift, r, c);
    }
    let n = [shift.clone(), Q::one()];
    let a = [shift.clone() - int(2), Q::one()];
    let b = [shift - Q::one(), Q::one()];
    let f = &shape.denominator;
    let first = scale(f, r);
    let second = scale(&mul(&first, &b), &(-r));
    let square = c * c;
    let check = |key, columns: &[Vec<Q>]| {
        shape.terms.get(&key).is_some_and(|term| {
            x_degree(term).is_some_and(|degree| degree < columns.len())
                && columns.iter().enumerate().all(|(j, expected)| {
                    vec_poly::is_zero(&sub(&mul(&a, &x_column(term, j)), expected))
                })
        })
    };
    if shape.terms.len() == 3 {
        // At level zero the shorter defining rule needs no elimination.
        let v = mul(&first, &a);
        return check((1, 0), &[v.clone(), scale(&mul(&v, &n), c)])
            && check((1, 1), &[vec![], v.clone(), scale(&v, &(-c))])
            && check((2, 0), &[vec![], scale(&mul(&second, &a), c)]);
    }
    let linear = if shape.terms.len() == 5 {
        // The extra term -(n-1)cx P_(n-2) contributes to two lags.
        let third = scale(&mul(&second, &a), &(-r * c));
        if !check((3, 0), &[vec![], third.clone(), scale(&third, c)]) {
            return false;
        }
        add(&n, &a)
    } else {
        n.to_vec()
    };
    let v = mul(&first, &a);
    check(
        (1, 0),
        &[
            mul(&first, &add(&a, &b)),
            scale(&mul(&first, &add(&mul(&a, &n), &b)), c),
        ],
    ) && check((1, 1), &[vec![], v.clone(), scale(&v, &(-c))])
        && check(
            (2, 0),
            &[
                second.clone(),
                scale(&mul(&second, &linear), c),
                scale(&mul(&second, &b), &square),
            ],
        )
        && check(
            (2, 1),
            &[vec![], second.clone(), vec![], scale(&second, &(-square))],
        )
}

// For the geometric sum, apply the order-two recurrence of S_n to
// [P_n - R_n P_(n-1)]/(n+1), clearing n(n-1). Unlike the binomial
// perturbation this leaves a derivative at lag three.
fn geometric_operators(shape: &RecurrenceShape, shift: Q, r: &Q, c: &Q) -> bool {
    let n = [shift, Q::one()];
    let a = sub(&n, &[int(2)]);
    let b = sub(&n, &[Q::one()]);
    let e = add(&n, &[Q::one()]);
    let divisor = mul(&n, &b);
    let common = scale(&shape.denominator, r);
    let u = mul(&common, &divisor);
    let v = mul(&common, &mul(&e, &b));
    let w = scale(&mul(&common, &mul(&n, &e)), c);
    let second = scale(&v, &(-r));
    let third = scale(&w, &(r * r));
    let check = |key, columns: &[Vec<Q>]| {
        shape.terms.get(&key).is_some_and(|term| {
            x_degree(term).is_some_and(|degree| degree < columns.len())
                && columns.iter().enumerate().all(|(j, expected)| {
                    vec_poly::is_zero(&sub(&mul(&divisor, &x_column(term, j)), expected))
                })
        })
    };
    check((1, 0), &[add(&u, &v), scale(&add(&mul(&u, &n), &v), c)])
        && check((1, 1), &[vec![], u.clone(), scale(&u, &(-c))])
        && check(
            (2, 0),
            &[
                second.clone(),
                sub(&scale(&mul(&second, &n), c), &scale(&w, r)),
                scale(&mul(&second, &b), &(c * c)),
            ],
        )
        && check(
            (2, 1),
            &[vec![], second.clone(), vec![], scale(&second, &(-c * c))],
        )
        && check((3, 0), &[vec![], third.clone(), scale(&mul(&third, &a), c)])
        && check(
            (3, 1),
            &[vec![], vec![], third.clone(), scale(&third, &(-c))],
        )
}

// Generate E_(n+1)(cx) and (1+cx)^n independently of the input rule.
// Return the constant factor of the first nonzero row.
fn match_seeds(rows: &[Vec<Q>], degree: usize, r: &Q, c: &Q) -> Option<Q> {
    let mut e = vec![Q::one()];
    let mut b = e.clone();
    let mut factor = None;
    let mut power = Q::one();
    for n in 1..degree + rows.len() {
        e = add(
            &mul(&[Q::one(), int(n) * c], &e),
            &mul(&[Q::zero(), Q::one(), -c], &derivative(&e)),
        );
        b = mul(&[Q::one(), c.clone()], &b);
        if n >= degree {
            let row = &rows[n - degree];
            let diff = sub(&e, &b);
            let initial = factor.get_or_insert_with(|| &row[1] / &diff[1]);
            if initial.is_zero() || scale(&diff, &(&power * &*initial)) != *row {
                return None;
            }
            power *= r;
        }
    }
    factor
}

fn scales(shape: &RecurrenceShape, shift: Q) -> Option<(Q, Q)> {
    let v = shape.terms.get(&(1, 1))?;
    let f = &shape.denominator;
    let lead = f.last()?;
    let linear = vec_poly::coeff(&x_column(v, 1), f.len() - 1);
    if linear.is_zero() || lead.is_zero() {
        return None;
    }
    let r = &linear / lead;
    let c = -vec_poly::coeff(&x_column(v, 2), f.len() - 1) / &linear;
    if !c.is_positive() || !operators(shape, shift, &r, &c) {
        return None;
    }
    Some((r, c))
}

fn difference(
    shape: &RecurrenceShape,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<(ResidueConeCertificate, Vec<LiftHypothesis>, String)> {
    if shape.terms.len() != 4 || seeds.len() < 2 {
        return None;
    }
    let prefix = seeds.iter().position(|row| !vec_poly::is_zero(row))?;
    let rows = &seeds[prefix..];
    let degree = rows[0].len();
    if degree < 2
        || (prefix != 0 && (prefix > 2 || degree != 2))
        || degree.checked_add(rows.len() - 1)? > MAX_DEGREE
        || rows
            .iter()
            .enumerate()
            .any(|(i, row)| row.len() != degree + i || !row[0].is_zero())
    {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    let base = first + prefix;
    let (r, c) = scales(shape, int(degree) - int(base))?;
    let factor = match_seeds(rows, degree, &r, &c)?;
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "eulerian_residual",
        "the Eulerian difference has the supplied seeds and satisfies the lag-two operator identity",
        Ok(format!(
            "checked {} seeds including {prefix} zero rows, both lags checked in Q[n,x], first computed degree {} exceeds 2",
            seeds.len(), degree + rows.len()
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "gamma_residue_bound",
        "the total variation of the signed residues stays small enough for strict alternation after division by x",
        Ok("M_4=1, M_n <= 3(3/2)^(n-5) for n >= 5, alpha_n (1+M_n)/2 <= 10/26 for n >= 5".into()),
    ));
    let normal = format!(
        "P_({base}+j) = ({factor}) ({r})^j (E_(n+1)(cx)-(1+cx)^n), n={degree}+j, c={c} (doc/eulerian-residual.md)"
    );
    Some((
        ResidueConeCertificate::EulerianResidual {
            prefix,
            first_degree: degree,
            scale: format_rational_coeff(&factor),
            row_ratio: format_rational_coeff(&r),
            argument_scale: format_rational_coeff(&c),
        },
        hypotheses,
        normal,
    ))
}

// Generate F_n and the binomial row independently. The linear
// coefficient in degree >=2 fixes the multiplier of F_n.
#[derive(Clone, Copy, PartialEq)]
enum Family {
    BinomialEulerian,
    BinomialLevel,
    Geometric,
}

fn level_seeds(rows: &[Vec<Q>], degree: usize, r: &Q, c: &Q, family: Family) -> Option<Q> {
    let m = if family == Family::BinomialEulerian {
        Q::one()
    } else {
        let k = 2usize.saturating_sub(degree);
        let n = degree + k;
        let row = rows.get(k)?;
        if row[0].is_zero() {
            return None;
        }
        let (base, slope) = if family == Family::Geometric {
            (Q::one(), int(2).pow(n as i32 + 1) - int(n + 3))
        } else {
            (int(n), int(2).pow(n as i32) - int(n + 1))
        };
        let m = (&row[1] / (&row[0] * c) - base) / slope;
        if m < Q::one() {
            return None;
        }
        m
    };
    let mut factor = rows[0][0].clone();
    let mut f = vec![Q::one()];
    let mut older = vec![Q::zero()];
    let mut b = f.clone();
    for n in 0..degree + rows.len() {
        if n >= degree {
            let expected = add(&b, &scale(&sub(&f, &b), &m));
            if scale(&expected, &factor) != rows[n - degree] {
                return None;
            }
            factor *= r;
        }
        let next = add(
            &mul(&[Q::one(), int(n + 1) * c], &f),
            &mul(&[Q::zero(), Q::one(), -c], &derivative(&f)),
        );
        if family == Family::Geometric {
            f = next;
            b.push(b.last()? * c);
        } else {
            let next = sub(&next, &mul(&[Q::zero(), int(n) * c], &older));
            older = f;
            f = next;
            b = mul(&b, &[Q::one(), c.clone()]);
        }
    }
    Some(m)
}

pub(super) fn recognize(
    _rule: &Recurrence,
    shape: &RecurrenceShape,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<(ResidueConeCertificate, Vec<LiftHypothesis>, String)> {
    let (family, minimum) = match shape.terms.len() {
        3 => (Family::BinomialEulerian, 2),
        5 => (Family::BinomialLevel, 3),
        6 => (Family::Geometric, 3),
        _ => return difference(shape, first, seeds),
    };
    if seeds.len() < minimum || seeds[0].first()?.is_zero() {
        return None;
    }
    let degree = seeds[0].len().checked_sub(1)?;
    if degree.checked_add(seeds.len() - 1)? > MAX_DEGREE
        || seeds
            .iter()
            .enumerate()
            .any(|(i, row)| row.len() != degree + i + 1)
    {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    let (r, c) = scales(shape, int(degree) - int(first))?;
    let m = level_seeds(seeds, degree, &r, &c, family)?;
    let factor = &seeds[0][0];
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    if family == Family::Geometric {
        hypotheses.push(exact_hypothesis(
            "geometric_residual",
            "the three lag operators and every seed agree with the Eulerian and geometric rows",
            Ok(format!(
                "verified all coefficients in Q[n,x] and {} seeds, m={m} >= 1",
                seeds.len()
            )),
        ));
        hypotheses.push(exact_hypothesis("endpoint_residue_bound",
            "both endpoint estimates give simple negative roots at every level 1-1/m",
            Ok("M_n <= (5/6)^(n-8)/25 for n >= 8, giving the level-one comparison (doc/eulerian-geometric.md)".into())));
        let normal = format!("P_({first}+j) = ({factor}) ({r})^j (m E_(n+1)(cx)-(m-1) sum_(k=0)^n (cx)^k), n={degree}+j, m={m}, c={c} (doc/eulerian-geometric.md)");
        return Some((
            ResidueConeCertificate::EulerianGeometric {
                first_degree: degree,
                scale: format_rational_coeff(factor),
                row_ratio: format_rational_coeff(&r),
                argument_scale: format_rational_coeff(&c),
                multiplier: format_rational_coeff(&m),
            },
            hypotheses,
            normal,
        ));
    }
    hypotheses.push(exact_hypothesis(
        "eulerian_level",
        "the operator identity and all seeds agree with the binomial perturbation",
        Ok(format!(
            "checked all coefficients in Q[n,x] and {} seeds, m={m} >= 1",
            seeds.len()
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "gamma_residue_bound",
        "the gamma polynomials at each fixed level in [0,1) have simple negative roots and strictly alternate",
        Ok("older row contribution bounded at y=1/4, signed residues satisfy n tau_n <= 1/25 for n >= 9 (doc/eulerian-residual.md)".into()),
    ));
    let normal = format!("P_({first}+j) = ({factor}) ({r})^j (m F_n(cx)-(m-1)(1+cx)^n), n={degree}+j, m={m}, c={c} (doc/eulerian-residual.md)");
    Some((
        ResidueConeCertificate::EulerianLevel {
            first_degree: degree,
            scale: format_rational_coeff(factor),
            row_ratio: format_rational_coeff(&r),
            argument_scale: format_rational_coeff(&c),
            multiplier: format_rational_coeff(&m),
        },
        hypotheses,
        normal,
    ))
}
