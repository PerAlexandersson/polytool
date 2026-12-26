//! Two weights on binomial cubes, including an independent term at the
//! two endpoints. See doc/binomial-cube.md for the two root arguments.

use super::*;
use crate::numeric::binomial_bigrational as choose;
use crate::recurrence::implicit::algebra::Biv;

struct Family {
    degree: usize,
    scale: Q,
    r: Q,
    c: Q,
    beta: Q,
    endpoints: bool,
}

impl Family {
    // All normalized rows have constant and leading coefficients one.
    // In degree n >= 2 the coefficient of x fixes beta for either model.
    fn recover(rows: &[Vec<Q>], degree: usize, endpoints: bool) -> Option<Self> {
        let scale = rows[0][0].clone();
        let r = &rows[1][0] / &scale;
        let c = rows[1].last()? / (rows[0].last()? * &r);
        if !c.is_positive() {
            return None;
        }
        let i = 2usize.saturating_sub(degree);
        let n = degree + i;
        let second = &rows[i][1] / (&rows[i][0] * &c);
        let base = int(usize::from(!endpoints));
        let beta = (second / int(n * n * (n + 1) / 2) - &base) * int(n) / int(2 * (n - 1));
        if beta.is_negative() || (endpoints && int(3) * &beta < int(2)) {
            return None;
        }
        let mut factor = scale.clone();
        for (i, row) in rows.iter().enumerate() {
            let n = degree + i;
            let mut power = factor.clone();
            for (k, actual) in row.iter().enumerate() {
                let v = if k == 0 || k == n {
                    Q::one()
                } else {
                    let b = choose(n, k).pow(3) * int(n + 1) / int((k + 1) * (n - k + 1));
                    b * (&base + &beta * int(2 * k * (n - k)) / int(n))
                };
                if actual != &(v * &power) {
                    return None;
                }
                power *= &c;
            }
            factor *= &r;
        }
        Some(Self {
            degree,
            scale,
            r,
            c,
            beta,
            endpoints,
        })
    }

    // Work in (input index, k). Divide out B(n,k) and clear the common
    // denominator prod_{i=0}^lag p(n-i), p(t)=t²(t+1). The extra factor
    // p(n-h) clears the weight denominator n-h even at the last lag.
    fn identity(&self, shape: &RecurrenceShape, first: usize, lag: usize) -> bool {
        let n = Biv::new(vec![vec![int(self.degree) - int(first)], vec![Q::one()]]);
        let k = Biv::monomial(0, 1, Q::one());
        let l = n.subtract(&k);
        let minus = |t: &Biv, j: usize| t.subtract(&Biv::constant(int(j)));
        let p = |t: &Biv| t.power(2).multiply(&t.add(&Biv::one()));
        let falling = |t: &Biv| {
            let mut values = vec![Biv::one()];
            for j in 0..lag {
                values.push(values[j].multiply(&p(&minus(t, j))));
            }
            values
        };
        let left = falling(&k);
        let right = falling(&l);
        let mut polynomial = Biv::zero();
        let mut low = vec![Biv::zero(); lag + 1];
        let mut high = low.clone();
        let mut terms = shape.terms.clone();
        terms.insert((0, 0), shape.denominator.iter().map(|x| vec![-x]).collect());
        for (&(h, d), coeff) in &terms {
            let m = minus(&n, h);
            let mut denom = m.multiply(&m.add(&Biv::one()));
            for a in h + 1..=lag {
                denom = denom.multiply(&p(&minus(&n, a)));
            }
            for j in 0..=h {
                let column = x_column(coeff, d + j);
                if column.is_empty() {
                    continue;
                }
                let term = Biv::from_index_polynomial(&column)
                    .scale(&(Q::one() / (self.r.pow(h as i32) * self.c.pow(j as i32))));
                // x^(j+d) D^d reads column k-j of row n-h.
                let derivative =
                    |t: &Biv| (0..d).fold(Biv::one(), |acc, i| acc.multiply(&minus(t, i)));
                let a = minus(&k, j);
                let b = minus(&l, h - j);
                let mut weight = a.multiply(&b).scale(&(int(2) * &self.beta));
                if !self.endpoints {
                    weight = weight.add(&m);
                } else {
                    // The series 1 + x^(n-h) has to satisfy the same rule.
                    if d == 0 {
                        low[j] = low[j].add(&term);
                    }
                    high[h - j] = high[h - j].add(&term.multiply(&derivative(&m)));
                }
                let v = term
                    .multiply(&derivative(&a))
                    .multiply(&weight)
                    .multiply(&denom)
                    .multiply(&left[j])
                    .multiply(&right[h - j]);
                polynomial = polynomial.add(&v);
            }
        }
        polynomial.is_zero() && low.iter().chain(&high).all(Biv::is_zero)
    }
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let degree = seeds.first()?.len().checked_sub(1)?;
    let lag = shape.terms.keys().map(|&(h, _)| h).max()?;
    // The operator identity uses n-h > 0. Check the possible step out of
    // row zero separately even when the supplied record has exactly lag seeds.
    let count = seeds.len().max(3).max(lag.checked_add(1)?);
    if degree.checked_add(count)? > 48
        || lag > 8
        || shape.terms.len() > 32
        || shape.denominator.len() > 9
        || shape.terms.iter().any(|(&(h, d), a)| {
            d > 6
                || a.len() > 9
                || x_degree(a).is_some_and(|j| j > d + h)
                || (0..d).any(|j| !x_column(a, j).is_empty())
        })
        || seeds
            .iter()
            .enumerate()
            .any(|(i, row)| row.len() != degree + i + 1 || row[0].is_zero())
    {
        return None;
    }
    first.checked_add(count)?;
    let rows = rule.generate_rows_rational(seeds, first, count).ok()?;
    if rows.iter().enumerate().any(|(i, row)| {
        row.len() != degree + i + 1 || row[0].is_zero() || row[degree + i].is_zero()
    }) {
        return None;
    }
    let family = [true, false].into_iter().find_map(|endpoints| {
        Family::recover(&rows, degree, endpoints).filter(|p| p.identity(shape, first, lag))
    })?;
    let Family {
        scale,
        c,
        r,
        beta,
        endpoints,
        ..
    } = family;
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, first + seeds.len())
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "binomial_cube_identity",
        "the full coefficient recurrence holds after clearing factorials and \
            comparing the support boundaries",
        Ok(format!(
            "{count} rows checked, zero residual in Q[n,k] through lag {lag}, \
            endpoint correction = {endpoints}"
        )),
    ));
    let (label, reason, description) = if endpoints {
        (
            "endpoint_convolution",
            format!(
                "3 beta >= 2, beta = {beta}. The increasing extremal values allow the \
            constant 1/beta."
            ),
            "2 beta k(n-k)/n times B(n,k), with endpoints replaced by 1",
        )
    } else {
        (
            "diagonal_weights",
            format!(
                "beta = {beta} >= 0, the weight splits into two positive linear diagonal \
            factors when beta > 0."
            ),
            "(1 + 2 beta k(n-k)/n) times B(n,k)",
        )
    };
    hypotheses.push(exact_hypothesis(
        label,
        "the coefficient model has only negative roots",
        Ok(reason),
    ));
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::BinomialCube {
            first_degree: degree,
            scale: scale.to_string(),
            row_ratio: r.to_string(),
            argument_scale: c.to_string(),
            beta: beta.to_string(),
            endpoints,
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+j) = ({scale}) ({r})^j p_n({c}x), n={degree}+j, p_0=1. For \
            n>0, [x^k]p_n = {description}, B(n,k)=binom(n,k)^3 (n+1)/((k+1)(n-k+1)) \
            (doc/binomial-cube.md)"
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: endpoints.then_some(first + 1),
            interlacing: endpoints.then_some(RowInterlacing::Weak),
            simple_roots: false,
            root_region: Some(RootInterval::from_real(&RealInterval {
                lower: None,
                lower_closed: false,
                upper: Some(Q::zero()),
                upper_closed: false,
            })),
            statement: format!(
                "For n >= {first}, all roots of P_n are negative.{}",
                if endpoints {
                    " Consecutive rows interlace weakly."
                } else {
                    ""
                }
            ),
        },
    })
}
