//! Recover a first-order Eulerian recurrence whose constant term depends
//! on parity, from a lag-two rule with no parity tests. See doc/parity-euler.md.

use super::*;
use crate::vec_poly::{add, derivative, mul, scale, sub};
use num_traits::ToPrimitive;

const MAX_ORDER: usize = 64;

struct Family {
    first_order: usize,
    parameter: Q,
    argument: Q,
    ratio: Q,
}

// In the supplied index i, put n = first_order + i - first.
// For p_n(cx) times a geometric scale r^i, the three multipliers are
//   cr x/2, c r² x [A + cx ((n-1)(n-1/2)-A)], c r² x²(1-cx)(n-1/2),
// where 4A=2+(n-1)(2a+4-n). Compare every column over the common f(i).
fn recover(shape: &RecurrenceShape, first: usize) -> Option<Family> {
    let l = shape.terms.get(&(1, 0))?;
    let u = shape.terms.get(&(2, 0))?;
    let v = shape.terms.get(&(2, 1))?;
    if shape.terms.len() != 3
        || x_degree(l) != Some(1)
        || x_degree(u) != Some(2)
        || x_degree(v) != Some(3)
        || [l, u, v].iter().any(|p| !x_column(p, 0).is_empty())
        || !x_column(v, 1).is_empty()
    {
        return None;
    }
    let f = &shape.denominator;
    let v2 = x_column(v, 2);
    let v3 = x_column(v, 3);
    let argument = -v3.last()? / v2.last()?;
    if !argument.is_positive() {
        return None;
    }
    let linear = x_column(l, 1);
    let ratio = int(2) * linear.last()? / (f.last()? * &argument);
    if ratio.is_zero()
        || linear != scale(f, &(&argument * &ratio / int(2)))
        || v3 != scale(&v2, &(-&argument))
    {
        return None;
    }
    // Divide the linear and quadratic expressions by matching their
    // coefficients from the top. Check the full identities afterwards.
    let g = scale(f, &(&argument * &ratio * &ratio));
    let offset_terms = sub(&v2, &mul(&g, &[Q::zero(), Q::one()]));
    let half = Q::one() / int(2);
    let shift = vec_poly::coeff(&offset_terms, g.len() - 1) / g.last()? + &half;
    let start = &shift + int(first);
    if !start.is_integer() || v2 != mul(&g, &[&shift - half, Q::one()]) {
        return None;
    }
    let first_order = start.to_integer().to_usize()?;
    let previous = [shift.clone() - Q::one(), Q::one()];
    let u1 = x_column(u, 1);
    let extra = sub(
        &sub(&scale(&u1, &int(4)), &scale(&g, &int(2))),
        &mul(&mul(&g, &previous), &[int(4) - shift, -Q::one()]),
    );
    let parameter = vec_poly::coeff(&extra, g.len()) / (int(2) * g.last()?);
    if !parameter.is_positive()
        || parameter > Q::one()
        || extra != scale(&mul(&g, &previous), &(int(2) * &parameter))
        || x_column(u, 2) != scale(&sub(&mul(&previous, &v2), &u1), &argument)
    {
        return None;
    }
    Some(Family {
        first_order,
        parameter,
        argument,
        ratio,
    })
}

impl Family {
    // Generate the normalized rows directly from the two parity steps,
    // independently of the input lag-two operator.
    fn check_seeds(&self, seeds: &[Vec<Q>]) -> Option<Q> {
        let n_max = self.first_order.checked_add(seeds.len() - 1)?;
        if n_max > MAX_ORDER {
            return None;
        }
        let c = &self.argument;
        let v = [Q::zero(), Q::one(), -c];
        let mut row = vec![Q::one()];
        let mut factor = Q::one();
        let mut initial = None;
        for n in 0..=n_max {
            if n > 0 {
                let b = if n % 2 == 0 {
                    Q::one()
                } else {
                    self.parameter.clone()
                } - int(n / 2);
                row = add(
                    &mul(&[b.clone(), (int(n) - b) * c], &row),
                    &mul(&v, &derivative(&row)),
                );
            }
            if n >= self.first_order {
                let seed = &seeds[n - self.first_order];
                if n == self.first_order {
                    factor = seed.last()? / row.last()?;
                    initial = Some(factor.clone());
                }
                if factor.is_zero() || scale(&row, &factor) != *seed {
                    return None;
                }
                factor *= &self.ratio;
            }
        }
        initial
    }
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    _rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    if seeds.len() < 2 {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    let family = recover(shape, first)?;
    let factor = family.check_seeds(seeds)?;
    let Family {
        first_order,
        parameter,
        argument,
        ratio,
    } = family;
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "parity_euler",
        "the Eulerian recurrence on even and odd indices gives every seed and the \
            lag-two operator",
        Ok(format!(
            "checked {} seeds and all three multipliers in Q[i,x], 0 < a = {parameter} <= 1",
            seeds.len()
        )),
    ));
    let region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: true,
    };
    let skip = if first_order == 0 && parameter.is_one() {
        2
    } else {
        1
    };
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::ParityEuler {
            first_order,
            parameter: parameter.to_string(),
            scale: factor.to_string(),
            argument_scale: argument.to_string(),
            row_ratio: ratio.to_string(),
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+j) = ({factor}) ({ratio})^j p_n({argument}x), \
                n={first_order}+j, p_0=1, p_n=(b_n+(n-b_n)x+x(1-x)D)p_(n-1), b_(2h)=1-h, \
                b_(2h+1)={parameter}-h (doc/parity-euler.md)"
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: Some(first + skip),
            interlacing: Some(RowInterlacing::Weak),
            simple_roots: false,
            root_region: Some(RootInterval::from_real(&region)),
            statement: format!(
                "For j >= 0, P_({first}+j) has a zero of multiplicity \
                    floor(({first_order}+j)/2) at zero and all other roots simple and \
                    negative. Consecutive rows interlace weakly from index {}.",
                first + skip
            ),
        },
    })
}
