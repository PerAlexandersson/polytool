//! Perturbations of even binomial sections and shifted Legendre polynomials.
//! Recover the argument scale and perturbation from two linear coefficients,
//! then check all seeds and the generating function. See doc/perturbed-binomial.md.

use super::*;
use crate::numeric::binomial_bigrational as choose;
use crate::recurrence::implicit::algebra::Biv;

#[derive(Clone, Copy)]
enum Family {
    Even,
    Legendre,
}

impl Family {
    // Coefficient of u^k before the substitution u=cx and common scaling.
    fn coefficient(self, n: usize, k: usize, lambda: &Q) -> Q {
        if k == 0 {
            return Q::one();
        }
        match self {
            Self::Even if n == 1 => Q::one(),
            Self::Even => choose(2 * n, 2 * k) - lambda * int(n) * choose(n - 2, k - 1),
            Self::Legendre => choose(n, k) * (choose(n + k, k) - lambda * choose(n + k - 2, k - 1)),
        }
    }

    // Return U,V,D,H for the unscaled series (U+V sqrt(D))/H.
    fn series(self, c: &Q, lambda: &Q) -> [Biv; 4] {
        let one = Biv::one();
        let z = Biv::monomial(1, 0, Q::one());
        let u = Biv::monomial(0, 1, c.clone());
        match self {
            Self::Even => {
                let t = one.add(&u).multiply(&z);
                let a = one.subtract(&t);
                let b = one
                    .subtract(&t.scale(&int(2)))
                    .add(&one.subtract(&u).multiply(&z).power(2));
                // a/b - lambda*u*z^2*(2-t)/a^2
                let correction = u.multiply(&z.power(2)).multiply(&one.add(&a)).scale(lambda);
                [
                    a.power(3).subtract(&correction.multiply(&b)),
                    Biv::zero(),
                    one,
                    a.power(2).multiply(&b),
                ]
            }
            Self::Legendre => {
                let y = one.add(&u.scale(&int(2)));
                let d = one
                    .subtract(&y.multiply(&z).scale(&int(2)))
                    .add(&z.power(2));
                // lambda*z/2 + (2-lambda*z*(y-z))/(2 sqrt(D))
                let lz = z.scale(lambda);
                let v = one.scale(&int(2)).subtract(&lz.multiply(&y.subtract(&z)));
                [lz.multiply(&d), v, d.clone(), d.scale(&int(2))]
            }
        }
    }
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let degree = seeds.first()?.len().checked_sub(1)?;
    let scale = seeds[0].first()?;
    // Use consecutive degrees n,n+1 with n>=2, valid in both formulas.
    let offset = 2usize.saturating_sub(degree);
    let count = seeds.len().max(offset + 2);
    if degree.checked_add(count)? > 32 || scale.is_zero() {
        return None;
    }
    let consistent =
        |i: usize, row: &[Q]| row.len() == degree + i + 1 && row.first() == Some(scale);
    if seeds.iter().enumerate().any(|(i, row)| !consistent(i, row)) {
        return None;
    }
    first.checked_add(count)?;
    let rows = rule.generate_rows_rational(seeds, first, count).ok()?;
    if rows
        .iter()
        .enumerate()
        .skip(seeds.len())
        .any(|(i, row)| !consistent(i, row))
    {
        return None;
    }
    let linear = |i: usize| &rows[i][1] / (int(degree + i) * scale);
    let n = degree + offset;
    let a = linear(offset);
    let slope = linear(offset + 1) - &a;
    if !slope.is_positive() {
        return None;
    }

    for family in [Family::Even, Family::Legendre] {
        let (c, lambda, limit) = match family {
            Family::Even => (
                &slope / int(2),
                int(2 * n - 1) - int(2) * &a / &slope,
                int(2),
            ),
            Family::Legendre => (slope.clone(), int(n + 1) - &a / &slope, Q::one()),
        };
        if lambda > limit || (matches!(family, Family::Even) && lambda < -int(2)) {
            continue;
        }
        let matches = rows.iter().enumerate().all(|(i, row)| {
            let mut factor = scale.clone();
            row.iter().enumerate().all(|(k, value)| {
                let expected = &factor * family.coefficient(degree + i, k, &lambda);
                factor *= &c;
                expected == *value
            })
        });
        if !matches
            || !quadratic::algebraic_identity(
                family.series(&c, &lambda),
                shape,
                first,
                seeds.len(),
                degree,
            )
        {
            continue;
        }

        let (certificate, lower, condition, name) = match family {
            Family::Even => (
                AuxiliaryInterlacingCertificate::PerturbedEvenSection {
                    c: c.to_string(),
                    lambda: lambda.to_string(),
                    scale: scale.to_string(),
                },
                None,
                "c > 0 and |lambda| <= 2",
                "perturbed even binomial section",
            ),
            Family::Legendre => (
                AuxiliaryInterlacingCertificate::PerturbedLegendre {
                    c: c.to_string(),
                    lambda: lambda.to_string(),
                    scale: scale.to_string(),
                },
                Some(-Q::one() / &c),
                "c > 0 and lambda <= 1",
                "perturbed shifted Legendre polynomial",
            ),
        };
        let mut hypotheses: Vec<_> =
            denominator_hypothesis(&shape.denominator, first + seeds.len())
                .into_iter()
                .collect();
        hypotheses.push(exact_hypothesis(
            "perturbation_bound",
            condition,
            Ok(format!("c = {c}, lambda = {lambda}")),
        ));
        hypotheses.push(exact_hypothesis(
            "perturbation_identity",
            "all seeds match and the recurrence annihilates the generating function beyond the prefix",
            Ok(format!("residual has z-degree below {}", degree + seeds.len())),
        ));
        let region = RealInterval {
            lower_closed: lower.is_some(),
            lower,
            upper: Some(Q::zero()),
            upper_closed: false,
        };
        let simple = degree > 2 || lambda < limit;
        let multiplicity = if simple {
            "All roots are simple."
        } else {
            "Only the degree-two row has a multiple root."
        };
        return Some(Proof {
            certificate,
            hypotheses,
            normal_form: format!(
                "{name}, c = {c}, lambda = {lambda}, scale = {scale}, first degree {degree}"
            ),
            conclusion: RealRootednessTheoremConclusion {
                first_index: first,
                zero_residue_classes: None,
                interlacing_from: None,
                interlacing: None,
                simple_roots: simple,
                root_region: Some(RootInterval::from_real(&region)),
                statement: format!(
                    "Every P_n for n >= {first} has only negative real roots. {multiplicity}"
                ),
            },
        });
    }
    None
}
