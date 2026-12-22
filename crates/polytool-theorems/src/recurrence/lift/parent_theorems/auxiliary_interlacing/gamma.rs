//! Recover products of Fibonacci and Pascal rows in the gamma basis, or
//! signed sums of binomial products. A quadratic generating function checks
//! the supplied rule. See doc/gamma-identity.md and doc/signed-binomial.md.

use super::*;
use crate::numeric::binomial_bigrational as choose;
use crate::recurrence::implicit::algebra::Biv;

const MAX_SHIFT: usize = 4;
const MAX_ROWS: usize = 32;

enum Family {
    Pascal(usize),
    Signed(Q),
}

// [x^j] sum_k binom(N-k,k) binom(N+a,k) x^k (1+x)^(N-2k).
fn coefficient(n: usize, j: usize, family: &Family) -> Q {
    match family {
        Family::Pascal(a) => (0..=j.min(n - j))
            .map(|k| choose(n - k, k) * choose(n + a, k) * choose(n - 2 * k, j - k))
            .sum(),
        Family::Signed(d) => (j.max(n - j)..=n).fold(Q::zero(), |acc, i| {
            choose(i, j) * choose(i, n - j) - d * acc
        }),
    }
}

// In u=cx the generating function is ((1+(1+u)z-sqrt(D))/W)^a / sqrt(D).
// Return [U,V,D,H] for (U+V sqrt(D))/H, without the common row scale.
fn series(c: &Q, family: &Family) -> [Biv; 4] {
    let z = Biv::monomial(1, 0, Q::one());
    let u = Biv::monomial(0, 1, c.clone());
    let t = Biv::one().add(&u).multiply(&z);
    let b = Biv::one().add(&t);
    let q = u.multiply(&z.power(2));
    let d = Biv::one().subtract(&t).power(2).subtract(&q.scale(&int(4)));
    let a = match family {
        Family::Signed(weight) => {
            // (2+w-wt+w sqrt(D))/(2(1+w-wt+w²q) sqrt(D))
            let wt = t.scale(weight);
            let numerator = Biv::constant(int(2) + weight).subtract(&wt);
            let h = Biv::constant(Q::one() + weight)
                .subtract(&wt)
                .add(&q.scale(&(weight * weight)))
                .scale(&int(2));
            return [d.scale(weight), numerator, d.clone(), h.multiply(&d)];
        }
        Family::Pascal(a) => *a,
    };
    let w = t.add(&q).scale(&int(2));
    let (mut p, mut r) = (Biv::one(), Biv::zero());
    for _ in 0..a {
        // (p+r sqrt(D))(b-sqrt(D)).
        (p, r) = (
            p.multiply(&b).subtract(&r.multiply(&d)),
            r.multiply(&b).subtract(&p),
        );
    }
    [r.multiply(&d), p, d.clone(), w.power(a).multiply(&d)]
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let degree = seeds.first()?.len().checked_sub(1)?;
    let scale = seeds[0].first()?;
    let count = seeds.len().max(2).max(3usize.saturating_sub(degree));
    if scale.is_zero() || degree.checked_add(count)? > MAX_ROWS {
        return None;
    }
    first.checked_add(count)?;
    let consistent = |i: usize, row: &[Q]| {
        row.len() == degree + i + 1 && row.first() == Some(scale) && !row[degree + i].is_zero()
    };
    if seeds.iter().enumerate().any(|(i, row)| !consistent(i, row)) {
        return None;
    }
    let rows = rule.generate_rows_rational(seeds, first, count).ok()?;
    if rows
        .iter()
        .enumerate()
        .skip(seeds.len())
        .any(|(i, row)| !consistent(i, row))
    {
        return None;
    }
    // Consecutive leading coefficients recover c. In degree N >= 2 the
    // normalized linear coefficient is N² + (N-1)a or N² - (N-1)d.
    let c = rows[1].last()? / rows[0].last()?;
    if !c.is_positive() {
        return None;
    }
    let n = degree.max(2);
    let linear = &rows[n - degree][1] / (scale * &c);
    let parameter = (linear - int(n * n)) / int(n - 1);
    let family = if parameter.is_negative() && parameter >= -Q::one() {
        Family::Signed(-parameter)
    } else {
        Family::Pascal((1..=MAX_SHIFT).find(|&a| parameter == int(a))?)
    };
    for (i, row) in rows.iter().enumerate() {
        let mut factor = scale.clone();
        for (j, value) in row.iter().enumerate() {
            if &factor * coefficient(degree + i, j, &family) != *value {
                return None;
            }
            factor *= &c;
        }
    }
    if !quadratic::algebraic_identity(series(&c, &family), shape, first, seeds.len(), degree) {
        return None;
    }
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, first + seeds.len())
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "gamma_identity",
        "all seeds match and applying the recurrence to the generating function leaves only the finite prefix",
        Ok(format!("radical part vanishes and the rational part has z-degree below {}", degree + seeds.len())),
    ));
    let (certificate, expression, interlacing) = match family {
        Family::Pascal(a) => {
            hypotheses.push(exact_hypothesis(
                "gamma_interlacing",
                "the Fibonacci and Pascal rows give strictly interlacing gamma polynomials and the argument scale is positive",
                Ok(format!("Pascal degree N+{a}, argument scale {c}, common nonzero row scale {scale}")),
            ));
            (
                AuxiliaryInterlacingCertificate::GammaIdentity {
                    argument_scale: c.to_string(),
                    scale: scale.to_string(),
                    first_degree: degree,
                    shift: a,
                },
                format!("sum_k binom(N-k,k) binom(N+{a},k) u^k (1+u)^(N-2k)"),
                Some(RowInterlacing::Strict),
            )
        }
        Family::Signed(d) => {
            hypotheses.push(exact_hypothesis(
                "legendre_extrema",
                "0 < d <= 1 and c > 0, so the normalized rows alternate at the Legendre extrema",
                Ok(format!(
                    "d = {d}, c = {c}, common nonzero row scale {scale} (doc/signed-binomial.md)"
                )),
            ));
            (
                AuxiliaryInterlacingCertificate::SignedBinomial {
                    argument_scale: c.to_string(),
                    scale: scale.to_string(),
                    first_degree: degree,
                    weight: d.to_string(),
                },
                format!("sum_j sum_k (-{d})^(N-j) binom(j,k) binom(j,N-k) u^k"),
                None,
            )
        }
    };
    let region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: false,
    };
    let mut statement = format!("Every P_n for n >= {first} has simple negative roots");
    if interlacing.is_some() {
        statement.push_str(" and strictly interlaces the next row");
    }
    statement.push('.');
    Some(Proof {
        certificate,
        hypotheses,
        normal_form: format!("N=n-{first}+{degree}, u=({c})x, P_n=({scale}) {expression}"),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: interlacing.map(|_| first + 1),
            interlacing,
            simple_roots: true,
            root_region: Some(RootInterval::from_real(&region)),
            statement,
        },
    })
}
