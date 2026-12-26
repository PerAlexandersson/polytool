//! A linear combination of consecutive Narayana rows. The strict
//! interlacing proof uses the Turán inequality in doc/narayana-difference.md.

use super::*;
use crate::numeric::binomial_bigrational as choose;
use crate::recurrence::implicit::algebra::Biv;

fn narayana(n: usize, k: usize) -> Q {
    if k < n {
        choose(n, k) * choose(n, k + 1) / int(n)
    } else {
        Q::zero()
    }
}

// p_0=1 and p_n=a N_(n+1)+(1-a)(1+x) N_n for n>0.
fn coefficient(n: usize, k: usize, a: &Q) -> Q {
    if n == 0 {
        return Q::one();
    }
    let previous = narayana(n, k)
        + if k == 0 {
            Q::zero()
        } else {
            narayana(n, k - 1)
        };
    a * narayana(n + 1, k) + (Q::one() - a) * previous
}

// F = sum_{n>=0} N_(n+1)(cx) (rz)^n. The generating function of
// the differences is 1-a + (a+(1-a)(1+cx)rz) F.
fn series(c: &Q, r: &Q, a: &Q) -> [Biv; 4] {
    let z = Biv::monomial(1, 0, r.clone());
    let x = Biv::monomial(0, 1, c.clone());
    let t = Biv::one().add(&x).multiply(&z);
    let b = Biv::one().subtract(&t);
    let h = x.multiply(&z.power(2)).scale(&int(2));
    let d = b.power(2).subtract(&h.scale(&int(2)));
    let weight = Q::one() - a;
    let u = Biv::constant(a.clone()).add(&t.scale(&weight));
    [
        u.multiply(&b).add(&h.scale(&weight)),
        u.scale(&(-Q::one())),
        d,
        h,
    ]
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let degree = seeds.first()?.len().checked_sub(1)?;
    let count = seeds.len().max(2).max(3usize.saturating_sub(degree));
    if degree.checked_add(count)? > 32 {
        return None;
    }
    first.checked_add(count)?;
    let rows = rule.generate_rows_rational(seeds, first, count).ok()?;
    if rows.iter().enumerate().any(|(i, row)| {
        row.len() != degree + i + 1 || row[0].is_zero() || row[degree + i].is_zero()
    }) {
        return None;
    }
    let factor = &rows[0][0];
    let r = &rows[1][0] / factor;
    let c = rows[1].last()? / (rows[0].last()? * &r);
    if !c.is_positive() {
        return None;
    }
    // Normalized coefficient of x is n+(n-1)(n-2)/2 + a(n-1).
    let n = degree.max(2);
    let row = &rows[n - degree];
    let a = (&row[1] / (&row[0] * &c) - int(n + (n - 1) * (n - 2) / 2)) / int(n - 1);
    if !a.is_positive() {
        return None;
    }
    let mut scale = factor.clone();
    for (i, row) in rows.iter().enumerate() {
        let mut power = scale.clone();
        for (k, v) in row.iter().enumerate() {
            if &power * coefficient(degree + i, k, &a) != *v {
                return None;
            }
            power *= &c;
        }
        scale *= &r;
    }
    if !quadratic::algebraic_identity(series(&c, &r, &a), shape, first, seeds.len(), degree) {
        return None;
    }
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, first + seeds.len())
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "narayana_difference",
        "the seeds and scalar rule agree with the generating function of the two \
            Narayana rows",
        Ok(format!(
            "{} rows checked, radical coefficient zero, rational residual supported \
            below degree {}",
            rows.len(),
            degree + seeds.len()
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "narayana_turan",
        "the positive multiplier and strict Turán inequality imply strict interlacing",
        Ok(format!(
            "a={a} > 0, recurrence ratios n/(n+3) strictly increase to one \
            (doc/narayana-difference.md)"
        )),
    ));
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::NarayanaDifference {
            first_degree: degree,
            multiplier: a.to_string(),
            scale: factor.to_string(),
            argument_scale: c.to_string(),
            row_ratio: r.to_string(),
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+j) = ({factor}) ({r})^j p_n({c}x), n={degree}+j, p_0=1, p_n=a \
            N_(n+1)+(1-a)(1+x) N_n for n>0, a={a} (doc/narayana-difference.md)"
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
