//! Recover F = 1 + AzF + cxz²F², G = F/(1+BzF) from four rows.
//! The fit only proposes A, B and c. Check every seed and the identity
//! of the full differential operator on G before using the sign lemma.

use super::*;
use crate::vec_poly::{add, mul, scale, shift, sub};

mod identity;

struct Parameters {
    a: [Q; 2],
    b: [Q; 2],
    c: Q,
    multiplier: Q,
    degree: usize,
}

impl Parameters {
    fn fit(rows: &[Vec<Q>]) -> Option<Self> {
        let degree = rows.first()?.len().checked_sub(1)?;
        if rows.len() < 4
            || rows.iter().enumerate().any(|(i, row)| {
                row.len() != degree + i + 1
                    || row[0].is_zero()
                    || row.last().is_some_and(Zero::is_zero)
            })
        {
            return None;
        }
        // The two endpoint sequences are geometric with ratios given by
        // the coefficients of T=A-B. After applying (1-r S^-1)^2 to
        // their neighboring coefficients one gets multiplier*c*a_i^m.
        let recover = |reverse: bool| {
            let at = |i: usize, j: usize| {
                let row = &rows[i];
                let idx = if reverse {
                    row.len().checked_sub(j + 1)
                } else {
                    Some(j)
                };
                idx.and_then(|k| row.get(k)).cloned().unwrap_or_default()
            };
            let r = at(1, 0) / at(0, 0);
            if !r.is_positive() {
                return None;
            }
            let diff = |i| at(i + 2, 1) - int(2) * &r * at(i + 1, 1) + &r * &r * at(i, 1);
            let d = diff(0);
            if d.is_zero() {
                return None;
            }
            let a = diff(1) / &d;
            if !a.is_positive() {
                return None;
            }
            let multiplier = at(0, 0) / r.clone().pow(degree as i32);
            let c = d / (&multiplier * a.clone().pow(degree as i32));
            let b = &a - r;
            Some((a, b, c, multiplier))
        };
        let (a0, b0, c, multiplier) = recover(false)?;
        let (a1, b1, c1, m1) = recover(true)?;
        if c != c1 || multiplier != m1 || !c.is_positive() {
            return None;
        }
        Some(Self {
            a: [a0, a1],
            b: [b0, b1],
            c,
            multiplier,
            degree,
        })
    }

    fn delta(&self) -> Vec<Q> {
        sub(
            &mul(&self.b, &sub(&self.a, &self.b)),
            &[Q::zero(), self.c.clone()],
        )
    }

    // Delta(-y)>=0 for every y>0. The proof includes double roots.
    fn nonnegative_delta(&self) -> bool {
        let mut d = self.delta();
        d.resize(3, Q::zero());
        let [a, b, c] = [&d[0], &d[1], &d[2]];
        if a.is_negative() || c.is_negative() {
            return false;
        }
        if !b.is_positive() {
            return true;
        }
        b * b <= int(4) * a * c
    }

    fn matches_rows(&self, rows: &[Vec<Q>]) -> bool {
        // G=1/(1-(A-B)z-cxz²F). Compute the short prefix independently
        // of the differential equation, including any skipped rows.
        let mut f = vec![vec![Q::one()]];
        let mut g = vec![vec![Q::one()]];
        let t = sub(&self.a, &self.b);
        for n in 1..self.degree + rows.len() {
            let next = |h: &[Vec<Q>], linear: &[Q]| {
                let mut out = mul(linear, &h[n - 1]);
                for i in 0..n - 1 {
                    out = add(&out, &scale(&shift(&mul(&f[i], &h[n - 2 - i])), &self.c));
                }
                out
            };
            let p = next(&g, &t);
            let aux = next(&f, &self.a);
            g.push(p);
            f.push(aux);
        }
        g[self.degree..]
            .iter()
            .zip(rows)
            .all(|(p, row)| scale(p, &self.multiplier) == *row)
    }
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let count = seeds.len().max(4);
    if seeds.is_empty()
        || count > 32
        || seeds[0].len() > 33 - count
        || seeds[0].first()?.is_zero()
        || shape.terms.is_empty()
        || shape.terms.len() > 32
        || shape.denominator.len() > 5
        || shape.terms.iter().any(|(&(lag, order), poly)| {
            lag > 8 || order > 4 || order + poly.len() > 5 || x_width(poly) > 9
        })
    {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    first.checked_add(count)?;
    let rows = rule.generate_rows_rational(seeds, first, count).ok()?;
    let p = Parameters::fit(&rows)?;
    if !p.nonnegative_delta()
        || !p.matches_rows(&rows)
        || !identity::holds(&p, shape, first, seeds.len())
    {
        return None;
    }
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "quadratic_identity",
        "the seeds match and applying the recurrence to G leaves only the finite prefix",
        Ok(format!(
            "radical part vanishes, rational part is polynomial in z of degree below {}",
            p.degree + seeds.len()
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "crossing_sign",
        "A and A-B have positive coefficients, c>0 and B(A-B)-cx>=0 for x<0",
        Ok(format!(
            "Delta(x) has ascending coefficients {:?}",
            p.delta()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
        )),
    ));
    let region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: false,
    };
    let statement = format!(
        "For n >= {first}, P_n has n - {first} + {} simple negative roots. \
         Consecutive rows strictly interlace.",
        p.degree
    );
    Some(Proof {
        normal_form: format!("F=1+AzF+cxz^2F^2, G=F/(1+BzF), first degree {}", p.degree),
        certificate: AuxiliaryInterlacingCertificate::Quadratic {
            a: p.a.map(|v| v.to_string()),
            b: p.b.map(|v| v.to_string()),
            c: p.c.to_string(),
            scale: p.multiplier.to_string(),
            first_degree: p.degree,
        },
        hypotheses,
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: Some(first + 1),
            interlacing: Some(RowInterlacing::Strict),
            simple_roots: true,
            root_region: Some(RootInterval::from_real(&region)),
            statement,
        },
    })
}
