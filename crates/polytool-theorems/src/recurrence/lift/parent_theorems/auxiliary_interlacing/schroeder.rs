//! Recover three transforms of Narayana rows. The order and argument
//! scale follow from the two leading terms. See doc/schroeder-narayana.md.

use super::*;
use crate::numeric::binomial_bigrational as choose;
use crate::recurrence::implicit::algebra::Biv;

#[derive(Clone, Copy)]
enum Family {
    Difference,
    Sum,
    ShiftedSum,
}

impl Family {
    fn name(self) -> &'static str {
        match self {
            Self::Difference => "G",
            Self::Sum => "Q",
            Self::ShiftedSum => "P",
        }
    }

    fn order(self, degree: usize) -> usize {
        match self {
            Self::ShiftedSum => degree,
            _ => degree + 1,
        }
    }

    fn row(self, n: usize, alpha: &Q) -> Vec<Q> {
        let shifted = matches!(self, Self::ShiftedSum);
        let mut row = vec![Q::zero(); n + usize::from(shifted)];
        row[0] = alpha.clone();
        for j in 1..=n {
            let weight = match self {
                Self::Difference => choose(n + j - 1, 2 * j - 1),
                _ => choose(n + j, 2 * j),
            } / int(j);
            for k in 0..j {
                row[k + usize::from(shifted)] += &weight * choose(j, k) * choose(j, k + 1);
            }
        }
        row
    }

    // G=z(1+G)(1+uG)/(1-z)^2. Use the root with zero constant term.
    // Index the series by degree, so G and Q-Q_0 must be divided by z.
    fn series(self, c: &Q, r: &Q, alpha: &Q) -> [Biv; 4] {
        let z = Biv::monomial(1, 0, r.clone());
        let u = Biv::monomial(0, 1, c.clone());
        let t = Biv::one().subtract(&z);
        let b = t.power(2).subtract(&Biv::one().add(&u).multiply(&z));
        let h = z.multiply(&u).scale(&int(2));
        let d = b.power(2).subtract(&z.multiply(&h).scale(&int(2)));
        let minus_one = Biv::constant(-Q::one());
        match self {
            Self::Difference => [b, minus_one, d, h.multiply(&z)],
            Self::Sum => [
                b.add(&h.multiply(&z).scale(alpha)),
                minus_one,
                d,
                h.multiply(&t).multiply(&z),
            ],
            Self::ShiftedSum => [
                b.multiply(&u).add(&h.scale(alpha)),
                u.scale(&(-Q::one())),
                d,
                h.multiply(&t),
            ],
        }
    }
}

fn candidate(
    family: Family,
    shape: &RecurrenceShape,
    first: usize,
    seeds: &[Vec<Q>],
    rows: &[Vec<Q>],
    degree: usize,
) -> Option<Proof> {
    let n = family.order(degree);
    // In degree >=3 the second highest coefficient is independent of alpha.
    let i = 3usize.saturating_sub(degree);
    let m = n + i;
    let second =
        int((m - 1) * (m + 4)) / int(2) + int(usize::from(!matches!(family, Family::Difference)));
    let c = second * rows[i].last()? / &rows[i][degree + i - 1];
    if !c.is_positive() {
        return None;
    }
    let scale = rows[0].last()? / c.pow(degree as i32);
    let r = rows[1].last()? / (rows[0].last()? * &c);
    // Q_1 and P_0 depend on alpha. Use the rows of degrees 1 and 2 instead.
    let (scale, r) = if !matches!(family, Family::Difference) && degree == 0 {
        let r = rows[2].last()? / (rows[1].last()? * &c);
        (rows[1].last()? / (&r * &c), r)
    } else {
        (scale, r)
    };
    let alpha = match family {
        Family::Difference => Q::zero(),
        Family::Sum => &rows[0][0] / &scale - (1..=n).map(|j| choose(n + j, 2 * j)).sum::<Q>(),
        Family::ShiftedSum => &rows[0][0] / &scale,
    };
    if !matches!(family, Family::Difference) && (!alpha.is_positive() || alpha > Q::one()) {
        return None;
    }
    let mut factor = scale.clone();
    for (j, row) in rows.iter().enumerate() {
        let expected = family.row(n + j, &alpha);
        let mut power = factor.clone();
        for (x, y) in row.iter().zip(expected) {
            if x != &(y * &power) {
                return None;
            }
            power *= &c;
        }
        factor *= &r;
    }
    if !quadratic::algebraic_identity(
        family.series(&c, &r, &alpha),
        shape,
        first,
        seeds.len(),
        degree,
    ) {
        return None;
    }
    let interlaces = matches!(family, Family::Difference);
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, first + seeds.len())
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "narayana_transform",
        "the seeds match and the scalar rule annihilates the algebraic series \
            beyond the prescribed rows",
        Ok(format!(
            "{} rows checked, radical coefficient zero, rational residual supported \
            in degrees below {}",
            rows.len(),
            degree + seeds.len()
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "chebyshev_extrema",
        "the transformed Chebyshev rows have enough alternating signs on the \
            negative axis",
        Ok(format!(
            "family {}, alpha={alpha}, using the derivative product in \
                doc/schroeder-narayana.md",
            family.name()
        )),
    ));
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::SchroederNarayana {
            family: family.name().into(),
            first_order: n,
            alpha: alpha.to_string(),
            scale: scale.to_string(),
            argument_scale: c.to_string(),
            row_ratio: r.to_string(),
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+j) = ({scale}) ({r})^j {}_({n}+j)({c}x), using \
            G=z(1+G)(1+xG)/(1-z)^2, Q=alpha/(1-z)+G/(1-z), P=(alpha+xG)/(1-z) \
            (doc/schroeder-narayana.md)",
            family.name()
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: interlaces.then_some(first + 1),
            interlacing: interlaces.then_some(RowInterlacing::Strict),
            simple_roots: true,
            root_region: Some(RootInterval::from_real(&RealInterval {
                lower: None,
                lower_closed: false,
                upper: Some(Q::zero()),
                upper_closed: false,
            })),
            statement: format!(
                "For j >= 0, P_({first}+j) has {degree} + j simple negative roots.{}",
                if interlaces {
                    " Consecutive rows strictly interlace."
                } else {
                    ""
                }
            ),
        },
    })
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let degree = seeds.first()?.len().checked_sub(1)?;
    let count = seeds.len().max(3).max(4usize.saturating_sub(degree));
    if degree.checked_add(count)? > 32 || !shape.terms.contains_key(&(1, 1)) {
        return None;
    }
    first.checked_add(count)?;
    let rows = rule.generate_rows_rational(seeds, first, count).ok()?;
    if rows
        .iter()
        .enumerate()
        .any(|(i, row)| row.len() != degree + i + 1 || row.iter().any(Q::is_zero))
    {
        return None;
    }
    [Family::Difference, Family::Sum, Family::ShiftedSum]
        .into_iter()
        .find_map(|family| candidate(family, shape, first, seeds, &rows, degree))
}
