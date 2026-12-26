//! Coefficients of z^n in a finite sum of z^j/(1-yz)^(j+1).
//! For y=x this is a finite differential operator applied to x^n.
//! For y=1 the row is a polynomial in the index. See doc/finite-symbol.md.
use super::*;
use crate::numeric::binomial_bigrational as choose;
use crate::recurrence::implicit::algebra::Biv;
use crate::vec_poly::{add, mul, scale};

fn series(coeffs: &[Q], ratio: &Q, scalar: bool) -> [Biv; 4] {
    let z = Biv::monomial(1, 0, ratio.clone());
    let h = Biv::one().subtract(&Biv::monomial(1, usize::from(!scalar), ratio.clone()));
    let mut numerator = Biv::zero();
    for (i, u) in coeffs.iter().enumerate() {
        numerator = numerator.add(&z.power(i).multiply(&h.power(coeffs.len() - 1 - i)).scale(u));
    }
    [numerator, Biv::zero(), Biv::one(), h.power(coeffs.len())]
}

// x^n -> sum u_j binom(n,j) x^(n-j). Recover u_j from one large row.
fn symbol(rows: &[Vec<Q>], m: usize, r: &Q) -> Option<Vec<Q>> {
    let i = rows.len() - 1;
    let n = m + i;
    let power = r.pow(i as i32);
    let mut u: Vec<_> = (0..=n)
        .map(|j| &rows[i][n - j] / (&power * choose(n, j)))
        .collect();
    vec_poly::trim_in_place(&mut u);
    if !(3..=9).contains(&u.len()) || u[0].is_zero() {
        return None;
    }
    let mut factorial = Q::one();
    let polynomial: Vec<_> = u
        .iter()
        .enumerate()
        .map(|(i, a)| {
            if i > 0 {
                factorial *= int(i);
            }
            a / &factorial
        })
        .collect();
    if !is_real_rooted_rational(&polynomial) {
        return None;
    }
    let mut power = Q::one();
    for (i, row) in rows.iter().enumerate() {
        let n = m + i;
        for j in 0..=n {
            if row[n - j] != vec_poly::coeff(&u, j) * choose(n, j) * &power {
                return None;
            }
        }
        power *= r;
    }
    Some(u)
}

// A scalar recurrence with one repeated nonzero characteristic root r.
// Its normalized rows give the Newton coefficients by forward differences.
fn constants(
    shape: &RecurrenceShape,
    seeds: &[Vec<Q>],
    first: usize,
) -> Option<(Q, Vec<Q>, Vec<Q>)> {
    let d = shape.terms.len();
    if !(2..=8).contains(&d) || seeds.len() < d || seeds.iter().any(|a| a.len() > 1) {
        return None;
    }
    let f = &shape.denominator;
    let r = x_column(shape.terms.get(&(1, 0))?, 0).last()? / (int(d) * f.last()?);
    if r.is_zero() {
        return None;
    }
    for h in 1..=d {
        let term = shape.terms.get(&(h, 0))?;
        let weight = -choose(d, h) * (-&r).pow(h as i32);
        if x_degree(term) != Some(0) || x_column(term, 0) != scale(f, &weight) {
            return None;
        }
    }
    let mut row: Vec<_> = seeds
        .iter()
        .enumerate()
        .map(|(j, p)| vec_poly::coeff(p, 0) / r.pow(j as i32))
        .collect();
    let mut u = vec![];
    let mut basis = vec![Q::one()];
    let mut polynomial = vec![Q::zero()];
    for j in 0..d {
        u.push(row[0].clone());
        polynomial = add(&polynomial, &scale(&basis, &row[0]));
        basis = scale(
            &mul(&basis, &[-int(first + j), Q::one()]),
            &(Q::one() / int(j + 1)),
        );
        row = row.windows(2).map(|w| &w[1] - &w[0]).collect();
    }
    if row.iter().any(|x| !x.is_zero()) || vec_poly::is_zero(&polynomial) {
        return None;
    }
    Some((r, u, polynomial))
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let start = first.checked_add(seeds.len())?;
    if seeds.len() < 2 || seeds.len() > 32 {
        return None;
    }
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    let scalar = seeds.iter().all(|p| p.len() <= 1);
    let (m, r, u, base, ray, statement) = if scalar {
        let (r, u, polynomial) = constants(shape, seeds, first)?;
        let base = first
            + seeds
                .iter()
                .rposition(|p| vec_poly::is_zero(p))
                .map_or(0, |i| i + 1);
        // Keep this branch for genuine exceptions in the given prefix.
        if base == first {
            return None;
        }
        let sign = sign_hypothesis(
            "scalar_tail_nonzero",
            "the polynomial in the index is nonzero throughout the remaining range",
            "g(n)",
            &IndexFunction::polynomial(polynomial),
            base,
            IndexSignCondition::Nonzero,
        );
        if sign.status != LiftHypothesisStatus::Verified {
            return None;
        }
        hypotheses.push(sign);
        (
            0,
            r,
            u,
            base,
            RealInterval {
                lower: None,
                lower_closed: false,
                upper: Some(Q::zero()),
                upper_closed: false,
            },
            format!(
                "Every row from index {base} is a nonzero constant. The last zero row is \
            at index {}.",
                base - 1
            ),
        )
    } else {
        let m = seeds[0].len().checked_sub(1)?;
        let count = seeds.len().max(9usize.saturating_sub(m));
        if m.checked_add(count)? > 32
            || seeds
                .iter()
                .enumerate()
                .any(|(i, row)| row.len() != m + i + 1 || row[m + i].is_zero())
        {
            return None;
        }
        first.checked_add(count)?;
        let r = seeds[1].last()? / seeds[0].last()?;
        let rows = rule.generate_rows_rational(seeds, first, count).ok()?;
        if rows
            .iter()
            .enumerate()
            .any(|(i, row)| row.len() != m + i + 1 || row[m + i].is_zero())
        {
            return None;
        }
        let u = symbol(&rows, m, &r)?;
        let normalized: Vec<_> = u.iter().map(|v| v / &u[0]).collect();
        let same = normalized.iter().all(|v| !v.is_negative());
        let alternating = normalized.iter().enumerate().all(|(i, v)| {
            if i % 2 == 0 {
                !v.is_negative()
            } else {
                !v.is_positive()
            }
        });
        let ray = RealInterval {
            lower: alternating.then(Q::zero),
            lower_closed: alternating,
            upper: same.then(Q::zero),
            upper_closed: same,
        };
        hypotheses.push(exact_hypothesis(
            "real_rooted_symbol",
            "sum u_j t^j/j! has only real zeros and u_0 is nonzero",
            Ok(format!(
                "degree {} verified exactly, {} rows checked",
                u.len() - 1,
                count
            )),
        ));
        (
            m,
            r,
            u,
            first,
            ray,
            format!(
                "All rows from index {first} are real-rooted and consecutive rows \
            interlace weakly by differentiation."
            ),
        )
    };
    if !quadratic::algebraic_identity(series(&u, &r, scalar), shape, first, seeds.len(), m) {
        return None;
    }
    hypotheses.push(exact_hypothesis(
        "finite_symbol_identity",
        "the supplied rule has zero residual beyond the initial rows",
        Ok(format!(
            "rational generating function checked through all lags, residual degree below {}",
            m + seeds.len()
        )),
    ));
    let y = if scalar { "1" } else { "x" };
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::FiniteSymbol {
            scalar,
            first_order: m,
            row_ratio: r.to_string(),
            coefficients: u.iter().map(ToString::to_string).collect(),
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+i)=({r})^i sum_j u_j binom(n,j) y^(n-j), n={m}+i, y={y} \
            (doc/finite-symbol.md)"
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: base,
            zero_residue_classes: None,
            interlacing_from: (!scalar).then_some(first + 1),
            interlacing: (!scalar).then_some(RowInterlacing::Weak),
            simple_roots: scalar,
            root_region: Some(RootInterval::from_real(&ray)),
            statement,
        },
    })
}
