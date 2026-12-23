//! Recover two linear combinations of adjacent Chebyshev polynomials,
//! one per parity. See doc/periodic-chebyshev.md.

use super::*;
use crate::vec_poly::{add, mul, scale, sub};

const MAX_DEGREE: usize = 64;

// The monic recurrence U_n=(x-u) U_(n-1)-b U_(n-2) implies
// U_n=((x-u)^2-2b) U_(n-2)-b² U_(n-4). The same holds for
// U_n + d U_(n-1), with d allowed to depend on parity.
pub(super) fn recognize(
    shape: &RecurrenceShape,
    _rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    let a = shape.terms.get(&(2, 0))?;
    let b = shape.terms.get(&(4, 0))?;
    if shape.terms.len() != 2 || x_degree(a) != Some(2) || x_degree(b) != Some(0) || seeds.len() < 4
    {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    let first_degree = seeds[0].len().checked_sub(1)?;
    let degree = first_degree.checked_add(seeds.len() - 1)?;
    if degree > MAX_DEGREE
        || seeds
            .iter()
            .enumerate()
            .any(|(i, row)| row.len() != first_degree + i + 1 || row[first_degree + i].is_zero())
    {
        return None;
    }
    let f = &shape.denominator;
    let constant = x_column(a, 0);
    let linear = x_column(a, 1);
    let square = x_column(a, 2);
    let lead = f.last()?;
    let ratio = square.last()? / lead;
    let leading = |p: &[Q]| vec_poly::coeff(p, f.len() - 1) / lead;
    let origin = -leading(&linear) / (int(2) * &ratio);
    let beta = (&origin * &origin - leading(&constant) / &ratio) / int(2);
    if !beta.is_positive()
        || square != scale(f, &ratio)
        || !vec_poly::is_zero(&sub(&linear, &scale(&square, &(-int(2) * &origin))))
        || !vec_poly::is_zero(&sub(
            &constant,
            &scale(&square, &(&origin * &origin - int(2) * &beta)),
        ))
        || x_column(b, 0) != scale(f, &(-(&ratio * &beta).pow(2)))
    {
        return None;
    }

    // U_n is monic with second coefficient -n u. The degree-zero
    // case gives no information about d, so use indices 2 and 1.
    let factors = [seeds[0].last()?.clone(), seeds[1].last()?.clone()];
    let corrections = [2, 1].map(|i: usize| {
        let n = first_degree + i;
        &seeds[i][n - 1] / &seeds[i][n] + int(n) * &origin
    });
    let t = [-&origin, Q::one()];
    let mut previous = vec![Q::zero()];
    let mut current = vec![Q::one()];
    let mut weights = factors.clone();
    for n in 0..=degree {
        if n >= first_degree {
            let i = n - first_degree;
            let k = i % 2;
            let row = add(&current, &scale(&previous, &corrections[k]));
            if scale(&row, &weights[k]) != seeds[i] {
                return None;
            }
            weights[k] *= &ratio;
        }
        let next = sub(&mul(&t, &current), &scale(&previous, &beta));
        previous = current;
        current = next;
    }

    let mut hypotheses: Vec<_> = denominator_hypothesis(f, start).into_iter().collect();
    hypotheses.push(exact_hypothesis(
        "periodic_chebyshev",
        "the two combinations of adjacent Chebyshev polynomials satisfy both lag \
            multipliers and all seeds",
        Ok(format!(
            "lag 2 and lag 4 checked in Q[n,x], {} seeds, beta = {beta} > 0, \
                corrections = [{}, {}]",
            seeds.len(),
            corrections[0],
            corrections[1]
        )),
    ));
    let interlace = corrections[0] == corrections[1];
    let statement = if interlace {
        format!(
            "Every P_n for n >= {first} has only simple real roots and strictly \
            interlaces the next row."
        )
    } else {
        format!("Every P_n for n >= {first} has only simple real roots.")
    };
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::PeriodicChebyshev {
            first_degree,
            scale: factors.each_ref().map(ToString::to_string),
            origin: origin.to_string(),
            beta: beta.to_string(),
            correction: corrections.each_ref().map(ToString::to_string),
            row_ratio: ratio.to_string(),
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+j) = L_k ({ratio})^floor(j/2) (U_n+d_k U_(n-1)), \
                n={first_degree}+j, k=j mod 2, L=[{},{}], d=[{},{}], U_(-1)=0, U_0=1, \
                U_n=(x-({origin}))U_(n-1)-({beta})U_(n-2) (doc/periodic-chebyshev.md)",
            factors[0], factors[1], corrections[0], corrections[1]
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: interlace.then_some(first + 1),
            interlacing: interlace.then_some(RowInterlacing::Strict),
            simple_roots: true,
            root_region: Some(RootInterval::from_real(&RealInterval {
                lower: None,
                lower_closed: false,
                upper: None,
                upper_closed: false,
            })),
            statement,
        },
    })
}
