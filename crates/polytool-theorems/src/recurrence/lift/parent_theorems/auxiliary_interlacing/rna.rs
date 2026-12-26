//! Two Fibonacci coefficient arrays with a Jacobi multiplier.
//! See doc/rna.md for the interlacing argument and coefficient identity.

use super::*;
use crate::numeric::binomial_bigrational as choose;
use crate::vec_poly::{mul, scale};

const MAX_ORDER: usize = 64;

// The only monomial of a derivative term of order j is x^(j+1).
fn column(shape: &RecurrenceShape, lag: usize, order: usize) -> Option<Vec<Q>> {
    let p = shape.terms.get(&(lag, order))?;
    if x_degree(p) != Some(order + 1) || (0..=order).any(|i| !x_column(p, i).is_empty()) {
        return None;
    }
    Some(x_column(p, order + 1))
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    _rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    if seeds.len() < 2 || shape.terms.len() != 4 {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    let n = seeds[0].len().checked_sub(1)?;
    if n.checked_add(seeds.len() - 1)? > MAX_ORDER
        || seeds
            .iter()
            .enumerate()
            .any(|(i, row)| row.len() != n + i + 1 || row.last().is_none_or(Q::is_zero))
    {
        return None;
    }

    // The leading coefficients have ratio cr. The derivative multipliers
    // have ratio -4r, even after clearing an arbitrary common factor.
    let a = column(shape, 1, 0)?;
    let v = column(shape, 1, 1)?;
    let b = column(shape, 2, 0)?;
    let w = column(shape, 2, 1)?;
    let cr = seeds[1].last()? / seeds[0].last()?;
    let r = -w.last()? / (int(4) * v.last()?);
    let c = &cr / &r;
    if !c.is_positive() {
        return None;
    }

    // True order N = i + shift. Compare in Q[i] after clearing N+3.
    let shift = int(n) - int(first);
    let denom = [&shift + int(3), Q::one()];
    let f = scale(&shape.denominator, &cr);
    let g = scale(&f, &r);
    if mul(&a, &denom) != mul(&f, &[int(3) * &shift + Q::one(), int(3)])
        || mul(&v, &denom) != scale(&f, &(-int(2)))
        || mul(&b, &denom) != mul(&g, &[int(11) - int(3) * &shift, -int(3)])
        || mul(&w, &denom) != scale(&g, &int(8))
    {
        return None;
    }

    // Check shifted tails directly from the binomial sums. This also
    // checks the possibly repeated root at zero, including every zero term.
    let factor = seeds[0].last()? / c.pow(n as i32);
    let mut leading = seeds[0].last()?.clone();
    for (i, row) in seeds.iter().enumerate() {
        let m = n + i;
        let mut power = leading.clone();
        let mut expected = vec![Q::zero(); m + 1];
        for k in 0..=m / 2 {
            expected[m - k] = &power * choose(m - k, k) * choose(m + 1 - k, k) / int(k + 1);
            power /= &c;
        }
        if *row != expected {
            return None;
        }
        leading *= &cr;
    }

    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "rna_coefficients",
        "the two binomial factors give the supplied seeds and both lag operators",
        Ok(format!(
            "{} rows checked, all four multipliers verified in Q[i], first computed order {}",
            seeds.len(),
            n + seeds.len()
        )),
    ));
    hypotheses.push(exact_hypothesis(
        "fibonacci_interlacing",
        "a common coefficient multiplier preserves the order of the two Fibonacci \
            polynomials",
        Ok(
            "Jacobi parameters (1,0), degree floor((N+2)/2), allowing the final \
            multiplier to vanish for even N"
                .into(),
        ),
    ));
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::Rna {
            first_order: n,
            scale: factor.to_string(),
            argument_scale: c.to_string(),
            row_ratio: r.to_string(),
        },
        hypotheses,
        normal_form: format!(
            "P_({first}+j) = ({factor}) ({r})^j p_N({c}x), N={n}+j, p_N(x)=sum_k \
                binom(N-k,k) binom(N+1-k,k) x^(N-k)/(k+1) (doc/rna.md)"
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: Some(first + 1),
            interlacing: Some(RowInterlacing::Weak),
            simple_roots: false,
            root_region: Some(RootInterval::from_real(&RealInterval {
                lower: None,
                lower_closed: false,
                upper: Some(Q::zero()),
                upper_closed: true,
            })),
            statement: format!(
                "For j >= 0, P_({first}+j) has a zero of multiplicity ceil(({n}+j)/2) at \
                    the origin and all other zeros simple and negative. Consecutive rows \
                    interlace weakly."
            ),
        },
    })
}
