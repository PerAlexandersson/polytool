//! Recover an auxiliary polynomial from a scalar lag-two rule. Bound
//! the total variation of the signed partial fractions of B/P.
//! See doc/signed-residues.md.

use super::*;

// Write u=t(1+t) where t bounds the total negative mass. The two
// conditions certify positive denominators and the Cauchy--Schwarz bound.
fn mass_witness(s: &Q, h: &Q, lambda: &Q) -> Option<(Q, Q)> {
    let square = lambda * lambda;
    let a = int(4) * h * h;
    let b = int(4) * s * (s + h) - &square * (int(2) * s - h);
    let c = square * s;
    if !b.is_positive() {
        return None;
    }
    let u = if a.is_zero() {
        if c.is_zero() {
            Q::one()
        } else {
            &c / &b
        }
    } else {
        &b / (int(2) * &a)
    };
    if h * h * &u >= s * (s + h) {
        return None;
    }
    let value = (a * &u - b) * &u + c;
    Some((u, value))
}

pub(super) fn recognize(
    rule: &Recurrence,
    shape: &RecurrenceShape,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<(ResidueConeCertificate, Vec<LiftHypothesis>, String)> {
    if !(3..=4).contains(&shape.terms.len()) || seeds.len() < 2 {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    // Adaptive fits sometimes supply only the two constant rows. In
    // this case compute the first nonconstant candidate exactly, keeping
    // the original rule start for the denominator check.
    let generated;
    let seeds = if seeds.iter().all(|row| row.len() == 1) {
        if shape.terms.keys().any(|&(lag, order)| lag > 2 || order > 1) {
            return None;
        }
        generated = rule
            .generate_rows_rational(seeds, first, seeds.len().checked_add(1)?)
            .ok()?;
        generated.as_slice()
    } else {
        seeds
    };
    // A reindexed record can include extra constant rows before the
    // initial constant of the degree-growing sequence.
    let prefix = seeds.iter().position(|p| p.len() != 1)?.checked_sub(1)?;
    if seeds[..prefix].iter().any(|p| p[0].is_zero()) {
        return None;
    }
    let first = first.checked_add(prefix)?;
    let seeds = &seeds[prefix..];
    let [base, next, ..] = seeds else { return None };
    if base.len() != 1 || base[0].is_zero() || next.len() != 2 || next[0].is_zero() {
        return None;
    }
    // Normalize P_(first+j) = L r^j p_j, with p_0=1 and p_1=1+dx.
    let r = &next[0] / &base[0];
    let d = &next[1] / &next[0];
    let f = &shape.denominator;
    let lead = f.last()? * &r;
    if !d.is_positive() || lead.is_zero() {
        return None;
    }
    let coefficient = |order, exponent| {
        let column = x_column(shape.terms.get(&(1, order))?, exponent);
        Some(vec_poly::coeff(&column, f.len() - 1) / &lead)
    };
    let s = coefficient(1, 1)?;
    let c = -coefficient(1, 2)?;
    if !s.is_positive() || c.is_negative() {
        return None;
    }
    let lambda = match shape.terms.get(&(2, 1)) {
        Some(v) => -vec_poly::coeff(&x_column(v, 1), f.len() - 1) / (&lead * &r * &s),
        None => Q::zero(),
    };
    let h = coefficient(0, 0)? - Q::one() - &lambda;
    // Eliminate B to obtain (R_j + lambda) P_(j-1)
    // - (lambda R_(j-1) + h(1-lambda)) P_(j-2).
    // Compare every index polynomial after clearing f(n).
    let expected_terms = if lambda.is_zero() { 3 } else { 4 };
    if shape.terms.len() != expected_terms {
        return None;
    }
    for lag in 1..=2 {
        let a = shape.terms.get(&(lag, 0))?;
        let (factor, weight, constant) = if lag == 1 {
            (r.clone(), Q::one(), &h + &lambda + Q::one())
        } else {
            (-&r * &r, lambda.clone(), &h + &lambda)
        };
        let common = vec_poly::scale(f, &factor);
        let matches = |poly, j, expected: &[Q]| {
            vec_poly::is_zero(&vec_poly::sub(
                &x_column(poly, j),
                &vec_poly::mul(&common, expected),
            ))
        };
        let intercept = &d - &c * (int(first) + int(lag));
        if x_degree(a)? > 1
            || !matches(a, 0, &[constant])
            || !matches(a, 1, &[&weight * intercept, &weight * &c])
        {
            return None;
        }
        if !weight.is_zero() {
            let v = shape.terms.get(&(lag, 1))?;
            if x_degree(v)? > 2
                || !x_column(v, 0).is_empty()
                || !matches(v, 1, &[&weight * &s])
                || !matches(v, 2, &[-&weight * &c])
            {
                return None;
            }
        }
    }

    // Propagate the auxiliary polynomial in the same normalization as
    // the input and check even seeds beyond the order of the recurrence.
    let mut auxiliary = base.clone();
    for (j, pair) in seeds.windows(2).enumerate() {
        let linear = [Q::one() + &h, &d + &c * int(j)];
        let derivative = [Q::zero(), s.clone(), -&c];
        let image = vec_poly::add(
            &vec_poly::mul(&linear, &pair[0]),
            &vec_poly::mul(&derivative, &vec_poly::derivative(&pair[0])),
        );
        let expected =
            vec_poly::scale(&vec_poly::sub(&image, &vec_poly::scale(&auxiliary, &h)), &r);
        if expected != pair[1] {
            return None;
        }
        auxiliary = vec_poly::add(
            &vec_poly::scale(&auxiliary, &(&r * &lambda)),
            &vec_poly::scale(&pair[0], &(&r * (Q::one() - &lambda))),
        );
    }

    let (u, value) = mass_witness(&s, &h, &lambda)?;
    let mut hypotheses: Vec<_> = denominator_hypothesis(f, start).into_iter().collect();
    hypotheses.push(exact_hypothesis(
        "signed_residues",
        "eliminating B gives the lag-two rule and the coupled recurrence agrees with all seeds",
        Ok(format!(
            "both operators checked in Q[n,x], constant prefix length {prefix}, {} starting rows checked with L={}, r={r}, supplied rule starts at {start}",
            seeds.len(),
            base[0]
        )),
    ));
    let evidence = format!("lambda={lambda}, h={h}, d={d}, c={c}, s={s}, u={u}, D(u)={value}");
    hypotheses.push(exact_hypothesis(
        "signed_residue_bound",
        "u=t(t+1)>0, h^2 u<s(s+h) and D(u)=4h^2 u^2-(4s(s+h)-lambda^2(2s-h))u+lambda^2 s <= 0 imply sum |p_i| <= 1+2t for the normalized residues",
        if value.is_positive() {Err((None,evidence))} else {Ok(evidence)},
    ));
    let normal = format!(
        "P_({first}+j) = L r^j p_j, p_0 = B_0 = 1, p_j = R_j p_(j-1) - h B_(j-1), B_j = lambda B_(j-1) + (1-lambda)p_(j-1), R_j = 1+h+(d+c(j-1))x+x(s-cx)D"
    );
    Some((
        ResidueConeCertificate::SignedResidues {
            prefix,
            h: format_rational_coeff(&h),
            lambda: format_rational_coeff(&lambda),
            d: format_rational_coeff(&d),
            c: format_rational_coeff(&c),
            s: format_rational_coeff(&s),
            mass_product: format_rational_coeff(&u),
        },
        hypotheses,
        normal,
    ))
}
