//! Two monomial seeds followed by alternating degree steps.
//! No fixed lower bound for c(n) is needed in this one-delay case.

use super::*;

pub(super) fn recognize(
    shape: &RecurrenceShape,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<(ResidueConeCertificate, Vec<LiftHypothesis>)> {
    let [g, f] = seeds else { return None };
    let power = f.len().checked_sub(1)?;
    let monomial =
        |p: &[Q]| p.len() == f.len() && p[power].is_positive() && vec_poly::is_zero(&p[..power]);
    let zero_seed = vec_poly::is_zero(g);
    if !monomial(f) || (!zero_seed && !monomial(g)) || shape.terms.len() != 3 {
        return None;
    }
    let a = shape.terms.get(&(1, 0))?;
    let v = shape.terms.get(&(1, 1))?;
    let w = shape.terms.get(&(2, 0))?;
    if x_width(a) > 2 || x_width(v) > 3 || !x_column(v, 0).is_empty() || x_width(w) > 2 {
        return None;
    }
    let start = first.checked_add(2)?;
    let phase = usize::from(!zero_seed);
    let at = |p: &Bivariate, j| IndexFunction::new(x_column(p, j), shape.denominator.clone());
    let c = at(v, 1);
    let k = at(v, 2).negated();
    let d = at(w, 0);
    let e = at(w, 1);
    let constant = at(a, 0).add(&c.scale(&int(power)));
    // For k(n)>0, B(n) / k(n) = power + (n - start + phase)/2. Subtracting the
    // input degree gives 0 or 1/2. If k vanishes identically, B does
    // too and the lag term alone determines whether the degree grows.
    let twice_degree = [int(2) * int(power) + int(phase) - int(start), Q::one()];
    if !vec_poly::is_zero(&vec_poly::sub(
        &vec_poly::scale(&x_column(a, 1), &int(2)),
        &vec_poly::mul(&twice_degree, &vec_poly::neg(&x_column(v, 2))),
    )) {
        return None;
    }
    use IndexSignCondition::{Nonnegative, Positive};
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    for (name, function, condition) in [
        ("reduced_constant", &constant, Positive),
        ("derivative_linear", &c, Positive),
        (
            "derivative_curvature",
            &k,
            if vec_poly::is_zero(&k.numerator) {
                Nonnegative
            } else {
                Positive
            },
        ),
        ("delay_constant", &d, Nonnegative),
        ("delay_linear", &e, Nonnegative),
    ] {
        let cmp = if condition == Positive { ">" } else { ">=" };
        hypotheses.push(sign_hypothesis(
            name,
            &format!("{name}(n) {cmp} 0 for n >= {start}"),
            name,
            function,
            start,
            condition,
        ));
    }
    // The total normalized residue of g/f is bounded by g(0)/f(0)
    // after removing the monomial. From the second step this ratio is
    // at most 1/A(n-1).
    if !vec_poly::is_zero(&d.numerator) {
        if vec_poly::is_zero(&constant.numerator) {
            return None;
        }
        let margin = c.sub(&d.div(&constant.shifted(-1)));
        hypotheses.push(sign_hypothesis(
            "residue_margin",
            "c(n) > d(n)/A(n-1) after the first step",
            "c(n)-d(n)/A(n-1)",
            &margin,
            start.checked_add(1)?,
            Positive,
        ));
    }
    Some((
        ResidueConeCertificate::Alternating {
            common_power: power,
            zero_seed,
        },
        hypotheses,
    ))
}
