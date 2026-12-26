//! Recognize binomial powers directly in a two-term coefficient recurrence.
//! The operator determines the exponent and argument scale without a row fit.
//! See doc/jacobi-products.md for the identity and strict interlacing.

use super::*;
use crate::vec_poly::evaluate;

fn int(n: usize) -> Q {
    Q::from_integer(n.into())
}

// Extract d(n) c_{n,k} = U(n,k) c_{n-1,k} + V(n,k) c_{n-1,k-1}.
// The derivative factors are falling factorials at k and k-1 respectively.
fn multipliers(shape: &RecurrenceShape, order: usize) -> Option<(Biv, Biv)> {
    let k = Biv::monomial(0, 1, Q::one());
    let mut falling = Biv::one();
    let (mut u, mut v) = (Biv::zero(), Biv::zero());
    for j in 0..=order {
        if let Some(term) = shape.terms.get(&(1, j)) {
            if x_degree(term)? > j + 1 || (0..j).any(|e| !x_column(term, e).is_empty()) {
                return None;
            }
            let coeff = |e| Biv::from_index_polynomial(&x_column(term, e));
            u = u.add(&coeff(j).multiply(&falling));
            v = v.add(&coeff(j + 1).multiply(&falling));
        }
        falling = falling.multiply(&k.subtract(&Biv::constant(int(j))));
    }
    Some((u, v.shift(&Q::zero(), &-Q::one())))
}

pub(super) fn try_report(
    mut report: RealRootednessTheoremReport,
    shape: &RecurrenceShape,
    first: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Option<RealRootednessTheoremReport> {
    let order = shape.terms.keys().map(|&(_, j)| j).max()?;
    // The usual ratio search already covers powers through four.
    if !(4..=32).contains(&order)
        || shape
            .terms
            .iter()
            .any(|(&(lag, _), term)| lag != 1 || term.len() > 65)
    {
        return None;
    }
    let initial_degree = seeds.first()?.len().checked_sub(1)?;
    let start = first.checked_add(seeds.len())?;
    let degree = initial_degree.checked_add(seeds.len())?;
    let (u, v) = multipliers(shape, order)?;
    let a = u.variable_coefficient(0);
    let at = int(start);
    let a0 = evaluate(&a, &at);
    if a0.is_zero() {
        return None;
    }
    // Differentiate the candidate identity in k at 0, then set k=M
    // in the original identity. These recover both unknown parameters.
    let m = int(degree);
    let exponent = &m * evaluate(&u.variable_coefficient(1), &at) / &a0;
    let r = exponent.to_integer().to_usize()?;
    if !exponent.is_integer() || !(5..=order + 1).contains(&r) {
        return None;
    }
    let c = evaluate(&v.evaluate_index(&at), &m) / a0;
    if !c.is_positive() {
        return None;
    }

    let size = Biv::from_index_polynomial(&[int(initial_degree) - int(first), Q::one()]);
    let k = Biv::monomial(0, 1, Q::one());
    let lhs = u
        .multiply(&size.subtract(&k).power(r))
        .add(&v.multiply(&k.power(r)).scale(&c.clone().recip()));
    if lhs != Biv::from_index_polynomial(&a).multiply(&size.power(r)) {
        return None;
    }
    for (i, p) in seeds.iter().enumerate() {
        let m = initial_degree + i;
        if p.len() != m + 1
            || p[0].is_zero()
            || (1..=m).any(|j| {
                &p[j] * int(j).pow(r as i32) != &p[j - 1] * &c * int(m + 1 - j).pow(r as i32)
            })
        {
            return None;
        }
    }
    let region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: false,
    };
    if options
        .root_region
        .as_ref()
        .is_some_and(|request| !requested_region_contains(request, &region))
    {
        return None;
    }
    report.reference =
        "Binomial powers by fixed multipliers in both directions (doc/jacobi-products.md)".into();
    report.normal_form = format!(
        "nonzero row multiples of sum_k binom(M,k)^{r} ({c} x)^k, M=n-{first}+{initial_degree}"
    );
    report
        .hypotheses
        .extend(denominator_hypothesis(&shape.denominator, start));
    report.hypotheses.push(sign_hypothesis(
        "constant_multiplier_nonzero",
        "U(n,0) is nonzero throughout the rule range",
        "U(n,0)",
        &IndexFunction::polynomial(a),
        start,
        IndexSignCondition::Nonzero,
    ));
    report.hypotheses.push(exact_hypothesis(
        "binomial_power_identity",
        "U(n,k)(M-k)^r + V(n,k)k^r/c = U(n,0)M^r with the required support and seeds",
        Ok(format!(
            "verified in Q[n,k] and on all {} seeds, r={r}, c={c}",
            seeds.len()
        )),
    ));
    Some(report.finish(RealRootednessTheoremConclusion {
        first_index: first,
        zero_residue_classes: None,
        interlacing_from: Some(first + 1),
        interlacing: Some(RowInterlacing::Strict),
        simple_roots: true,
        root_region: Some(RootInterval::from_real(&region)),
        statement: format!(
            "Every row from index {first} has simple negative zeros and strictly interlaces \
             the next row by the binomial power identity with exponent {r}."
        ),
    }))
}
