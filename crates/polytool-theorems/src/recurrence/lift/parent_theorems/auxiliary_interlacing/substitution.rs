//! Two first-order differential operators in an affine coordinate.
//! One descends to the Eulerian gamma recurrence. The other acts by
//! multiplication on conjugate powers. See doc/real-substitutions.md.

use super::*;
use crate::recurrence::implicit::algebra::Biv;
use crate::vec_poly::{add, derivative, evaluate, mul, scale, sub};

// The target index is n, so m=n-first-lag is the degree index
// of the row on the right. All identities are checked before division.
fn gamma(
    first: usize,
    seeds: &[Vec<Q>],
    a: &Biv,
    v: &Biv,
    d: &Biv,
) -> Option<AuxiliaryInterlacingCertificate> {
    // At m=0 the operator maps a constant to r L times that
    // constant. The x^3 coefficient of V is 2 r (L')^2.
    let m = Biv::from_index_polynomial(&[-int(first.checked_add(1)?), Q::one()]);
    let lead = d.rows().last()?.first()?;
    let top = v.rows().last()?.get(3)? / lead;
    if top.is_zero() {
        return None;
    }
    // Read r L from the first two rows, generating the second from
    // the rule when only the initial constant was prescribed.
    let p = &seeds[0][0];
    let q = seeds.get(1)?;
    if q.len() != 2 || q[1].is_zero() {
        return None;
    }
    let slope = &q[1] / p;
    let r = int(2) * &slope * &slope / top;
    let l = [&q[0] / (p * &r), &slope / &r];
    let y = mul(&l, &sub(&[Q::one()], &l));
    let expected_a = Biv::from_variable_polynomial(&l)
        .add(&Biv::from_variable_polynomial(&scale(&y, &int(2))).multiply(&m));
    let expected_v = mul(&y, &sub(&[Q::one()], &scale(&l, &int(2))));
    if *a != d.multiply(&expected_a).scale(&r)
        || *v
            != d.multiply(&Biv::from_variable_polynomial(&expected_v))
                .scale(&(&r / &l[1]))
    {
        return None;
    }
    for (m, pair) in seeds.windows(2).enumerate() {
        let factor = add(&l, &scale(&y, &(int(2) * int(m))));
        let next = add(
            &scale(&mul(&factor, &pair[0]), &r),
            &scale(&mul(&expected_v, &derivative(&pair[0])), &(&r / &l[1])),
        );
        if next != pair[1] {
            return None;
        }
    }
    Some(AuxiliaryInterlacingCertificate::EulerianGamma {
        linear: l.map(|v| v.to_string()),
        ratio: r.to_string(),
    })
}

fn powers(
    first: usize,
    seeds: &[Vec<Q>],
    a: &Biv,
    v: &Biv,
    d: &Biv,
) -> Option<AuxiliaryInterlacingCertificate> {
    let [_, p, q, ..] = seeds else { return None };
    if p.len() != 2 || q.len() != 3 || p[1].is_zero() || q[2].is_zero() {
        return None;
    }
    let m = Biv::from_index_polynomial(&[-int(first.checked_add(2)?), Q::one()]);
    let u = scale(a.rows().last()?, &d.rows().last()?.first()?.clone().recip());
    let r = u.get(2)? / int(3);
    if r.is_zero() {
        return None;
    }
    let h = -&u[1] / (int(6) * &r);
    let b = -evaluate(&u, &h) / &r;
    if !b.is_positive() || evaluate(q, &h) != -&b * &q[2] {
        return None;
    }
    let t = [-&h, Q::one()];
    let t2 = mul(&t, &t);
    let expected_a = scale(&sub(&scale(&t2, &int(3)), std::slice::from_ref(&b)), &r);
    let expected_v = scale(
        &mul(&t, &add(&t2, std::slice::from_ref(&b))),
        &(-int(2) * &r),
    );
    if *a != d.multiply(&Biv::from_variable_polynomial(&expected_a))
        || m.multiply(v) != d.multiply(&Biv::from_variable_polynomial(&expected_v))
    {
        return None;
    }
    for (m, window) in seeds.windows(3).enumerate().skip(1) {
        let next = add(
            &mul(&expected_a, &window[0]),
            &scale(&mul(&expected_v, &derivative(&window[0])), &int(m).recip()),
        );
        if next != window[2] {
            return None;
        }
    }
    Some(AuxiliaryInterlacingCertificate::ConjugatePowers {
        origin: h.to_string(),
        square: b.to_string(),
        ratio: r.to_string(),
    })
}

pub(super) fn recognize(
    shape: &RecurrenceShape,
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<Proof> {
    if shape.terms.len() != 2 || seeds.first()?.len() != 1 || seeds[0][0].is_zero() {
        return None;
    }
    let lag = shape.terms.keys().next()?.0;
    let a = shape.terms.get(&(lag, 0))?;
    let v = shape.terms.get(&(lag, 1))?;
    if x_width(a) != 3 || x_width(v) != 4 {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    let d = Biv::from_index_polynomial(&shape.denominator);
    let (a, v) = (Biv::new(a.clone()), Biv::new(v.clone()));
    let (certificate, form) = match lag {
        1 => {
            let rows = rule
                .generate_rows_rational(seeds, first, seeds.len().max(2))
                .ok()?;
            (
                gamma(first, &rows, &a, &v, &d)?,
                "Eulerian gamma polynomials in L(1-L)",
            )
        }
        2 => (
            powers(first, seeds, &a, &v, &d)?,
            "real parts of conjugate powers on each parity",
        ),
        _ => return None,
    };
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "substitution_identity",
        "all seeds and both operator multipliers agree after substitution",
        Ok(form.into()),
    ));
    Some(Proof {
        certificate,
        hypotheses,
        normal_form: form.into(),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: None,
            interlacing: None,
            simple_roots: true,
            root_region: Some(RootInterval::from_real(&RealInterval {
                lower: None,
                lower_closed: false,
                upper: None,
                upper_closed: false,
            })),
            statement: format!(
                "Every P_n for n >= {first} is nonzero and has only simple real roots."
            ),
        },
    })
}
