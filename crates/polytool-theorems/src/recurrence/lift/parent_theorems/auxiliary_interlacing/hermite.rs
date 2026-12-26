//! Identify the square of a monic Hermite sequence with shifted argument.
//! Match every coefficient, including the (n-first-1)^2 factor on lag two.

use super::*;

pub(super) fn recognize(shape: &RecurrenceShape, first: usize, seeds: &[Vec<Q>]) -> Option<Proof> {
    let [p, q] = seeds else { return None };
    if shape.terms.len() != 3 || p.len() != 1 || p[0].is_zero() || q.len() != 2 || q[1].is_zero() {
        return None;
    }
    let a = shape.terms.get(&(1, 0))?;
    let v = shape.terms.get(&(1, 1))?;
    let w = shape.terms.get(&(2, 0))?;
    if x_width(a) != 2 || x_width(v) != 2 || x_width(w) != 1 {
        return None;
    }
    let d = &shape.denominator;
    let slope = &q[1] / &p[0];
    let origin = -&q[0] / &q[1];
    let k = x_column(v, 1).last()? / d.last()?;
    if k.is_zero() {
        return None;
    }
    for (term, coefficient) in [(a, &slope), (v, &k)] {
        if x_column(term, 1) != vec_poly::scale(d, coefficient)
            || vec_poly::trim(&x_column(term, 0)) != vec_poly::scale(d, &(-&origin * coefficient))
        {
            return None;
        }
    }
    let lambda = -k / int(2);
    let factor = vec_poly::scale(&[-int(first.checked_add(1)?), Q::one()], &lambda);
    if x_column(w, 0) != vec_poly::mul(d, &vec_poly::mul(&factor, &factor)) {
        return None;
    }
    let positive = lambda.is_positive() == slope.is_positive();
    let region = RealInterval {
        lower: positive.then(|| origin.clone()),
        lower_closed: positive,
        upper: (!positive).then(|| origin.clone()),
        upper_closed: !positive,
    };
    let mut hypotheses: Vec<_> = denominator_hypothesis(d, first.checked_add(2)?)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "hermite_square_identity",
        "the recurrence is the square of a scaled Hermite recurrence in the shifted variable",
        Ok("both seeds and all three polynomial multipliers agree exactly".into()),
    ));
    let statement = format!(
        "Every P_n for n >= {first} is real-rooted. Roots away from {origin} have multiplicity two."
    );
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::HermiteSquare {
            origin: origin.to_string(),
            slope: slope.to_string(),
            parameter: lambda.to_string(),
        },
        hypotheses,
        normal_form: format!("Hermite square, shift {origin}, slope {slope}, parameter {lambda}"),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: None,
            interlacing: None,
            simple_roots: false,
            root_region: Some(RootInterval::from_real(&region)),
            statement,
        },
    })
}
