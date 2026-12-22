//! Recover a first-order recurrence for primitives F_n of the supplied rows.
//! The lag-two terms determine the missing integration constants. The sign
//! checks concern F_n, whose strict interlacing passes to its derivatives.

use super::*;
use crate::vec_poly::{add, derivative, mul, scale, sub, trim};

struct Step {
    constant: IndexFunction,
    linear: IndexFunction,
    v: Vec<Q>,
}

// Write V=x(c-kx), A_n=a_n+b_n x and rho_n=r_n+b_n x.
// Eliminating F_(n-2) gives the four multipliers
// L=A_n+V'+rho_n, V, U=b_n V-rho_n(A_(n-1)+V'), W=-rho_n V.
// Here r_n b_(n-1)=b_n a_(n-1). Check identities before dividing
// by b_(n-1), whose positivity follows from the degree check.
fn recover(shape: &RecurrenceShape) -> Option<Step> {
    let l = shape.terms.get(&(1, 0))?;
    let v = shape.terms.get(&(1, 1))?;
    let u = shape.terms.get(&(2, 0))?;
    let w = shape.terms.get(&(2, 1))?;
    if shape.terms.len() != 4
        || x_width(l) > 2
        || x_width(v) > 3
        || x_width(u) > 3
        || x_width(w) > 4
        || !x_column(v, 0).is_empty()
        || !x_column(w, 0).is_empty()
    {
        return None;
    }
    let f = &shape.denominator;
    let constant_ratio = |j| {
        let column = trim(&x_column(v, j));
        let ratio = column.last()? / f.last()?;
        (column == scale(f, &ratio)).then_some(ratio)
    };
    let c = constant_ratio(1)?;
    let k = -constant_ratio(2)?;
    if !c.is_positive() || k.is_negative() {
        return None;
    }
    // All columns below are numerators over f(n). The linear term
    // of L is 2(b_n-k), and the linear term of W is -c r_n.
    let half = Q::new(1.into(), 2.into());
    let b = add(&scale(&x_column(l, 1), &half), &scale(f, &k));
    let r = scale(&x_column(w, 1), &(-c.recip()));
    let a = sub(&sub(&x_column(l, 0), &scale(f, &c)), &r);
    if trim(&x_column(w, 2)) != sub(&scale(&r, &k), &scale(&b, &c))
        || trim(&x_column(w, 3)) != scale(&b, &k)
    {
        return None;
    }

    // Clear the remaining shifted denominator f(n-1) in U.
    let previous = |p: &[Q]| vec_poly::compose(p, &[-Q::one(), Q::one()]);
    let (a0, b0, f0) = (previous(&a), previous(&b), previous(f));
    let lag = |j| mul(&x_column(u, j), &f0);
    let two = Q::from_integer(2.into());
    if mul(&r, &b0) != mul(&b, &a0)
        || lag(0) != mul(&r, &sub(&scale(&f0, &(-&c)), &a0))
        || lag(1) != scale(&mul(&r, &sub(&scale(&f0, &k), &b0)), &two)
        || lag(2) != mul(&b, &sub(&scale(&f0, &k), &b0))
    {
        return None;
    }
    Some(Step {
        constant: IndexFunction::new(a, f.clone()),
        linear: IndexFunction::new(b, f.clone()),
        v: vec![Q::zero(), c, -k],
    })
}

pub(super) fn recognize(shape: &RecurrenceShape, first: usize, seeds: &[Vec<Q>]) -> Option<Proof> {
    let [p, q] = seeds else { return None };
    let step = recover(shape)?;
    let start = first.checked_add(1)?;
    let a = step.constant.at(start)?;
    let b = step.linear.at(start)?;
    if !b.is_positive() || !p.last()?.is_positive() {
        return None;
    }
    // q = b F_first + (A_start+V')p + V p'. The first seed
    // must equal the derivative of this uniquely determined primitive.
    let known = add(
        &mul(&add(&[a, b.clone()], &derivative(&step.v)), p),
        &mul(&step.v, &derivative(p)),
    );
    let initial = scale(&sub(q, &known), &b.recip());
    if derivative(&initial) != *p
        || !has_simple_real_roots(&initial)
        || !has_real_roots_below(&initial, &Q::zero())
    {
        return None;
    }

    let degree = initial.len() - 1;
    let input_degree = IndexFunction::polynomial(vec![
        Q::from_integer(BigInt::from(degree) - BigInt::from(start)),
        Q::one(),
    ]);
    let growth = step.linear.add(&input_degree.scale(&step.v[2]));
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    hypotheses.push(exact_hypothesis(
        "primitive_identity",
        "the derivative of the recovered family satisfies the rule and both seeds",
        Ok(format!("all four multipliers agree identically and F_{first} has degree {degree} with simple negative roots")),
    ));
    for (name, label, function) in [
        ("primitive_constant", "a(n)", &step.constant),
        ("primitive_growth", "b(n) - k deg F_(n-1)", &growth),
    ] {
        hypotheses.push(sign_hypothesis(
            name,
            &format!("{label} > 0 for n >= {start}"),
            label,
            function,
            start,
            IndexSignCondition::Positive,
        ));
    }
    let region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: false,
    };
    Some(Proof {
        certificate: AuxiliaryInterlacingCertificate::Primitive {
            initial: initial.iter().map(ToString::to_string).collect(),
        },
        hypotheses,
        normal_form: format!(
            "P_n=F_n', F_n=({} + ({})x)F_(n-1) + x({}-{}x)F'_(n-1)",
            step.constant.text(),
            step.linear.text(),
            step.v[1],
            -&step.v[2],
        ),
        conclusion: RealRootednessTheoremConclusion {
            first_index: first,
            zero_residue_classes: None,
            interlacing_from: Some(start),
            interlacing: Some(RowInterlacing::Strict),
            simple_roots: true,
            root_region: Some(RootInterval::from_real(&region)),
            statement: format!(
                "Every P_n for n >= {first} has only simple negative roots. Consecutive rows strictly interlace by differentiation."
            ),
        },
    })
}
