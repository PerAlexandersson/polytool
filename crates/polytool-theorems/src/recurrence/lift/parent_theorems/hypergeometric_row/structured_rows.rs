//! Two coefficient identities beyond the multiplier search. The annihilator
//! proves the row relation. Its denominator has no positive integer root,
//! so one nonzero constant term determines the whole row, including its end.
//! See doc/triangle-powers.md and doc/recurrence-proof-candidates.md.

use super::*;

struct Model {
    reference: &'static str,
    description: String,
    consecutive: bool,
    simple: bool,
}

fn natural(a: &Affine, start: usize) -> bool {
    affine_is_integral(a)
        && matches!(
            affine_function(a).decide(start, IndexSignCondition::Nonnegative),
            IndexSignDecision::Holds { .. }
        )
}

// Each affine pair denotes the offset u in a monic factor j + u(n).
fn matches_factors(ratio: &Ratio, mut num: [Affine; 3], mut den: [Affine; 3]) -> bool {
    num.sort();
    den.sort();
    ratio.numerators == num && ratio.denominators == den
}

fn triangle_square(ratio: &Ratio, size: &Affine, start: usize) -> Option<Model> {
    if !natural(size, start) {
        return None;
    }
    let half = Q::one() / Q::from_integer(2.into());
    let base = affine_neg(&affine_add(size, &affine_constant(1)));
    // In both orientations one denominator factor is j + nu. Integral
    // nu makes the extra pole M + nu + 1/2 in the direct ratio harmless.
    for offset in &ratio.denominators {
        if !offset.1.is_zero() || !natural(offset, start) {
            continue;
        }
        let nu = &offset.0;
        let shift = |v: Q| (&base.0 - v, base.1.clone());
        let direct = matches_factors(
            ratio,
            [base.clone(), shift(nu.clone()), shift(nu + nu)],
            [affine_constant(0), offset.clone(), shift(nu - &half)],
        );
        let reversed = matches_factors(
            ratio,
            [base.clone(), shift(nu.clone()), (nu - &half, Q::zero())],
            [affine_constant(0), offset.clone(), (nu + nu, Q::zero())],
        );
        if direct || reversed {
            return Some(Model {
                reference: "Triangle squares and reversal by Laguerre approximation (doc/triangle-powers.md)",
                description: format!("triangle square, nu={nu}, M(n)={}, reversed={reversed}", affine_text(size)),
                consecutive: size.1 == Q::one(),
                simple: false,
            });
        }
    }
    None
}

fn odd_section(ratio: &Ratio, start: usize) -> Option<Model> {
    let half = Q::one() / Q::from_integer(2.into());
    for (i, factor) in ratio.numerators.iter().enumerate() {
        let n = (
            -(&factor.0 + Q::one()) * Q::from_integer(2.into()),
            -(&factor.1 + &factor.1),
        );
        if !natural(&n, start) {
            continue;
        }
        for (j, a) in ratio.numerators.iter().enumerate() {
            if i != j
                && natural(a, start)
                && matches_factors(
                    ratio,
                    [
                        factor.clone(),
                        (&factor.0 + &half, factor.1.clone()),
                        a.clone(),
                    ],
                    [
                        affine_constant(0),
                        affine_constant(0),
                        (half.clone(), Q::zero()),
                    ],
                )
            {
                return Some(Model {
                    reference: "Odd binomial sections with Euler factors (doc/recurrence-proof-candidates.md)",
                    description: format!("odd binomial section, N(n)={}, A(n)={}", affine_text(&n), affine_text(a)),
                    consecutive: n.1 == Q::one() && *a == n,
                    simple: true,
                });
            }
        }
    }
    None
}

pub(super) fn try_report(
    mut report: RealRootednessTheoremReport,
    context: RowContext<'_>,
    options: &RealRootednessTheoremOptions,
) -> Option<RealRootednessTheoremReport> {
    let RowContext {
        shape,
        p,
        q,
        valuation,
        degree,
        rows,
        first_index,
        rule_start,
        from,
        shape_from,
    } = context;
    if *valuation != affine_constant(0)
        || p.roots.len() != 3
        || q.roots.len() != 3
        || p.scalar.len() != 1
        || q.scalar.len() != 1
        || p.scalar[0].is_zero()
    {
        return None;
    }
    let mut ratio = ratio_in_coordinates(p, q, valuation, degree, Coordinates::Identity)?;
    if !(-&q.scalar[0] / &p.scalar[0]).is_positive() {
        return None;
    }
    ratio.numerators.sort();
    ratio.denominators.sort();
    let s = from.max(shape_from);
    let model = degree
        .and_then(|m| triangle_square(&ratio, m, s))
        .or_else(|| odd_section(&ratio, s))?;
    report.reference = model.reference.into();
    report.lean_declarations.clear();
    report
        .normal_form
        .push_str(&format!("; {} from n={s}", model.description));
    report.hypotheses.push(exact_hypothesis(
        "structured_row_ratio",
        "the exact ratio has a fixed positive scale and no pole at any positive integer j",
        Ok(format!(
            "{} for n >= {s}, R(n,j) = {}",
            model.description,
            ratio.text()
        )),
    ));
    let (anchor, start, _) = row_first_coefficient_hypothesis(
        shape,
        &ratio,
        Coordinates::Identity,
        valuation,
        (rows, first_index, rule_start),
        s,
        false,
    );
    report.hypotheses.push(anchor);
    let region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: false,
    };
    let failing =
        (first_index..start).find(|n| !has_real_roots_in_region(&rows[n - first_index], &region));
    report.hypotheses.push(exact_hypothesis(
        "earlier_rows",
        "every row before induction is nonzero with only negative real roots",
        match failing {
            None => Ok("checked exactly".into()),
            Some(n) => Err((Some(n), format!("P_{n} fails the exact check"))),
        },
    ));
    if let Some(requested) = &options.root_region {
        report.hypotheses.push(exact_hypothesis(
            "requested_region",
            "the requested region contains the open negative ray",
            if requested_region_contains(requested, &region) {
                Ok("exact containment".into())
            } else {
                Err((None, "the certified region is not contained".into()))
            },
        ));
    }
    let simple_roots =
        model.simple && (first_index..start).all(|n| has_simple_real_roots(&rows[n - first_index]));
    let interlacing = model.consecutive.then_some(RowInterlacing::Weak);
    let interlacing_from =
        interlacing.map(|kind| extend_interlacing_backward(rows, first_index, s + 1, kind));
    Some(report.finish(RealRootednessTheoremConclusion {
        first_index, zero_residue_classes: None, interlacing_from, interlacing, simple_roots,
        root_region: Some(RootInterval::from_real(&region)),
        statement: format!("Every P_n for n >= {first_index} is nonzero with only negative real roots. For n >= {s}, its constant term and ratio identify a scaled {}.", model.description),
    }))
}
