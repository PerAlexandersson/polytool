//! Coefficient identities beyond the multiplier search. The annihilator
//! proves the row relation. A nonzero constant term and the pole-free
//! ratio on the certified support determine the row. See
//! doc/jacobi-products.md, doc/triangle-powers.md and
//! doc/recurrence-proof-candidates.md.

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

// After removing (j - M - 1)/j, the remaining monic factors are
//   j - M - 1 - b, j + a               for homogeneous Jacobi,
//   j + M + a + b, j + a               for shifted Jacobi,
//   j - M - 1 - a, j - 2M - 1 - a - b  for its reversal.
// The last two ratios need a minus sign. M has slope one, so testing
// both slopes and recovering a,b from the intercepts proves the identity.
fn jacobi_factor(m: &Affine, u: &Affine, v: &Affine) -> Option<(String, bool)> {
    let (a, b, kind, negative) = if u.1 == -Q::one() && v.1.is_zero() {
        (v.0.clone(), -&u.0 - &m.0 - Q::one(), "homogeneous", false)
    } else if u.1 == Q::one() && v.1.is_zero() {
        (v.0.clone(), &u.0 - &m.0 - &v.0, "shifted", true)
    } else if u.1 == -Q::one() && v.1 == -Q::one() - Q::one() {
        (
            -&u.0 - &m.0 - Q::one(),
            &u.0 - &v.0 - &m.0,
            "reversed shifted",
            true,
        )
    } else {
        return None;
    };
    (a > -Q::one() && b > -Q::one()).then(|| (format!("{kind} Jacobi({a},{b})"), negative))
}

fn jacobi_product(ratio: &Ratio, m: &Affine, start: usize, scale: &Q) -> Option<Model> {
    if m.1 != Q::one() || !natural(m, start) {
        return None;
    }
    let base = affine_neg(&affine_add(m, &affine_constant(1)));
    let mut num = ratio.numerators.clone();
    let mut den = ratio.denominators.clone();
    let zero = affine_constant(0);
    num.remove(num.iter().position(|u| *u == base)?);
    den.remove(den.iter().position(|v| *v == zero)?);
    // With only one binomial factor, the remaining three pairs may be
    // homogeneous. One gives the Jacobi polynomial. The other two give
    // fixed reciprocal rising factorial multipliers in both directions.
    if !num.contains(&base) || !den.contains(&zero) {
        if !scale.is_positive() {
            return None;
        }
        let mut pairs = Vec::new();
        for (u, v) in num.iter().zip(den.iter().rev()) {
            let a = &v.0;
            let b = -&u.0 - &m.0 - Q::one();
            if u.1 != -Q::one() || !v.1.is_zero() || v.0 <= -Q::one() || b <= -Q::one() {
                return None;
            }
            pairs.push(format!("({a},{b})"));
        }
        return Some(Model {
            reference: "Strict interlacing of Jacobi polynomials with fixed multipliers (doc/jacobi-products.md)",
            description: format!("homogeneous Jacobi{} with multiplier pairs {} and {}, M(n)={}, argument scale={scale}", pairs[0], pairs[1], pairs[2], affine_text(m)),
            consecutive: true,
            simple: true,
        });
    }
    num.remove(num.iter().position(|u| *u == base)?);
    den.remove(den.iter().position(|v| *v == zero)?);
    for i in [0, 1] {
        let Some((left, neg_left)) = jacobi_factor(m, &num[0], &den[i]) else {
            continue;
        };
        let Some((right, neg_right)) = jacobi_factor(m, &num[1], &den[1 - i]) else {
            continue;
        };
        let argument = if neg_left == neg_right {
            scale.clone()
        } else {
            -scale
        };
        if argument.is_positive() {
            return Some(Model {
                reference: "Strict interlacing of Hadamard products of Jacobi polynomials (doc/jacobi-products.md)",
                description: format!("Hadamard product of {left} and {right}, M(n)={}, argument scale={argument}", affine_text(m)),
                consecutive: true,
                simple: true,
            });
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
        || !matches!(p.roots.len(), 3 | 4)
        || p.roots.len() != q.roots.len()
        || p.scalar.len() != 1
        || q.scalar.len() != 1
        || p.scalar[0].is_zero()
    {
        return None;
    }
    let mut ratio = ratio_in_coordinates(p, q, valuation, degree, Coordinates::Identity)?;
    let scale = -&q.scalar[0] / &p.scalar[0];
    ratio.numerators.sort();
    ratio.denominators.sort();
    let s = from.max(shape_from);
    let quartic = p.roots.len() == 4;
    let (model, statement) = if quartic {
        let model = jacobi_product(&ratio, degree?, s, &scale)?;
        // A reversed shifted factor may have a pole *above* M. Bound the
        // degree independently, and ensure the constant-term recurrence
        // reads only lagged constants, never a ratio outside the support.
        if shape
            .terms
            .iter()
            .any(|(&(_, d), c)| (0..d.min(x_width(c))).any(|e| !x_column(c, e).is_empty()))
        {
            return None;
        }
        let support = support_hypotheses(
            shape,
            p,
            q,
            valuation,
            degree,
            (rows, first_index, rule_start),
            s,
        );
        if support
            .iter()
            .any(|h| h.status != LiftHypothesisStatus::Verified)
        {
            return None;
        }
        report.hypotheses.extend(support);
        (model, "the Jacobi and multiplier parameters exceed -1, the argument scale is fixed and positive, and the ratio has no pole for 1 <= j <= M(n)")
    } else {
        if !scale.is_positive() {
            return None;
        }
        let model = degree
            .and_then(|m| triangle_square(&ratio, m, s))
            .or_else(|| odd_section(&ratio, s))?;
        (
            model,
            "the exact ratio has a fixed positive scale and no pole at any positive integer j",
        )
    };
    report.reference = model.reference.into();
    report.lean_declarations.clear();
    report
        .normal_form
        .push_str(&format!("; {} from n={s}", model.description));
    report.hypotheses.push(exact_hypothesis(
        "structured_row_ratio",
        statement,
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
    let interlacing = model.consecutive.then_some(if quartic {
        RowInterlacing::Strict
    } else {
        RowInterlacing::Weak
    });
    let interlacing_from =
        interlacing.map(|kind| extend_interlacing_backward(rows, first_index, s + 1, kind));
    Some(report.finish(RealRootednessTheoremConclusion {
        first_index, zero_residue_classes: None, interlacing_from, interlacing, simple_roots,
        root_region: Some(RootInterval::from_real(&region)),
        statement: format!("Every P_n for n >= {first_index} is nonzero with only negative real roots. For n >= {s}, its constant term and ratio identify a scaled {}.", model.description),
    }))
}
