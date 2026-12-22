//! Jensen polynomials of a product of two Laguerre series.
//! The proof and ratio, including removable factors, are in doc/jensen-products.md.

use super::*;

// Recover alpha = a - 1 and beta = b - 1. In the reduced ratio we may
// have lost one of the half-shifts, e.g. for two equal parameters.
fn parameters(ratio: &Ratio, size: &Affine) -> Option<(Q, Q)> {
    if ratio
        .denominators
        .iter()
        .any(|(x, slope)| !slope.is_zero() || *x <= -Q::one())
    {
        return None;
    }
    let base = affine_neg(&affine_add(size, &affine_constant(1)));
    let fixed = |x: Q| (x, Q::zero());
    let two = Q::from_integer(2.into());
    for (u, _) in ratio.numerators.iter().filter(|(_, s)| s.is_zero()) {
        for sum in [u * &two, u * &two + Q::one()] {
            if sum <= -Q::one() {
                continue;
            }
            for (alpha, _) in &ratio.denominators {
                let beta = &sum - alpha;
                if beta <= -Q::one() {
                    continue;
                }
                // Compare exactly as multisets after cross multiplication.
                let mut left = ratio.numerators.clone();
                left.extend([
                    affine_constant(0),
                    fixed(alpha.clone()),
                    fixed(beta.clone()),
                    fixed(sum.clone()),
                ]);
                let mut right = ratio.denominators.clone();
                right.extend([
                    base.clone(),
                    fixed((&sum - Q::one()) / &two),
                    fixed(&sum / &two),
                ]);
                left.sort();
                right.sort();
                if left == right {
                    return Some((alpha + Q::one(), beta + Q::one()));
                }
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
    let size = affine_add(degree?, &affine_neg(valuation));
    if !valuation.1.is_zero()
        || !affine_is_integral(valuation)
        || !size.1.is_one()
        || !affine_is_integral(&size)
        || p.scalar.len() != 1
        || q.scalar.len() != 1
        || p.scalar[0].is_zero()
    {
        return None;
    }
    let v = valuation.0.to_integer().to_usize()?;
    let scale = &q.scalar[0] / &p.scalar[0] / Q::from_integer(4.into());
    if !scale.is_positive() {
        return None;
    }
    let ratio = ratio_in_coordinates(p, q, valuation, degree, Coordinates::Identity)?;
    let (a, b) = parameters(&ratio, &size)?;
    let range = (rows, first_index, rule_start);
    let (s, support, anchor, start) = (shape_from.max(from)..=from + MAX_STRUCTURE_DELAY)
        .find_map(|s| {
            if !matches!(
                affine_function(&size).decide(s, IndexSignCondition::Nonnegative),
                IndexSignDecision::Holds { .. }
            ) {
                return None;
            }
            let support = support_hypotheses(shape, p, q, valuation, None, range, s);
            if support
                .iter()
                .any(|h| h.status != LiftHypothesisStatus::Verified)
            {
                return None;
            }
            let (anchor, start, _) = row_first_coefficient_hypothesis(
                shape,
                &ratio,
                Coordinates::Identity,
                valuation,
                range,
                s,
                false,
            );
            (anchor.status == LiftHypothesisStatus::Verified
                && start <= first_index + rows.len()
                && (s..start).all(|n| rows[n - first_index].get(v).is_some_and(|c| !c.is_zero())))
            .then_some((s, support, anchor, start))
        })?;
    let region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: v > 0,
    };
    let earlier = &rows[..start - first_index];
    if earlier
        .iter()
        .any(|r| !has_real_roots_in_region(r, &region))
        || options
            .root_region
            .as_ref()
            .is_some_and(|r| !requested_region_contains(r, &region))
    {
        return None;
    }
    let model = format!(
        "Jensen product with a={a}, b={b}, M(n)={}, argument scale={scale}",
        affine_text(&size)
    );
    report.reference =
        "Jensen polynomials of a product of two Laguerre series (doc/jensen-products.md)".into();
    report.lean_declarations.clear();
    report
        .normal_form
        .push_str(&format!("; {model} from n={s}"));
    report.hypotheses.extend(support);
    report.hypotheses.push(exact_hypothesis("jensen_product",
        "the ratio is that of J_M, with a,b > 0, a+b > 1, nonnegative M and no denominator zeros for j >= 1",
        Ok(format!("{model} for n >= {s}, R(n,j) = {}",ratio.text()))));
    report.hypotheses.push(anchor);
    report.hypotheses.push(exact_hypothesis(
        "earlier_rows",
        "the earlier rows are nonzero and have all roots in the certified region",
        Ok(format!("checked exactly for {first_index} <= n < {start}")),
    ));
    let kind = if v == 0 {
        RowInterlacing::Strict
    } else {
        RowInterlacing::Weak
    };
    let roots = if v == 0 { "negative" } else { "nonpositive" };
    Some(report.finish(RealRootednessTheoremConclusion {
        first_index, zero_residue_classes: None,
        interlacing_from: Some(extend_interlacing_backward(rows,first_index,s+1,kind)), interlacing: Some(kind),
        simple_roots: v <= 1 && earlier.iter().all(|r| has_simple_real_roots(r)),
        root_region: Some(RootInterval::from_real(&region)),
        statement: format!("Every P_n for n >= {first_index} is nonzero with only {roots} real roots. For n >= {s}, P_n / x^{v} is a nonzero multiple of the {model}. These quotients strictly interlace."),
    }))
}
