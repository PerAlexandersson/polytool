//! Delayed differential recurrences with two simultaneous residue bounds.
//! See doc/residue-cone.md for the induction and the scalar inequality.

use super::*;

theorem_entry_point! {
/// Prove strict interlacing by the residue inequalities in doc/residue-cone.md.
/// With relative input index m, the undelayed operators are
/// a + (b_m + mk)x and x(c-kx)D. Older rows have nonnegative affine
/// multipliers. The constant term is normalized to one, including during
/// startup. Every supplied seed step is checked.
///
/// # Errors
///
/// Invalid recurrence records or seed normalization.
check_residue_cone_theorem, ResidueCone
}

pub(super) const ROUTE: RoutePolicy = RoutePolicy {
    certificate_name: Some("residue cone"),
    discovery: DiscoveryPolicy::WhenApplicable,
    ..RoutePolicy::direct(
        "Residue inequalities for delayed differential recurrences (doc/residue-cone.md)",
        check,
    )
};

/// Exact data for the one-variable feasibility test, reconstructed on replay.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ResidueConeCertificate {
    /// Lower bound for the leading coefficient ratio, including the seeds.
    pub slope_bound: String,
    /// Coefficients in ascending powers of delta, after clearing denominators.
    pub polynomial: Vec<String>,
    /// Distinct positive solutions of the boundary equation.
    pub positive_roots: usize,
}

fn int(i: usize) -> Q {
    Q::from_integer(BigInt::from(i))
}

struct Parameters {
    b: Q,
    c: Q,
    k: Q,
    delays: Vec<(Q, Q)>,
}

impl Parameters {
    fn recognize(rule: &Recurrence, first: usize, seeds: &[Vec<Q>]) -> Result<Self, String> {
        let shape = recurrence_shape(rule)?;
        let form = "expected an affine delayed recurrence with x(c-kx)D";
        let m = shape.terms.keys().map(|key| key.0).max().unwrap_or(0);
        if m < 2 || m > seeds.len() || shape.denominator.len() != 1 {
            return Err(form.into());
        }
        let mut a = Q::zero();
        let mut intercept = Q::zero();
        let mut slope = Q::zero();
        let mut c = Q::zero();
        let mut k = Q::zero();
        let mut delays = vec![(Q::zero(), Q::zero()); m - 1];
        for ((lag, order), poly) in shape.terms {
            for (i, row) in poly.iter().enumerate() {
                for (j, coeff) in row.iter().enumerate() {
                    if coeff.is_zero() {
                        continue;
                    }
                    let value = coeff / &shape.denominator[0];
                    match (lag, order, i, j) {
                        (1, 0, 0, 0) => a = value,
                        (1, 0, 0, 1) => intercept = value,
                        (1, 0, 1, 1) => slope = value,
                        (1, 1, 0, 1) => c = value,
                        (1, 1, 0, 2) => k = -value,
                        (2.., 0, 0, 0) => delays[lag - 2].0 = value,
                        (2.., 0, 0, 1) => delays[lag - 2].1 = value,
                        _ => return Err(form.into()),
                    }
                }
            }
        }
        // Polytool indexes the output row. Its relative input degree is
        // absolute_output - first - 1. The slope surplus must stay nonnegative.
        let b = intercept + &slope * (int(first) + int(seeds.len())) - &k * int(seeds.len() - 1);
        if !c.is_positive()
            || k.is_negative()
            || slope < k
            || !b.is_positive()
            || a.is_negative()
            || delays
                .iter()
                .any(|(d, e)| d.is_negative() || e.is_negative())
            || delays.iter().fold(a, |s, (d, _)| s + d) != Q::one()
        {
            return Err("coefficient signs or constant normalization do not match".into());
        }
        if k.is_zero() && delays[0].1.is_zero() && delays.iter().any(|(_, e)| !e.is_zero()) {
            return Err("a linear delay beyond the first needs k + e_1 > 0".into());
        }
        let mut params = Self { b, c, k, delays };
        params.check_seeds(seeds)?;
        Ok(params)
    }

    fn check_seeds(&mut self, seeds: &[Vec<Q>]) -> Result<(), String> {
        if vec_poly::trim(&seeds[0]) != [Q::one()] {
            return Err("expected initial row 1".into());
        }
        for (n, pair) in seeds.windows(2).enumerate() {
            let f = vec_poly::trim(&pair[0]);
            let g = vec_poly::trim(&pair[1]);
            if g.len() != n + 2 || !g[n + 1].is_positive() {
                return Err("wrong seed degree or leading sign".into());
            }
            let b = &g[n + 1] / &f[n];
            let mut a = Q::one();
            let mut next = vec![Q::zero(); n + 2];
            for (j, (d, e)) in self.delays.iter().take(n).enumerate() {
                a -= d;
                for (i, h) in seeds[n - j - 1].iter().take(n - j).enumerate() {
                    next[i] += d * h;
                    next[i + 1] += e * h;
                }
            }
            for (i, h) in f.iter().enumerate() {
                next[i] += (&a + &self.c * int(i)) * h;
                next[i + 1] += (&b + &self.k * int(n - i)) * h;
            }
            if next != g {
                return Err(format!(
                    "invalid residue-cone seed at relative index {}",
                    n + 1
                ));
            }
            if b < self.b {
                self.b = b;
            }
        }
        Ok(())
    }

    fn certificate(&self) -> ResidueConeCertificate {
        // Multiply (1), left minus right, by delta^(m-1). The leading
        // coefficient is negative, so feasibility is equivalent to existence
        // of a positive root, including even multiplicities.
        let m = self.delays.len();
        let eta_b = (&self.k + &self.delays[0].1) * &self.b;
        let mut p = vec![Q::zero(); m + 1];
        let mut tail = Q::zero();
        for (j, (d, e)) in self.delays.iter().enumerate().rev() {
            tail += d;
            if j > 0 {
                p[m - 1 - j] -= &tail * &tail;
                if !e.is_zero() {
                    p[m - j] -= e * e / &eta_b;
                }
            }
        }
        p[m - 1] += int(4) * &self.c * (&self.c - tail);
        p[m] = -int(4) * &self.c;
        let coeffs = vec_poly::clear_denominators(&p);
        ResidueConeCertificate {
            slope_bound: format_rational_coeff(&self.b),
            polynomial: coeffs.iter().map(ToString::to_string).collect(),
            positive_roots: crate::root_count::count_positive_roots_prs_bigint_coeffs(&coeffs),
        }
    }
}

pub(super) fn verify_certificate_in_report(
    cert: &ResidueConeCertificate,
    report: &RealRootednessTheoremReport,
) -> Result<(), RecurrenceError> {
    let (rule, first, seeds) = report.recurrence.to_recurrence_parts()?;
    let (rule, _) = rule_with_x_free_left_hand_factor(&rule)?;
    let params =
        Parameters::recognize(&rule, first, &seeds).map_err(RecurrenceError::VerificationFailed)?;
    if params.certificate() != *cert || (report.is_proved() && cert.positive_roots == 0) {
        return Err(RecurrenceError::VerificationFailed(
            "invalid residue cone certificate".into(),
        ));
    }
    Ok(())
}

fn check(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Result<RealRootednessTheoremReport, RecurrenceError> {
    let mut report = RealRootednessTheoremReport::new(
        RealRootednessTheorem::ResidueCone,
        rule,
        first,
        seeds,
        options,
    );
    let params = match Parameters::recognize(rule, first, seeds) {
        Ok(p) => p,
        Err(reason) => return Ok(report.not_applicable(reason)),
    };
    let cert = params.certificate();
    report.normal_form = format!(
        "x(c-kx)D with c={}, k={}, {} delays and b_m >= {}",
        params.c,
        params.k,
        params.delays.len(),
        cert.slope_bound
    );
    report.hypotheses.push(exact_hypothesis(
        "residue_cone",
        "the feasibility polynomial has a positive root",
        if cert.positive_roots > 0 {
            Ok(format!(
                "{} distinct positive roots by signed PRS",
                cert.positive_roots
            ))
        } else {
            Err((
                None,
                "no feasible positive parameter for this sufficient criterion".into(),
            ))
        },
    ));
    report.certificate = Some(RouteCertificate::ResidueCone(cert));
    if options
        .root_region
        .as_ref()
        .is_some_and(|r| r.lower.is_some() || r.upper.as_ref().is_some_and(Signed::is_negative))
    {
        report.hypotheses.push(unresolved_hypothesis(
            "requested_root_region",
            "the region contains (-inf, 0)",
            "only the open negative ray is certified".into(),
        ));
    }
    let negative_axis = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: false,
    };
    Ok(report.finish(RealRootednessTheoremConclusion {
        first_index: first,
        zero_residue_classes: None,
        interlacing_from: Some(first + 1),
        interlacing: Some(RowInterlacing::Strict),
        simple_roots: true,
        root_region: Some(open_root_interval(&negative_axis)),
        statement: format!(
            "Every P_n for n >= {first} has n - {first} simple negative roots. \
             Consecutive rows strictly interlace."
        ),
    }))
}
