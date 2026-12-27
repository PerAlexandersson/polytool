//! Delayed differential recurrences with two simultaneous residue bounds.
//! See doc/residue-cone.md for the induction and the scalar inequality.

use super::*;

mod alternating;
mod eulerian;
mod feasibility;
mod hankel;
mod modal;
mod signed;
mod system;

theorem_entry_point! {
/// Prove real-rootedness and interlacing by the residue inequalities in doc/residue-cone.md.
/// With relative input index m, the undelayed operators are
/// a + L(m)x and x(c-kx)D. Older rows have nonnegative affine
/// multipliers. The fixed-coefficient check normalizes the constant
/// term to one, including during startup. The alternating degree check
/// permits rational functions of the output index and a common power of x.
/// The coupled recurrence check bounds the total variation of the signed
/// partial fractions of one or more auxiliary polynomials divided by the
/// normalized row; when no tested matrix realization satisfies its bound,
/// two Hankel matrices of the reduced transfer can certify the recurrence
/// instead (doc/ellipsoidal-residues.md). A separate gamma-basis check
/// covers differences of Eulerian polynomials and binomial powers.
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
#[serde(tag = "method", rename_all = "snake_case", deny_unknown_fields)]
pub enum ResidueConeCertificate {
    /// Recovered system of several auxiliary polynomials, certified by signed residues.
    AuxiliarySystem {
        /// Number of constant rows preceding the normalized family.
        prefix: usize,
        /// Positive ratio of consecutive normalized leading coefficients.
        d: String,
        /// Nonnegative coefficient of -x² in the derivative multiplier.
        c: String,
        /// Positive coefficient of x in the derivative multiplier.
        s: String,
        /// Square matrix A, indexed by row then column, both zero-based.
        matrix: Vec<Vec<String>>,
        /// Weights w, in the same order as the rows of A.
        weights: Vec<String>,
    },
    /// Recovered auxiliary transfer N/D certified by two Hankel matrices:
    /// H = (g_(i+j)) is positive definite and 2sH - H_2 is positive
    /// semidefinite, where g_k are the power-series coefficients of N/D.
    /// The dimension, moments, matrices and inertia are recomputed on replay.
    AuxiliaryHankel {
        /// Number of constant rows preceding the normalized family.
        prefix: usize,
        /// Positive ratio of consecutive normalized leading coefficients.
        d: String,
        /// Nonnegative coefficient of -x² in the derivative multiplier.
        c: String,
        /// Positive coefficient of x in the derivative multiplier.
        s: String,
        /// Reduced, trimmed numerator N in ascending powers of z; never empty.
        numerator: Vec<String>,
        /// Reduced, trimmed denominator D in ascending powers of z, with
        /// constant coefficient `"1"`.
        denominator: Vec<String>,
    },
    /// Eulerian polynomial perturbed by a finite geometric sum.
    EulerianGeometric {
        /// Degree of the first polynomial.
        first_degree: usize,
        /// Nonzero multiplier of the first polynomial.
        scale: String,
        /// Nonzero ratio of consecutive multipliers.
        row_ratio: String,
        /// Positive scale applied to x.
        argument_scale: String,
        /// Multiplier m >= 1 of the Eulerian row.
        multiplier: String,
    },
    /// Gamma polynomial evaluated at a horizontal level in [0,1).
    EulerianLevel {
        /// Degree of the first polynomial.
        first_degree: usize,
        /// Nonzero multiplier of the first polynomial.
        scale: String,
        /// Nonzero ratio of consecutive multipliers.
        row_ratio: String,
        /// Positive scale applied to x.
        argument_scale: String,
        /// Parameter m >= 1 in the level 1 - 1/m.
        multiplier: String,
    },
    /// Eulerian polynomial with a binomial power subtracted.
    EulerianResidual {
        /// Number of initial zero rows before the first nonzero row.
        prefix: usize,
        /// Exponent of the subtracted power in the first nonzero row.
        first_degree: usize,
        /// Multiplier of the first nonzero Eulerian difference.
        scale: String,
        /// Nonzero ratio of consecutive multipliers.
        row_ratio: String,
        /// Positive scale applied to x.
        argument_scale: String,
    },
    /// Two coupled first-order rules certified by a signed residue bound.
    SignedResidues {
        /// Number of constant rows preceding the normalized family.
        prefix: usize,
        /// Coefficient of the subtracted auxiliary polynomial.
        h: String,
        /// Weight of the previous auxiliary polynomial in its update.
        lambda: String,
        /// Positive ratio of consecutive leading coefficients.
        d: String,
        /// Nonnegative curvature in the derivative coefficient.
        c: String,
        /// Positive coefficient of x in the derivative coefficient.
        s: String,
        /// Rational u = t(t+1), where t bounds the total negative mass.
        mass_product: String,
    },
    /// Both residue estimates, for strictly growing degree.
    Growing {
        /// Positive lower bound on ratios of leading coefficients.
        slope_bound: String,
        /// Integer feasibility polynomial in ascending powers of delta.
        polynomial: Vec<String>,
        /// Distinct positive roots of the polynomial.
        positive_roots: usize,
    },
    /// Separate the terms constant and linear in the negative of a root.
    Split {
        /// Integer polynomial for the constant inequality.
        constant: Vec<String>,
        /// Integer polynomial for the linear inequality.
        linear: Vec<String>,
        /// Positive roots of the first polynomial satisfying the second inequality.
        admissible_roots: usize,
    },
    /// One delay with rational functions of the index. The sign
    /// certificates are recorded in the enclosing theorem report.
    Alternating {
        /// Common power of x removed from the rows.
        common_power: usize,
        /// Whether the older seed vanishes identically.
        zero_seed: bool,
    },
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
    fn recognize(shape: &RecurrenceShape, first: usize, seeds: &[Vec<Q>]) -> Result<Self, String> {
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
        for (&(lag, order), poly) in &shape.terms {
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
        // Polytool indexes the output row. Its relative input index is
        // absolute_output - first - 1. The slope surplus must stay nonnegative.
        let degree = seeds
            .last()
            .and_then(|row| row.len().checked_sub(1))
            .ok_or(form)?;
        let b = intercept + &slope * (int(first) + int(seeds.len())) - &k * int(degree);
        if !c.is_positive()
            || k.is_negative()
            || b.is_negative()
            || a.is_negative()
            || delays
                .iter()
                .any(|(d, e)| d.is_negative() || e.is_negative())
            || delays.iter().fold(a, |s, (d, _)| s + d) != Q::one()
        {
            return Err("coefficient signs or constant normalization do not match".into());
        }
        let mut params = Self { b, c, k, delays };
        let h = params.b.clone();
        params.check_seeds(seeds)?;
        if slope < params.k {
            // h=L-k deg changes by slope on plateaus and by -gap on
            // growth steps. At h=0, any preceding growth kills all lag
            // contributions to the next top degree.
            let gap = &params.k - &slope;
            if !slope.is_positive()
                || !(&params.k / &gap).is_integer()
                || !(&h / &gap).is_integer()
                || (h.is_zero()
                    && seeds[seeds.len() - 2].len() == degree + 1
                    && params.delays.iter().any(|(_, e)| e.is_positive()))
            {
                return Err("uncertified degree steps".into());
            }
            params.b = Q::zero();
        }
        Ok(params)
    }

    fn check_seeds(&mut self, seeds: &[Vec<Q>]) -> Result<(), String> {
        if seeds[0] != [Q::one()] {
            return Err("expected initial row 1".into());
        }
        for (n, pair) in seeds.windows(2).enumerate() {
            let f = &pair[0];
            let g = &pair[1];
            let degree = f.len() - 1;
            if g.len() < f.len()
                || g.len() > f.len() + 1
                || !g.last().is_some_and(Signed::is_positive)
            {
                return Err("wrong seed degree or leading sign".into());
            }
            let mut a = Q::one();
            let mut next = vec![Q::zero(); degree + 2];
            for (j, (d, e)) in self.delays.iter().take(n).enumerate() {
                a -= d;
                for (i, h) in seeds[n - j - 1].iter().enumerate() {
                    next[i] += d * h;
                    next[i + 1] += e * h;
                }
            }
            for (i, h) in f.iter().enumerate() {
                next[i] += (&a + &self.c * int(i)) * h;
                next[i + 1] += &self.k * int(degree - i) * h;
            }
            // Recover the missing multiple of x f from [x], since f(0)=1.
            let b = g.get(1).cloned().unwrap_or_default() - &next[1];
            for (i, h) in f.iter().enumerate() {
                next[i + 1] += &b * h;
            }
            if b.is_negative() || vec_poly::trim(&next) != *g {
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
        let m = self.delays.len();
        let eta_b = (&self.k + &self.delays[0].1) * &self.b;
        let mut p = vec![Q::zero(); m + 1];
        let mut linear = vec![Q::zero(); m];
        let mut tail = Q::zero();
        let mut e_tail = Q::zero();
        for (j, (d, e)) in self.delays.iter().enumerate().rev() {
            tail += d;
            e_tail += e;
            if j > 0 {
                p[m - 1 - j] -= &tail * &tail;
                linear[m - 1 - j] -= &e_tail * &e_tail;
            }
        }
        p[m - 1] += int(4) * &self.c * (&self.c - tail);
        p[m] = -int(4) * &self.c;
        linear[m - 1] += int(4) * &self.k * (&self.k + e_tail);
        if self.b.is_positive()
            && (eta_b.is_positive() || self.delays.iter().all(|(_, e)| e.is_zero()))
        {
            let mut growing = p.clone();
            for (j, (_, e)) in self.delays.iter().enumerate().skip(1) {
                if !e.is_zero() {
                    growing[m - j] -= e * e / &eta_b;
                }
            }
            let coeffs = vec_poly::clear_denominators(&growing);
            let count = crate::root_count::count_positive_roots_prs_bigint_coeffs(&coeffs);
            if count > 0 {
                return ResidueConeCertificate::Growing {
                    slope_bound: format_rational_coeff(&self.b),
                    polynomial: coeffs.iter().map(ToString::to_string).collect(),
                    positive_roots: count,
                };
            }
        }
        split(&p, &linear)
    }
}

// Substitute delta=y^2, drop the zero root, and count both signs
// of each square root by one sign distribution on the real axis.
fn split(p: &[Q], linear: &[Q]) -> ResidueConeCertificate {
    let even = |poly: &[Q]| {
        let mut v = vec![Q::zero(); 2 * poly.len() - 1];
        for (i, a) in poly.iter().enumerate() {
            v[2 * i] = a.clone();
        }
        vec_poly::clear_denominators(&v)
    };
    let constant = even(p);
    let nonzero = constant
        .iter()
        .position(|v| !v.is_zero())
        .expect("leading term is -4c");
    let signs =
        crate::root_count::count_root_signs_prs_bigint_coeffs(&constant[nonzero..], &even(linear));
    ResidueConeCertificate::Split {
        constant: vec_poly::clear_denominators(p)
            .iter()
            .map(ToString::to_string)
            .collect(),
        linear: vec_poly::clear_denominators(linear)
            .iter()
            .map(ToString::to_string)
            .collect(),
        admissible_roots: (signs.positive + signs.zero) / 2,
    }
}

pub(super) fn verify_certificate_in_report(
    cert: &ResidueConeCertificate,
    report: &RealRootednessTheoremReport,
) -> Result<(), RecurrenceError> {
    let (rule, first, seeds) = report.recurrence.to_recurrence_parts()?;
    let (rule, _) = rule_with_x_free_left_hand_factor(&rule)?;
    let expected = recognize(&rule, first, &seeds).map_err(RecurrenceError::VerificationFailed)?;
    if expected.0 != *cert
        || (report.is_proved()
            && expected
                .1
                .iter()
                .any(|h| h.status != LiftHypothesisStatus::Verified))
    {
        return Err(RecurrenceError::VerificationFailed(
            "invalid residue cone certificate".into(),
        ));
    }
    Ok(())
}

fn recognize(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
) -> Result<(ResidueConeCertificate, Vec<LiftHypothesis>, String), String> {
    let shape = recurrence_shape(rule)?;
    let params = match Parameters::recognize(&shape, first, seeds) {
        Ok(p) => p,
        Err(reason) => {
            if let Some(proof) = signed::recognize(rule, &shape, first, seeds) {
                return Ok(proof);
            }
            if let Some(proof) = system::recognize(rule, &shape, first, seeds)
                .or_else(|| eulerian::recognize(rule, &shape, first, seeds))
            {
                return Ok(proof);
            }
            let Some((cert, hypotheses)) = alternating::recognize(&shape, first, seeds) else {
                return Err(reason);
            };
            return Ok((
                cert,
                hypotheses,
                "one affine delay with degree steps 0 or 1 and exact index signs".into(),
            ));
        }
    };
    let cert = params.certificate();
    let count = match &cert {
        ResidueConeCertificate::Growing { positive_roots, .. } => *positive_roots,
        ResidueConeCertificate::Split {
            admissible_roots, ..
        } => *admissible_roots,
        ResidueConeCertificate::Alternating { .. }
        | ResidueConeCertificate::AuxiliarySystem { .. }
        | ResidueConeCertificate::AuxiliaryHankel { .. }
        | ResidueConeCertificate::EulerianGeometric { .. }
        | ResidueConeCertificate::EulerianLevel { .. }
        | ResidueConeCertificate::EulerianResidual { .. }
        | ResidueConeCertificate::SignedResidues { .. } => unreachable!(),
    };
    if count == 0 {
        if let Some(proof) = system::recognize(rule, &shape, first, seeds) {
            if proof
                .1
                .iter()
                .all(|h| h.status == LiftHypothesisStatus::Verified)
            {
                return Ok(proof);
            }
        }
    }
    let normal = format!(
        "x(c-kx)D with c={}, k={}, {} delay(s)",
        params.c,
        params.k,
        params.delays.len()
    );
    let hypothesis = exact_hypothesis(
        "residue_cone",
        "a positive parameter satisfies the residue bounds",
        if count > 0 {
            Ok(format!(
                "{count} admissible positive boundary roots by signed PRS"
            ))
        } else {
            Err((
                None,
                "no feasible positive parameter for this sufficient criterion".into(),
            ))
        },
    );
    Ok((cert, vec![hypothesis], normal))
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
    let (cert, hypotheses, normal) = match recognize(rule, first, seeds) {
        Ok(result) => result,
        Err(reason) => return Ok(report.not_applicable(reason)),
    };
    let geometric = matches!(cert, ResidueConeCertificate::EulerianGeometric { .. });
    let level = matches!(cert, ResidueConeCertificate::EulerianLevel { .. });
    let eulerian = matches!(cert, ResidueConeCertificate::EulerianResidual { .. });
    let (power, skip) = match &cert {
        ResidueConeCertificate::EulerianResidual { prefix, .. } => (1, *prefix),
        ResidueConeCertificate::Alternating {
            common_power,
            zero_seed,
        } => (*common_power, usize::from(*zero_seed)),
        _ => (0, 0),
    };
    let growing_from = match &cert {
        ResidueConeCertificate::Growing { .. } | ResidueConeCertificate::EulerianLevel { .. } => {
            Some(first)
        }
        ResidueConeCertificate::AuxiliarySystem { prefix, .. }
        | ResidueConeCertificate::AuxiliaryHankel { prefix, .. }
        | ResidueConeCertificate::SignedResidues { prefix, .. } => Some(first + prefix),
        _ => None,
    };
    report.normal_form = normal;
    report.hypotheses = hypotheses;
    report.certificate = Some(RouteCertificate::ResidueCone(cert));
    let ray = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: power > 0,
    };
    if options
        .root_region
        .as_ref()
        .is_some_and(|r| !requested_region_contains(r, &ray))
    {
        report.hypotheses.push(unresolved_hypothesis(
            "requested_root_region",
            "the requested region contains the certified ray",
            "the residue bound gives no smaller region".into(),
        ));
    }
    let start = first + skip;
    let prefix = if skip > 0 {
        format!("P_{first} is zero. ")
    } else {
        String::new()
    };
    let statement = if geometric {
        format!("Every P_n for n >= {first} has only simple negative roots.")
    } else if level {
        format!("Every P_n for n >= {first} has only simple negative roots and strictly interlaces the next row.")
    } else if eulerian {
        format!("Every P_n for n >= {start} has a simple zero at zero and all other zeros simple and negative. Consecutive rows strictly interlace after division by x.")
    } else if let Some(base) = growing_from.filter(|&n| n > first) {
        format!("Every P_n for n >= {first} has only simple negative roots. Rows through index {base} are constant. From P_{base} on, consecutive rows strictly interlace.")
    } else if growing_from.is_some() {
        format!("Every P_n for n >= {first} has n - {first} simple negative roots. Consecutive rows strictly interlace.")
    } else {
        format!("{prefix}For n >= {start}, P_n / x^{power} has simple negative roots. Consecutive rows interlace weakly.")
    };
    Ok(report.finish(RealRootednessTheoremConclusion {
        first_index: start,
        zero_residue_classes: None,
        interlacing_from: (!geometric).then_some(growing_from.unwrap_or(start) + 1),
        interlacing: (!geometric).then_some(if growing_from.is_some() {
            RowInterlacing::Strict
        } else {
            RowInterlacing::Weak
        }),
        simple_roots: power <= 1,
        root_region: Some(RootInterval::from_real(&ray)),
        statement,
    }))
}
