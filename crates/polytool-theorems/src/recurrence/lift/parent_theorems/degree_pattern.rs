//! First-order derivative recurrences whose degree stays constant on some
//! steps (degree plateaus), by the degree-pattern theorem.
//!
//! # The theorem
//!
//! Let `P_n = A_n(x) P'_(n-1) + B_n(x) P_(n-1)` for `n >= N`, and assume for
//! every `n >= N`:
//!
//! 1. `deg P_n - deg P_(n-1)` is `0` or `1`;
//! 2. `P_(n-1)` and `P_n` have positive leading coefficients;
//! 3. `P_(n-1)` has nonnegative coefficients;
//! 4. `A_n(x) <= 0` for every `x <= 0`.
//!
//! If `P_(N-1)` is real-rooted, then so is every `P_n`, `n >= N`, and `P_(n-1)`
//! interlaces `P_n` whenever `deg P_(n-1) >= 1`.  Each step is Theorem 2.1 of
//! L. L. Liu and Y. Wang, *A unified approach to polynomial sequences with
//! only real zeros*, Adv. in Appl. Math. 38 (2007) 542--560, with
//! `f = P_(n-1)` and `g = f'`: by condition 3 every zero of `f` is `<= 0`, so
//! condition 4 gives the sign of `A_n` there, and Theorem 2.1 admits
//! `deg P_n = deg f` as well as `deg f + 1`.  A row that follows a constant
//! row has degree at most one.  The RealRooted declarations are
//! `derivativeRecurrence_splits_of_degree_pattern_of_nonnegCoeffs` and
//! `derivativeRecurrence_strictInterl_of_degree_pattern_of_nonnegCoeffs`.
//! Their `StrictInterl` compares the roots weakly (repeated and shared roots
//! are allowed; "strict" excludes the zero polynomial), so this check claims
//! [`RowInterlacing::Weak`] and no simple roots.
//!
//! # How the hypotheses are decided for every index
//!
//! Conditions 1 to 3 are the `cancel` route of the leading-coefficient
//! module ([`crate::recurrence::certify_leading_coefficient`]).  It proves a
//! degree law by residue class, `deg P_(s + p q + r) = b_r + g q`.  On a class
//! where the degree grows, the top multiplier
//! `[x^1] B_n + deg P_(n-1) [x^2] A_n` is positive.  On a plateau class it is
//! identically zero, `[x^2] A_n <= 0`, and the coefficient that becomes the
//! leading one is positive.  The multipliers of the coefficients of `P_(n-1)`
//! are nonnegative on both kinds of classes.  Each of these is a sign
//! condition on a rational function of the class index, decided on the whole
//! infinite range by [`crate::decide_index_rational_function_sign`].  Finitely
//! many rows only propose the law.  The complete certificate is stored in
//! [`DegreePatternCertificate`] and replayed.
//!
//! Condition 4 is the check used for [`check_liu_wang_theorem`] (continuity
//! gives the point `x = 0`).
//!
//! # The shape
//!
//! Put `m = max(deg_x B_n, deg_x A_n - 1)`.  Only `m = 1` is admitted.  For
//! `m = 0` the degree never grows.  For `m >= 2` a step of at most one needs
//! cancellation of the top terms, so on the `cancel` route `m = 2` and
//! `[x^3] A_n <= 0` for infinitely many `n`; then `A_n(x) <= 0` near `-inf`
//! forces `[x^3] A_n = [x^2] B_n = 0`, against `m = 2`.
//!
//! # Relation to the Liu--Wang check
//!
//! [`check_liu_wang_theorem`] needs `deg P_n = deg P_(n-1) + 1` and
//! `P_n(0) != 0` but not nonnegative coefficient multipliers.  Here plateaus
//! and roots at `0` are allowed.  The certified region is `(-inf, 0]`, and
//! `(-inf, 0)` when `P_(N-1)(0) > 0` and `B_n(0) > 0` for every `n >= N`.

use super::liu_wang::derivative_coefficient_hypothesis;
use super::*;

const REFERENCE: &str = "L. L. Liu and Y. Wang, A unified approach to polynomial sequences with \
     only real zeros, Adv. in Appl. Math. 38 (2007) 542-560, Theorem 2.1 with g = f', for rows \
     with nonnegative coefficients and degree steps 0 or 1 (RealRooted \
     derivativeRecurrence_splits_of_degree_pattern_of_nonnegCoeffs)";

/// The certificate of [`check_degree_pattern_theorem`]: the degree law by
/// residue class, the positive leading coefficients and the nonnegative
/// coefficients, for every index.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DegreePatternCertificate {
    /// The proved `cancel` certificate of the family at the induction start
    /// of the report (a moved start has the generated rows as seeds), with
    /// the replayable sign certificate of every residue class.
    pub degree_law: LeadingCoefficientCertificate,
}

impl DegreePatternCertificate {
    /// Replay the certificate on the family: the recorded family is this one,
    /// the law is proved by the `cancel` route from the last seed row on, its
    /// steps are `0` or `1`, and every sign certificate replays.
    ///
    /// # Errors
    ///
    /// [`RecurrenceError::VerificationFailed`] for another family, another
    /// route, a larger degree step or a certificate that does not replay.
    pub fn verify(
        &self,
        rule: &Recurrence,
        first_index: usize,
        seeds: &[Vec<BigRational>],
    ) -> Result<(), RecurrenceError> {
        let failed = |what: String| Err(RecurrenceError::VerificationFailed(what));
        let (rule, _) = rule_with_x_free_left_hand_factor(rule)?;
        if self.degree_law.recurrence
            != RecurrenceJson::from_recurrence_rational(&rule, first_index, seeds, None)
        {
            return failed("the degree-law certificate is of another family".into());
        }
        if let Err((_, reason)) = degree_pattern(&self.degree_law, first_index + seeds.len()) {
            return failed(format!("degree-pattern certificate: {reason}"));
        }
        self.degree_law.verify()
    }
}

theorem_entry_point! {
/// Check the degree-pattern theorem (module documentation of the
/// `degree_pattern` submodule, summarized here) for the family given by
/// `rule`, `first_index` and the seed rows `seeds` (the rule applies from
/// `N = first_index + seeds.len()` on).
///
/// The rule must be `f(n) P_n = c_0(n, x) P_(n-1) + c_1(n, x) P'_(n-1)` with
/// `f` free of `x`, `deg_x c_0 <= 1` and `deg_x c_1 <= 2`, and `deg_x c_0 = 1`
/// or `deg_x c_1 = 2`.  The hypotheses, each decided exactly, are:
///
/// - `f(n) != 0` for `n >= N` (sign checker);
/// - `P_(N-1)` is nonzero and real-rooted with nonnegative coefficients, and
///   every earlier seed row is nonzero and real-rooted with every root
///   `<= 0` (exact);
/// - `c_1(n, x) / f(n) <= 0` for `x <= 0` and `n >= N`;
/// - for `n >= N`, `deg P_n - deg P_(n-1)` is `0` or `1` by a degree law
///   periodic by residue class, the leading coefficients are positive and the
///   coefficients nonnegative ([`certify_leading_coefficient`], route
///   `cancel`; stored in the [`DegreePatternCertificate`]);
/// - a requested root region must contain the certified one.
///
/// When all hold, every `P_n`, `n >= first_index`, is nonzero and real-rooted
/// with every root in `(-inf, 0]`, and `P_(n-1)` interlaces `P_n` (weakly) for
/// every `n >= N` with `deg P_(n-1) >= 1`.
///
/// # Errors
///
/// Errors of the record itself.
///
/// # Example
///
/// ```
/// use polytool::recurrence::{
///     algebra::q, check_degree_pattern_theorem, BivarPoly, Recurrence, RecurrenceTerm,
/// };
///
/// // P_n = (1 + (n - 1) x) P_(n-1) + x (1 - 2 x) P'_(n-1), P_0 = 1 (Andre
/// // polynomials): the top terms cancel for odd n, so deg P_n = floor(n / 2).
/// let rule = Recurrence {
///     terms: vec![
///         RecurrenceTerm::new(1, 0, BivarPoly::from_integer_rows(&[&[1, -1], &[0, 1]])),
///         RecurrenceTerm::new(1, 1, BivarPoly::from_integer_rows(&[&[0, 1, -2]])),
///     ],
///     denominator: None,
///     inhomogeneous: None,
/// };
/// let report =
///     check_degree_pattern_theorem(&rule, 0, &[vec![q(1)]], &Default::default()).unwrap();
/// assert!(report.is_proved());
/// let law = &report.degree_pattern_certificate().unwrap().degree_law;
/// assert_eq!(law.degree_at(1001), Some(500));
/// report.verify().unwrap();
/// ```
check_degree_pattern_theorem, DegreePattern
}

/// The registry entry of the degree-pattern theorem ([`super::registry::ROUTES`]).
pub(super) const ROUTE: RoutePolicy = RoutePolicy {
    start_policy: StartPolicy::MovesStart,
    certificate_name: Some("degree-pattern"),
    phase: DiscoveryPhase::AfterClosures,
    discovery_replay: DiscoveryReplayPolicy::TrailingClosure {
        premature_error: "the degree pattern is recorded before another proof",
    },
    discovery: DiscoveryPolicy::WhileUnproved,
    in_residue_class_menu: true,
    in_degree_law_reversal_menu: true,
    parent: ParentPolicy {
        stage: ParentStage::WhileUnproved,
        region: ParentRegion::Unrestricted,
        record_only_if_applicable: true,
    },
    ..RoutePolicy::direct(REFERENCE, degree_pattern_report)
};

/// The degree steps of a proved `cancel` certificate that starts at the last
/// seed row `P_(rule_start - 1)`, all `0` or `1`; else the witness index and
/// the reason.
fn degree_pattern(
    certificate: &LeadingCoefficientCertificate,
    rule_start: usize,
) -> Result<BTreeSet<usize>, (Option<BigInt>, String)> {
    let law = match &certificate.degree_law {
        Some(law) if certificate.degree_is_exact => law,
        _ => {
            return Err((
                None,
                format!("no exact degree law is found ({})", certificate.normal_form),
            ))
        }
    };
    if !certificate.is_proved() {
        // The hypothesis that fails at the smallest index, else the first
        // open one.
        let witness = |h: &LiftHypothesis| match &h.status {
            LiftHypothesisStatus::Failed { witness } => witness.clone(),
            _ => None,
        };
        let open = certificate
            .hypotheses
            .iter()
            .filter(|h| witness(h).is_some())
            .min_by_key(|h| witness(h))
            .or_else(|| {
                certificate
                    .hypotheses
                    .iter()
                    .find(|h| h.status != LiftHypothesisStatus::Verified)
            });
        return Err(match open {
            Some(h) => (
                witness(h),
                format!(
                    "for the degree law read off the first rows ({}), {} is not verified: {}: {}",
                    law.text(),
                    h.name,
                    h.statement,
                    h.evidence
                ),
            ),
            None => (None, "the degree law is not proved".into()),
        });
    }
    if certificate.route != Some(LeadingCoefficientRoute::Cancel) {
        return Err((
            None,
            "only the cancel route gives nonnegative coefficients".into(),
        ));
    }
    if certificate.induction_start != rule_start {
        return Err((
            None,
            format!(
                "the degree law starts at n = {}, after the last seed row P_{}",
                law.start,
                rule_start - 1
            ),
        ));
    }
    // The steps repeat with the period of the law, and the law starts at or
    // before the last seed row.
    let mut steps = BTreeSet::new();
    for n in rule_start..rule_start + law.period {
        let degrees = law.degree_at(n - 1).zip(law.degree_at(n));
        match degrees.and_then(|(before, after)| after.checked_sub(before)) {
            Some(step) if step <= 1 => steps.insert(step),
            _ => {
                return Err((
                    Some(BigInt::from(n)),
                    format!("deg P_{n} - deg P_{} is not 0 or 1", n - 1),
                ))
            }
        };
    }
    Ok(steps)
}

/// The `cancel` certificate of the family: the one found by the search, or
/// the one for the law that the search proves (or first tries) by another
/// route, which does not give nonnegative coefficients.
fn cancel_certificate(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
) -> Result<LeadingCoefficientCertificate, RecurrenceError> {
    let options = LeadingCoefficientOptions::default();
    let found = certify_leading_coefficient(rule, first_index, seeds, &options)?;
    if found.is_proved() && found.route == Some(LeadingCoefficientRoute::Cancel) {
        return Ok(found);
    }
    match &found.degree_law {
        Some(law) if found.degree_is_exact => certify_leading_coefficient_route(
            rule,
            first_index,
            seeds,
            &options,
            law,
            LeadingCoefficientRoute::Cancel,
            None,
        ),
        _ => Ok(found),
    }
}

/// The check with the induction at the given (normalized) seeds.
fn degree_pattern_report(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Result<RealRootednessTheoremReport, RecurrenceError> {
    let mut report = RealRootednessTheoremReport::new(
        RealRootednessTheorem::DegreePattern,
        rule,
        first_index,
        seeds,
        options,
    );
    let Some(seed) = seeds.last() else {
        return Ok(report.not_applicable("the theorem needs a seed row"));
    };
    let shape = match recurrence_shape(rule) {
        Ok(shape) => shape,
        Err(reason) => return Ok(report.not_applicable(reason)),
    };
    let Some(c1) = shape
        .terms
        .get(&(1, 1))
        .filter(|_| shape.terms.keys().all(|&(lag, d)| lag == 1 && d <= 1))
    else {
        return Ok(report
            .not_applicable("the rule is not f(n) P_n = c_0(n, x) P_(n-1) + c_1(n, x) P'_(n-1)"));
    };
    let empty = Bivariate::new();
    let c0 = shape.terms.get(&(1, 0)).unwrap_or(&empty);
    let growth = x_degree(c0)
        .unwrap_or(0)
        .max(x_degree(c1).unwrap_or(0).saturating_sub(1));
    if growth != 1 {
        return Ok(report.not_applicable(
            "max(deg_x c_0, deg_x c_1 - 1) is not 1: the degree never grows, or grows by more \
             than one, or the derivative coefficient is positive near -inf",
        ));
    }
    let start = first_index + seeds.len();
    let f = &shape.denominator;
    let over_f = |p: Vec<Q>| IndexFunction::new(p, f.clone());
    report.normal_form = format!(
        "P_n = B_n(x) P_(n-1) + A_n(x) P'_(n-1) for n >= {start}, with B_n(x) = ({}) + ({}) x and \
         A_n(x) = ({}) + ({}) x + ({}) x^2",
        over_f(x_column(c0, 0)).text(),
        over_f(x_column(c0, 1)).text(),
        over_f(x_column(c1, 0)).text(),
        over_f(x_column(c1, 1)).text(),
        over_f(x_column(c1, 2)).text(),
    );
    report.lean_route = Some("degreePattern".into());

    let mut region = RealInterval {
        lower: None,
        lower_closed: false,
        upper: Some(Q::zero()),
        upper_closed: true,
    };
    let mut hypotheses: Vec<LiftHypothesis> = Vec::new();
    hypotheses.extend(denominator_hypothesis(f, start));
    hypotheses.push(exact_hypothesis(
        "seed_real_rooted_nonnegative",
        &format!(
            "P_{} is nonzero and real-rooted with nonnegative coefficients",
            start - 1
        ),
        if vec_poly::is_zero(&vec_poly::trim(seed))
            || seed.iter().any(Signed::is_negative)
            || !is_real_rooted_rational(seed)
        {
            Err((
                Some(start - 1),
                format!(
                    "P_{} is zero, has a negative coefficient or is not real-rooted (exact)",
                    start - 1
                ),
            ))
        } else {
            Ok("checked exactly".into())
        },
    ));
    let earlier = &seeds[..seeds.len() - 1];
    if !earlier.is_empty() {
        let failing = earlier
            .iter()
            .position(|row| !has_real_roots_in_region(row, &region));
        hypotheses.push(exact_hypothesis(
            "earlier_seeds",
            &format!(
                "the seed rows P_{first_index}, ..., P_{} are nonzero and real-rooted with every \
                 root <= 0",
                start - 2
            ),
            match failing {
                None => Ok("checked exactly".into()),
                Some(i) => Err((
                    Some(first_index + i),
                    format!(
                        "P_{} is zero, not real-rooted or has a positive root (exact)",
                        first_index + i
                    ),
                )),
            },
        ));
    }
    hypotheses.push(derivative_coefficient_hypothesis(c1, f, start));

    let law_statement = format!(
        "for every n >= {start}: deg P_n - deg P_(n-1) is 0 or 1, the leading coefficients of \
         P_(n-1) and P_n are positive and their coefficients are nonnegative"
    );
    let mut interlacing_from = None;
    let mut degree_law_text = String::new();
    if hypotheses
        .iter()
        .all(|h| h.status == LiftHypothesisStatus::Verified)
    {
        let certificate = cancel_certificate(rule, first_index, seeds)?;
        match degree_pattern(&certificate, start) {
            Ok(steps) => {
                let law = certificate
                    .degree_law
                    .as_ref()
                    .expect("a proved certificate has a law");
                degree_law_text = law.text();
                // The degree is nondecreasing, and positive within two
                // periods unless it is zero for every index.
                interlacing_from = (start..=start + 2 * law.period)
                    .find(|&n| law.degree_at(n - 1).is_some_and(|degree| degree >= 1));
                hypotheses.push(exact_hypothesis(
                    "degree_pattern",
                    &law_statement,
                    Ok(format!(
                        "{degree_law_text}; degree steps {steps:?}; every sign condition on every \
                         residue class is decided for all indices by the stored degree-law \
                         certificate (route cancel)"
                    )),
                ));
                report.lean_declarations = [
                    "RealRooted.derivativeRecurrence_splits_of_degree_pattern_of_nonnegCoeffs",
                    "RealRooted.derivativeRecurrence_strictInterl_of_degree_pattern_of_nonnegCoeffs",
                ]
                .map(str::to_string)
                .into_iter()
                .chain(certificate.lean_declarations.iter().cloned())
                .collect();
                report.certificate = Some(RouteCertificate::DegreePattern(Box::new(
                    DegreePatternCertificate {
                        degree_law: certificate,
                    },
                )));
            }
            Err((Some(witness), reason)) => {
                let mut hypothesis =
                    exact_hypothesis("degree_pattern", &law_statement, Err((None, reason)));
                hypothesis.status = LiftHypothesisStatus::Failed {
                    witness: Some(witness),
                };
                hypotheses.push(hypothesis);
            }
            Err((None, reason)) => hypotheses.push(unresolved_hypothesis(
                "degree_pattern",
                &law_statement,
                reason,
            )),
        }
    } else {
        hypotheses.push(unresolved_hypothesis(
            "degree_pattern",
            &law_statement,
            "not examined: an earlier hypothesis is not verified".into(),
        ));
    }

    // P_n(0) = B_n(0) P_(n-1)(0) + A_n(0) P'_(n-1)(0) >= B_n(0) P_(n-1)(0),
    // since A_n(0) >= 0 is one of the nonnegative multipliers.
    let constant_terms = sign_hypothesis(
        "constant_terms_positive",
        &format!(
            "every seed row is nonzero at 0 and B_n(0) > 0 for every n >= {start}, so P_n(0) > 0 \
             and the region is open at 0"
        ),
        "B_n(0)",
        &over_f(x_column(c0, 0)),
        start,
        IndexSignCondition::Positive,
    );
    if constant_terms.status == LiftHypothesisStatus::Verified
        && seeds
            .iter()
            .all(|row| row.first().is_some_and(|c| !c.is_zero()))
    {
        region.upper_closed = false;
        hypotheses.push(constant_terms);
    }
    if let Some(requested) = &options.root_region {
        let statement = format!(
            "the requested region {} contains the certified region {}",
            open_root_interval(requested),
            RootInterval::from_real(&region)
        );
        hypotheses.push(if requested_region_contains(requested, &region) {
            exact_hypothesis("requested_root_region", &statement, Ok("exact".into()))
        } else {
            unresolved_hypothesis(
                "requested_root_region",
                &statement,
                "this theorem certifies no smaller region".into(),
            )
        });
    }
    report.hypotheses = hypotheses;
    let root_region = RootInterval::from_real(&region);
    let interlacing = interlacing_from.map_or_else(String::new, |from| {
        format!(
            "; P_(n-1) interlaces P_n (weakly: repeated and shared roots are allowed) for n >= \
             {from}"
        )
    });
    Ok(report.finish(RealRootednessTheoremConclusion {
        first_index,
        zero_residue_classes: None,
        interlacing_from,
        interlacing: interlacing_from.map(|_| RowInterlacing::Weak),
        simple_roots: false,
        statement: format!(
            "every P_n, n >= {first_index}, is nonzero and real-rooted with every root in \
             {root_region}; from n = {} on the coefficients are nonnegative and {degree_law_text}\
             {interlacing}",
            start - 1
        ),
        root_region: Some(root_region),
    }))
}

pub(super) fn verify_certificate_in_report(
    certificate: &DegreePatternCertificate,
    report: &RealRootednessTheoremReport,
) -> Result<(), RecurrenceError> {
    let (rule, first_index, seeds) = report.recurrence.to_recurrence_parts()?;
    let (normalized, _) = rule_with_x_free_left_hand_factor(&rule)?;
    let rows = normalized
        .generate_rows_rational(&seeds, first_index, seeds.len() + report.start_delay)
        .map_err(|error| RecurrenceError::VerificationFailed(error.to_string()))?;
    let rows = normalized_seed_rows(&normalized, first_index, &rows)?;
    certificate.verify(&normalized, first_index, &rows)
}
