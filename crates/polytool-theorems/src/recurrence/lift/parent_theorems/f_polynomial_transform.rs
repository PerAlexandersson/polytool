//! The `f`-polynomial transform: first-order derivative recurrences proved
//! through the coordinate `t = x / (1 + x)`.
//!
//! # The theorem
//!
//! Let `P_n`, `n >= n_0`, satisfy
//! `f(n) P_n = c_0(n, x) P_(n-1) + c_1(n, x) P'_(n-1)` for `n >= N`, with
//! `f(n) != 0` there, and let `d_n = e + s (n - n_0)`, `e, s >= 0`.  Put
//!
//! ```text
//! Q_n(t) = (1 - t)^(d_n) P_n(t / (1 - t)),   P_n(x) = (1 + x)^(d_n) Q_n(x / (1 + x)),
//! ```
//!
//! so `P_n = sum_k h_(n,k) x^k (1 + x)^(d_n - k)` when `Q_n = sum_k h_(n,k) t^k`.
//! Assume that
//!
//! 1. every seed row has `deg P_n <= d_n`;
//! 2. for every `n >= N` the right-hand side maps polynomials of degree at
//!    most `d_(n-1)` to polynomials of degree at most `d_n`;
//! 3. every `Q_n` is zero or real-rooted.
//!
//! Then `deg P_n <= d_n` for every `n` by induction, every `Q_n` is a
//! polynomial, and every `P_n` is zero or real-rooted.  Indeed
//! `Q_n = c prod_i (t - t_i)` gives
//! `P_n = c (1 + x)^(d_n - deg Q_n) prod_i ((1 - t_i) x - t_i)`: a root
//! `t_i != 1` becomes `t_i / (1 - t_i)`, a root `t_i = 1` becomes a constant
//! factor, and a missing degree gives a root `-1`.  This is the transform
//! `fPolynomial` of RealRooted (`RealRooted.splits_fPolynomial`,
//! `RealRooted.splits_of_eq_fPolynomial`).
//!
//! # How the hypotheses are decided for every index
//!
//! Write `m_e(n, k) = [x^e] c_0 + k [x^(e+1)] c_1`, the contribution of the
//! coefficient of `x^k` in `P_(n-1)` to the one of `x^(k+e)`.  Condition 2
//! says `m_e(n, d_(n-1) - j) = 0` for `s < e` and `0 <= j < e - s`.  These are
//! polynomials in `n`, required to be identically zero.  The recurrence of
//! `Q_n` is the transport of the rule by the Mobius map
//! ([`RecurrenceTransformation::Mobius`]), an identity of operators over
//! `Q(n, t)`; under condition 2 its left-hand factor is free of `t`.
//!
//! Condition 3 is proved by a nonrecursive theorem of the registry on that
//! rule and the transformed seeds (the menu of the degree-law reversal, with
//! the degree-pattern theorem).  Its complete report is stored in
//! [`FPolynomialTransformCertificate`] and replayed.  No coordinate change is
//! nested in it.
//!
//! # The schedule
//!
//! Let `E = max(deg_x c_0, deg_x c_1 - 1)`.  When
//! `-[x^E] c_0 / [x^(E+1)] c_1 = (E - 1) n + b` with an integer `b`, the top
//! terms cancel exactly in degree `d_(n-1) = (E - 1) n + b`, and this schedule
//! is used.  Otherwise `s = E`, with the smallest `e` allowed by the seeds.
//! Both are read off the rule, and no other slope satisfies condition 2
//! without padding.
//!
//! The check is limited to `c_1` divisible by `1 + x`: then the derivative
//! multiplier of `Q_n` has degree at most `s + 1`, the shape of the
//! first-order theorems.
//!
//! # What is concluded
//!
//! Rows are nonzero where the rows `Q_n` are.  A root region with upper end
//! `u < 1` gives roots in `[-1, u / (1 - u)]`.  Simple roots and interlacing
//! are not claimed: the factor `(1 + x)^(d_n - deg Q_n)` can repeat the root
//! `-1`.

use super::*;

const REFERENCE: &str = "f-polynomial transform P_n(x) = (1+x)^(d_n) Q_n(x/(1+x)): a Mobius \
     change of the variable maps linear factors to linear factors, with possible additional \
     roots at -1 (RealRooted splits_fPolynomial)";

/// A theorem proved after the `f`-polynomial transform (module documentation
/// of the `f_polynomial_transform` submodule).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FPolynomialTransformCertificate {
    /// The degree bounds `d_n` of `P_n(x) = (1 + x)^(d_n) Q_n(x / (1 + x))`.
    pub schedule: DegreeSchedule,
    /// A proved theorem report on the exact rule of `Q_n` and all its seeds.
    pub transformed_proof: Box<RealRootednessTheoremReport>,
    /// Search bound passed to the inner theorem's induction-start retries.
    pub maximum_start_delay: usize,
}

impl FPolynomialTransformCertificate {
    /// Replay the degree bounds, the transformed family and the inner proof.
    ///
    /// # Errors
    ///
    /// [`RecurrenceError::VerificationFailed`] for a schedule that does not
    /// bound the degrees, another transformed family, an inner theorem outside
    /// the menu or a proof that does not replay.
    pub fn verify(
        &self,
        rule: &Recurrence,
        first_index: usize,
        seeds: &[Vec<Q>],
    ) -> Result<(), RecurrenceError> {
        let failed = |what: String| RecurrenceError::VerificationFailed(what);
        let (rule, _) = rule_with_x_free_left_hand_factor(rule)?;
        let step = FirstOrderStep::new(&rule).map_err(failed)?;
        if let Some(hypothesis) = step
            .degree_hypotheses(&self.schedule, first_index, seeds)
            .iter()
            .chain(&denominator_hypothesis(
                &step.denominator,
                first_index + seeds.len(),
            ))
            .find(|h| h.status != LiftHypothesisStatus::Verified)
        {
            return Err(failed(format!(
                "f-polynomial certificate: {} is not verified: {}",
                hypothesis.name, hypothesis.evidence
            )));
        }
        if self.maximum_start_delay > index_section::MAXIMUM_PARENT_START_DELAY
            || self.transformed_proof.start_delay > self.maximum_start_delay
            || !self.transformed_proof.is_proved()
            || !route(self.transformed_proof.theorem)
                .policy
                .in_degree_law_reversal_menu
            || self.transformed_proof.recurrence
                != transformed_family(&rule, first_index, seeds, &self.schedule)?
        {
            return Err(failed("invalid f-polynomial transform certificate".into()));
        }
        self.transformed_proof.verify()
    }
}

/// The multipliers of `f(n) P_n = c_0 P_(n-1) + c_1 P'_(n-1)`, with `c_1`
/// nonzero and divisible by `1 + x`.
struct FirstOrderStep {
    c0: Bivariate,
    c1: Bivariate,
    denominator: Vec<Q>,
    /// `E = max(deg_x c_0, deg_x c_1 - 1)`.
    growth: usize,
}

impl FirstOrderStep {
    fn new(rule: &Recurrence) -> Result<Self, String> {
        let shape = recurrence_shape(rule)?;
        let c1 = shape
            .terms
            .get(&(1, 1))
            .filter(|_| shape.terms.keys().all(|&(lag, d)| lag == 1 && d <= 1))
            .ok_or("the rule is not f(n) P_n = c_0(n, x) P_(n-1) + c_1(n, x) P'_(n-1)")?
            .clone();
        let at_minus_one = |row: &Vec<Q>| row.iter().rev().fold(Q::zero(), |value, c| c - value);
        if c1.iter().any(|row| !at_minus_one(row).is_zero()) {
            return Err("the derivative coefficient is not divisible by 1 + x".into());
        }
        let c0 = shape.terms.get(&(1, 0)).cloned().unwrap_or_default();
        let growth = x_degree(&c0)
            .unwrap_or(0)
            .max(x_degree(&c1).unwrap_or(0).saturating_sub(1));
        Ok(Self {
            c0,
            c1,
            denominator: shape.denominator,
            growth,
        })
    }

    /// The schedule on which the top terms cancel, else the one of slope `E`
    /// with the smallest offset allowed by the seeds (module documentation).
    fn schedule(&self, first_index: usize, seeds: &[Vec<Q>]) -> Option<DegreeSchedule> {
        self.cancelling_schedule(first_index).or_else(|| {
            let step = self.growth;
            let offset = degree_law_reversal::degree_offset(seeds, step);
            Some(DegreeSchedule::new(
                first_index,
                offset,
                i64::try_from(step).ok()?,
            ))
        })
    }

    fn cancelling_schedule(&self, first_index: usize) -> Option<DegreeSchedule> {
        let slope = self.growth.checked_sub(1)?;
        let top = x_column(&self.c0, self.growth);
        let derivative_top = x_column(&self.c1, self.growth + 1);
        let leading = derivative_top.last()?;
        // -top = (slope n + b) derivative_top, with b from the leading terms.
        let slope_q = Q::from_integer(BigInt::from(slope));
        let remainder = vec_poly::trim(&vec_poly::add(
            &top,
            &vec_poly::mul(&[Q::zero(), slope_q], &derivative_top),
        ));
        let b = -remainder
            .get(derivative_top.len() - 1)
            .cloned()
            .unwrap_or_else(Q::zero)
            / leading;
        let exact = vec_poly::trim(&vec_poly::add(
            &remainder,
            &vec_poly::scale(&derivative_top, &b),
        ));
        if !vec_poly::is_zero(&exact) || !b.is_integer() {
            return None;
        }
        // d_(n-1) = slope n + b, so d_(n_0) = slope (n_0 + 1) + b.
        let first_degree = b.to_integer() + BigInt::from(slope) * BigInt::from(first_index + 1);
        Some(DegreeSchedule::new(
            first_index,
            usize::try_from(first_degree).ok()?,
            i64::try_from(slope).ok()?,
        ))
    }

    /// Conditions 1 and 2 of the module documentation.
    fn degree_hypotheses(
        &self,
        schedule: &DegreeSchedule,
        first_index: usize,
        seeds: &[Vec<Q>],
    ) -> Vec<LiftHypothesis> {
        let start = first_index + seeds.len();
        let (offset, slope) = (schedule.first_degree, schedule.step);
        let domain = exact_hypothesis(
            "degree_schedule",
            &format!("d_n = {offset} + {slope} (n - {first_index}) is nonnegative for every n"),
            if schedule.first_index == first_index
                && schedule.last_index.is_none()
                && slope >= 0
                && schedule.validate().is_ok()
            {
                Ok("a nondecreasing schedule from the first row on".into())
            } else {
                Err((None, "the schedule has another domain or decreases".into()))
            },
        );
        if domain.status != LiftHypothesisStatus::Verified {
            return vec![domain];
        }
        let exceeding = (first_index..).zip(seeds).find(|(n, row)| {
            vec_poly::degree(row)
                .is_some_and(|degree| schedule.degree_at(*n).is_ok_and(|bound| degree > bound))
        });
        let seed_degrees = exact_hypothesis(
            "seed_degrees",
            "every seed row has deg P_n <= d_n",
            match exceeding {
                None => Ok("checked exactly".into()),
                Some((n, row)) => Err((
                    Some(n),
                    format!(
                        "deg P_{n} = {} exceeds d_{n}",
                        vec_poly::degree(row).unwrap_or(0)
                    ),
                )),
            },
        );
        // d_(n-1) as a polynomial in n.
        let slope = slope as usize;
        let constant = BigInt::from(offset) - BigInt::from(slope) * BigInt::from(first_index + 1);
        for excess in slope + 1..=self.growth {
            for j in 0..excess - slope {
                let power = [
                    Q::from_integer(&constant - BigInt::from(j)),
                    Q::from_integer(BigInt::from(slope)),
                ];
                let multiplier = vec_poly::trim(&vec_poly::add(
                    &x_column(&self.c0, excess),
                    &vec_poly::mul(&power, &x_column(&self.c1, excess + 1)),
                ));
                if vec_poly::is_zero(&multiplier) {
                    continue;
                }
                // The coefficient of x^(d_(n-1) - j) occurs once d_(n-1) >= j,
                // and a nonzero polynomial has finitely many zeros.
                let witness = (start..=start + multiplier.len() + j).find(|&n| {
                    schedule.degree_at(n - 1).is_ok_and(|degree| degree >= j)
                        && !IndexFunction::polynomial(multiplier.clone())
                            .at(n)
                            .is_some_and(|value| value.is_zero())
                });
                let evidence = format!(
                    "the coefficient of x^(d_(n-1) - {j}) in P_(n-1) is multiplied into \
                     x^(d_(n-1) + {}) in P_n, above d_n",
                    excess - j
                );
                return vec![
                    domain,
                    seed_degrees,
                    exact_hypothesis(
                        "degree_bound_preserved",
                        DEGREE_BOUND_STATEMENT,
                        Err((witness, evidence)),
                    ),
                ];
            }
        }
        vec![
            domain,
            seed_degrees,
            exact_hypothesis(
                "degree_bound_preserved",
                DEGREE_BOUND_STATEMENT,
                Ok(
                    "every multiplier into a degree above d_n is identically zero in n, so \
                     deg P_n <= d_n for every n by induction"
                        .into(),
                ),
            ),
        ]
    }
}

const DEGREE_BOUND_STATEMENT: &str = "the rule maps polynomials of degree at most d_(n-1) to \
     polynomials of degree at most d_n, for every index of the rule";

/// The exact rule and seeds of `Q_n(t) = (1 - t)^(d_n) P_n(t / (1 - t))`.
fn transformed_family(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    schedule: &DegreeSchedule,
) -> Result<RecurrenceJson, RecurrenceError> {
    let failed = |error: TransformError| RecurrenceError::VerificationFailed(error.to_string());
    let coordinate = RecurrenceTransformation::Mobius {
        a: "1".into(),
        b: "0".into(),
        c: "-1".into(),
        e: "1".into(),
        schedule: schedule.clone(),
    };
    let TransportedRecurrence::Scalar(transformed) = coordinate.transport(rule).map_err(failed)?
    else {
        return Err(RecurrenceError::VerificationFailed(
            "the Mobius transport is not scalar".into(),
        ));
    };
    // The rows Q_n are polynomials, so a factor 1 - t on the left is impossible
    // under the degree bounds; refuse anything else.
    recurrence_shape(&transformed).map_err(RecurrenceError::VerificationFailed)?;
    let rows = (first_index..)
        .zip(seeds)
        .map(|(n, row)| {
            coordinate
                .map_row(n, row)
                .map(|mut images| images.remove(0))
                .map_err(failed)
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(RecurrenceJson::from_recurrence_rational(
        &transformed,
        first_index,
        &rows,
        None,
    ))
}

/// The region of the roots of `P_n` from a region of the roots of `Q_n`
/// (module documentation, "What is concluded").
fn transported_region(region: &RealInterval) -> Option<RealInterval> {
    let upper = region.upper.as_ref().filter(|u| **u < Q::one())?;
    Some(RealInterval {
        lower: Some(-Q::one()),
        lower_closed: true,
        upper: Some(upper / (Q::one() - upper)),
        upper_closed: region.upper_closed,
    })
}

theorem_entry_point! {
/// Prove a first-order derivative recurrence through its `f`-polynomial
/// transform `P_n(x) = (1 + x)^(d_n) Q_n(x / (1 + x))` (module documentation
/// of the `f_polynomial_transform` submodule, summarized here).
///
/// The rule must be `f(n) P_n = c_0(n, x) P_(n-1) + c_1(n, x) P'_(n-1)` with
/// `f` free of `x` and `c_1` divisible by `1 + x`.  The hypotheses, each
/// decided exactly, are:
///
/// - `f(n) != 0` at every index of the rule (sign checker);
/// - `deg P_n <= d_n` on the seeds, and the rule keeps this bound for every
///   index (an identity of polynomials in `n`), with `d_n` affine in `n`;
/// - a nonrecursive theorem proves the family `Q_n`, given by the exact
///   Mobius transport of the rule and the seeds
///   ([`FPolynomialTransformCertificate`]);
/// - a requested root region must contain the transported one.
///
/// Every row `P_n` is then real-rooted, and nonzero where `Q_n` is.
///
/// # Errors
///
/// Errors of the record itself or of an inner exact check.
///
/// # Example
///
/// ```
/// use polytool::recurrence::{
///     algebra::q, check_f_polynomial_transform_theorem, BivarPoly, Recurrence, RecurrenceTerm,
/// };
///
/// // P_n = (1 + 3x + (n - 1) x^2) P_(n-1) + x (1 - x^2) P'_(n-1), P_0 = 1.
/// let rule = Recurrence {
///     terms: vec![
///         RecurrenceTerm::new(1, 0, BivarPoly::from_integer_rows(&[&[1, 3, -1], &[0, 0, 1]])),
///         RecurrenceTerm::new(1, 1, BivarPoly::from_integer_rows(&[&[0, 1, 0, -1]])),
///     ],
///     denominator: None,
///     inhomogeneous: None,
/// };
/// let report =
///     check_f_polynomial_transform_theorem(&rule, 0, &[vec![q(1)]], &Default::default())
///         .unwrap();
/// assert!(report.is_proved());
/// let inner = &report.f_polynomial_transform_certificate().unwrap().transformed_proof;
/// assert_eq!(inner.theorem.as_str(), "degree_pattern");
/// report.verify().unwrap();
/// ```
check_f_polynomial_transform_theorem, FPolynomialTransform
}

/// The registry entry of the transform ([`super::registry::ROUTES`]).
pub(super) const ROUTE: RoutePolicy = RoutePolicy {
    certificate_name: Some("f-polynomial transform"),
    phase: DiscoveryPhase::AfterClosures,
    discovery_replay: DiscoveryReplayPolicy::TrailingClosure {
        premature_error: "the f-polynomial transform is recorded before another proof",
    },
    discovery: DiscoveryPolicy::WhileUnproved,
    parent: ParentPolicy {
        stage: ParentStage::WhileUnproved,
        region: ParentRegion::Unrestricted,
        record_only_if_applicable: true,
    },
    ..RoutePolicy::direct(REFERENCE, f_polynomial_transform_report)
};

/// The check at the given (normalized) seeds.
fn f_polynomial_transform_report(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Result<RealRootednessTheoremReport, RecurrenceError> {
    let mut report = RealRootednessTheoremReport::new(
        RealRootednessTheorem::FPolynomialTransform,
        rule,
        first_index,
        seeds,
        options,
    );
    if seeds.is_empty() {
        return Ok(report.not_applicable("the transform needs a seed row"));
    }
    let step = match FirstOrderStep::new(rule) {
        Ok(step) => step,
        Err(reason) => return Ok(report.not_applicable(reason)),
    };
    let Some(schedule) = step.schedule(first_index, seeds) else {
        return Ok(report.not_applicable("the degree schedule is out of range"));
    };
    let degree_text = format!(
        "d_n = {} + {} (n - {first_index})",
        schedule.first_degree, schedule.step
    );
    report.normal_form =
        format!("P_n(x) = (1+x)^(d_n) Q_n(x/(1+x)), {degree_text}, for n >= {first_index}");
    report.hypotheses.extend(denominator_hypothesis(
        &step.denominator,
        first_index + seeds.len(),
    ));
    report
        .hypotheses
        .extend(step.degree_hypotheses(&schedule, first_index, seeds));
    let theorem_statement = "a theorem proves the family Q_n of the exact transformed rule and \
                             seeds zero or real-rooted";
    if report
        .hypotheses
        .iter()
        .any(|h| h.status != LiftHypothesisStatus::Verified)
    {
        report.hypotheses.push(unresolved_hypothesis(
            "transformed_theorem",
            theorem_statement,
            "not examined: an earlier hypothesis is not verified".into(),
        ));
        return Ok(report.finish(open_conclusion(first_index)));
    }
    let transformed = transformed_family(rule, first_index, seeds, &schedule)?;
    let (inner_rule, inner_first, inner_seeds) = transformed.to_recurrence_parts()?;
    let inner_options = RealRootednessTheoremOptions {
        root_region: None,
        ..options.clone()
    };
    let rule_text = inner_rule.to_string();
    let mut uncontained = None;
    for candidate in ROUTES
        .iter()
        .filter(|route| route.policy.in_degree_law_reversal_menu)
    {
        let proof = check_with_first_proving_start(
            candidate.theorem,
            &inner_rule,
            inner_first,
            &inner_seeds,
            &inner_options,
        )?;
        let Some(inner) = proof.conclusion.as_ref().filter(|_| proof.is_proved()) else {
            continue;
        };
        let region = inner
            .root_region
            .as_ref()
            .filter(|region| region.is_index_independent())
            .and_then(|region| region.at(0).ok())
            .and_then(|region| transported_region(&region));
        if let Some(requested) = &options.root_region {
            let contained = region
                .as_ref()
                .is_some_and(|certified| requested_region_contains(requested, certified));
            if !contained {
                uncontained = Some(candidate.theorem);
                continue;
            }
            report.hypotheses.push(exact_hypothesis(
                "requested_root_region",
                "the requested region contains the transported region",
                Ok("exact".into()),
            ));
        }
        let root_region = region.as_ref().map(RootInterval::from_real);
        let rows = if inner.zero_residue_classes.is_some() {
            "zero exactly where Q_n is, and otherwise real-rooted"
        } else {
            "nonzero and real-rooted"
        };
        let conclusion = RealRootednessTheoremConclusion {
            statement: format!(
                "every P_n, n >= {}, is {rows}{}; P_n(x) = (1+x)^(d_n) Q_n(x/(1+x)) with \
                 {degree_text}, and for Q_n: {}",
                inner.first_index,
                root_region
                    .as_ref()
                    .map_or_else(String::new, |r| format!(" with every root in {r}")),
                inner.statement
            ),
            root_region,
            simple_roots: false,
            interlacing: None,
            interlacing_from: None,
            ..inner.clone()
        };
        // The Lean recurrence identity is stated for a constant first row and
        // d_n = n - first_index; the splitting theorem for every degree bound.
        let lean_route = schedule.first_degree == 0 && schedule.step == 1;
        report.lean_route = lean_route.then(|| "fTransform".into());
        report.lean_declarations = ["RealRooted.splits_fPolynomial"]
            .into_iter()
            .chain(
                [
                    "RealRooted.eq_fPolynomial_of_derivativeRecurrence_of_natDegree_zero",
                    "RealRooted.splits_of_eq_fPolynomial",
                ]
                .into_iter()
                .filter(|_| lean_route),
            )
            .map(str::to_string)
            .chain(proof.lean_declarations.iter().cloned())
            .collect();
        report.hypotheses.push(exact_hypothesis(
            "transformed_theorem",
            theorem_statement,
            Ok(format!(
                "{}: {}; the rule of Q_n is {rule_text}",
                proof.theorem.as_str(),
                proof.reference
            )),
        ));
        report.certificate = Some(RouteCertificate::FPolynomialTransform(Box::new(
            FPolynomialTransformCertificate {
                schedule,
                transformed_proof: Box::new(proof),
                maximum_start_delay: options.maximum_start_delay,
            },
        )));
        return Ok(report.finish(conclusion));
    }
    report.hypotheses.push(match uncontained {
        None => unresolved_hypothesis(
            "transformed_theorem",
            theorem_statement,
            format!("no theorem of the menu proves the rule {rule_text}"),
        ),
        Some(theorem) => unresolved_hypothesis(
            "requested_root_region",
            "the requested region contains the transported region",
            format!("{} certifies no smaller region", theorem.as_str()),
        ),
    });
    Ok(report.finish(open_conclusion(first_index)))
}

/// The conclusion passed to a report with an open hypothesis (not recorded).
fn open_conclusion(first_index: usize) -> RealRootednessTheoremConclusion {
    RealRootednessTheoremConclusion {
        first_index,
        zero_residue_classes: None,
        interlacing_from: None,
        interlacing: None,
        simple_roots: false,
        statement: String::new(),
        root_region: None,
    }
}

pub(super) fn verify_certificate_in_report(
    certificate: &FPolynomialTransformCertificate,
    report: &RealRootednessTheoremReport,
) -> Result<(), RecurrenceError> {
    let (rule, first_index, seeds) = report.recurrence.to_recurrence_parts()?;
    certificate.verify(&rule, first_index, &seeds)
}
