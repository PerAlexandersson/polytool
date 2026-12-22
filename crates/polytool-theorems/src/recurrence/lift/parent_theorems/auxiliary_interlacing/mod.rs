//! Recover a simpler interlacing family, certify the identity with the
//! supplied rows and transfer the conclusion. See doc/auxiliary-interlacing.md.

use super::*;

mod hermite;
mod primitive;
mod quadratic;

theorem_entry_point! {
/// Recover a primitive, a quadratic generating function or a Hermite square.
/// The certificate includes the auxiliary data found from coefficients or
/// seeds. Replay also checks the operator identity over the entire rule range.
/// See doc/auxiliary-interlacing.md for the criteria and search limits.
///
/// # Errors
///
/// Invalid recurrence records or seed normalization.
check_auxiliary_interlacing_theorem, AuxiliaryInterlacing
}

pub(super) const ROUTE: RoutePolicy = RoutePolicy {
    certificate_name: Some("auxiliary interlacing"),
    discovery: DiscoveryPolicy::WhenApplicable,
    parent: ParentPolicy {
        stage: ParentStage::WhileUnproved,
        region: ParentRegion::Unrestricted,
        record_only_if_applicable: true,
    },
    ..RoutePolicy::direct(
        "Auxiliary interlacing sequences (doc/auxiliary-interlacing.md)",
        check,
    )
};

/// Exact data of a recovered auxiliary sequence. Rationals are strings.
/// Coefficients in a row or affine pair are in ascending order.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "method", rename_all = "snake_case", deny_unknown_fields)]
pub enum AuxiliaryInterlacingCertificate {
    /// Recover the integration constant and prove interlacing by differentiation.
    Primitive {
        /// The entire first primitive, including the recovered constant.
        initial: Vec<String>,
    },
    /// F=1+AzF+cxz²F², G=F/(1+BzF). The input rows are multiples of
    /// consecutive coefficients of G starting at the first seed degree.
    Quadratic {
        /// Affine A in the equation of F.
        a: [String; 2],
        /// Affine B in the transformation of F.
        b: [String; 2],
        /// Positive coefficient c.
        c: String,
        /// Same nonzero multiplier for every row of G.
        scale: String,
        /// Degree of the first supplied row.
        first_degree: usize,
    },
    /// A shifted square in the variable x-origin.
    HermiteSquare {
        /// Location of the possible simple endpoint root.
        origin: String,
        /// Coefficient multiplying (x-origin) times the previous row.
        slope: String,
        /// Minus half the derivative multiplier after dividing out x-origin.
        parameter: String,
    },
}

struct Proof {
    certificate: AuxiliaryInterlacingCertificate,
    hypotheses: Vec<LiftHypothesis>,
    normal_form: String,
    conclusion: RealRootednessTheoremConclusion,
}

fn int(i: usize) -> Q {
    Q::from_integer(BigInt::from(i))
}

fn recognize(rule: &Recurrence, first: usize, seeds: &[Vec<Q>]) -> Option<Proof> {
    let shape = recurrence_shape(rule).ok()?;
    if shape
        .terms
        .keys()
        .any(|&(lag, _)| lag == 0 || lag > seeds.len())
    {
        return None;
    }
    if let Some(pair) = seeds.get(..2) {
        if let Some(mut proof) = primitive::recognize(&shape, first, pair)
            .or_else(|| hermite::recognize(&shape, first, pair))
        {
            // The CLI may include a reindexed combinatorial prefix. An
            // identity for the first two seeds must also agree with every
            // prescribed row between those seeds and the rule range.
            if seeds.len() == 2 {
                return Some(proof);
            }
            if rule
                .generate_rows_rational(pair, first, seeds.len())
                .ok()
                .as_deref()
                == Some(seeds)
            {
                proof.hypotheses.push(exact_hypothesis(
                    "additional_seeds",
                    "all additional seeds satisfy the recovered recurrence",
                    Ok(format!("verified {} further rows exactly", seeds.len() - 2)),
                ));
                return Some(proof);
            }
        }
    }
    quadratic::recognize(&shape, rule, first, seeds)
}

pub(super) fn verify_certificate_in_report(
    certificate: &AuxiliaryInterlacingCertificate,
    report: &RealRootednessTheoremReport,
) -> Result<(), RecurrenceError> {
    let (rule, first, seeds) = report.recurrence.to_recurrence_parts()?;
    let (rule, _) = rule_with_x_free_left_hand_factor(&rule)?;
    if !recognize(&rule, first, &seeds).is_some_and(|proof| {
        proof.certificate == *certificate
            && (!report.is_proved()
                || proof
                    .hypotheses
                    .iter()
                    .all(|h| h.status == LiftHypothesisStatus::Verified))
    }) {
        return Err(RecurrenceError::VerificationFailed(
            "invalid auxiliary interlacing certificate".into(),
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
        RealRootednessTheorem::AuxiliaryInterlacing,
        rule,
        first,
        seeds,
        options,
    );
    let Some(proof) = recognize(rule, first, seeds) else {
        return Ok(
            report.not_applicable("no supported auxiliary sequence with a certified identity")
        );
    };
    report.normal_form = proof.normal_form;
    report.certificate = Some(RouteCertificate::AuxiliaryInterlacing(proof.certificate));
    report.hypotheses = proof.hypotheses;
    if let Some(requested) = &options.root_region {
        if !proof
            .conclusion
            .root_region
            .as_ref()
            .and_then(|r| r.at(0).ok())
            .is_some_and(|r| requested_region_contains(requested, &r))
        {
            report.hypotheses.push(unresolved_hypothesis(
                "requested_root_region",
                "the requested region contains the certified ray",
                "the auxiliary theorem gives no smaller region".into(),
            ));
        }
    }
    Ok(report.finish(proof.conclusion))
}
