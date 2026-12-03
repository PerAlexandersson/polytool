//! The interlacing claim of a preserver-image lift: whether consecutive
//! input rows `Q_(n-1)`, `Q_n` interlace, transferred from the parent's
//! proved interlacing by the Hermite--Kakeya--Obreschkoff argument.
//!
//! # The rule
//!
//! Interlacing is claimed only when all of the following hold; otherwise the
//! claim is `none` with the reason (never from finitely many rows):
//!
//! 1. the identity `Q_n = lambda(n) T(P_(n+s))` is certified for every
//!    `n >= n0`;
//! 2. the operator `T` does not depend on `n` and maps *every* real-rooted
//!    polynomial (of any degree) to a real-rooted polynomial or zero: a fixed
//!    `f(theta)` with real roots `<= 0` (Laguerre), a fixed real-rooted
//!    `phi(D)`, `D^j o x^m`, `x^m D^j`, an affine substitution, a reversal or
//!    Möbius map with a constant schedule `d_n = d`, or a hypergeometric
//!    multiplier free of `n` that is a multiplier sequence (`1/k!`,
//!    `1/(alpha)_k`); its side conditions are verified;
//! 3. a parent theorem report (the three-term or Liu--Wang checks, replayed)
//!    proves every parent row from its first index on real-rooted and
//!    `P_(m-1)` interlacing `P_m` for every `m >= m0` (its `interlacing_from`).
//!
//! **Argument.**  For `m >= m0` the rows `P_(m-1)`, `P_m` are real-rooted and
//! interlace, so by the Hermite--Kakeya--Obreschkoff theorem (Obreschkoff,
//! *Verteilung und Berechnung der Nullstellen reeller Polynome*, 1963; see
//! Fisk, *Polynomials, Roots, and Interlacing*) every combination
//! `alpha P_(m-1) + beta P_m`, `alpha, beta` real, is real-rooted or zero.
//! `T` is linear and preserves real-rootedness of every polynomial, so
//! `alpha T(P_(m-1)) + beta T(P_m) = T(alpha P_(m-1) + beta P_m)` is
//! real-rooted or zero for all `alpha, beta`; by the converse direction of
//! the same theorem `T(P_(m-1))` and `T(P_m)` have weakly interlacing zeros
//! (their degrees then differ by at most one; a zero row interlaces every
//! polynomial by convention).  The nonzero factors `lambda(n)` do not move
//! zeros.  With `m = n + s` this holds for every `n` with
//! `n - 1 >= n0` and `n + s >= m0`.
//!
//! **Kind and orientation.** The original HKO claim is weak and unordered.
//! Replayed nonzero successor image degrees fix the order. Positive fixed
//! diagonals and eligible degree-dependent reciprocal-factorial diagonals
//! use their dedicated multiplier theorems, with exact degree alignment
//! and nonzero constant terms in the cross-rank case. Other index-dependent
//! maps retain the existing conclusion.

use super::certify::{PreserverImageCandidate, PreserverImageIdentityStatus};
use super::operator::PreserverOperator;
use super::transfer::operator_transfer;
use crate::recurrence::{
    HadamardFactorTerm, LiftHypothesisStatus, LiftInterlacingTransfer, RealRootednessTheoremReport,
    RowInterlacing, VeroneseParentProof,
};
use serde::{Deserialize, Serialize};

/// Whether consecutive input rows are claimed to interlace (module
/// documentation of the interlacing rule).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
pub enum PreserverInterlacingClaim {
    /// No interlacing is claimed.
    None {
        /// Why the rule does not apply.
        reason: String,
    },
    /// `Q_(n-1)` and `Q_n` interlace for every `n >= from_index`.
    Claimed {
        /// The kind (always [`RowInterlacing::Weak`] from the
        /// Hermite--Kakeya--Obreschkoff argument).
        kind: RowInterlacing,
        /// The orientation: `unordered` (zeros alternate weakly, the
        /// direction is not determined).
        orientation: String,
        /// The first input index `n` with `Q_(n-1)`, `Q_n` interlacing; it
        /// holds for every later index.
        from_index: usize,
        /// The argument, with the parent's interlacing it starts from.
        justification: String,
        /// Exact all-index evidence and Lean names for a stronger transfer.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        transfer: Option<Box<LiftInterlacingTransfer>>,
    },
}

impl PreserverInterlacingClaim {
    fn none(reason: impl Into<String>) -> Self {
        Self::None {
            reason: reason.into(),
        }
    }

    /// Whether interlacing is claimed.
    pub fn is_claimed(&self) -> bool {
        matches!(self, Self::Claimed { .. })
    }
}

/// Why `operator` is not an `n`-independent preserver of every real-rooted
/// polynomial, or `None` when it is (its side conditions verified).
pub(in crate::recurrence::lift) fn independent_preserver(
    operator: &PreserverOperator,
    n0: usize,
) -> Option<String> {
    let constant = |coefficients: &[super::operator::IndexRationalFunction]| {
        coefficients.iter().all(|c| {
            c.parse().is_ok_and(|(p, q)| {
                crate::vec_poly::degree(&p).is_none_or(|d| d == 0)
                    && crate::vec_poly::degree(&q).is_none_or(|d| d == 0)
            })
        })
    };
    let shape_reason = match operator {
        PreserverOperator::EulerPolynomial { coefficients }
        | PreserverOperator::DerivativePolynomial { coefficients } => {
            (!constant(coefficients)).then(|| "the operator coefficients depend on n".to_string())
        }
        PreserverOperator::DerivativeOfPowerMultiple { .. }
        | PreserverOperator::PowerTimesDerivative { .. }
        | PreserverOperator::Affine { .. } => None,
        PreserverOperator::Reversal { schedule } | PreserverOperator::Mobius { schedule, .. } => {
            (schedule.step != 0).then(|| "the schedule d_n depends on n".to_string())
        }
        PreserverOperator::HadamardMultiplier { factor } => factor
            .terms
            .iter()
            .any(|term| {
                !matches!(
                    term,
                    HadamardFactorTerm::InverseFactorial
                        | HadamardFactorTerm::InverseRisingFactorial { .. }
                )
            })
            .then(|| "the factor depends on n".to_string()),
        PreserverOperator::EulerStep { .. } => Some(
            "the Euler step preserves only polynomials with nonnegative coefficients and real \
             roots, not every real-rooted polynomial"
                .to_string(),
        ),
        PreserverOperator::WeylOperator { .. } => {
            Some("a general Weyl operator has no preservation theorem".to_string())
        }
        // `PreserverOperator` is non-exhaustive outside `polytool-theorems`.
        _ => Some("no interlacing-preservation theorem for this operator".to_string()),
    };
    if shape_reason.is_some() {
        return shape_reason;
    }
    let transfer = operator_transfer(operator, n0);
    if !transfer.from_real_line
        || transfer
            .hypotheses
            .iter()
            .any(|h| h.status != LiftHypothesisStatus::Verified)
    {
        return Some(
            "the operator is not proved to preserve real-rootedness of every polynomial".into(),
        );
    }
    None
}

/// The interlacing claim of a certification (module documentation).
pub(super) fn legacy_interlacing_claim(
    candidate: &PreserverImageCandidate,
    input_first_index: usize,
    identity: &PreserverImageIdentityStatus,
    parent_report: Option<&RealRootednessTheoremReport>,
) -> PreserverInterlacingClaim {
    if !matches!(identity, PreserverImageIdentityStatus::Certified { .. }) {
        return PreserverInterlacingClaim::none("the identity is not certified");
    }
    if let Some(reason) = independent_preserver(&candidate.operator, input_first_index) {
        return PreserverInterlacingClaim::none(reason);
    }
    let Some(report) = parent_report.filter(|report| report.is_proved()) else {
        return PreserverInterlacingClaim::none(
            "no parent theorem report with an interlacing conclusion",
        );
    };
    let Some(conclusion) = &report.conclusion else {
        return PreserverInterlacingClaim::none("the parent report has no conclusion");
    };
    let (Some(kind), Some(parent_from)) = (conclusion.interlacing, conclusion.interlacing_from)
    else {
        return PreserverInterlacingClaim::none("the parent proof claims no interlacing");
    };
    let s = candidate.index_shift;
    let n0 = input_first_index as i64;
    if (conclusion.first_index as i64) > n0 + s {
        return PreserverInterlacingClaim::none(
            "the parent theorem does not cover every parent row used",
        );
    }
    let from = (parent_from as i64 - s).max(n0 + 1);
    let Ok(from_index) = usize::try_from(from) else {
        return PreserverInterlacingClaim::none("index overflow");
    };
    let parent_kind = match kind {
        RowInterlacing::Strict => "strictly",
        RowInterlacing::Weak => "weakly",
    };
    PreserverInterlacingClaim::Claimed {
        kind: RowInterlacing::Weak,
        orientation: "unordered".into(),
        from_index,
        justification: format!(
            "the parent theorem ({:?}) proves P_(m-1) {parent_kind} interlacing P_m for every \
             m >= {parent_from}; T = {} is independent of n and maps every real-rooted \
             polynomial to a real-rooted polynomial or zero, so by the Hermite--Kakeya--\
             Obreschkoff theorem (both directions) T(P_(m-1)) and T(P_m) have weakly \
             interlacing zeros; the nonzero gauge does not move zeros, so Q_(n-1) and Q_n \
             interlace weakly (orientation not determined) for every n >= {from_index}",
            report.theorem,
            candidate.operator.text()
        ),
        transfer: None,
    }
}

/// Strengthen the existing claim only when an exact transfer theorem applies.
pub(super) fn interlacing_claim(
    candidate: &PreserverImageCandidate,
    input_first_index: usize,
    identity: &PreserverImageIdentityStatus,
    parent_report: Option<&RealRootednessTheoremReport>,
    parent_proof: &VeroneseParentProof,
) -> PreserverInterlacingClaim {
    use super::certify::PreserverImageCertificate;
    use crate::recurrence::lift::interlacing_transfer::{metadata, successor_degrees};
    let mut legacy =
        legacy_interlacing_claim(candidate, input_first_index, identity, parent_report);
    if let (
        PreserverInterlacingClaim::Claimed {
            orientation,
            from_index,
            transfer,
            ..
        },
        PreserverImageIdentityStatus::Certified { certificate },
    ) = (&mut legacy, identity)
    {
        let input = match certificate.as_ref() {
            PreserverImageCertificate::OperatorDivision(c) => &c.input,
            PreserverImageCertificate::HadamardConjugation(c) => &c.input,
        };
        let degree_evidence = successor_degrees(input, *from_index)
            .map(|c| {
                (
                    c,
                    "the image recurrence has certified nonzero successor degrees".to_string(),
                )
            })
            .or_else(|| source_successor_degrees(candidate, *from_index));
        if let Some((degrees, explanation)) = degree_evidence {
            *orientation = "previous_interlaces_next".into();
            *transfer = Some(metadata(
                &[
                    "RealRooted.PreservesRealRootedOrZero.interlaces",
                    "RealRooted.interlaces_map_of_pencil",
                ],
                vec![degrees],
                None,
                vec![explanation],
            ));
        }
    }
    let PreserverOperator::HadamardMultiplier { factor } = &candidate.operator else {
        return legacy;
    };
    let summary =
        super::summary::preserver_image_summary(super::summary::PreserverImageSummaryParts {
            candidate,
            input_first_index,
            identity,
            parent_proof,
            whole_line_parent_proof: None,
            interval_parent_proof: None,
            interlacing: &legacy,
        });
    let fallback = super::summary::preserver_input_interlacing(&legacy);
    let report_pair = parent_report.and_then(|report| {
        crate::recurrence::lift::parent_proof::theorem_report_interlacing(
            report,
            report.theorem.as_str(),
        )
    });
    let parent_pair =
        crate::recurrence::lift::lift_summary::proved_parent_interlacing(parent_proof)
            .or_else(|reason| report_pair.as_ref().ok_or(reason));
    let claim = crate::recurrence::lift::hadamard_factor::interlacing::diagonal_interlacing(
        &summary,
        factor,
        parent_pair,
        fallback,
    );
    if let crate::recurrence::LiftInterlacingClaim::Proved { interlacing } = claim {
        if interlacing.justification.transfer.is_some() {
            return PreserverInterlacingClaim::Claimed {
                kind: interlacing.kind,
                orientation: "previous_interlaces_next".into(),
                from_index: interlacing.from_index,
                justification: interlacing.justification.theorem,
                transfer: interlacing.justification.transfer,
            };
        }
    }
    legacy
}

/// An operator's triangular leading action can prove image degrees even when
/// the computed image recurrence has a less accessible leading recurrence.
fn source_successor_degrees(
    candidate: &PreserverImageCandidate,
    from: usize,
) -> Option<(crate::recurrence::LeadingCoefficientCertificate, String)> {
    use crate::recurrence::lift::interlacing_transfer::successor_degrees;
    use num_traits::Zero;
    let parent_from =
        usize::try_from((from as i128).checked_add(i128::from(candidate.index_shift))?).ok()?;
    let certificate = successor_degrees(&candidate.parent, parent_from)?;
    let minimum_degree = certificate.degree_at(parent_from.checked_sub(1)?)?;
    let reason = match &candidate.operator {
        PreserverOperator::DerivativePolynomial { coefficients } => {
            let order = coefficients.iter().position(|c| c.parse().is_ok_and(|(p, _)| !crate::vec_poly::is_zero(&p)))?;
            if minimum_degree < order { return None; }
            format!("the fixed differential polynomial has least nonzero derivative order {order}; parent degrees start at {minimum_degree} and increase by one, so every image degree is the parent degree minus {order}")
        }
        PreserverOperator::EulerPolynomial { coefficients } => {
            let constant_nonzero = coefficients.first()?.parse().is_ok_and(|(p, _)| !crate::vec_poly::is_zero(&p));
            if minimum_degree == 0 && !constant_nonzero { return None; }
            "the fixed nonzero Euler polynomial has roots <=0 by the verified preserver hypothesis, so its value on each positive parent degree is nonzero; degree zero is used only when its constant term is nonzero".into()
        }
        PreserverOperator::DerivativeOfPowerMultiple { power, derivative_order } => {
            if minimum_degree.checked_add(*power)? < *derivative_order { return None; }
            format!("D^{derivative_order}(x^{power} P) has degree deg(P)+{power}-{derivative_order}; the lowest degree before differentiation is at least {derivative_order}")
        }
        PreserverOperator::PowerTimesDerivative { power, derivative_order } => {
            if minimum_degree < *derivative_order { return None; }
            format!("x^{power} D^{derivative_order}(P) has degree deg(P)+{power}-{derivative_order}; all parent degrees are at least {derivative_order}")
        }
        PreserverOperator::Affine { slope, .. } if crate::recurrence::parse_rational_coeff(slope).is_ok_and(|c| !c.is_zero()) =>
            "a fixed affine substitution with nonzero slope preserves every degree and nonzero polynomial".into(),
        PreserverOperator::HadamardMultiplier { factor } if factor.terms.iter().all(|t| matches!(t,
            HadamardFactorTerm::InverseFactorial | HadamardFactorTerm::InverseRisingFactorial { .. })) =>
            "the fixed multiplier has strictly positive weights by the verified preserver hypotheses, so every parent degree is preserved".into(),
        _ => return None,
    };
    Some((certificate, reason))
}
