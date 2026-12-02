//! The hypotheses of a transfer theorem with their status and evidence, shared by the
//! leading-coefficient certificates and the lift reports.

use crate::integer_range_sign::exact_serde;
use crate::integer_range_sign::IndexSignDecision;
use num_bigint::BigInt;
use serde::{Deserialize, Serialize};

/// Status of one hypothesis of the transfer theorem.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum LiftHypothesisStatus {
    /// Established for every index of the domain.
    Verified,
    /// Refuted exactly.
    Failed {
        /// The smallest index where an index statement fails (exact integer
        /// string), when there is one.
        #[serde(
            default,
            skip_serializing_if = "Option::is_none",
            with = "exact_serde::optional_integer"
        )]
        witness: Option<BigInt>,
    },
    /// Neither established nor refuted (for example over a budget).
    Unresolved,
}

/// One hypothesis of the transfer theorem with its status and evidence.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LiftHypothesis {
    /// Stable snake-case name.
    pub name: String,
    /// What is claimed.
    pub statement: String,
    /// The status.
    pub status: LiftHypothesisStatus,
    /// How the status was obtained.
    pub evidence: String,
    /// For a sign hypothesis, the decision of
    /// [`crate::decide_index_rational_function_sign`] (with its replayable
    /// certificate when it holds).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sign_decision: Option<IndexSignDecision>,
}

impl LiftHypothesis {
    /// A sign hypothesis whose status is the checker's decision.
    #[doc(hidden)]
    pub fn from_sign_decision(
        name: &str,
        statement: &str,
        decision: IndexSignDecision,
        function: &str,
    ) -> Self {
        let status = match &decision {
            IndexSignDecision::Holds { .. } => LiftHypothesisStatus::Verified,
            IndexSignDecision::FailsAt { index, .. } => LiftHypothesisStatus::Failed {
                witness: Some(index.clone()),
            },
            IndexSignDecision::Undecided { .. } => LiftHypothesisStatus::Unresolved,
        };
        Self {
            name: name.into(),
            statement: statement.into(),
            status,
            evidence: decision.describe(function),
            sign_decision: Some(decision),
        }
    }
}
