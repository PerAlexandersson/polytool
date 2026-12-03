//! The root regions and the constant of the lift summaries that the theorem
//! routes share.  `LiftSummary` itself, with every lift's mapping, is in
//! `polytool-proofs`.

use super::*;

/// The value of `LiftSummary::lean_replay` in this version.
pub const LIFT_LEAN_REPLAY_NOT_ATTEMPTED: &str = "not_attempted";

/// The closed ray `(-infinity, 0]`.
pub fn nonpositive_ray() -> RootInterval {
    RootInterval {
        lower: None,
        upper: Some(RootEndpoint {
            value: "0".into(),
            per_index: None,
            closed: true,
            exact: None,
        }),
    }
}

/// The whole real line, the root region when nothing more is known.
pub fn real_line() -> RootInterval {
    RootInterval {
        lower: None,
        upper: None,
    }
}
