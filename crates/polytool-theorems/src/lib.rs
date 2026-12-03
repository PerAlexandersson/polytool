//! The real-rootedness theorem routes of Polytool.
//!
//! [`recurrence`] adds the general real-rootedness theorems for recurrences
//! (three-term, Liu--Wang, Ma--Wang, iterated preservers, index sections,
//! factor gauges, matrix orbits, effective BKW and the other routes of
//! [`recurrence::RealRootednessTheorem::ALL`]) with their registry, route
//! certificates and replay, and the exact lift algebra the theorems share
//! with the lifts.  [`bkw`] is the Beraha--Kahane--Weiss layer.  The lifts,
//! the parent cascade and proof discovery are in `polytool-proofs`.  Most
//! users depend on the `polytool` facade, which re-exports every layer at
//! the same paths.

// The layers below, re-exported at the same paths.
pub use polytool_recurrence::*;

pub mod bkw;
pub mod recurrence;
pub use bkw::{
    BkwError, BkwRootComputation, BkwRootInfo, BkwRootOptions, BkwScout, BkwScoutCandidate,
    BkwScoutFailures, BkwScoutOptions, BkwSymbol, Complex64,
};
