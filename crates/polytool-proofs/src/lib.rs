//! The proof routes of Polytool.
//!
//! [`recurrence`] completes the recurrence namespace with proof discovery: parent sequences
//! whose real-rootedness transfers (Veronese sections, symmetric companions, Hadamard
//! factors, row factors, gamma lifts, preserver images, basis maps, the catalog lift) and the
//! real-rootedness theorem checks. [`bkw`] is the Beraha--Kahane--Weiss layer and [`renewal`]
//! the renewal-sequence theorems. Most users depend on the `polytool` facade, which re-exports
//! every layer at the same paths.

// The layers below, re-exported at the same paths.
pub use polytool_recurrence::*;

pub mod bkw;
pub mod recurrence;
pub mod renewal;
pub use bkw::{
    BkwError, BkwRootComputation, BkwRootInfo, BkwRootOptions, BkwScout, BkwScoutCandidate,
    BkwScoutFailures, BkwScoutOptions, BkwSymbol, Complex64,
};
