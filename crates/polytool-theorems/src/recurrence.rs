//! The recurrence namespace with the real-rootedness theorem routes.
//!
//! Re-exports the recurrence searches of `polytool-recurrence` and adds the
//! general real-rootedness theorems for recurrences
//! ([`check_real_rootedness_theorem`], the list
//! [`RealRootednessTheorem::ALL`] and one check per theorem, each with a
//! replayable [`RealRootednessTheoremReport`]).  The lifts and proof
//! discovery complete this namespace in `polytool-proofs`.

pub use polytool_recurrence::recurrence::*;

#[doc(hidden)]
pub mod lift;
pub use lift::*;
