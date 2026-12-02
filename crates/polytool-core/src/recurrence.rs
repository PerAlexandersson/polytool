//! The recurrence model shared by every recurrence search and proof route.
//!
//! Recurrence and vector-system types, polynomial helpers, exact verification, modular
//! prefiltering, evaluation (including the lazy [`RecurrenceRowIterator`]), display, export,
//! JSON encoding, parameter counting, the Ore-algebra adapter, and the error types. The
//! `polytool` facade merges this module with the searches into `polytool::recurrence`.

use num_bigint::BigInt;

/// Exact rational number used for every coefficient (`num_rational::Ratio<BigInt>`).
pub use crate::BigRational;

#[doc(hidden)]
pub mod algebra;
mod base;
pub use base::*;
mod error;
pub use error::*;
// The `BivarPoly` conversions of the Ore-algebra adapter, for every submodule.
#[doc(hidden)]
pub use algebra::BivarConversion;

#[cfg(test)]
mod test_support;
