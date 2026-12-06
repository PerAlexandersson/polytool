//! Recurrence searches over the recurrence model of `polytool-core`.
//!
//! Fixed-shape, adaptive and vector searches with complete bounded spaces (`fit`), exact
//! coordinate transformations (`transform`), implicit differential relations (`implicit`),
//! recurrences derived from closed forms (`closed_form`), rational row generating functions
//! ([`generating_function`]), root-domain information (`root_domain`), interlacing
//! refinements (`refinement`), the representation search (`representation`) and
//! leading-coefficient certificates (`leading_coefficient`). The `polytool` facade merges this
//! module with the model and the proof routes into `polytool::recurrence`.
use num_bigint::BigInt;

pub use polytool_core::recurrence::*;

mod modular;
mod source;
use modular::*;

#[doc(hidden)]
pub mod closed_form;
pub use closed_form::*;
#[doc(hidden)]
pub mod fit;
pub use fit::*;
pub mod generating_function;
pub use generating_function::*;
#[doc(hidden)]
pub mod implicit;
pub use implicit::*;
#[doc(hidden)]
pub mod leading_coefficient;
pub use leading_coefficient::*;
#[doc(hidden)]
pub mod refinement;
pub use refinement::*;
#[doc(hidden)]
pub mod representation;
pub use representation::*;
#[doc(hidden)]
pub mod root_domain;
pub use root_domain::*;
#[doc(hidden)]
pub mod transform;
pub use transform::*;

#[doc(hidden)]
pub mod affine_pencils;
pub use affine_pencils::{MatrixOrbitCopositivityCheck, MatrixOrbitPencilCheck};
#[doc(hidden)]
pub mod left_hand_factor;
#[doc(hidden)]
pub use left_hand_factor::rule_with_x_free_left_hand_factor;
pub use left_hand_factor::LeftHandFactorNormalization;
mod lift_hypothesis;
pub use lift_hypothesis::{LiftHypothesis, LiftHypothesisStatus};
#[doc(hidden)]
pub mod quadratic;
pub use quadratic::{AlgebraicEndpoint, AlgebraicInterval, QuadraticNumber};

#[cfg(test)]
mod model_tests;
#[cfg(test)]
mod test_support;
