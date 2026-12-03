//! The parts of the preserver-image lifts that the theorem routes share:
//! `operator` (the menu of real-rootedness preservers, its normal forms and
//! the conjugation), `transfer` (the transfer theorems, side conditions,
//! regions and Lean names) and `interval` (interval parents and interval
//! images).  The certificates, the parent library and the search are in
//! `polytool-proofs`.

pub mod interval;
pub mod operator;
pub mod transfer;
pub use interval::find_bounded_root_region_report;
pub use interval::region_contains;
pub use operator::{IndexRationalFunction, PreserverOperator, MAX_PRESERVER_OPERATOR_DEGREE};
pub use transfer::{operator_transfer, polynomial_hypotheses};
