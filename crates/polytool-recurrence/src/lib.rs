//! The recurrence searches of Polytool.
//!
//! [`recurrence`] extends the recurrence model of `polytool-core` with the searches: fitting,
//! coordinate transformations, implicit relations, closed forms, generating functions, root
//! domains, interlacing refinements, representations and leading-coefficient certificates.
//! Most users depend on the `polytool` facade, which re-exports every layer at the same paths.

// The layers below, re-exported at the same paths.
pub use polytool_oeis::*;

mod legacy_keys;
pub mod recurrence;
