//! The exact algebra of the Hadamard-factor lifts that the theorem routes
//! share: `factor` (the menu, values, Gamma atoms and the lemma's
//! conditions), `certify` (conjugation, divisions, the certificate),
//! `annihilator` (invariant annihilators of first-order parents),
//! `annihilator_system` (invariant systems of parents of any order) and
//! `prepare` (input validation shared with the row-factor lifts).  The
//! detection, the report and the interlacing transfer are in
//! `polytool-proofs`.

pub mod annihilator;
pub mod annihilator_system;
pub mod certify;
pub mod factor;
pub mod prepare;

pub use certify::{
    HadamardAnnihilatorGenerator, HadamardAnnihilatorSystem, HadamardDivisionQuotient,
    HadamardFactorCertificate, MAX_HADAMARD_FACTOR_ROWS, MAX_HADAMARD_OPERATOR_TERMS,
};
pub use factor::{HadamardFactor, HadamardFactorTerm};
