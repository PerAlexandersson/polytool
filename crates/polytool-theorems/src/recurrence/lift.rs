//! The theorem layer of the lifts: the real-rootedness theorem checks of
//! `parent_theorems` (with their registry, certificates and the parts of
//! proof discovery they use) and the exact algebra that the theorems share
//! with the lifts of `polytool-proofs`: Veronese coefficient sections
//! (`veronese_algebra`), the transport of operators to section matrices
//! (`section_operators`), gauges and pseudo-divisions (`section_certify`),
//! the Hadamard-factor annihilators and certificates (`hadamard_factor`),
//! the preserver menu and its transfer theorems (`preserver_image`) and the
//! shared root regions of the lift summaries (`lift_summary`).

use super::*;

pub mod hadamard_factor;
pub use hadamard_factor::prepare::{prepare_lift_rule, PreparedLiftRule};
pub use hadamard_factor::{
    HadamardAnnihilatorGenerator, HadamardAnnihilatorSystem, HadamardDivisionQuotient,
    HadamardFactor, HadamardFactorCertificate, HadamardFactorTerm, MAX_HADAMARD_FACTOR_ROWS,
    MAX_HADAMARD_OPERATOR_TERMS,
};
pub mod lift_summary;
pub use lift_summary::LIFT_LEAN_REPLAY_NOT_ATTEMPTED;
pub mod parent_theorems;
pub use parent_theorems::*;
pub mod preserver_image;
pub use preserver_image::{
    find_bounded_root_region_report, IndexRationalFunction, PreserverOperator,
    MAX_PRESERVER_OPERATOR_DEGREE,
};
pub mod section_certify;
pub use section_certify::{
    VeroneseDivisionQuotient, VeroneseForwardDivisionCertificate, VeroneseSectionGauge,
    MAX_VERONESE_CERTIFY_DERIVATIVE_ORDER, MAX_VERONESE_CERTIFY_INDEX_SHIFT,
    MAX_VERONESE_CERTIFY_MODULUS, MAX_VERONESE_OPERATOR_TERMS,
};
pub mod section_operators;
pub mod veronese_algebra;

#[cfg(test)]
fn biv(rows: &[&[i64]]) -> crate::recurrence::implicit::algebra::Biv {
    use crate::recurrence::implicit::algebra::{q, Biv};
    Biv::new(
        rows.iter()
            .map(|row| row.iter().map(|&c| q(c)).collect())
            .collect(),
    )
}
