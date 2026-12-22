//! The route certificate of a [`RealRootednessTheoremReport`]: at most one
//! [`RouteCertificate`] per report, of the report's own theorem, replayed by
//! [`RealRootednessTheoremReport::verify`] through the certificate's own
//! module.

use super::*;

// Keep the typed certificate, its theorem, its replay, its delay bound and
// its existing public accessor together. Adding a certificate needs one row.
macro_rules! route_certificates {
    ($( $(#[$doc:meta])* $variant:ident($payload:ty) => $module:ident,
        $accessor:ident: $view:ty, $bound:expr; )*) => {
        /// A route certificate, tagged in JSON by its theorem's snake-case name.
        /// Each report carries at most one; replay checks that it is its own theorem.
        #[derive(Debug, PartialEq, Eq, Serialize, Deserialize)]
        #[serde(rename_all = "snake_case")]
        #[non_exhaustive]
        pub enum RouteCertificate {
            $($(#[$doc])* $variant($payload),)*
        }

        // Some certificates contain further theorem reports. Emit the recursive
        // clone once instead of inlining every variant into each report clone.
        impl Clone for RouteCertificate {
            #[inline(never)]
            fn clone(&self) -> Self {
                match self { $(Self::$variant(certificate) => Self::$variant(certificate.clone()),)* }
            }
        }

        impl RouteCertificate {
            /// The theorem whose reports carry this certificate.
            pub fn theorem(&self) -> RealRootednessTheorem {
                match self { $(Self::$variant(_) => RealRootednessTheorem::$variant,)* }
            }

            /// The bound passed to sub-checks, checked against its route's limit.
            pub(super) fn sub_check_start_delay_bound(&self) -> Result<Option<usize>, RecurrenceError> {
                match self { $(Self::$variant(certificate) => ($bound)(certificate),)* }
            }

            /// Replay a certificate on a recomputed report of its own theorem.
            pub(super) fn verify_in_report(&self, report: &RealRootednessTheoremReport)
                -> Result<(), RecurrenceError> {
                match self {
                    $(Self::$variant(certificate) =>
                        $module::verify_certificate_in_report(certificate, report),)*
                }
            }
        }

        impl RealRootednessTheoremReport {
            $(#[doc = concat!("The [`", stringify!($view), "`] of this route, when recorded.")]
            pub fn $accessor(&self) -> Option<&$view> {
                match &self.certificate {
                    Some(RouteCertificate::$variant(certificate)) => Some(certificate),
                    _ => None,
                }
            })*
        }
    };
}

route_certificates! {
    /// Exact expansion, domination, phase, exterior and finite-row evidence.
    EffectiveBkw(Box<crate::bkw::effective::EffectiveBkwReport>) => effective_bkw,
        effective_bkw_certificate: crate::bkw::effective::EffectiveBkwReport,
    |_: &crate::bkw::effective::EffectiveBkwReport| Ok(None);
    /// [`check_degree_pattern_theorem`]: the degree law by residue class,
    /// with the sign certificates of every class (JSON key `degree_pattern`).
    DegreePattern(Box<DegreePatternCertificate>) => degree_pattern,
        degree_pattern_certificate: DegreePatternCertificate,
    |_: &DegreePatternCertificate| Ok(None);
    /// [`check_f_polynomial_transform_theorem`]: the degree bounds and the
    /// proof of the transformed family (JSON key `f_polynomial_transform`).
    FPolynomialTransform(Box<FPolynomialTransformCertificate>) => f_polynomial_transform,
        f_polynomial_transform_certificate: FPolynomialTransformCertificate,
    |c: &FPolynomialTransformCertificate| {
        if c.maximum_start_delay > index_section::MAXIMUM_PARENT_START_DELAY {
            return Err(RecurrenceError::VerificationFailed(
                "invalid f-polynomial transform proof bound".into(),
            ));
        }
        Ok(Some(c.maximum_start_delay))
    };
    /// [`check_product_representation_theorem`]: the ratio relations, the
    /// product rule and the product proofs (JSON key `product_representation`).
    ProductRepresentation(Box<ProductRepresentationCertificate>) => product_representation,
        product_representation_certificate: ProductRepresentationCertificate,
    |c: &ProductRepresentationCertificate| {
        if c.maximum_start_delay > index_section::MAXIMUM_PARENT_START_DELAY {
            return Err(RecurrenceError::VerificationFailed(
                "invalid product-representation proof bound".into(),
            ));
        }
        Ok(Some(c.maximum_start_delay))
    };
    /// Stationary affine state realization and all quantified pencil checks.
    MatrixOrbit(Box<MatrixOrbitReport>) => matrix_orbit,
        matrix_orbit_certificate: MatrixOrbitReport,
    |_: &MatrixOrbitReport| Ok(None);
    /// Exact cubic factorization, polynomial seeds and two factor proofs.
    ParityProduct(Box<ParityProductCertificate>) => parity_product,
        parity_product_certificate: ParityProductCertificate,
    |c: &ParityProductCertificate| {
        if c.maximum_start_delay > index_section::MAXIMUM_PARENT_START_DELAY
            || c.proof_depth != MAXIMUM_PARITY_PRODUCT_PROOF_DEPTH {
            return Err(RecurrenceError::VerificationFailed(
                "invalid parity-product proof bounds".into(),
            ));
        }
        Ok(Some(c.maximum_start_delay))
    };

    /// Terminating three-over-two recognition within the row-hypergeometric route.
    HypergeometricRow(HypergeometricThreeFTwoCertificate) => hypergeometric_row,
        hypergeometric_three_f_two_certificate: HypergeometricThreeFTwoCertificate,
    |_: &HypergeometricThreeFTwoCertificate| Ok(None);
    /// Linear Ma--Wang half-line induction with exact endpoint multiplicity.
    MaWangInterval(MaWangEndpointCertificate) => ma_wang,
        ma_wang_endpoint_certificate: MaWangEndpointCertificate,
    |c: &MaWangEndpointCertificate| {
        if c.maximum_endpoint_hits != ma_wang::MAXIMUM_ENDPOINT_HITS
            || c.maximum_hit_scan != ma_wang::MAXIMUM_HIT_SCAN {
            return Err(RecurrenceError::VerificationFailed(
                "Ma--Wang endpoint search bounds changed".into(),
            ));
        }
        Ok(None)
    };
    /// [`check_iterated_preserver_theorem`]: the recognized step, the
    /// induction start, the degree step and the region (JSON key
    /// `iterated_preserver`).
    IteratedPreserver(IteratedPreserverCertificate) => iterated_preserver,
        iterated_preserver_certificate: IteratedPreserverCertificate,
    |_: &IteratedPreserverCertificate| Ok(None);
    /// [`check_rational_pf_riordan_theorem`]: exact generating functions and PF evidence.
    RationalPfRiordan(Box<RationalPfRiordanCertificate>) => rational_pf_riordan,
        rational_pf_riordan_certificate: RationalPfRiordanCertificate,
    |_: &RationalPfRiordanCertificate| Ok(None);
    /// Shared reversal transform and a proved theorem on the transformed family.
    DegreeLawReversal(Box<DegreeLawReversalCertificate>) => degree_law_reversal,
        degree_law_reversal_certificate: DegreeLawReversalCertificate,
    |c: &DegreeLawReversalCertificate| {
        if c.maximum_start_delay > index_section::MAXIMUM_PARENT_START_DELAY {
            return Err(RecurrenceError::VerificationFailed(
                "reversal start-delay bound exceeds 16".into(),
            ));
        }
        Ok(Some(c.maximum_start_delay))
    };
    /// [`check_variable_delay_theorem`]: the delay and the seed rows as exact
    /// steps of the window (JSON key `variable_delay`).
    VariableDelay(VariableDelayCertificate) => variable_delay,
        variable_delay_certificate: VariableDelayCertificate,
    |_: &VariableDelayCertificate| Ok(None);
    /// Seeded half-step lag seeds and window width.
    HalfStepLag(HalfStepLagCertificate) => half_step_lag,
        half_step_lag_certificate: HalfStepLagCertificate,
    |_: &HalfStepLagCertificate| Ok(None);
    /// [`check_residue_class_subsequence_theorem`]: the period and the class
    /// families with their theorem reports (JSON key `residue_class_subsequences`).
    ResidueClassSubsequences(ResidueClassCertificate) => residue_class,
        residue_class_certificate: ResidueClassCertificate,
    |c: &ResidueClassCertificate| {
        if c.class_maximum_start_delay > residue_class::MAXIMUM_CLASS_START_DELAY {
            return Err(RecurrenceError::VerificationFailed(format!(
                "the class start-delay bound exceeds {}",
                residue_class::MAXIMUM_CLASS_START_DELAY
            )));
        }
        Ok(Some(c.class_maximum_start_delay))
    };
    /// [`check_index_section_lift_theorem`]: the period, the transform, the
    /// parent family and its theorem reports (JSON key `index_section_lift`).
    IndexSectionLift(IndexSectionCertificate) => index_section,
        index_section_certificate: IndexSectionCertificate,
    |c: &IndexSectionCertificate| {
        if c.parent_maximum_start_delay > index_section::MAXIMUM_PARENT_START_DELAY {
            return Err(RecurrenceError::VerificationFailed(format!(
                "the parent start-delay bound exceeds {}",
                index_section::MAXIMUM_PARENT_START_DELAY
            )));
        }
        Ok(Some(c.parent_maximum_start_delay))
    };
    /// [`check_factor_gauge_theorem`]: the gauge factor, the scalar
    /// multipliers, the common factor, the residual window and its
    /// coefficient polynomials (JSON key `factor_gauge`).
    FactorGauge(FactorGaugeCertificate) => factor_gauge,
        factor_gauge_certificate: FactorGaugeCertificate,
    |_: &FactorGaugeCertificate| Ok(None);
    /// [`check_residue_cone_theorem`]: the exact feasibility polynomial.
    ResidueCone(ResidueConeCertificate) => residue_cone,
        residue_cone_certificate: ResidueConeCertificate,
    |_: &ResidueConeCertificate| Ok(None);
    /// [`check_auxiliary_interlacing_theorem`] and its reconstructed auxiliary data.
    AuxiliaryInterlacing(AuxiliaryInterlacingCertificate) => auxiliary_interlacing,
        auxiliary_interlacing_certificate: AuxiliaryInterlacingCertificate,
    |_: &AuxiliaryInterlacingCertificate| Ok(None);
    /// [`check_lag_two_euler_theorem`]: normalized operators and exact seed steps.
    LagTwoEuler(LagTwoEulerCertificate) => lag_two_euler,
        lag_two_euler_certificate: LagTwoEulerCertificate,
    |_: &LagTwoEulerCertificate| Ok(None);
    /// [`check_binomial_perturbed_euler_orbit_theorem`]: parameters, exact
    /// coordinate transport and canonical seeds.
    BinomialPerturbedEulerOrbit(BinomialPerturbedEulerOrbitCertificate) => binomial_perturbed_euler_orbit,
        binomial_perturbed_euler_orbit_certificate: BinomialPerturbedEulerOrbitCertificate,
    |_: &BinomialPerturbedEulerOrbitCertificate| Ok(None);
}
