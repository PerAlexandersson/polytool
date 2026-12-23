//! Recover a simpler interlacing family, certify the identity with the
//! supplied rows and transfer the conclusion. See doc/auxiliary-interlacing.md.

use super::*;

mod binomial_cube;
mod diagonal_stirling;
mod finite_symbol;
mod gamma;
mod hermite;
mod matchings;
mod narayana_difference;
mod parity_euler;
mod periodic_chebyshev;
mod perturbed;
mod perturbed_cosine;
mod primitive;
mod quadratic;
mod rational;
mod rna;
mod schroeder;
mod substitution;

theorem_entry_point! {
/// Recover an auxiliary family by integration, a generating function,
/// a Hermite square or a four-state recurrence for graph matchings.
/// The certificate includes the auxiliary data found from coefficients or
/// seeds. Replay also checks the operator identity over the entire rule range.
/// See doc/auxiliary-interlacing.md for the criteria and search limits.
///
/// # Errors
///
/// Invalid recurrence records or seed normalization.
check_auxiliary_interlacing_theorem, AuxiliaryInterlacing
}

pub(super) const ROUTE: RoutePolicy = RoutePolicy {
    certificate_name: Some("auxiliary interlacing"),
    discovery: DiscoveryPolicy::WhenApplicable,
    parent: ParentPolicy {
        stage: ParentStage::WhileUnproved,
        region: ParentRegion::Unrestricted,
        record_only_if_applicable: true,
    },
    ..RoutePolicy::direct(
        "Auxiliary interlacing sequences (doc/auxiliary-interlacing.md)",
        check,
    )
};

/// Exact data of a recovered auxiliary sequence. Rationals are strings.
/// Coefficients in a row or affine pair are in ascending order.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "method", rename_all = "snake_case", deny_unknown_fields)]
pub enum AuxiliaryInterlacingCertificate {
    /// Signed diagonals of a rising factorial triangle.
    DiagonalStirling {
        /// Degree of the first polynomial.
        first_degree: usize,
        /// First factor b in the rising factorial.
        parameter: String,
        /// Multiplier of the first row.
        scale: String,
        /// Positive scale of x.
        argument_scale: String,
        /// Geometric ratio between row multipliers.
        row_ratio: String,
    },
    /// A weighted difference of even binomial sections and geometric sums.
    PerturbedCosine {
        /// Degree of the first polynomial.
        first_degree: usize,
        /// Constant term of the affine weight.
        intercept: String,
        /// Slope of the affine weight.
        slope: String,
        /// Multiplier of the first row.
        scale: String,
        /// Positive scale of x.
        argument_scale: String,
        /// Geometric ratio between row multipliers.
        row_ratio: String,
    },
    /// A weighted difference of successive Narayana polynomials.
    NarayanaDifference {
        /// Degree of the first polynomial.
        first_degree: usize,
        /// Positive multiplier of the higher Narayana polynomial.
        multiplier: String,
        /// Multiplier of the first row.
        scale: String,
        /// Positive scale of x.
        argument_scale: String,
        /// Geometric ratio between row multipliers.
        row_ratio: String,
    },
    /// Apply a fixed polynomial in the derivative to monomials, or evaluate at one.
    FiniteSymbol {
        /// Order of the first normalized row.
        first_order: usize,
        /// Evaluate the image at one.
        scalar: bool,
        /// Coefficients in the divided power basis, in ascending order.
        coefficients: Vec<String>,
        /// Geometric ratio between row multipliers.
        row_ratio: String,
    },
    /// RNA rows from two Fibonacci coefficient arrays.
    Rna {
        /// Order of the first normalized row.
        first_order: usize,
        /// Multiplier of the first row.
        scale: String,
        /// Positive scale of x.
        argument_scale: String,
        /// Geometric ratio between row multipliers.
        row_ratio: String,
    },
    /// Two combinations of consecutive scaled Chebyshev polynomials.
    PeriodicChebyshev {
        /// Degree of the first polynomial.
        first_degree: usize,
        /// One scalar for each parity, starting with the first row.
        scale: [String; 2],
        /// Translation of the argument.
        origin: String,
        /// Positive coefficient in the monic Chebyshev recurrence.
        beta: String,
        /// Multipliers of the preceding polynomial, in parity order.
        correction: [String; 2],
        /// Multiplier of each two-step shift.
        row_ratio: String,
    },
    /// Binomial cubes with a quadratic weight or a correction at the endpoints.
    BinomialCube {
        /// Degree of the first polynomial.
        first_degree: usize,
        /// Weight of the quadratic term.
        beta: String,
        /// Replace the endpoints by one instead of adding the base row.
        endpoints: bool,
        /// Multiplier of the first row.
        scale: String,
        /// Positive scale of x.
        argument_scale: String,
        /// Geometric ratio between row multipliers.
        row_ratio: String,
    },
    /// Schroeder rows and differences of sums of Narayana rows.
    SchroederNarayana {
        /// One of P, Q or G as in doc/schroeder-narayana.md.
        family: String,
        /// Order of the first normalized row.
        first_order: usize,
        /// Added constant for P and Q, zero for G.
        alpha: String,
        /// Multiplier of the first row.
        scale: String,
        /// Positive scale of x.
        argument_scale: String,
        /// Geometric ratio between row multipliers.
        row_ratio: String,
    },
    /// Eulerian recurrence with different even and odd steps.
    ParityEuler {
        /// Order of the first normalized row.
        first_order: usize,
        /// Shift a of the odd step, in (0,1].
        parameter: String,
        /// Multiplier of the first row.
        scale: String,
        /// Positive scale of x.
        argument_scale: String,
        /// Geometric ratio between row multipliers.
        row_ratio: String,
    },
    /// Weighted matching polynomials with two distinguished terminals.
    Matchings {
        /// Bits 0 and 1 mark the initial isolated vertices.
        initial_mask: usize,
        /// One or two new vertices per step, in slots 2 and possibly 3.
        new_vertices: usize,
        /// Bits in order (0,2), (1,2), (0,3), (1,3), (2,3) specify edges.
        edge_mask: usize,
        /// The two slots retained as terminals at the next step.
        terminals: [usize; 2],
        /// Positive weight of each edge.
        weight: String,
        /// Nonzero common multiplier of the rows.
        scale: String,
    },
    /// Gamma coefficients with a signed binomial sum.
    SignedBinomial {
        /// Positive rescaling of the argument.
        argument_scale: String,
        /// Nonzero common multiplier of the rows.
        scale: String,
        /// Degree of the first row.
        first_degree: usize,
        /// Magnitude of the negative weight in the sum.
        weight: String,
    },
    /// A gamma expansion from a coefficientwise product with a binomial row.
    GammaIdentity {
        /// Positive rescaling of the argument.
        argument_scale: String,
        /// Nonzero common multiplier of the rows.
        scale: String,
        /// Degree of the first row.
        first_degree: usize,
        /// Shift of the upper binomial index.
        shift: usize,
    },
    /// Recover the integration constant and prove interlacing by differentiation.
    Primitive {
        /// The entire first primitive, including the recovered constant.
        initial: Vec<String>,
    },
    /// F=1+AzF+cxz²F², G=F/(1+BzF). The input rows are multiples of
    /// consecutive coefficients of G starting at the first seed degree.
    Quadratic {
        /// Affine A in the equation of F.
        a: [String; 2],
        /// Affine B in the transformation of F.
        b: [String; 2],
        /// Positive coefficient c.
        c: String,
        /// Same nonzero multiplier for every row of G.
        scale: String,
        /// Degree of the first supplied row.
        first_degree: usize,
    },
    /// Even binomial sections with the constant term removed, divided by cx.
    EvenBinomialTail {
        /// Positive argument scale.
        c: String,
        /// Nonzero common multiplier.
        scale: String,
    },
    /// A level set of 2 T_n(1 + cx/2).
    ChebyshevLevel {
        /// Positive argument scale.
        c: String,
        /// Subtracted constant strictly between -2 and 2.
        level: String,
        /// Nonzero common multiplier.
        scale: String,
    },
    /// Even binomial sections with a correction proportional to n cx (1+cx)^(n-2).
    PerturbedEvenSection {
        /// Positive argument scale.
        c: String,
        /// Subtracted multiple of the correction, of modulus at most two.
        lambda: String,
        /// Nonzero common multiplier.
        scale: String,
    },
    /// Shifted Legendre polynomials with an integral correction.
    PerturbedLegendre {
        /// Positive argument scale.
        c: String,
        /// Subtracted multiple of the correction, at most one.
        lambda: String,
        /// Nonzero common multiplier.
        scale: String,
    },
    /// Gamma polynomials evaluated at L(1-L), with an extra factor L.
    EulerianGamma {
        /// Constant and linear coefficients of L.
        linear: [String; 2],
        /// Nonzero scalar at each step.
        ratio: String,
    },
    /// A real part of a complex power for each parity.
    ConjugatePowers {
        /// Real translation of the argument.
        origin: String,
        /// Positive square of the imaginary part.
        square: String,
        /// Nonzero scalar at each two-step transition.
        ratio: String,
    },
    /// A shifted square in the variable x-origin.
    HermiteSquare {
        /// Location of the possible simple endpoint root.
        origin: String,
        /// Coefficient multiplying (x-origin) times the previous row.
        slope: String,
        /// Minus half the derivative multiplier after dividing out x-origin.
        parameter: String,
    },
}

struct Proof {
    certificate: AuxiliaryInterlacingCertificate,
    hypotheses: Vec<LiftHypothesis>,
    normal_form: String,
    conclusion: RealRootednessTheoremConclusion,
}

fn int(i: usize) -> Q {
    Q::from_integer(BigInt::from(i))
}

fn recognize(rule: &Recurrence, first: usize, seeds: &[Vec<Q>]) -> Option<Proof> {
    let shape = recurrence_shape(rule).ok()?;
    if shape
        .terms
        .keys()
        .any(|&(lag, _)| lag == 0 || lag > seeds.len())
    {
        return None;
    }
    if let Some(pair) = seeds.get(..2) {
        if let Some(mut proof) = primitive::recognize(&shape, first, pair)
            .or_else(|| hermite::recognize(&shape, first, pair))
        {
            // The CLI may include a reindexed combinatorial prefix. An
            // identity for the first two seeds must also agree with every
            // prescribed row between those seeds and the rule range.
            if seeds.len() == 2 {
                return Some(proof);
            }
            if rule
                .generate_rows_rational(pair, first, seeds.len())
                .ok()
                .as_deref()
                == Some(seeds)
            {
                proof.hypotheses.push(exact_hypothesis(
                    "additional_seeds",
                    "all additional seeds satisfy the recovered recurrence",
                    Ok(format!("verified {} further rows exactly", seeds.len() - 2)),
                ));
                return Some(proof);
            }
        }
    }
    if let Some(proof) = binomial_cube::recognize(&shape, rule, first, seeds) {
        return Some(proof);
    }
    if let Some(proof) = periodic_chebyshev::recognize(&shape, rule, first, seeds) {
        return Some(proof);
    }
    if let Some(proof) = perturbed_cosine::recognize(&shape, rule, first, seeds) {
        return Some(proof);
    }
    if let Some(proof) = diagonal_stirling::recognize(&shape, rule, first, seeds) {
        return Some(proof);
    }
    if let Some(proof) = rational::recognize(&shape, rule, first, seeds) {
        return Some(proof);
    }
    if let Some(proof) = matchings::recognize(&shape, rule, first, seeds) {
        return Some(proof);
    }
    // Bound the degree and number of differentiations in the shared
    // bivariate generating function check.
    if shape.terms.is_empty()
        || shape.terms.len() > 32
        || shape.denominator.len() > 5
        || shape.terms.iter().any(|(&(lag, order), poly)| {
            lag > 8 || order > 4 || order + poly.len() > 5 || x_width(poly) > 9
        })
    {
        return None;
    }
    substitution::recognize(&shape, rule, first, seeds)
        .or_else(|| quadratic::recognize(&shape, rule, first, seeds))
        .or_else(|| perturbed::recognize(&shape, rule, first, seeds))
        .or_else(|| gamma::recognize(&shape, rule, first, seeds))
        .or_else(|| narayana_difference::recognize(&shape, rule, first, seeds))
        .or_else(|| finite_symbol::recognize(&shape, rule, first, seeds))
        .or_else(|| rna::recognize(&shape, rule, first, seeds))
        .or_else(|| schroeder::recognize(&shape, rule, first, seeds))
        .or_else(|| parity_euler::recognize(&shape, rule, first, seeds))
}

pub(super) fn verify_certificate_in_report(
    certificate: &AuxiliaryInterlacingCertificate,
    report: &RealRootednessTheoremReport,
) -> Result<(), RecurrenceError> {
    let (rule, first, seeds) = report.recurrence.to_recurrence_parts()?;
    let (rule, _) = rule_with_x_free_left_hand_factor(&rule)?;
    if !recognize(&rule, first, &seeds).is_some_and(|proof| {
        proof.certificate == *certificate
            && (!report.is_proved()
                || proof
                    .hypotheses
                    .iter()
                    .all(|h| h.status == LiftHypothesisStatus::Verified))
    }) {
        return Err(RecurrenceError::VerificationFailed(
            "invalid auxiliary interlacing certificate".into(),
        ));
    }
    Ok(())
}

fn check(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Result<RealRootednessTheoremReport, RecurrenceError> {
    let mut report = RealRootednessTheoremReport::new(
        RealRootednessTheorem::AuxiliaryInterlacing,
        rule,
        first,
        seeds,
        options,
    );
    let Some(proof) = recognize(rule, first, seeds) else {
        return Ok(
            report.not_applicable("no supported auxiliary sequence with a certified identity")
        );
    };
    report.normal_form = proof.normal_form;
    report.certificate = Some(RouteCertificate::AuxiliaryInterlacing(proof.certificate));
    report.hypotheses = proof.hypotheses;
    if let Some(requested) = &options.root_region {
        if !proof
            .conclusion
            .root_region
            .as_ref()
            .and_then(|r| r.at(0).ok())
            .is_some_and(|r| requested_region_contains(requested, &r))
        {
            report.hypotheses.push(unresolved_hypothesis(
                "requested_root_region",
                "the requested region contains the certified ray",
                "the auxiliary theorem gives no smaller region".into(),
            ));
        }
    }
    Ok(report.finish(proof.conclusion))
}
