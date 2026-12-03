//! Dispatch: exact prepasses and structural decisions first, then the
//! smallest applicable formula.

use super::bivariate::{self as bv, Pencil};
use super::compile;
use super::constant_term_cubic::{
    classify_constant_term_cubic, ConstantTermCubicClassification, ConstantTermCubicWitness,
};
use super::degree_gap::{
    degree_gap_certificate, even_gap_witness, DegreeGapCertificate, EvenGapWitness,
};
use super::fixed::{fixed_polynomial_dominance, largest_real_root, FixedPolynomialDominance};
use super::level_interval::real_rooted_level_interval;
use super::reciprocal::{reciprocal_parameter_certificate, ReciprocalParameterCertificate};
use super::trinomial::{rotational_order, trinomial_certificate, TrinomialCertificate};
use super::univariate as u;
use super::CharacteristicPolynomial;
use crate::parametric::{ConstructionError, ConstructionLimits, RealQuery};
use crate::{BigRational as Q, GaussianRational as G};
use num_traits::Zero;

/// Which compiler to use once no exact shortcut applies.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DominanceCompiler {
    /// Structural decisions, then pencil, quadratic or first-order formulas.
    #[default]
    Automatic,
    /// The general radial reference formula in `(a, y, R)` (prepasses still run).
    Radial,
    /// The first-order formula with marker and discriminant fallback.
    FirstOrder,
}

/// Options of [`analyze_dominance`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DominanceOptions {
    /// Compiler selection.
    pub compiler: DominanceCompiler,
    /// Symbolic size limits.
    pub limits: ConstructionLimits,
}

/// One exact reduction applied before compiling.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DominanceReduction {
    /// `P = t^q Q`: positive-radius roots are those of `Q`.
    RemovedStructuralZeroRoots {
        /// The order `q`.
        order: usize,
    },
    /// `Q = P / gcd(P, P_t)` and marker `V`; repeated roots of `P` are repeated
    /// roots of `Q` or roots of `V`.
    SquarefreeSupport {
        /// Degree in `t` of the support.
        support_degree: usize,
        /// Degree in `t` of the marker (zero when `P` is generically squarefree).
        marker_degree: usize,
    },
    /// `P = A − φ(x)B`.
    RecognizedPencil(Pencil),
    /// `P = G(t)·P₁(x, t)` with a fixed factor `G` of positive degree.
    FixedFactor {
        /// Monic `G`, ascending.
        factor: Vec<Q>,
        /// `Σ m_ν²` over the dominant roots of `G` (one: unique and simple).
        dominant_multiplicity: usize,
    },
    /// The first-order formula needs the radial fallback at nonreal zeros of
    /// this discriminant `Δ(x)`.
    DiscriminantFallback {
        /// `Δ(x) = Res_t(Q, Q_t)`, ascending in `x`.
        discriminant: Vec<Q>,
    },
}

/// Why some nonreal parameter fails unique simple dominance.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DominanceFailureEvidence {
    /// `P = t^d` with `d ≥ 2`: every parameter, e.g. `x = i`, has only the
    /// root zero, of multiplicity `d`.
    AllRootsZeroIdentically,
    /// All roots vanish at the nonreal roots of this common factor of the
    /// lower coefficients (a nonzero polynomial in `x` with a nonreal root).
    AllRootsZeroAt {
        /// Monic gcd of `c_0, …, c_{d−1}`.
        common_factor: Vec<Q>,
    },
    /// Every root of `P` is generically repeated (`V = Q`), so every
    /// parameter, e.g. `x = i`, has a repeated dominant root.
    EveryRootRepeated,
    /// The nonzero characteristic exponents have a common divisor greater
    /// than one. At every parameter, including `x = i`, the roots contain
    /// equal-modulus rotational orbits (or all roots vanish).
    RotationalSymmetry {
        /// Gcd of the exponents after structural zero roots are removed.
        exponent_gcd: usize,
    },
    /// A trinomial is a nonzero root scaling of a real reference polynomial
    /// with a distinct conjugate dominant pair at the recorded parameters.
    Trinomial(Box<TrinomialCertificate>),
    /// Reciprocal parameter and uniform characteristic-root scaling reveal
    /// a composed pencil covered by the degree-gap theorem.
    ReciprocalParameter(Box<ReciprocalParameterCertificate>),
    /// `P` does not depend on `x` and itself fails unique simple dominance.
    FixedPolynomial(FixedPolynomialDominance),
    /// Degree-gap theorem: ties at unbounded nonreal parameters (existential).
    DegreeGap(Box<DegreeGapCertificate>),
    /// Even degree gap: an explicit algebraic parameter with a conjugate tie.
    EvenDegreeGap(Box<EvenGapWitness>),
    /// The fixed factor `G` has two or more dominant roots and every root of
    /// the moving factor `P₁` vanishes at the nonreal roots of `common_factor`.
    FixedFactorTieWhereMovingRootsVanish {
        /// Monic gcd of the lower coefficients of `P₁`.
        common_factor: Vec<Q>,
    },
    /// Constant-term cubic classification with an explicit witness for the
    /// normalized family `t³ + αt² + βt + γ − x'`, where `x' = scale·x`.
    ConstantTermCubic {
        /// Witness for the normalized parameter `x'`.
        witness: Box<ConstantTermCubicWitness>,
        /// The real factor `φ₁` with `x' = φ₁·x`.
        scale: Q,
    },
}

/// Why every nonreal parameter has a unique simple dominant root.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DominanceUniquenessReason {
    /// The positive-radius part has degree at most one and the zero-radius
    /// prepass found no nonreal parameter with all roots zero.
    DegreeAtMostOne,
    /// `P` does not depend on `x` and has a unique simple dominant root.
    FixedPolynomial(FixedPolynomialDominance),
    /// The constant-term cubic classification.
    ConstantTermCubic,
}

/// Formula route that produced a query.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DominanceRoute {
    /// General radial reference in `(a, y, R)`.
    Radial,
    /// First-order chains in `(a, y, R)`, possibly with the discriminant branch.
    FirstOrder,
    /// Quadratic equal-modulus criterion in `(a, y)`.
    Quadratic,
    /// Coprime pencil in `(u, Y)` of a dominant root `w = u + i√Y`.
    Pencil,
}

/// An existential formula equivalent to a nonreal dominance failure (given
/// the reductions), to be decided by a solver.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DominanceFormula {
    /// Compiler route.
    pub route: DominanceRoute,
    /// The query.
    pub query: RealQuery,
    /// The recognized pencil `A − φ(x)B` (of the moving factor), present
    /// exactly for [`DominanceRoute::Pencil`]. Model replay uses it to
    /// reconstruct the level `φ(x) = A(w)/B(w)`.
    pub pencil: Option<Pencil>,
}

impl DominanceFormula {
    /// How a satisfying assignment translates into a parameter.
    pub fn model_meaning(&self) -> &'static str {
        match self.route {
            DominanceRoute::Radial | DominanceRoute::FirstOrder | DominanceRoute::Quadratic => {
                "x = a + i*sqrt(y); R is the squared dominant modulus (absent for the quadratic route)"
            }
            DominanceRoute::Pencil => {
                "w = u + i*sqrt(Y) is a dominant root; x is a nonreal solution of phi(x) = A(w)/B(w)"
            }
        }
    }
}

/// Result of [`analyze_dominance`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DominanceOutcome {
    /// Exactly decided: some nonreal parameter has two or more dominant roots
    /// counted with multiplicity.
    NonrealDominanceFailure(DominanceFailureEvidence),
    /// Exactly decided: every nonreal parameter has a unique simple dominant root.
    UniqueSimpleDominantRoot(DominanceUniquenessReason),
    /// Reduced to an existential real formula (satisfiable iff failure).
    RequiresSolver(DominanceFormula),
}

/// Reductions and outcome.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DominanceAnalysis {
    /// Exact reductions, in order.
    pub reductions: Vec<DominanceReduction>,
    /// The decision or the compiled formula.
    pub outcome: DominanceOutcome,
}

/// Decide or compile the nonreal dominance question for `P(x, t)`.
///
/// Order: degree one; `P = t^d`; zero-radius prepass (all roots vanish at a
/// nonreal parameter); removal of structural zero roots; parameter-free
/// input; rotational and trinomial prepasses; squarefree support and marker;
/// pencil recognition with the
/// degree-gap theorem, the constant-term cubic classification and the
/// coprime pencil compiler; reciprocal parameter with a transformed
/// degree-gap certificate; the quadratic criterion; the first-order
/// compiler. [`DominanceCompiler::Radial`] and
/// [`DominanceCompiler::FirstOrder`] skip the structural and pencil steps.
pub fn analyze_dominance(
    polynomial: &CharacteristicPolynomial,
    options: &DominanceOptions,
    expired: &dyn Fn() -> bool,
) -> Result<DominanceAnalysis, ConstructionError> {
    use DominanceOutcome::*;
    let mut reductions = Vec::new();
    let finish = |reductions, outcome| {
        Ok(DominanceAnalysis {
            reductions,
            outcome,
        })
    };
    let p = polynomial.t_coefficients();
    let d = polynomial.degree();
    if d == 1 {
        return finish(
            reductions,
            UniqueSimpleDominantRoot(DominanceUniquenessReason::DegreeAtMostOne),
        );
    }
    // Zero-radius prepass.
    let lower = bv::content(&p[..d]);
    if lower.is_empty() {
        return finish(
            reductions,
            NonrealDominanceFailure(DominanceFailureEvidence::AllRootsZeroIdentically),
        );
    }
    if u::has_nonreal_root(&lower) {
        return finish(
            reductions,
            NonrealDominanceFailure(DominanceFailureEvidence::AllRootsZeroAt {
                common_factor: lower,
            }),
        );
    }
    let order = polynomial.structural_zero_order();
    let reduced = polynomial.without_structural_zero_roots();
    if order > 0 {
        reductions.push(DominanceReduction::RemovedStructuralZeroRoots { order });
    }
    let q = reduced.t_coefficients().to_vec();
    let e = reduced.degree();
    if e <= 1 {
        return finish(
            reductions,
            UniqueSimpleDominantRoot(DominanceUniquenessReason::DegreeAtMostOne),
        );
    }
    if reduced.is_constant_in_x() {
        let coefficients: Vec<G> = q
            .iter()
            .map(|c| G::from(c.first().cloned().unwrap_or_else(Q::zero)))
            .collect();
        let dominance = fixed_polynomial_dominance(&coefficients).expect("positive degree");
        return finish(
            reductions,
            if dominance.has_unique_simple_dominant_root() {
                UniqueSimpleDominantRoot(DominanceUniquenessReason::FixedPolynomial(dominance))
            } else {
                NonrealDominanceFailure(DominanceFailureEvidence::FixedPolynomial(dominance))
            },
        );
    }
    if options.compiler == DominanceCompiler::Radial {
        let query = compile::radial_query(&q, &options.limits, expired)?;
        return finish(
            reductions,
            RequiresSolver(DominanceFormula {
                route: DominanceRoute::Radial,
                query,
                pencil: None,
            }),
        );
    }
    if options.compiler == DominanceCompiler::Automatic {
        if expired() {
            return Err(ConstructionError::TimeLimitExceeded);
        }
        let exponent_gcd = rotational_order(&reduced);
        if exponent_gcd > 1 {
            return finish(
                reductions,
                NonrealDominanceFailure(DominanceFailureEvidence::RotationalSymmetry {
                    exponent_gcd,
                }),
            );
        }
        if let Some(certificate) = trinomial_certificate(&reduced, &options.limits, expired)? {
            return finish(
                reductions,
                NonrealDominanceFailure(DominanceFailureEvidence::Trinomial(Box::new(certificate))),
            );
        }
    }
    let (support, marker) = bv::squarefree_support_and_marker(&q);
    let support_degree = bv::t_degree(&support).unwrap_or(0);
    let marker_degree = bv::t_degree(&marker).unwrap_or(0);
    if marker_degree > 0 {
        reductions.push(DominanceReduction::SquarefreeSupport {
            support_degree,
            marker_degree,
        });
        if marker == support {
            return finish(
                reductions,
                NonrealDominanceFailure(DominanceFailureEvidence::EveryRootRepeated),
            );
        }
    }
    if options.compiler == DominanceCompiler::Automatic {
        if let Some(pencil) = bv::recognize_pencil(&q) {
            reductions.push(DominanceReduction::RecognizedPencil(pencil.clone()));
            if let Ok(witness) = even_gap_witness(&pencil.a, &pencil.b, &pencil.phi) {
                return finish(
                    reductions,
                    NonrealDominanceFailure(DominanceFailureEvidence::EvenDegreeGap(Box::new(
                        witness,
                    ))),
                );
            }
            if let Ok(certificate) = degree_gap_certificate(&pencil.a, &pencil.b, &pencil.phi) {
                return finish(
                    reductions,
                    NonrealDominanceFailure(DominanceFailureEvidence::DegreeGap(Box::new(
                        certificate,
                    ))),
                );
            }
            let coprime = u::degree(&u::gcd(&pencil.a, &pencil.b)) == Some(0);
            if coprime {
                if let Some(outcome) = constant_term_cubic(&pencil) {
                    return finish(reductions, outcome);
                }
                let interval = real_rooted_level_interval(&pencil.phi);
                let query = compile::pencil_query(&pencil, &interval, &options.limits, expired)?;
                return finish(
                    reductions,
                    RequiresSolver(DominanceFormula {
                        route: DominanceRoute::Pencil,
                        query,
                        pencil: Some(pencil),
                    }),
                );
            }
        }
        if let Some(certificate) =
            reciprocal_parameter_certificate(&reduced, &options.limits, expired)?
        {
            return finish(
                reductions,
                NonrealDominanceFailure(DominanceFailureEvidence::ReciprocalParameter(Box::new(
                    certificate,
                ))),
            );
        }
        let factor = bv::fixed_factor(&q);
        if u::degree(&factor).unwrap_or(0) > 0 {
            let moving = bv::divide_by_fixed_factor(&q, &factor);
            let gaussian: Vec<G> = factor.iter().cloned().map(G::from).collect();
            let dominance = fixed_polynomial_dominance(&gaussian).expect("positive degree");
            reductions.push(DominanceReduction::FixedFactor {
                factor: factor.clone(),
                dominant_multiplicity: dominance.dominant_multiplicity,
            });
            let fails_alone = !dominance.has_unique_simple_dominant_root();
            let moving_degree = bv::t_degree(&moving).unwrap_or(0);
            if fails_alone && moving_degree > 0 {
                let lower = bv::content(&moving[..moving_degree]);
                if lower.is_empty() || u::has_nonreal_root(&lower) {
                    return finish(
                        reductions,
                        NonrealDominanceFailure(
                            DominanceFailureEvidence::FixedFactorTieWhereMovingRootsVanish {
                                common_factor: lower,
                            },
                        ),
                    );
                }
            }
            let fixed = compile::FixedFactorData {
                dominant_modulus_squared: largest_real_root(&dominance.conjugate_product)
                    .expect("the squared dominant modulus is a real root"),
                fails_alone,
            };
            let pencil =
                bv::recognize_pencil(&moving).filter(|p| u::degree(&u::gcd(&p.a, &p.b)) == Some(0));
            let formula = match pencil {
                Some(pencil) => {
                    let interval = real_rooted_level_interval(&pencil.phi);
                    reductions.push(DominanceReduction::RecognizedPencil(pencil.clone()));
                    DominanceFormula {
                        route: DominanceRoute::Pencil,
                        query: compile::fixed_factor_pencil_query(
                            &pencil,
                            &interval,
                            &fixed,
                            &options.limits,
                            expired,
                        )?,
                        pencil: Some(pencil),
                    }
                }
                None => DominanceFormula {
                    route: DominanceRoute::Radial,
                    query: compile::fixed_factor_radial_query(
                        &moving,
                        &fixed,
                        &options.limits,
                        expired,
                    )?,
                    pencil: None,
                },
            };
            return finish(reductions, RequiresSolver(formula));
        }
        if e == 2 {
            return finish(
                reductions,
                RequiresSolver(DominanceFormula {
                    route: DominanceRoute::Quadratic,
                    query: compile::quadratic_query(&q),
                    pencil: None,
                }),
            );
        }
    }
    let (query, fallback) =
        compile::first_order_query(&support, &marker, &options.limits, expired)?;
    if fallback {
        reductions.push(DominanceReduction::DiscriminantFallback {
            discriminant: bv::discriminant_in_x(&support),
        });
    }
    finish(
        reductions,
        RequiresSolver(DominanceFormula {
            route: DominanceRoute::FirstOrder,
            query,
            pencil: None,
        }),
    )
}

/// `t³ + αt² + βt + γ − x` up to a real affine change of `x`.
fn constant_term_cubic(pencil: &Pencil) -> Option<DominanceOutcome> {
    if pencil.a.len() != 4 || pencil.b.len() != 1 || pencil.phi.len() != 2 {
        return None;
    }
    // P = A − φ₁·x·B₀ with B₀ = 1 (monic) and real φ₁ ≠ 0: x' = φ₁x is
    // nonreal iff x is.
    let (gamma, beta, alpha) = (&pencil.a[0], &pencil.a[1], &pencil.a[2]);
    Some(match classify_constant_term_cubic(alpha, beta, gamma) {
        ConstantTermCubicClassification::UniqueSimpleDominantRoot => {
            DominanceOutcome::UniqueSimpleDominantRoot(DominanceUniquenessReason::ConstantTermCubic)
        }
        ConstantTermCubicClassification::NonrealDominantTie(witness) => {
            DominanceOutcome::NonrealDominanceFailure(DominanceFailureEvidence::ConstantTermCubic {
                witness: Box::new(witness),
                scale: pencil.phi[1].clone(),
            })
        }
    })
}
