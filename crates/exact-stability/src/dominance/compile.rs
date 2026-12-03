//! Compilers from a characteristic polynomial to an existential real
//! formula whose satisfiability is the nonreal dominance failure.
//!
//! Variable slots: the general, first-order and quadratic routes use
//! `a = Re x` (slot 0), `y = (Im x)²` (slot 1) and the squared radius `R`
//! (slot 2). The pencil route uses `u = Re w`, `Y = (Im w)²` of a chosen
//! dominant root `w` (slots 0, 1). Slot 3 is the internal perturbation `ε`
//! and never occurs in a finished query.

use super::bivariate::{self as bv, Pencil};
use super::level_interval::{RealAlgebraicNumber, RealLevelInterval};
use super::univariate as u;
use crate::parametric::schur::{first_order_minor_rows, radial_leading_minors, SchurVariables};
use crate::parametric::{
    closed_disk_formula, closed_disk_formula_at, simple_boundary_closed_disk_formula,
    ConstructionError, ConstructionLimits, FormulaBuilder, RealFormula, RealQuery, SignCondition,
    SparseGaussianPolynomial as Gp, SparseIntegerPolynomial as P,
};
use crate::BigRational as Q;
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};

/// Slot of the real part (`a` or `u`).
pub const REAL_PART: usize = 0;
/// Slot of the squared imaginary part (`y` or `Y`).
pub const SQUARED_IMAGINARY_PART: usize = 1;
/// Slot of the squared radius `R`.
pub const SQUARED_RADIUS: usize = 2;
const PERTURBATION: usize = 3;
const SCHUR: SchurVariables = SchurVariables {
    squared_radius: SQUARED_RADIUS,
    perturbation: PERTURBATION,
};
/// Names of the slots in parameter queries.
pub const PARAMETER_NAMES: [&str; 4] = ["a", "y", "R", "eps"];
/// Names of the slots in pencil queries.
pub const PENCIL_NAMES: [&str; 4] = ["u", "Y", "R", "eps"];

/// Common positive denominator of a set of rationals.
fn common_denominator<'a>(values: impl IntoIterator<Item = &'a Q>) -> BigInt {
    values
        .into_iter()
        .fold(BigInt::one(), |d, c| d.lcm(c.denom()))
}

fn integer_polynomial(p: &[Q], scale: &BigInt) -> Vec<BigInt> {
    p.iter()
        .map(|c| (c * Q::from_integer(scale.clone())).to_integer())
        .collect()
}

/// `x = a + i b` with `a`, `b` in slots 0 and 1.
fn parameter_point() -> Gp {
    Gp::new(P::variable(REAL_PART), P::variable(SQUARED_IMAGINARY_PART))
}

/// Coefficients `L·c_j(a + ib)` of `t^j`, integer, for a common positive `L`.
pub fn parameter_coefficients(p: &[Vec<Q>]) -> Vec<Gp> {
    let scale = common_denominator(p.iter().flatten());
    let x = parameter_point();
    p.iter()
        .map(|c| x.evaluate_integer_polynomial(&integer_polynomial(c, &scale)))
        .collect()
}

/// Replace `b²` by `y` in a polynomial even in `b`.
fn even_in_imaginary(p: &P) -> P {
    p.substitute_square(SQUARED_IMAGINARY_PART)
        .expect("real-coefficient input gives polynomials even in the imaginary part")
}

/// Replace `b²` by `y` in `p / b` for `p` odd in `b`.
fn odd_in_imaginary(p: &P) -> P {
    let quotient = p
        .divide_exact(&P::variable(SQUARED_IMAGINARY_PART))
        .expect("odd polynomial is divisible by b");
    even_in_imaginary(&quotient)
}

/// Radial minors `D_k(a, y, R)` of `P(a + i√y, t)`.
pub fn parameter_radial_minors(
    p: &[Vec<Q>],
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<Vec<P>, ConstructionError> {
    Ok(
        radial_leading_minors(&parameter_coefficients(p), SCHUR, limits, expired)?
            .iter()
            .map(even_in_imaginary)
            .collect(),
    )
}

/// Guard `y > 0` (nonreal parameter).
fn nonreal_parameter(builder: &mut FormulaBuilder) -> RealFormula {
    builder.atom(
        &P::variable(SQUARED_IMAGINARY_PART),
        SignCondition::Positive,
    )
}

/// General radial reference:
/// `y > 0 ∧ R ≥ 0 ∧ D_d = ∂_R D_d = 0 ∧ ⋀_k RightPositive(D_k, R)`,
/// conjoined with `extra` guards.
pub fn radial_query(
    p: &[Vec<Q>],
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<RealQuery, ConstructionError> {
    let minors = parameter_radial_minors(p, limits, expired)?;
    let mut builder = FormulaBuilder::new();
    let formula = radial_formula(&mut builder, &minors, None);
    Ok(builder.finish(PARAMETER_NAMES, formula))
}

fn radial_formula(builder: &mut FormulaBuilder, minors: &[P], marker: Option<&P>) -> RealFormula {
    let full = minors.last().expect("positive degree");
    let nonreal = nonreal_parameter(builder);
    let radius = builder.atom(&P::variable(SQUARED_RADIUS), SignCondition::NonNegative);
    let vanishes = builder.atom(full, SignCondition::Zero);
    let double = builder.atom(&full.derivative(SQUARED_RADIUS), SignCondition::Zero);
    let repeated = match marker {
        Some(marker) => {
            let marked = builder.atom(marker, SignCondition::Zero);
            builder.or([double, marked])
        }
        None => double,
    };
    let disk = closed_disk_formula(builder, minors, SQUARED_RADIUS);
    builder.and([nonreal, radius, vanishes, repeated, disk])
}

/// The full conjugate-product polynomial of the marker `V`, or `None` for `V = 1`.
fn marker_product(
    marker: &[Vec<Q>],
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<Option<P>, ConstructionError> {
    if bv::t_degree(marker).unwrap_or(0) == 0 {
        return Ok(None);
    }
    Ok(parameter_radial_minors(marker, limits, expired)?.pop())
}

/// First-order route on the squarefree support `Q` with marker `V`:
///
/// ```text
/// y > 0 ∧ R > 0 ∧ ⋀_k FirstNonzeroPositive(E_{k,0..k}) ∧ E_{e,0} = 0
///       ∧ (E_{e,1} = 0 ∨ M_V(R) = 0)
/// ```
///
/// complete away from the zeros of `Δ = disc_t Q`. When `Δ` has a nonreal
/// root the radial formula restricted to `Δ(a + i√y) = 0` is added as a
/// second branch. The zero-radius case is decided separately.
pub fn first_order_query(
    support: &[Vec<Q>],
    marker: &[Vec<Q>],
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<(RealQuery, bool), ConstructionError> {
    let rows: Vec<Vec<P>> =
        first_order_minor_rows(&parameter_coefficients(support), SCHUR, limits, expired)?
            .iter()
            .map(|row| row.iter().map(even_in_imaginary).collect())
            .collect();
    let marker_polynomial = marker_product(marker, limits, expired)?;
    let mut builder = FormulaBuilder::new();
    let nonreal = nonreal_parameter(&mut builder);
    let radius = builder.atom(&P::variable(SQUARED_RADIUS), SignCondition::Positive);
    let last = rows.last().expect("positive degree");
    let vanishes = builder.atom(&last[0], SignCondition::Zero);
    let double = builder.atom(&last[1], SignCondition::Zero);
    let repeated = match &marker_polynomial {
        Some(m) => {
            let marked = builder.atom(m, SignCondition::Zero);
            builder.or([double, marked])
        }
        None => double,
    };
    let disk = simple_boundary_closed_disk_formula(&mut builder, &rows);
    let first_order = builder.and([nonreal, radius, vanishes, repeated, disk]);
    let discriminant = bv::discriminant_in_x(support);
    let fallback_needed = u::has_nonreal_root(&discriminant);
    let formula = if fallback_needed {
        let minors = parameter_radial_minors(support, limits, expired)?;
        let radial = radial_formula(&mut builder, &minors, marker_polynomial.as_ref());
        let scale = common_denominator(&discriminant);
        let value = parameter_point()
            .evaluate_integer_polynomial(&integer_polynomial(&discriminant, &scale));
        let real = builder.atom(&even_in_imaginary(&value.real), SignCondition::Zero);
        let imaginary = builder.atom(&odd_in_imaginary(&value.imaginary), SignCondition::Zero);
        let at_discriminant_zero = builder.and([radial, real, imaginary]);
        builder.or([first_order, at_discriminant_zero])
    } else {
        first_order
    };
    Ok((builder.finish(PARAMETER_NAMES, formula), fallback_needed))
}

/// Quadratic route for `t² + Bt + C`: nonzero `C` and
/// `B²/C ∈ [0, 4]` (equal moduli), as
/// `y > 0 ∧ |C|² > 0 ∧ Im(B² conj C)/b = 0 ∧ 0 ≤ Re(B² conj C) ≤ 4|C|²`.
pub fn quadratic_query(p: &[Vec<Q>]) -> RealQuery {
    let coefficients = parameter_coefficients(p);
    let (c, b) = (&coefficients[0], &coefficients[1]);
    let h = c.norm_squared();
    let w = b.multiply(b).multiply(&c.conjugate());
    // Monic up to the scale L: the ratio B²/(AC) is scale-free with A = L.
    let leading = coefficients[2].real.clone();
    let mut builder = FormulaBuilder::new();
    let nonreal = nonreal_parameter(&mut builder);
    let h_even = even_in_imaginary(&h);
    let nonzero = builder.atom(&h_even, SignCondition::Positive);
    let real_ratio = builder.atom(&odd_in_imaginary(&w.imaginary), SignCondition::Zero);
    // U ≥ 0 and U ≤ 4·A·H with A = L > 0 (B² conj(AC) = L·B² conj C).
    let u_even = even_in_imaginary(&w.real);
    let lower = builder.atom(&u_even, SignCondition::NonNegative);
    let upper = builder.atom(
        &u_even.subtract(&h_even.multiply(&leading).scale(&BigInt::from(4))),
        SignCondition::NonPositive,
    );
    let formula = builder.and([nonreal, nonzero, real_ratio, lower, upper]);
    builder.finish(PARAMETER_NAMES, formula)
}

/// Bezoutian `K(w, t) = (B(w)A(t) − A(w)B(t)) / (t − w)` as a table
/// `k[p][s]` of the coefficient of `w^p t^s`.
pub fn bezoutian_table(a: &[Q], b: &[Q]) -> Vec<Vec<Q>> {
    let n = a.len().max(b.len()).max(1);
    let mut table = vec![vec![Q::zero(); n]; n];
    for (i, ai) in a.iter().enumerate() {
        for (j, bj) in b.iter().enumerate() {
            let product = ai * bj;
            if product.is_zero() || i == j {
                continue;
            }
            // t^i w^j − w^i t^j over (t − w).
            let (high, low, sign) = if i > j {
                (i, j, Q::one())
            } else {
                (j, i, -Q::one())
            };
            for m in 0..high - low {
                // w^low t^low · t^m w^{high−low−1−m}
                let w_power = low + high - low - 1 - m;
                let t_power = low + m;
                table[w_power][t_power] += &product * &sign;
            }
        }
    }
    table
}

/// Coefficients (in `z`) of `q_w(z) = K(w, wz)`, each a polynomial in `w`.
fn quotient_coefficients(table: &[Vec<Q>]) -> Vec<Vec<Q>> {
    let n = table.len();
    let mut result = vec![Vec::new(); n];
    for (s, slot) in result.iter_mut().enumerate() {
        let mut coefficient = vec![Q::zero(); 2 * n];
        for (p, row) in table.iter().enumerate() {
            coefficient[p + s] += &row[s];
        }
        *slot = u::trimmed(&coefficient);
    }
    while result.last().is_some_and(Vec::is_empty) {
        result.pop();
    }
    result
}

/// `w = u + iv` in slots 0 and 1.
fn root_point() -> Gp {
    parameter_point()
}

/// `(L·A(w), L·B(w))` at `w = u + iv` for one common positive integer `L`.
///
/// The shared scale keeps quotients exact: `Re(A(w)·conj B(w)) / |B(w)|²` is
/// the level `Re(A(w)/B(w))` itself, which is compared with the endpoints of
/// `I_φ`. Clearing the denominators of `A` and `B` separately would only
/// preserve signs (polytool#122).
fn evaluate_pair_at_root(a: &[Q], b: &[Q]) -> (Gp, Gp) {
    let scale = common_denominator(a.iter().chain(b));
    let w = root_point();
    (
        w.evaluate_integer_polynomial(&integer_polynomial(a, &scale)),
        w.evaluate_integer_polynomial(&integer_polynomial(b, &scale)),
    )
}

/// Comparison of a real expression with an algebraic constant.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Relation {
    /// `E < α`.
    Less,
    /// `E ≤ α`.
    LessOrEqual,
    /// `E = α`.
    Equal,
    /// `E ≥ α`.
    GreaterOrEqual,
    /// `E > α`.
    Greater,
}

/// `y ∉ I_φ` for `y = N / D` with `D > 0`, as a formula in `N`, `D`.
fn outside_level_interval(
    builder: &mut FormulaBuilder,
    interval: &RealLevelInterval,
    numerator: &P,
    denominator: &P,
) -> RealFormula {
    match interval {
        RealLevelInterval::Everything => RealFormula::False,
        RealLevelInterval::Empty => RealFormula::True,
        RealLevelInterval::AtLeast(lower) => {
            compare(builder, numerator, denominator, lower, Relation::Less)
        }
        RealLevelInterval::AtMost(upper) => {
            compare(builder, numerator, denominator, upper, Relation::Greater)
        }
        RealLevelInterval::Closed { lower, upper } => {
            let below = compare(builder, numerator, denominator, lower, Relation::Less);
            let above = compare(builder, numerator, denominator, upper, Relation::Greater);
            builder.or([below, above])
        }
    }
}

/// `N/D ⋈ α` for `D > 0`, without new variables.
///
/// For `α` the only root of the squarefree `p` in `(l, u)` and
/// `s = sign p(l)`: on `(l, α)` `s·p > 0` and on `(α, u)` `s·p < 0`, so for
/// example `E ≤ α ⇔ E ≤ l ∨ (l < E < u ∧ s·p(E) ≥ 0)`. `p(N/D)` is replaced by
/// `D^deg p(N/D)`, which has the same sign.
pub fn compare(
    builder: &mut FormulaBuilder,
    numerator: &P,
    denominator: &P,
    value: &RealAlgebraicNumber,
    relation: Relation,
) -> RealFormula {
    // N − cD with c = n/d rational, scaled by d > 0.
    let shifted = |c: &Q| {
        numerator
            .scale(c.denom())
            .subtract(&denominator.scale(c.numer()))
    };
    let direct = match relation {
        Relation::Less => SignCondition::Negative,
        Relation::LessOrEqual => SignCondition::NonPositive,
        Relation::Equal => SignCondition::Zero,
        Relation::GreaterOrEqual => SignCondition::NonNegative,
        Relation::Greater => SignCondition::Positive,
    };
    match value {
        RealAlgebraicNumber::Rational(c) => builder.atom(&shifted(c), direct),
        RealAlgebraicNumber::Isolated {
            polynomial,
            lower,
            upper,
        } => {
            let sign_at_lower = polynomial
                .iter()
                .rev()
                .fold(Q::zero(), |acc, c| acc * lower + Q::from_integer(c.clone()))
                .signum();
            let degree = polynomial.len() - 1;
            let mut homogenized = P::zero();
            for (k, c) in polynomial.iter().enumerate() {
                homogenized = homogenized.add(
                    &numerator
                        .power(k as u32)
                        .multiply(&denominator.power((degree - k) as u32))
                        .scale(c),
                );
            }
            let oriented = if sign_at_lower.is_negative() {
                homogenized.negate()
            } else {
                homogenized
            };
            // Inside (l, u), E ⋈ α corresponds to the opposite sign of s·p(E).
            let inside_condition = direct.for_negated();
            let after_lower = builder.atom(&shifted(lower), SignCondition::Positive);
            let before_upper = builder.atom(&shifted(upper), SignCondition::Negative);
            let side = builder.atom(&oriented, inside_condition);
            let inside = builder.and([after_lower, before_upper, side]);
            let edge = match relation {
                Relation::Less | Relation::LessOrEqual => {
                    builder.atom(&shifted(lower), SignCondition::NonPositive)
                }
                Relation::Greater | Relation::GreaterOrEqual => {
                    builder.atom(&shifted(upper), SignCondition::NonNegative)
                }
                Relation::Equal => RealFormula::False,
            };
            builder.or([edge, inside])
        }
    }
}

/// The pieces of the coprime pencil construction for a nonzero root
/// `w = u + i√Y` of `P = A − φ(x)B`.
struct PencilParts {
    /// `Y ≥ 0 ∧ u² + Y > 0 ∧ |B(w)|² > 0 ∧ x ∉ ℝ` for some preimage `x`.
    admissible: RealFormula,
    /// Every other root has modulus at most `|w|` (w is dominant).
    dominant: RealFormula,
    /// `dominant` and some other root has modulus `|w|`.
    tie: RealFormula,
    /// `|w|² = u² + Y`.
    modulus_squared: P,
}

fn pencil_parts(
    builder: &mut FormulaBuilder,
    pencil: &Pencil,
    interval: &RealLevelInterval,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<PencilParts, ConstructionError> {
    let table = bezoutian_table(&pencil.a, &pencil.b);
    let quotient: Vec<Gp> = {
        let coefficients = quotient_coefficients(&table);
        let scale = common_denominator(coefficients.iter().flatten());
        coefficients
            .iter()
            .map(|c| root_point().evaluate_integer_polynomial(&integer_polynomial(c, &scale)))
            .collect()
    };
    let (dominant, tie) = match quotient.len() {
        // Degree one: w is the only root.
        0 | 1 => (RealFormula::True, RealFormula::False),
        3 => {
            let tie = cubic_pencil_boundary(builder, &quotient);
            let minors: Vec<P> = radial_leading_minors(&quotient, SCHUR, limits, expired)?
                .iter()
                .map(even_in_imaginary)
                .collect();
            let closed = closed_disk_formula_at(builder, &minors, SQUARED_RADIUS, &BigInt::one());
            (closed, tie)
        }
        _ => {
            let minors: Vec<P> = radial_leading_minors(&quotient, SCHUR, limits, expired)?
                .iter()
                .map(even_in_imaginary)
                .collect();
            let closed = closed_disk_formula_at(builder, &minors, SQUARED_RADIUS, &BigInt::one());
            let full = minors
                .last()
                .expect("positive degree")
                .substitute_integer(SQUARED_RADIUS, &BigInt::one());
            let boundary = builder.atom(&full, SignCondition::Zero);
            let tie = builder.and([closed.clone(), boundary]);
            (closed, tie)
        }
    };
    let w = root_point();
    let modulus_squared = P::variable(REAL_PART)
        .power(2)
        .add(&P::variable(SQUARED_IMAGINARY_PART));
    let modulus = builder.atom(&modulus_squared, SignCondition::Positive);
    let y_nonnegative = builder.atom(
        &P::variable(SQUARED_IMAGINARY_PART),
        SignCondition::NonNegative,
    );
    let (a_value, b_value) = evaluate_pair_at_root(&pencil.a, &pencil.b);
    let b_norm = even_in_imaginary(&b_value.norm_squared());
    let b_nonzero = builder.atom(&b_norm, SignCondition::Positive);
    // K(w, w̄) = Σ k[p][s] w^p w̄^s, real and even in v.
    let scale = common_denominator(table.iter().flatten());
    let mut diagonal = Gp::zero();
    let mut w_powers = vec![Gp::from_real(P::one())];
    for _ in 1..table.len() {
        let next = w_powers.last().expect("nonempty").multiply(&w);
        w_powers.push(next);
    }
    for (p, row) in table.iter().enumerate() {
        for (s, c) in row.iter().enumerate() {
            if c.is_zero() {
                continue;
            }
            let value = (c * Q::from_integer(scale.clone())).to_integer();
            diagonal = diagonal.add(&w_powers[p].multiply(&w_powers[s].conjugate()).scale(&value));
        }
    }
    debug_assert!(diagonal.imaginary.is_zero());
    let diagonal = even_in_imaginary(&diagonal.real);
    let positive_y = builder.atom(
        &P::variable(SQUARED_IMAGINARY_PART),
        SignCondition::Positive,
    );
    let off_axis = builder.atom(&diagonal, SignCondition::NonZero);
    let nonreal_level = builder.and([positive_y, off_axis]);
    // Re y = Re(A(w) conj B(w)) / |B(w)|².
    let real_numerator = even_in_imaginary(&a_value.multiply(&b_value.conjugate()).real);
    let real_level_outside = outside_level_interval(builder, interval, &real_numerator, &b_norm);
    let nonreal_preimage = builder.or([nonreal_level, real_level_outside]);
    let admissible = builder.and([y_nonnegative, modulus, b_nonzero, nonreal_preimage]);
    Ok(PencilParts {
        admissible,
        dominant,
        tie,
        modulus_squared,
    })
}

/// Pencil route for `P = A − φ(x)B` with `gcd(A, B) = 1`, `A` monic of
/// degree `d ≥ 2` and `deg B < d`.
///
/// For a nonzero root `w = u + iv` with `B(w) ≠ 0`, `y = A(w)/B(w) = φ(x)`
/// and the remaining roots divided by `w` are the roots of
/// `q_w(z) = K(w, wz)` (degree `d − 1`). A nonreal dominance failure exists
/// exactly when some such `w` has: a nonreal preimage `x` of `y`
/// (`Y > 0 ∧ K(w, w̄) ≠ 0`, or `y` real outside `I_φ`), every root of `q_w` in
/// the closed unit disk and at least one on its boundary. Two variables;
/// `R` occurs only during construction.
pub fn pencil_query(
    pencil: &Pencil,
    interval: &RealLevelInterval,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<RealQuery, ConstructionError> {
    let mut builder = FormulaBuilder::new();
    let parts = pencil_parts(&mut builder, pencil, interval, limits, expired)?;
    let formula = builder.and([parts.admissible, parts.tie]);
    Ok(builder.finish(PENCIL_NAMES, formula))
}

/// The fixed factor `G(t)` of `P = G·P₁`: `α = ρ_G²`, the largest squared
/// root modulus of `G`, and whether `G` alone has two or more dominant roots.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FixedFactorData {
    /// `ρ_G² > 0` as an exact real algebraic number.
    pub dominant_modulus_squared: RealAlgebraicNumber,
    /// Whether `G` fails unique simple dominance on its own.
    pub fails_alone: bool,
}

/// The failure of `P = G·P₁` from the dominant data of the moving factor at
/// squared modulus `E` (`ρ₁² = E`): `(P₁ tie ∧ E ≥ α) ∨ E = α ∨ (G fails ∧ E ≤ α)`,
/// all under "`E` is the dominant squared modulus of `P₁`".
fn fixed_factor_combination(
    builder: &mut FormulaBuilder,
    fixed: &FixedFactorData,
    tie: RealFormula,
    modulus_squared: &P,
) -> RealFormula {
    let one = P::one();
    let alpha = &fixed.dominant_modulus_squared;
    let at_least = compare(
        builder,
        modulus_squared,
        &one,
        alpha,
        Relation::GreaterOrEqual,
    );
    let equal = compare(builder, modulus_squared, &one, alpha, Relation::Equal);
    let tie_above = builder.and([tie, at_least]);
    let below = if fixed.fails_alone {
        compare(builder, modulus_squared, &one, alpha, Relation::LessOrEqual)
    } else {
        RealFormula::False
    };
    builder.or([tie_above, equal, below])
}

/// Pencil route for `P = G(t)·(A − φ(x)B)` with a fixed factor `G` and
/// coprime `A`, `B`.
pub fn fixed_factor_pencil_query(
    pencil: &Pencil,
    interval: &RealLevelInterval,
    fixed: &FixedFactorData,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<RealQuery, ConstructionError> {
    let mut builder = FormulaBuilder::new();
    let parts = pencil_parts(&mut builder, pencil, interval, limits, expired)?;
    let combination =
        fixed_factor_combination(&mut builder, fixed, parts.tie, &parts.modulus_squared);
    let formula = builder.and([parts.admissible, parts.dominant, combination]);
    Ok(builder.finish(PENCIL_NAMES, formula))
}

/// Radial route for `P = G(t)·P₁(x, t)`: `R` is the dominant squared modulus
/// of `P₁` (`C_R(P₁) ∧ M₁(R) = 0`, `R ≥ 0`), combined with the fixed factor as in
/// [`fixed_factor_pencil_query`].
pub fn fixed_factor_radial_query(
    moving: &[Vec<Q>],
    fixed: &FixedFactorData,
    limits: &ConstructionLimits,
    expired: &dyn Fn() -> bool,
) -> Result<RealQuery, ConstructionError> {
    let minors = parameter_radial_minors(moving, limits, expired)?;
    let mut builder = FormulaBuilder::new();
    let full = minors.last().expect("positive degree");
    let nonreal = nonreal_parameter(&mut builder);
    // R = 0 is allowed: the radial chains are valid there (all roots zero).
    let radius = builder.atom(&P::variable(SQUARED_RADIUS), SignCondition::NonNegative);
    let vanishes = builder.atom(full, SignCondition::Zero);
    let disk = closed_disk_formula(&mut builder, &minors, SQUARED_RADIUS);
    // Multiplicities are kept in P₁, so a repeated dominant root shows in M₁'.
    let tie = builder.atom(&full.derivative(SQUARED_RADIUS), SignCondition::Zero);
    let combination =
        fixed_factor_combination(&mut builder, fixed, tie, &P::variable(SQUARED_RADIUS));
    let formula = builder.and([nonreal, radius, vanishes, disk, combination]);
    Ok(builder.finish(PARAMETER_NAMES, formula))
}

/// For `q(z) = αz² + βz + γ`, `α ≠ 0`: all roots in the closed unit disk and
/// one on the circle iff `δ ≥ 0 ∧ δ² = |ℓ|² ∧ (δ > 0 ∨ |β|² ≤ 4|α|²)`, with
/// `δ = |α|² − |γ|²` and `ℓ = conj(α)β − γ conj(β)`.
fn cubic_pencil_boundary(builder: &mut FormulaBuilder, quotient: &[Gp]) -> RealFormula {
    let (gamma, beta, alpha) = (&quotient[0], &quotient[1], &quotient[2]);
    let delta = alpha.norm_squared().subtract(&gamma.norm_squared());
    let ell = alpha
        .conjugate()
        .multiply(beta)
        .subtract(&gamma.multiply(&beta.conjugate()));
    let delta_even = even_in_imaginary(&delta);
    let nonnegative = builder.atom(&delta_even, SignCondition::NonNegative);
    let boundary = builder.atom(
        &even_in_imaginary(&delta.multiply(&delta).subtract(&ell.norm_squared())),
        SignCondition::Zero,
    );
    let strict = builder.atom(&delta_even, SignCondition::Positive);
    let unit_pair = builder.atom(
        &even_in_imaginary(
            &beta
                .norm_squared()
                .subtract(&alpha.norm_squared().scale(&BigInt::from(4))),
        ),
        SignCondition::NonPositive,
    );
    let degenerate = builder.or([strict, unit_pair]);
    builder.and([nonnegative, boundary, degenerate])
}
