//! Product representations by residue class: a family defined by a
//! general rule whose rows are products, found from the rows and proved for
//! every index, then proved real-rooted by product induction.
//!
//! # The theorem
//!
//! Let the defining rule be `f(n) P_n = sum_(j=1..L) c_j(n, x) P_(n-j)`
//! (homogeneous, no derivatives, `f` free of `x`), applied from
//! `N = n_0 + K` on (`n_0` the first index, `K >= L` seed rows).  Let
//! `m in {1, 2}` and, for every residue `r = n mod m`, polynomials
//! `N_r(n, x)`, `D_r(n, x)`.  Write `rho_i = N_(r-i)(n-i) / D_(r-i)(n-i)`
//! (residues mod `m`).  Fix a start `S >= N - L + 1` and assume
//!
//! 1. `f(n) != 0` for every `n >= S + L - 1`;
//! 2. `D_r(n, .)` is not the zero polynomial for every `n >= S`,
//!    `n = r mod m` (the sum of the squares of its coefficients is
//!    positive, an exact sign decision on the class);
//! 3. `D(n) P_n = N(n) P_(n-1)` for `S <= n <= S + L - 2` (exact rows);
//! 4. for every residue `r` the identity in `Q[n, x]`
//!
//!    ```text
//!    f(n) prod_(i<L) N_i = sum_(j=1..L) c_j(n, x) prod_(i<j) D_i prod_(j<=i<L) N_i,
//!    ```
//!
//!    with `N_i = N_(r-i)(n-i)`, `D_i = D_(r-i)(n-i)`.
//!
//! Then `D(n) P_n = N(n) P_(n-1)` for every `n >= S`.  Indeed, for
//! `n >= S + L - 1` the relations at `n-1, ..., n-L+1` give
//! `P_(n-j) prod_(j<=i<L) D_i = prod_(j<=i<L) N_i P_(n-L)` (products of the
//! relations, no division).  Multiplying the defining rule at `n` by
//! `prod_(1<=i<L) D_i` and using identity 4 gives
//! `f(n) prod_(1<=i<L) D_i (D_0 P_n - N_0 P_(n-1)) = 0`, and the factor is a
//! nonzero polynomial by 1 and 2 (`Q[x]` has no zero divisors).
//!
//! With `k in {1, 2}` (`k = 1` when every `D_r` is free of `x`) and
//! `A_r(n, x)`, `B_r(n)` such that
//!
//! 5. `A_r prod_(i<k) D_i = B_r prod_(i<k) N_i` in `Q[n, x]`,
//!
//! the relations give `prod_(i<k) D_i (B_r(n) P_n - A_r(n, x) P_(n-k)) = 0`,
//! so `B_r(n) P_n = A_r(n, x) P_(n-k)` for every `n >= S + k - 1`.  For
//! `m = 1` this is one product rule with the rows `P_(n_0), ...,
//! P_(S + k - 2)` as seeds.  For `m = 2` every class
//! `Q_t = P_(n_0 + c + 2 t)`, `c = 0, 1`, follows the lag-one product rule
//! `B'(t) Q_t = A'(t, x) Q_(t-1)` for `n_0 + c + 2 t >= S + 1`, with
//! `A' = A_r(n) A_(r-1)(n-1)` and `B' = B_r(n) B_(r-1)(n-1)` when `k = 1`
//! (`A' = A_r`, `B' = B_r` when `k = 2`), `n = n_0 + c + 2 t`, and the class
//! rows of index at most `S` as seeds.
//!
//! 6. The product theorem ([`check_product_recurrence_theorem`],
//!    `RealRooted.productSequence_splits`) proves every product family:
//!    `B` nonzero on the whole class, nonzero real-rooted seeds and
//!    multipliers real-rooted for every index of the class (a quadratic by
//!    its discriminant on the integer range of the class).
//!
//! A product family has the rows of `P` (both rules have nonzero leading
//! factors and the same seeds), so every `P_n`, `n >= n_0`, is nonzero and
//! real-rooted.  No interlacing or simplicity is claimed.
//!
//! # The search
//!
//! The polynomials are proposed from exact rows (submodule `search`): for
//! `m = 1, 2` and `S = N - L + 1 + delay`, `delay <= maximum_start_delay`,
//! the reduced ratios `P_n / P_(n-1)` of every class must have constant
//! degrees at most two; `D_r`, `N_r` with coefficients of degree at most four
//! in `n` are fitted by an exact kernel on the class rows except the last
//! two, which must satisfy the fitted relation.  `A_r`, `B_r` are the exact
//! quotient in `Q(n)[x]` (degree at most two in `x`).  A row of the last
//! three not divisible by the row one or two steps before rejects the family
//! at once.  The first proposal found is decided; the fit itself proves
//! nothing.

use super::*;

mod search;
use search::{
    bivariate_from_columns, columns_add, columns_from_bivariate, columns_mul, columns_scale,
    columns_shift, find_product_representation, ratio_holds, sum_of_squares, tidy, Columns,
    ProductRepresentation, ROWS_AFTER_SEEDS,
};

const REFERENCE: &str = "Product representation by residue class: ratio relations \
     D_r(n,x) P_n = N_r(n,x) P_(n-1), proved for every index from the defining rule by an exact \
     identity in Q[n,x] per residue class, give B_r(n) P_n = A_r(n,x) P_(n-k), and product \
     induction proves every class (RealRooted.productSequence_splits)";

/// Largest modulus `m` of the residue classes `r = n mod m` searched.
pub const MAXIMUM_PRODUCT_REPRESENTATION_MODULUS: usize = 2;

const NO_REPRESENTATION: &str = "no product representation of lag at most 2 by residue classes \
     mod 1 or 2 is found on the generated rows";

/// One residue class of a [`ProductRepresentationCertificate`].  Polynomials
/// in `n` are ascending rational strings; a polynomial in `n` and `x` is the
/// list of its `x`-coefficients (entry `j` the coefficient of `x^j`, a
/// polynomial in `n`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProductRepresentationClass {
    /// The residue `r`: the class of the indices `n` with `n mod modulus = r`.
    pub residue: usize,
    /// `N_r(n, x)` of the ratio relation `D_r(n, x) P_n = N_r(n, x) P_(n-1)`.
    pub ratio_numerator: Vec<Vec<String>>,
    /// `D_r(n, x)` of the ratio relation.
    pub ratio_denominator: Vec<Vec<String>>,
    /// `B_r(n)` (monic) of the product rule `B_r(n) P_n = A_r(n, x) P_(n-k)`.
    pub scalar: Vec<String>,
    /// `A_r(n, x)` of the product rule.
    pub multiplier: Vec<Vec<String>>,
}

/// The exact data of a [`check_product_representation_theorem`] report.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProductRepresentationCertificate {
    /// The modulus `m` (`1` or `2`) of the residue classes of `n`.
    pub modulus: usize,
    /// The lag `k` (`1` or `2`) of the product rule.
    pub lag: usize,
    /// The first index `S` of the ratio relations.
    pub ratio_start: usize,
    /// The classes `r = 0, ..., m - 1`.
    pub classes: Vec<ProductRepresentationClass>,
    /// The product theorem reports: one for `m = 1`, else one per class
    /// `P_(first + c + 2 t)`, `c = 0, 1`; empty when an earlier hypothesis
    /// is not verified.
    pub product_proofs: Vec<RealRootednessTheoremReport>,
    /// Search bound of the ratio start and of the product checks'
    /// induction-start retries, at most 16.
    pub maximum_start_delay: usize,
}

fn strings(p: &[Q]) -> Vec<String> {
    p.iter().map(ToString::to_string).collect()
}

fn column_strings(a: &Columns) -> Vec<Vec<String>> {
    a.iter().map(|column| strings(column)).collect()
}

fn parse_polynomial(p: &[String]) -> Result<Vec<Q>, RecurrenceError> {
    p.iter()
        .map(|c| {
            c.parse::<Q>().map_err(|_| {
                RecurrenceError::VerificationFailed(format!(
                    "product-representation certificate: invalid rational `{c}`"
                ))
            })
        })
        .collect::<Result<Vec<_>, _>>()
        .map(tidy)
}

fn parse_columns(a: &[Vec<String>]) -> Result<Columns, RecurrenceError> {
    let columns = a
        .iter()
        .map(|column| parse_polynomial(column))
        .collect::<Result<Columns, _>>()?;
    Ok(columns_add(&columns, &Vec::new()))
}

impl ProductRepresentationCertificate {
    fn new(representation: &ProductRepresentation, maximum_start_delay: usize) -> Self {
        Self {
            modulus: representation.modulus,
            lag: representation.lag,
            ratio_start: representation.ratio_start,
            classes: (0..representation.modulus)
                .map(|r| ProductRepresentationClass {
                    residue: r,
                    ratio_numerator: column_strings(&representation.ratio_numerators[r]),
                    ratio_denominator: column_strings(&representation.ratio_denominators[r]),
                    scalar: strings(&representation.scalars[r]),
                    multiplier: column_strings(&representation.multipliers[r]),
                })
                .collect(),
            product_proofs: Vec::new(),
            maximum_start_delay,
        }
    }

    fn representation(&self) -> Result<ProductRepresentation, RecurrenceError> {
        let failed = |what: &str| {
            RecurrenceError::VerificationFailed(format!(
                "product-representation certificate: {what}"
            ))
        };
        if !(1..=MAXIMUM_PRODUCT_REPRESENTATION_MODULUS).contains(&self.modulus)
            || !(1..=2).contains(&self.lag)
            || self.classes.len() != self.modulus
            || self.classes.iter().enumerate().any(|(r, c)| c.residue != r)
        {
            return Err(failed("invalid modulus, lag or classes"));
        }
        if self.maximum_start_delay > index_section::MAXIMUM_PARENT_START_DELAY {
            return Err(failed("the start-delay bound exceeds 16"));
        }
        let mut representation = ProductRepresentation {
            modulus: self.modulus,
            lag: self.lag,
            ratio_start: self.ratio_start,
            ratio_numerators: Vec::new(),
            ratio_denominators: Vec::new(),
            scalars: Vec::new(),
            multipliers: Vec::new(),
        };
        for class in &self.classes {
            representation
                .ratio_numerators
                .push(parse_columns(&class.ratio_numerator)?);
            representation
                .ratio_denominators
                .push(parse_columns(&class.ratio_denominator)?);
            representation
                .scalars
                .push(parse_polynomial(&class.scalar)?);
            representation
                .multipliers
                .push(parse_columns(&class.multiplier)?);
        }
        if representation.scalars.iter().any(Vec::is_empty)
            || representation.ratio_denominators.iter().any(Vec::is_empty)
        {
            return Err(failed("a zero scalar or ratio denominator"));
        }
        Ok(representation)
    }

    /// Replay the certificate on the family `rule`, `first_index`, `seeds`
    /// of its report: every hypothesis of the ratio relations and of the
    /// product rule is decided again from the recorded polynomials, the
    /// product families are rebuilt from them and the rows, and every
    /// product report must be proved and replay.
    ///
    /// # Errors
    ///
    /// [`RecurrenceError::VerificationFailed`] for out-of-range data, a
    /// hypothesis that does not hold, another product family or a product
    /// report that is not proved or does not replay.
    pub fn verify(
        &self,
        rule: &Recurrence,
        first_index: usize,
        seeds: &[Vec<Q>],
    ) -> Result<(), RecurrenceError> {
        let failed = |what: String| RecurrenceError::VerificationFailed(what);
        let (rule, _) = rule_with_x_free_left_hand_factor(rule)?;
        let seeds = normalized_seed_rows(&rule, first_index, seeds)?;
        let defining = DefiningRule::new(&rule, seeds.len()).map_err(failed)?;
        let representation = self.representation()?;
        let base = defining.ratio_base(first_index, seeds.len());
        if representation.ratio_start < base
            || representation.ratio_start > base + self.maximum_start_delay
        {
            return Err(failed(
                "product-representation certificate: the ratio start is out of range".into(),
            ));
        }
        let count = representation.ratio_start + defining.order() - first_index;
        let rows = defining_rows(&rule, first_index, &seeds, count)
            .ok_or_else(|| failed("the rule cannot generate the rows".into()))?;
        if let Some(open) = equality_hypotheses(&defining, &representation, &rows, first_index)
            .iter()
            .find(|h| h.status != LiftHypothesisStatus::Verified)
        {
            return Err(failed(format!(
                "product-representation certificate: {} is not verified: {}",
                open.name, open.evidence
            )));
        }
        let families = product_families(&representation, &rows, first_index);
        if families.len() != self.product_proofs.len() {
            return Err(failed(
                "product-representation certificate: wrong number of product proofs".into(),
            ));
        }
        for ((family_rule, family_first, family_seeds), proof) in
            families.iter().zip(&self.product_proofs)
        {
            let family = RecurrenceJson::from_recurrence_rational(
                family_rule,
                *family_first,
                family_seeds,
                None,
            );
            if proof.theorem != RealRootednessTheorem::ProductRecurrence
                || !proof.is_proved()
                || proof.recurrence != family
                || proof.start_delay > self.maximum_start_delay
            {
                return Err(failed(
                    "product-representation certificate: invalid product proof".into(),
                ));
            }
            proof.verify()?;
        }
        Ok(())
    }
}

/// The defining rule `f(n) P_n = sum_(j=1..L) c_j(n, x) P_(n-j)`.
struct DefiningRule {
    /// `c_j` at entry `j - 1` (empty for a missing lag).
    multipliers: Vec<Columns>,
    denominator: Vec<Q>,
}

impl DefiningRule {
    fn new(rule: &Recurrence, seed_count: usize) -> Result<Self, String> {
        let shape = recurrence_shape(rule)?;
        if shape
            .terms
            .keys()
            .any(|&(lag, derivative)| lag == 0 || derivative != 0)
        {
            return Err("the route needs a rule without derivatives and with positive lags".into());
        }
        if shape.terms.len() < 2 {
            return Err("the rule has at most one term (a product rule itself)".into());
        }
        let order = shape.terms.keys().map(|&(lag, _)| lag).max().unwrap_or(0);
        if seed_count < order {
            return Err(format!(
                "the rule has lag {order} but only {seed_count} seed row(s)"
            ));
        }
        let mut multipliers = vec![Vec::new(); order];
        for (&(lag, _), coefficient) in &shape.terms {
            multipliers[lag - 1] = columns_from_bivariate(coefficient);
        }
        Ok(Self {
            multipliers,
            denominator: shape.denominator,
        })
    }

    fn order(&self) -> usize {
        self.multipliers.len()
    }

    /// The smallest ratio start `N - L + 1`.
    fn ratio_base(&self, first_index: usize, seed_count: usize) -> usize {
        first_index + seed_count + 1 - self.order()
    }
}

/// The first `count` rows of the family (tidy), `None` when the rule cannot
/// generate them.
fn defining_rows(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    count: usize,
) -> Option<Vec<Vec<Q>>> {
    let rows = rule
        .generate_rows_rational(seeds, first_index, count.max(seeds.len()))
        .ok()?;
    (rows.len() == count.max(seeds.len())).then(|| rows.into_iter().map(tidy).collect())
}

/// `N_(r-i)(n - i)` or `D_(r-i)(n - i)` for `i = 0, ..., count - 1`.
fn shifted_window(polynomials: &[Columns], residue: usize, count: usize) -> Vec<Columns> {
    let modulus = polynomials.len();
    (0..count)
        .map(|i| {
            let class = (residue + modulus * count - i) % modulus;
            columns_shift(&polynomials[class], -(i as i64))
        })
        .collect()
}

fn product_of(factors: &[Columns]) -> Columns {
    factors
        .iter()
        .fold(vec![vec![Q::one()]], |product, factor| {
            columns_mul(&product, factor)
        })
}

fn columns_text(a: &Columns) -> String {
    let terms: Vec<String> = a
        .iter()
        .enumerate()
        .rev()
        .filter(|(_, column)| !column.is_empty())
        .map(|(j, column)| {
            let coefficient = format_index_polynomial(column, "n");
            match j {
                0 => format!("({coefficient})"),
                1 => format!("({coefficient}) x"),
                _ => format!("({coefficient}) x^{j}"),
            }
        })
        .collect();
    if terms.is_empty() {
        "0".into()
    } else {
        terms.join(" + ")
    }
}

/// Hypotheses 1 to 5 of the module documentation.
fn equality_hypotheses(
    defining: &DefiningRule,
    representation: &ProductRepresentation,
    rows: &[Vec<Q>],
    first_index: usize,
) -> Vec<LiftHypothesis> {
    let modulus = representation.modulus;
    let start = representation.ratio_start;
    let order = defining.order();
    let mut hypotheses = Vec::new();
    hypotheses.extend(denominator_hypothesis(
        &defining.denominator,
        start + order - 1,
    ));
    for (r, denominator) in representation.ratio_denominators.iter().enumerate() {
        let class_start = start + (r + modulus - start % modulus) % modulus;
        let norm =
            residue_class::substitute_index(&sum_of_squares(denominator), class_start, modulus);
        let decision = decide_index_rational_function_sign(
            &norm,
            &[Q::one()],
            &IntegerRange::starting_at(0),
            IndexSignCondition::Positive,
        );
        hypotheses.push(LiftHypothesis::from_sign_decision(
            &format!("ratio_denominator_nonzero_{r}"),
            &format!(
                "D_{r}(n, x) is not the zero polynomial for n = {class_start} + {modulus} t, \
                 t >= 0 (the sum of the squares of its coefficients is positive)"
            ),
            decision,
            &format!(
                "sum of squares at n = {class_start} + {modulus} t: {}",
                format_index_polynomial(&norm, "t")
            ),
        ));
    }
    let row = |n: usize| rows.get(n.checked_sub(first_index)?);
    let failing_row = (start..start + order - 1).find(|&n| {
        let r = n % modulus;
        !matches!((row(n), row(n - 1)), (Some(current), Some(previous))
        if ratio_holds(
            &representation.ratio_numerators[r],
            &representation.ratio_denominators[r],
            current,
            previous,
            n,
        ))
    });
    hypotheses.push(exact_hypothesis(
        "ratio_base_rows",
        &format!(
            "D_r(n, x) P_n = N_r(n, x) P_(n-1), r = n mod {modulus}, for n = {start}, ..., {}",
            start + order - 2
        ),
        match failing_row {
            None => Ok("checked exactly on the rows".into()),
            Some(n) => Err((Some(n), format!("the relation fails at P_{n} (exact)"))),
        },
    ));
    let f: Columns = vec![defining.denominator.clone()];
    for r in 0..modulus {
        let numerators = shifted_window(&representation.ratio_numerators, r, order);
        let denominators = shifted_window(&representation.ratio_denominators, r, order);
        let left = columns_mul(&f, &product_of(&numerators));
        let right = (1..=order).fold(Vec::new(), |sum, j| {
            let term = columns_mul(
                &defining.multipliers[j - 1],
                &columns_mul(
                    &product_of(&denominators[..j]),
                    &product_of(&numerators[j..]),
                ),
            );
            columns_add(&sum, &term)
        });
        hypotheses.push(exact_hypothesis(
            &format!("ratio_identity_{r}"),
            &format!(
                "for n = {r} mod {modulus}: f(n) prod_(i<{order}) N_i = sum_j c_j(n, x) \
                 prod_(i<j) D_i prod_(j<=i<{order}) N_i in Q[n, x], N_i = N_(r-i)(n-i), \
                 D_i = D_(r-i)(n-i)"
            ),
            if left == right {
                Ok("exact identity of polynomials in n and x".into())
            } else {
                Err((
                    None,
                    "the two sides differ as polynomials in n and x".into(),
                ))
            },
        ));
    }
    let lag = representation.lag;
    for r in 0..modulus {
        let numerators = shifted_window(&representation.ratio_numerators, r, lag);
        let denominators = shifted_window(&representation.ratio_denominators, r, lag);
        let left = columns_mul(&representation.multipliers[r], &product_of(&denominators));
        let right = columns_scale(&product_of(&numerators), &representation.scalars[r]);
        hypotheses.push(exact_hypothesis(
            &format!("product_identity_{r}"),
            &format!(
                "for n = {r} mod {modulus}: A_{r}(n, x) prod_(i<{lag}) D_i = B_{r}(n) \
                 prod_(i<{lag}) N_i in Q[n, x], so B_{r}(n) P_n = A_{r}(n, x) P_(n-{lag})"
            ),
            if left == right && !left.is_empty() {
                Ok(format!(
                    "exact identity; B_{r}(n) = {}, A_{r}(n, x) = {}",
                    format_index_polynomial(&representation.scalars[r], "n"),
                    columns_text(&representation.multipliers[r])
                ))
            } else {
                Err((None, "the two sides differ or vanish".into()))
            },
        ));
    }
    hypotheses
}

/// The product families of the module documentation, with the rows
/// `rows[i] = P_(first_index + i)` as seeds.
fn product_families(
    representation: &ProductRepresentation,
    rows: &[Vec<Q>],
    first_index: usize,
) -> Vec<(Recurrence, usize, Vec<Vec<Q>>)> {
    let rule = |lag: usize, multiplier: Bivariate, scalar: Vec<Q>| Recurrence {
        terms: vec![RecurrenceTerm::new(
            lag,
            0,
            BivarPoly::from_coefficients_normalized(multiplier),
        )],
        denominator: (scalar != [Q::one()]).then(|| {
            BivarPoly::from_coefficients_normalized(scalar.into_iter().map(|c| vec![c]).collect())
        }),
        inhomogeneous: None,
    };
    let start = representation.ratio_start;
    let lag = representation.lag;
    if representation.modulus == 1 {
        let seeds = rows[..start + lag - 1 - first_index].to_vec();
        return vec![(
            rule(
                lag,
                bivariate_from_columns(&representation.multipliers[0]),
                representation.scalars[0].clone(),
            ),
            first_index,
            seeds,
        )];
    }
    (0..2)
        .map(|c| {
            let class_first = first_index + c;
            let r = class_first % 2;
            let (multiplier, scalar) = if lag == 2 {
                (
                    representation.multipliers[r].clone(),
                    representation.scalars[r].clone(),
                )
            } else {
                let previous = 1 - r;
                (
                    columns_mul(
                        &representation.multipliers[r],
                        &columns_shift(&representation.multipliers[previous], -1),
                    ),
                    columns_mul(
                        &vec![representation.scalars[r].clone()],
                        &columns_shift(&vec![representation.scalars[previous].clone()], -1),
                    )
                    .pop()
                    .unwrap_or_default(),
                )
            };
            let multiplier = residue_class::substitute_bivariate(
                &bivariate_from_columns(&multiplier),
                class_first,
                2,
            );
            let scalar = tidy(residue_class::substitute_index(&scalar, class_first, 2));
            let seeds = (class_first..=start)
                .step_by(2)
                .map(|n| rows[n - first_index].clone())
                .collect();
            (rule(1, multiplier, scalar), 0, seeds)
        })
        .collect()
}

theorem_entry_point! {
/// Find and prove a product representation of a family defined by a
/// general rule (module documentation of the `product_representation`
/// submodule, summarized here).
///
/// The rule must be `f(n) P_n = sum_j c_j(n, x) P_(n-j)` with at least two
/// terms, no derivatives and `f` free of `x`.  Exact rows propose ratio
/// relations `D_r(n, x) P_n = N_r(n, x) P_(n-1)` on the residue classes
/// `r = n mod m`, `m <= 2`, and a product rule `B_r(n) P_n = A_r(n, x)
/// P_(n-k)`, `k <= 2`, `deg_x A_r <= 2`.  The hypotheses, each decided
/// exactly for every index, are:
///
/// - `f(n) != 0` and `D_r(n, .) != 0` on the whole range (sign checker);
/// - the ratio relations on the first `L - 1` rows (exact rows);
/// - one identity in `Q[n, x]` per residue class showing that the defining
///   rule propagates the ratio relations, and one deriving the product rule
///   from them;
/// - the product theorem ([`check_product_recurrence_theorem`]) on the
///   product family (`m = 1`) or on each of its two classes (`m = 2`), its
///   reports kept in [`ProductRepresentationCertificate`].
///
/// Every row is then nonzero and real-rooted.  A requested root region is
/// passed to the product checks.  Rows used for the search are evidence
/// only: nothing is concluded from finitely many rows.
///
/// # Errors
///
/// Errors of the record itself or of an inner exact check.
///
/// # Example
///
/// ```
/// use polytool::recurrence::{
///     algebra::q, check_product_representation_theorem, BivarPoly, Recurrence, RecurrenceTerm,
/// };
///
/// // P_n = 2 P_(n-1) + (2n - 2)(x + 2n - 3) P_(n-2), P_0 = 1, P_1 = 2:
/// // P_n = 2n P_(n-1) for odd n and P_n = (x + 2n - 1) P_(n-1) for even n.
/// let rule = Recurrence {
///     terms: vec![
///         RecurrenceTerm::new(1, 0, BivarPoly::from_integer_rows(&[&[2]])),
///         RecurrenceTerm::new(
///             2,
///             0,
///             BivarPoly::from_integer_rows(&[&[6, -2], &[-10, 2], &[4]]),
///         ),
///     ],
///     denominator: None,
///     inhomogeneous: None,
/// };
/// let seeds = [vec![q(1)], vec![q(2)]];
/// let report =
///     check_product_representation_theorem(&rule, 0, &seeds, &Default::default()).unwrap();
/// assert!(report.is_proved());
/// let certificate = report.product_representation_certificate().unwrap();
/// assert_eq!((certificate.modulus, certificate.lag), (2, 1));
/// report.verify().unwrap();
/// ```
check_product_representation_theorem, ProductRepresentation
}

/// The registry entry of the product representation
/// ([`super::registry::ROUTES`]).
pub(super) const ROUTE: RoutePolicy = RoutePolicy {
    certificate_name: Some("product-representation"),
    phase: DiscoveryPhase::AfterClosures,
    discovery_replay: DiscoveryReplayPolicy::TrailingClosure {
        premature_error: "the product representation is recorded before another proof",
    },
    discovery: DiscoveryPolicy::WhileUnproved,
    parent: ParentPolicy {
        stage: ParentStage::WhileUnproved,
        region: ParentRegion::OpenNonpositiveRay,
        record_only_if_applicable: true,
    },
    ..RoutePolicy::direct(REFERENCE, product_representation_report)
};

/// The check at the given (normalized) seeds.
fn product_representation_report(
    rule: &Recurrence,
    first_index: usize,
    seeds: &[Vec<Q>],
    options: &RealRootednessTheoremOptions,
) -> Result<RealRootednessTheoremReport, RecurrenceError> {
    let mut report = RealRootednessTheoremReport::new(
        RealRootednessTheorem::ProductRepresentation,
        rule,
        first_index,
        seeds,
        options,
    );
    let defining = match DefiningRule::new(rule, seeds.len()) {
        Ok(defining) => defining,
        Err(reason) => return Ok(report.not_applicable(reason)),
    };
    let Some(rows) = defining_rows(rule, first_index, seeds, seeds.len() + ROWS_AFTER_SEEDS) else {
        return Ok(report.not_applicable("the rule cannot generate the rows of the search"));
    };
    let maximum_start_delay = options
        .maximum_start_delay
        .min(index_section::MAXIMUM_PARENT_START_DELAY);
    let Some(representation) = find_product_representation(
        &rows,
        first_index,
        defining.ratio_base(first_index, seeds.len()),
        maximum_start_delay,
    ) else {
        return Ok(report.not_applicable(NO_REPRESENTATION));
    };
    let (modulus, lag, start) = (
        representation.modulus,
        representation.lag,
        representation.ratio_start,
    );
    let ratios: Vec<String> = (0..modulus)
        .map(|r| {
            format!(
                "[{}] P_n = [{}] P_(n-1) for n = {r} mod {modulus}",
                columns_text(&representation.ratio_denominators[r]),
                columns_text(&representation.ratio_numerators[r])
            )
        })
        .collect();
    report.normal_form = format!(
        "{}, n >= {start}; hence B_r(n) P_n = A_r(n,x) P_(n-{lag}), r = n mod {modulus}, \
         for n >= {}",
        ratios.join("; "),
        start + lag - 1
    );
    report.lean_declarations = vec!["RealRooted.productSequence_splits".into()];
    report.hypotheses = equality_hypotheses(&defining, &representation, &rows, first_index);
    let mut certificate =
        ProductRepresentationCertificate::new(&representation, maximum_start_delay);
    let product_statement = "the product theorem proves every product family (nonzero scalar, \
                             nonzero real-rooted seeds and multipliers on the whole class)";
    if report
        .hypotheses
        .iter()
        .any(|h| h.status != LiftHypothesisStatus::Verified)
    {
        report.hypotheses.push(unresolved_hypothesis(
            "product_theorem",
            product_statement,
            "not examined: an earlier hypothesis is not verified".into(),
        ));
        report.certificate = Some(RouteCertificate::ProductRepresentation(Box::new(
            certificate,
        )));
        return Ok(report.finish(open_conclusion(first_index)));
    }
    let product_options = RealRootednessTheoremOptions {
        maximum_start_delay,
        ..options.clone()
    };
    for (c, (family_rule, family_first, family_seeds)) in
        product_families(&representation, &rows, first_index)
            .into_iter()
            .enumerate()
    {
        let proof = check_product_recurrence_theorem(
            &family_rule,
            family_first,
            &family_seeds,
            &product_options,
        )?;
        let family = if modulus == 1 {
            format!(
                "B_0(n) P_n = A_0(n,x) P_(n-{lag}) from n = {}",
                start + lag - 1
            )
        } else {
            format!("the class P_({} + 2 t): {family_rule}", first_index + c)
        };
        let open = proof.open_hypotheses().join("; ");
        report.hypotheses.push(match proof.status {
            RealRootednessTheoremStatus::Proved => exact_hypothesis(
                &format!("product_theorem_{c}"),
                product_statement,
                Ok(format!("product_recurrence proves {family}")),
            ),
            RealRootednessTheoremStatus::HypothesisFailed => exact_hypothesis(
                &format!("product_theorem_{c}"),
                product_statement,
                Err((
                    None,
                    format!("product_recurrence fails for {family}: {open}"),
                )),
            ),
            _ => unresolved_hypothesis(
                &format!("product_theorem_{c}"),
                product_statement,
                format!("product_recurrence leaves {family} open: {open}"),
            ),
        });
        certificate.product_proofs.push(proof);
    }
    let region = options.root_region.as_ref().map(open_root_interval);
    let conclusion = RealRootednessTheoremConclusion {
        statement: format!(
            "every P_n, n >= {first_index}, is nonzero and real-rooted{}: the rows satisfy \
             B_r(n) P_n = A_r(n,x) P_(n-{lag}), r = n mod {modulus}, for n >= {} (proved for every \
             index from the defining rule), and product induction proves every residue class",
            region
                .as_ref()
                .map_or_else(String::new, |r| format!(" with every root in {r}")),
            start + lag - 1
        ),
        root_region: region,
        ..open_conclusion(first_index)
    };
    report.certificate = Some(RouteCertificate::ProductRepresentation(Box::new(
        certificate,
    )));
    Ok(report.finish(conclusion))
}

/// A conclusion without claims beyond nonzero real-rooted rows.
fn open_conclusion(first_index: usize) -> RealRootednessTheoremConclusion {
    RealRootednessTheoremConclusion {
        first_index,
        zero_residue_classes: None,
        interlacing_from: None,
        interlacing: None,
        simple_roots: false,
        statement: String::new(),
        root_region: None,
    }
}

/// Replay the certificate of a recomputed report: a proved report is
/// replayed completely ([`ProductRepresentationCertificate::verify`]);
/// otherwise only its data and every recorded product report.
pub(super) fn verify_certificate_in_report(
    certificate: &ProductRepresentationCertificate,
    report: &RealRootednessTheoremReport,
) -> Result<(), RecurrenceError> {
    if report.is_proved() {
        let (rule, first_index, seeds) = report.recurrence.to_recurrence_parts()?;
        return certificate.verify(&rule, first_index, &seeds);
    }
    certificate.representation()?;
    for proof in &certificate.product_proofs {
        proof.verify()?;
    }
    Ok(())
}
