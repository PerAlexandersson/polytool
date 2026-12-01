//! Replaying a recurrence: index shifts, initial-row requirements and exact
//! row generation.

use super::*;
use num_integer::Integer;
use num_traits::{One, Zero};
use std::borrow::Cow;
use std::fmt;

impl Recurrence {
    /// Largest recurrence offset used by any term.
    pub fn max_offset(&self) -> usize {
        self.terms.iter().map(|term| term.offset).max().unwrap_or(0)
    }

    /// Number of available initial rows needed for robust JSON generation.
    ///
    /// A denominator recurrence cannot be evaluated at an index where the
    /// evaluated LHS factor is the zero polynomial.  If such singular indices
    /// occur inside the known prefix, keep those rows as initial conditions so
    /// `recurrence generate` can still reproduce and extend the checked rows.
    pub fn generation_initial_count(&self, first_index: usize, available_rows: usize) -> usize {
        let count = self.max_offset().min(available_rows);
        let mut required = count;
        if let Some(denominator) = &self.denominator {
            for offset in count..available_rows {
                let Some(n) = first_index.checked_add(offset) else {
                    return available_rows;
                };
                if poly_is_zero_rational(&bivar_eval_n(denominator, n)) {
                    required = offset + 1;
                }
            }
        }
        required
    }

    /// Substitute `n + shift` for every occurrence of the recurrence index.
    ///
    /// Polynomial references keep the same offsets.  Alternating factors are
    /// adjusted as `(-1)^(n + shift) = (-1)^shift (-1)^n`.
    pub fn shift_index(&self, shift: i64) -> Self {
        let odd_shift = shift.rem_euclid(2) == 1;
        Self {
            terms: self
                .terms
                .iter()
                .map(|term| {
                    let mut coefficient = term.coeff.shift_index(shift);
                    if odd_shift && term.sign == RecurrenceSign::AlternatingN {
                        coefficient = coefficient.negated();
                    }
                    RecurrenceTerm {
                        offset: term.offset,
                        deriv_order: term.deriv_order,
                        sign: term.sign,
                        coeff: coefficient,
                    }
                })
                .collect(),
            denominator: self
                .denominator
                .as_ref()
                .map(|polynomial| polynomial.shift_index(shift)),
            inhomogeneous: self
                .inhomogeneous
                .as_ref()
                .map(|polynomial| polynomial.shift_index(shift)),
        }
    }
}

/// Errors that can occur while replaying a recurrence to generate rows.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RecurrenceEvaluationError {
    /// More initial rows are needed before the recurrence can be evaluated.
    InsufficientInitialRows {
        /// Number of rows needed, the largest term offset.
        required: usize,
        /// Number of rows supplied.
        provided: usize,
    },
    /// An offset points before the first available initial/generated row.
    OffsetBeforeInitialRow {
        /// Index `n` of the row being evaluated.
        n: usize,
        /// Offset `r` of the term that refers to `P_{n-r}`.
        offset: usize,
        /// Index of the first available row.
        first_index: usize,
    },
    /// The evaluated LHS factor is the zero polynomial.
    ZeroDenominator,
    /// A denominator recurrence produced a rational function rather than a polynomial.
    NonPolynomialQuotient,
    /// The requested row index cannot be represented by `usize`.
    IndexOverflow {
        /// Index of the first available row.
        first_index: usize,
        /// Number of rows already available; `first_index + row_offset` overflowed.
        row_offset: usize,
    },
}

impl fmt::Display for RecurrenceEvaluationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InsufficientInitialRows { required, provided } => write!(
                f,
                "insufficient initial rows: need at least {required}, got {provided}"
            ),
            Self::OffsetBeforeInitialRow {
                n,
                offset,
                first_index,
            } => write!(
                f,
                "cannot evaluate P({n}): offset {offset} refers before first index {first_index}"
            ),
            Self::ZeroDenominator => write!(f, "evaluated denominator is the zero polynomial"),
            Self::NonPolynomialQuotient => write!(
                f,
                "recurrence evaluation did not divide exactly to a polynomial"
            ),
            Self::IndexOverflow {
                first_index,
                row_offset,
            } => write!(
                f,
                "row index overflow: {first_index} + {row_offset} does not fit in usize"
            ),
        }
    }
}

impl std::error::Error for RecurrenceEvaluationError {}

impl Recurrence {
    /// Evaluate the next row after `rows`, where `rows[0]` is `P(first_index)`.
    ///
    /// The step is computed on integer polynomials over one common
    /// denominator (coefficient denominators cleared once, an integer long
    /// division by the left-hand factor); each output coefficient is reduced
    /// once.
    pub fn evaluate_next_rational(
        &self,
        rows: &[Vec<BigRational>],
        first_index: usize,
    ) -> Result<Vec<BigRational>, RecurrenceEvaluationError> {
        IntegerRecurrenceStep::new(self)
            .evaluate_next(rows, first_index)
            .map(|row| row.to_rational())
    }

    /// Generate `total_rows` rows, including the supplied initial rows.
    ///
    /// Collects the first `total_rows` items of [`Self::generate_rows_rational_iter`];
    /// a request with `total_rows <= initial_rows.len()` evaluates no
    /// recurrence step and needs no sufficient seed count.  The first failing
    /// step aborts with its error.
    pub fn generate_rows_rational(
        &self,
        initial_rows: &[Vec<BigRational>],
        first_index: usize,
        total_rows: usize,
    ) -> Result<Vec<Vec<BigRational>>, RecurrenceEvaluationError> {
        self.generate_rows_rational_iter(initial_rows, first_index)
            .take(total_rows)
            .collect()
    }
}

/// A row reference usable by [`IntegerRecurrenceStep::evaluate_next`]: a
/// rational coefficient vector (converted on use) or a row already in
/// integer form.
pub(in crate::recurrence) trait IntegerStepRow {
    /// The row as integer numerators over one denominator.
    fn integer_row(&self) -> Cow<'_, IntegerRowPolynomial>;
}

impl IntegerStepRow for Vec<BigRational> {
    fn integer_row(&self) -> Cow<'_, IntegerRowPolynomial> {
        Cow::Owned(IntegerRowPolynomial::from_rational(self))
    }
}

impl IntegerStepRow for IntegerRowPolynomial {
    fn integer_row(&self) -> Cow<'_, IntegerRowPolynomial> {
        Cow::Borrowed(self)
    }
}

#[derive(Debug, Clone)]
struct ClearedRecurrenceTerm {
    offset: usize,
    deriv_order: usize,
    alternating: bool,
    coefficient: ClearedBivariatePolynomial,
}

/// A [`Recurrence`] with the denominators of every coefficient polynomial
/// cleared once, evaluating a step without per-operation rational
/// normalization.
///
/// At index `n` the right-hand side `sum ± c_k(n, t) D^{d_k} P_{n-r_k} + g(n, t)`
/// is accumulated as an integer polynomial over the least common multiple of
/// the term denominators (cleared coefficient times row denominator); the
/// left-hand factor `f(n, t)` divides it by an integer long division over
/// the rationals ([`integer_poly_divide_over_rationals`]), and the quotient
/// is reduced once.  Rows, errors and their precedence equal the rational
/// evaluation.
#[derive(Debug, Clone)]
pub(in crate::recurrence) struct IntegerRecurrenceStep {
    terms: Vec<ClearedRecurrenceTerm>,
    denominator: Option<ClearedBivariatePolynomial>,
    inhomogeneous: Option<ClearedBivariatePolynomial>,
    max_offset: usize,
    n_degree: usize,
}

impl IntegerRecurrenceStep {
    /// Clear the coefficient denominators of `recurrence`.
    pub(in crate::recurrence) fn new(recurrence: &Recurrence) -> Self {
        let terms: Vec<ClearedRecurrenceTerm> = recurrence
            .terms
            .iter()
            .map(|term| ClearedRecurrenceTerm {
                offset: term.offset,
                deriv_order: term.deriv_order,
                alternating: term.sign == RecurrenceSign::AlternatingN,
                coefficient: ClearedBivariatePolynomial::from_bivariate(&term.coeff),
            })
            .collect();
        let denominator = recurrence
            .denominator
            .as_ref()
            .map(ClearedBivariatePolynomial::from_bivariate);
        let inhomogeneous = recurrence
            .inhomogeneous
            .as_ref()
            .map(ClearedBivariatePolynomial::from_bivariate);
        let n_degree = terms
            .iter()
            .map(|term| term.coefficient.n_degree())
            .chain(denominator.iter().map(ClearedBivariatePolynomial::n_degree))
            .chain(
                inhomogeneous
                    .iter()
                    .map(ClearedBivariatePolynomial::n_degree),
            )
            .max()
            .unwrap_or(0);
        Self {
            max_offset: recurrence.max_offset(),
            terms,
            denominator,
            inhomogeneous,
            n_degree,
        }
    }

    /// Evaluate the next row after `rows` (`rows[0]` is `P(first_index)`),
    /// with the errors of [`Recurrence::evaluate_next_rational`].
    pub(in crate::recurrence) fn evaluate_next<R: IntegerStepRow>(
        &self,
        rows: &[R],
        first_index: usize,
    ) -> Result<IntegerRowPolynomial, RecurrenceEvaluationError> {
        let required = self.max_offset;
        if rows.len() < required {
            return Err(RecurrenceEvaluationError::InsufficientInitialRows {
                required,
                provided: rows.len(),
            });
        }
        let n = first_index.checked_add(rows.len()).ok_or(
            RecurrenceEvaluationError::IndexOverflow {
                first_index,
                row_offset: rows.len(),
            },
        )?;

        // Resolve every reference first; evaluation itself cannot fail, so
        // the first failing term (in order) gives the same error as before.
        let mut row_indices = Vec::with_capacity(self.terms.len());
        for term in &self.terms {
            let row_index = n
                .checked_sub(term.offset)
                .filter(|&reference| reference >= first_index)
                .map(|reference| reference - first_index)
                .filter(|&row_index| row_index < rows.len())
                .ok_or(RecurrenceEvaluationError::OffsetBeforeInitialRow {
                    n,
                    offset: term.offset,
                    first_index,
                })?;
            row_indices.push(row_index);
        }

        let n_powers = integer_index_powers(n, self.n_degree);
        let odd_index = n % 2 == 1;

        // Group the terms by (row, derivative order): `groups` holds the
        // coefficient polynomial `sum ± c_k(n, t) / delta_k` of each group as
        // integer numerators over a group denominator.
        let mut converted: Vec<(usize, Cow<'_, IntegerRowPolynomial>)> = Vec::new();
        let mut groups: Vec<TermGroup> = Vec::new();
        for (term, &row_index) in self.terms.iter().zip(&row_indices) {
            let mut coefficient = term.coefficient.evaluate_numerator(&n_powers);
            if coefficient.is_empty() {
                continue;
            }
            if term.alternating && odd_index {
                for coeff in &mut coefficient {
                    *coeff = -std::mem::take(coeff);
                }
            }
            if !converted.iter().any(|(index, _)| *index == row_index) {
                converted.push((row_index, rows[row_index].integer_row()));
            }
            let key = (row_index, term.deriv_order);
            match groups.iter_mut().find(|group| group.key == key) {
                Some(group) => group.add(coefficient, term.coefficient.denominator()),
                None => groups.push(TermGroup {
                    key,
                    coefficient,
                    denominator: term.coefficient.denominator().clone(),
                }),
            }
        }

        // Products `coefficient * D^d row` with their denominators.
        let mut products: Vec<(Vec<BigInt>, BigInt)> = Vec::with_capacity(groups.len() + 1);
        for group in groups {
            let row = &converted
                .iter()
                .find(|(index, _)| *index == group.key.0)
                .expect("every referenced row is converted")
                .1;
            if group.coefficient.iter().all(Zero::is_zero) {
                continue;
            }
            let derivative = integer_poly_nth_derivative(row.numerators(), group.key.1);
            if derivative.is_empty() {
                continue;
            }
            let product = crate::vec_poly::mul(&group.coefficient, &derivative);
            products.push((product, group.denominator * row.denominator()));
        }
        if let Some(inhomogeneous) = &self.inhomogeneous {
            let value = inhomogeneous.evaluate_numerator(&n_powers);
            if !value.is_empty() {
                products.push((value, inhomogeneous.denominator().clone()));
            }
        }

        let mut common = BigInt::one();
        for (_, denominator) in &products {
            if !denominator.is_one() {
                common = common.lcm(denominator);
            }
        }
        let width = products
            .iter()
            .map(|(poly, _)| poly.len())
            .max()
            .unwrap_or(0);
        let mut numerator = vec![BigInt::zero(); width];
        for (poly, denominator) in &products {
            if denominator == &common {
                for (target, coeff) in numerator.iter_mut().zip(poly) {
                    *target += coeff;
                }
            } else {
                let multiplier = &common / denominator;
                for (target, coeff) in numerator.iter_mut().zip(poly) {
                    if !coeff.is_zero() {
                        *target += coeff * &multiplier;
                    }
                }
            }
        }

        let Some(denominator) = &self.denominator else {
            return Ok(IntegerRowPolynomial::from_scaled(numerator, common));
        };
        let divisor = denominator.evaluate_numerator(&n_powers);
        if divisor.is_empty() {
            return Err(RecurrenceEvaluationError::ZeroDenominator);
        }
        // numerator / common divided by divisor / delta_f, with the content
        // of the divisor moved into the scalar denominator.
        let divisor_content = exact_algebra::integer_polynomial::content(&divisor);
        let divisor: Vec<BigInt> = if divisor_content.is_one() {
            divisor
        } else {
            divisor
                .iter()
                .map(|coeff| coeff / &divisor_content)
                .collect()
        };
        while numerator.last().is_some_and(Zero::is_zero) {
            numerator.pop();
        }
        let (mut quotient, scale) = integer_poly_divide_over_rationals(&numerator, &divisor)
            .ok_or(RecurrenceEvaluationError::NonPolynomialQuotient)?;
        if !denominator.denominator().is_one() {
            for coeff in &mut quotient {
                *coeff *= denominator.denominator();
            }
        }
        Ok(IntegerRowPolynomial::from_scaled(
            quotient,
            common * divisor_content * scale,
        ))
    }
}

/// Terms sharing one row and derivative order: `coefficient / denominator`.
struct TermGroup {
    key: (usize, usize),
    coefficient: Vec<BigInt>,
    denominator: BigInt,
}

impl TermGroup {
    fn add(&mut self, mut coefficient: Vec<BigInt>, denominator: &BigInt) {
        if denominator != &self.denominator {
            let common = self.denominator.lcm(denominator);
            let own = &common / &self.denominator;
            if !own.is_one() {
                for coeff in &mut self.coefficient {
                    *coeff *= &own;
                }
            }
            let other = &common / denominator;
            if !other.is_one() {
                for coeff in &mut coefficient {
                    *coeff *= &other;
                }
            }
            self.denominator = common;
        }
        if self.coefficient.len() < coefficient.len() {
            self.coefficient.resize(coefficient.len(), BigInt::zero());
        }
        for (target, coeff) in self.coefficient.iter_mut().zip(coefficient) {
            *target += coeff;
        }
    }
}

/// The previous rational step (one normalized rational operation per
/// coefficient product), kept as the oracle of the differential tests.
#[cfg(test)]
pub(super) fn evaluate_next_rational_oracle(
    recurrence: &Recurrence,
    rows: &[Vec<BigRational>],
    first_index: usize,
) -> Result<Vec<BigRational>, RecurrenceEvaluationError> {
    let required = recurrence.max_offset();
    if rows.len() < required {
        return Err(RecurrenceEvaluationError::InsufficientInitialRows {
            required,
            provided: rows.len(),
        });
    }

    let n =
        first_index
            .checked_add(rows.len())
            .ok_or(RecurrenceEvaluationError::IndexOverflow {
                first_index,
                row_offset: rows.len(),
            })?;
    let mut rhs = rational_zero_poly();

    for term in &recurrence.terms {
        let Some(reference_index) = n.checked_sub(term.offset) else {
            return Err(RecurrenceEvaluationError::OffsetBeforeInitialRow {
                n,
                offset: term.offset,
                first_index,
            });
        };
        if reference_index < first_index {
            return Err(RecurrenceEvaluationError::OffsetBeforeInitialRow {
                n,
                offset: term.offset,
                first_index,
            });
        }
        let row_index = reference_index - first_index;
        let Some(ref_poly) = rows.get(row_index) else {
            return Err(RecurrenceEvaluationError::OffsetBeforeInitialRow {
                n,
                offset: term.offset,
                first_index,
            });
        };

        let deriv = poly_nth_derivative_rational(ref_poly, term.deriv_order);
        let coeff = bivar_eval_n(&term.coeff, n);
        let product = poly_mul_rational(&coeff, &deriv);
        let sign = match term.sign {
            RecurrenceSign::None => BigRational::one(),
            RecurrenceSign::AlternatingN if n % 2 == 1 => {
                BigRational::from_integer(BigInt::from(-1))
            }
            RecurrenceSign::AlternatingN => BigRational::one(),
        };
        poly_add_scaled_assign(&mut rhs, &product, &sign);
    }

    if let Some(inhomogeneous) = &recurrence.inhomogeneous {
        let inh = bivar_eval_n(inhomogeneous, n);
        poly_add_scaled_assign(&mut rhs, &inh, &BigRational::one());
    }

    if let Some(denominator) = &recurrence.denominator {
        poly_div_exact_rational(&rhs, &bivar_eval_n(denominator, n))
    } else {
        Ok(trim_poly_rational(rhs))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::recurrence::test_support::*;

    #[test]
    fn generation_initial_count_keeps_singular_denominator_rows() {
        let recurrence = Recurrence {
            terms: vec![RecurrenceTerm::new(
                1,
                0,
                BivarPoly {
                    coeffs: vec![vec![BigRational::one()]],
                },
            )],
            denominator: Some(BivarPoly {
                coeffs: vec![vec![br(20, 1)], vec![br(-9, 1)], vec![br(1, 1)]],
            }),
            inhomogeneous: None,
        };

        assert_eq!(recurrence.generation_initial_count(1, 7), 5);
        assert_eq!(recurrence.generation_initial_count(1, 4), 4);
    }

    #[test]
    fn recurrence_generation_reports_index_overflow() {
        let recurrence = Recurrence {
            terms: vec![RecurrenceTerm::new(
                1,
                0,
                BivarPoly::from_coefficients_normalized(vec![vec![BigRational::one()]]),
            )],
            denominator: None,
            inhomogeneous: None,
        };
        assert_eq!(
            recurrence.evaluate_next_rational(&[vec![BigRational::one()]], usize::MAX),
            Err(RecurrenceEvaluationError::IndexOverflow {
                first_index: usize::MAX,
                row_offset: 1,
            })
        );
    }

    /// Deterministic SplitMix64 stream for the differential tests.
    struct Stream(u64);

    impl Stream {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }

        fn below(&mut self, bound: u64) -> u64 {
            self.next() % bound
        }

        fn chance(&mut self, numerator: u64, denominator: u64) -> bool {
            self.below(denominator) < numerator
        }

        fn small_integer(&mut self, bound: i64) -> BigInt {
            BigInt::from(self.below(2 * bound as u64 + 1) as i64 - bound)
        }

        /// Mostly small integers, sometimes rationals or 100-bit values.
        fn coefficient(&mut self) -> BigRational {
            let numerator = match self.below(10) {
                0 => {
                    let big = BigInt::from(self.next()) << 40u32;
                    if self.chance(1, 2) {
                        -big - BigInt::from(self.next())
                    } else {
                        big + BigInt::from(self.next())
                    }
                }
                _ => self.small_integer(5),
            };
            let denominator = if self.chance(1, 4) {
                BigInt::from(self.below(12) + 1)
            } else {
                BigInt::one()
            };
            BigRational::new(numerator, denominator)
        }

        fn bivariate(&mut self, n_degree: usize, t_degree: usize) -> BivarPoly {
            let coeffs = (0..=n_degree)
                .map(|_| {
                    (0..=t_degree)
                        .map(|_| {
                            if self.chance(1, 3) {
                                BigRational::zero()
                            } else {
                                self.coefficient()
                            }
                        })
                        .collect()
                })
                .collect();
            BivarPoly { coeffs }
        }

        fn row(&mut self) -> Vec<BigRational> {
            let length = self.below(5) as usize + 1;
            let mut row: Vec<BigRational> = (0..length).map(|_| self.coefficient()).collect();
            if self.chance(1, 8) {
                row = vec![BigRational::zero(); length];
            }
            if self.chance(1, 6) {
                // Untrimmed input rows are accepted.
                row.push(BigRational::zero());
            }
            row
        }
    }

    fn bivariate_product(lhs: &BivarPoly, rhs: &BivarPoly) -> BivarPoly {
        let n_len = lhs.coeffs.len() + rhs.coeffs.len() - 1;
        let width = lhs.coefficient_width() + rhs.coefficient_width() - 1;
        let mut coeffs = vec![vec![BigRational::zero(); width]; n_len];
        for (i, lhs_row) in lhs.coeffs.iter().enumerate() {
            for (j, a) in lhs_row.iter().enumerate() {
                for (k, rhs_row) in rhs.coeffs.iter().enumerate() {
                    for (l, b) in rhs_row.iter().enumerate() {
                        coeffs[i + k][j + l] += a * b;
                    }
                }
            }
        }
        BivarPoly { coeffs }
    }

    /// A random recurrence, often with a left-hand factor that divides every
    /// term (so that long rows exist), sometimes vanishing at an index in the
    /// generated range or not dividing.
    fn random_recurrence(stream: &mut Stream) -> Recurrence {
        let term_count = stream.below(4) as usize + 1;
        let mut terms: Vec<RecurrenceTerm> = (0..term_count)
            .map(|_| {
                let offset = if stream.chance(1, 40) {
                    0
                } else {
                    stream.below(3) as usize + 1
                };
                let n_degree = stream.below(3) as usize;
                let t_degree = stream.below(3) as usize;
                let sign = if stream.chance(1, 3) {
                    RecurrenceSign::AlternatingN
                } else {
                    RecurrenceSign::None
                };
                RecurrenceTerm::new(
                    offset,
                    stream.below(3) as usize,
                    stream.bivariate(n_degree, t_degree),
                )
                .with_sign(sign)
            })
            .collect();
        if stream.chance(1, 4) {
            // A repeated (offset, derivative) pair with another sign.
            let mut copy = terms[0].clone();
            copy.sign = match copy.sign {
                RecurrenceSign::None => RecurrenceSign::AlternatingN,
                RecurrenceSign::AlternatingN => RecurrenceSign::None,
            };
            copy.coeff = stream.bivariate(1, 1);
            terms.push(copy);
        }
        let mut inhomogeneous = if stream.chance(1, 3) {
            let (n_degree, t_degree) = (stream.below(2) as usize, stream.below(3) as usize);
            Some(stream.bivariate(n_degree, t_degree))
        } else {
            None
        };
        let denominator = match stream.below(5) {
            0 | 1 => None,
            2 => {
                // Scalar in t: vanishes at n = root when root is in range.
                let root = stream.below(12) as i64;
                let scale = stream.coefficient();
                let scale = if scale.is_zero() {
                    BigRational::one()
                } else {
                    scale
                };
                Some(BivarPoly {
                    coeffs: vec![vec![-scale.clone() * BigInt::from(root)], vec![scale]],
                })
            }
            _ => {
                // A factor in t; it divides every term unless one is left out.
                let n_degree = stream.below(2) as usize;
                let mut factor = stream.bivariate(n_degree, 1);
                if factor.coeffs.iter().all(|row| row[1].is_zero()) {
                    factor.coeffs[0][1] = br(stream.below(5) as i64 + 1, 2);
                }
                let keep_dividing = !stream.chance(1, 4);
                for (index, term) in terms.iter_mut().enumerate() {
                    if keep_dividing || index > 0 {
                        term.coeff = bivariate_product(&term.coeff, &factor);
                    }
                }
                if let Some(g) = inhomogeneous.as_mut() {
                    *g = bivariate_product(g, &factor);
                }
                Some(factor)
            }
        };
        Recurrence {
            terms,
            denominator,
            inhomogeneous,
        }
    }

    /// Rows from the oracle step with the full history, until the first error.
    fn oracle_rows(
        recurrence: &Recurrence,
        seeds: &[Vec<BigRational>],
        first_index: usize,
        total: usize,
    ) -> Vec<Result<Vec<BigRational>, RecurrenceEvaluationError>> {
        let mut rows = Vec::new();
        let mut out = Vec::new();
        for seed in seeds.iter().take(total) {
            rows.push(seed.clone());
            out.push(Ok(seed.clone()));
        }
        while out.len() < total {
            match evaluate_next_rational_oracle(recurrence, &rows, first_index) {
                Ok(row) => {
                    rows.push(row.clone());
                    out.push(Ok(row));
                }
                Err(error) => {
                    out.push(Err(error));
                    break;
                }
            }
        }
        out
    }

    #[test]
    fn integer_rows_match_the_rational_oracle_on_random_recurrences() {
        let mut stream = Stream(0x5eed_0106);
        let mut outcomes = [0usize; 4];
        for case in 0..600 {
            let recurrence = random_recurrence(&mut stream);
            let seed_count = recurrence.max_offset() + stream.below(2) as usize;
            let seed_count = if stream.chance(1, 30) {
                seed_count.saturating_sub(1)
            } else {
                seed_count
            };
            let seeds: Vec<_> = (0..seed_count).map(|_| stream.row()).collect();
            let first_index = stream.below(4) as usize;
            let total = seed_count + 12;
            let expected = oracle_rows(&recurrence, &seeds, first_index, total);
            let actual: Vec<_> = recurrence
                .generate_rows_rational_iter(&seeds, first_index)
                .take(total)
                .collect();
            assert_eq!(
                actual, expected,
                "case {case}: {recurrence:?} seeds {seeds:?}"
            );
            match expected.last() {
                Some(Err(RecurrenceEvaluationError::ZeroDenominator)) => outcomes[1] += 1,
                Some(Err(RecurrenceEvaluationError::NonPolynomialQuotient)) => outcomes[2] += 1,
                Some(Err(_)) => outcomes[3] += 1,
                _ => outcomes[0] += 1,
            }
            // The public one-step evaluation on the full prefix, too.
            let prefix: Vec<_> = expected
                .iter()
                .take_while(|row| row.is_ok())
                .map(|row| row.clone().unwrap())
                .collect();
            for cut in [seed_count, prefix.len()] {
                let rows = &prefix[..cut.min(prefix.len())];
                assert_eq!(
                    recurrence.evaluate_next_rational(rows, first_index),
                    evaluate_next_rational_oracle(&recurrence, rows, first_index),
                    "case {case}, cut {cut}"
                );
            }
        }
        // Every outcome class is exercised.
        assert!(outcomes.iter().all(|&count| count > 10), "{outcomes:?}");
    }

    #[test]
    fn integer_rows_match_the_oracle_on_long_rational_rows() {
        // Rows with growing rational coefficients: P_n = (1/2 + n t/3) P_{n-1}
        // + (2/5) t (1 - t) P'_{n-1} - (-1)^n (1/7) P_{n-2} + n/11.
        let recurrence = Recurrence {
            terms: vec![
                RecurrenceTerm::new(
                    1,
                    0,
                    BivarPoly {
                        coeffs: vec![vec![br(1, 2), br(0, 1)], vec![br(0, 1), br(1, 3)]],
                    },
                ),
                RecurrenceTerm::new(
                    1,
                    1,
                    BivarPoly {
                        coeffs: vec![vec![br(0, 1), br(2, 5), br(-2, 5)]],
                    },
                ),
                RecurrenceTerm::new(
                    2,
                    0,
                    BivarPoly {
                        coeffs: vec![vec![br(-1, 7)]],
                    },
                )
                .with_sign(RecurrenceSign::AlternatingN),
            ],
            denominator: None,
            inhomogeneous: Some(BivarPoly {
                coeffs: vec![vec![br(0, 1)], vec![br(1, 11)]],
            }),
        };
        let seeds = vec![vec![br(1, 1)], vec![br(3, 4), br(-5, 6)]];
        let expected = oracle_rows(&recurrence, &seeds, 0, 60);
        let actual: Vec<_> = recurrence
            .generate_rows_rational_iter(&seeds, 0)
            .take(60)
            .collect();
        assert_eq!(actual, expected);
        assert!(expected.iter().all(Result::is_ok));
    }

    #[test]
    fn integer_division_over_rationals_matches_rational_division() {
        let mut stream = Stream(0xd1_7150);
        for _ in 0..2000 {
            let divisor_length = stream.below(4) as usize + 1;
            let mut divisor: Vec<BigInt> = (0..divisor_length)
                .map(|_| stream.small_integer(6))
                .collect();
            if divisor.last().unwrap().is_zero() {
                *divisor.last_mut().unwrap() = BigInt::from(stream.below(5) as i64 + 2);
            }
            let quotient_length = stream.below(6) as usize;
            let quotient: Vec<BigInt> = (0..quotient_length)
                .map(|_| stream.small_integer(50))
                .collect();
            let mut numerator = if quotient.is_empty() {
                Vec::new()
            } else {
                crate::vec_poly::mul(&quotient, &divisor)
            };
            if stream.chance(1, 3) && !numerator.is_empty() {
                numerator[0] += BigInt::from(stream.below(3) as i64);
            }
            if stream.chance(1, 3) {
                // Rational quotients: scale the divisor.
                for coeff in &mut divisor {
                    *coeff *= BigInt::from(stream.below(3) + 2);
                }
            }
            while numerator.last().is_some_and(Zero::is_zero) {
                numerator.pop();
            }
            let rational = |poly: &[BigInt]| -> Vec<BigRational> {
                poly.iter()
                    .cloned()
                    .map(BigRational::from_integer)
                    .collect()
            };
            let expected = if numerator.is_empty() {
                Ok(rational_zero_poly())
            } else {
                poly_div_exact_rational(&rational(&numerator), &rational(&divisor))
            };
            let actual = integer_poly_divide_over_rationals(&numerator, &divisor)
                .map(|(quotient, scale)| {
                    IntegerRowPolynomial::from_scaled(quotient, scale).to_rational()
                })
                .ok_or(RecurrenceEvaluationError::NonPolynomialQuotient);
            assert_eq!(actual, expected, "{numerator:?} / {divisor:?}");
        }
    }

    #[test]
    fn integer_rows_keep_errors_and_their_precedence() {
        // P_n = P_{n-1} / (n - 3): zero denominator at n = 3, after the
        // offset checks.
        let recurrence = Recurrence {
            terms: vec![RecurrenceTerm::new(
                1,
                0,
                BivarPoly {
                    coeffs: vec![vec![br(1, 1)]],
                },
            )],
            denominator: Some(BivarPoly {
                coeffs: vec![vec![br(-3, 1)], vec![br(1, 1)]],
            }),
            inhomogeneous: None,
        };
        let rows = vec![vec![br(1, 1)]; 3];
        for (rows, first_index) in [
            (&rows[..], 0),
            (&rows[..0], 0),
            (&rows[..1], usize::MAX),
            (&rows[..2], 1),
        ] {
            assert_eq!(
                recurrence.evaluate_next_rational(rows, first_index),
                evaluate_next_rational_oracle(&recurrence, rows, first_index)
            );
        }
        assert_eq!(
            recurrence.evaluate_next_rational(&rows, 0),
            Err(RecurrenceEvaluationError::ZeroDenominator)
        );
        // A zero right-hand side over a vanishing factor is still an error.
        assert_eq!(
            recurrence.evaluate_next_rational(&vec![vec![br(0, 1)]; 3], 0),
            Err(RecurrenceEvaluationError::ZeroDenominator)
        );
        // A self-reference (offset 0) fails before the denominator is seen.
        let mut self_referential = recurrence.clone();
        self_referential.terms.push(RecurrenceTerm::new(
            0,
            0,
            BivarPoly {
                coeffs: vec![vec![br(1, 1)]],
            },
        ));
        assert_eq!(
            self_referential.evaluate_next_rational(&rows, 0),
            evaluate_next_rational_oracle(&self_referential, &rows, 0)
        );
    }
}
