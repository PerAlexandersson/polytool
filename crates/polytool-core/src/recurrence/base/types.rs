//! Core recurrence data types: search options, bivariate coefficients,
//! recurrence terms, scalar recurrences and normal-ordered Weyl operators.

use super::*;
use num_traits::One;
use num_traits::Zero;

/// Options controlling the search space for `find_polynomial_recurrence`.
#[derive(Debug, Clone)]
pub struct RecurrenceOptions {
    /// Max degree of coefficient polynomials in the variable t.
    pub var_deg: usize,
    /// Max degree of coefficient polynomials in the index n.
    pub idx_deg: usize,
    /// Max order of differentiation (0 = no derivatives).
    pub diff_deg: usize,
    /// How many previous terms the recurrence may use.
    pub rec_len: usize,
    /// If false, allow an additive inhomogeneous polynomial g(n,t).
    pub homogeneous: bool,
    /// Max degree in t of the inhomogeneous term g(n,t).
    ///
    /// Only used when `homogeneous == false`.
    pub inhomo_var_deg: usize,
    /// Max degree in n of the inhomogeneous term g(n,t).
    ///
    /// Only used when `homogeneous == false`.
    pub inhomo_idx_deg: usize,
    /// Degree in t of the LHS factor f(n,t) beyond the implicit constant 1.
    pub denom_var_deg: usize,
    /// Degree in n of the LHS factor f(n,t) beyond the implicit constant 1.
    pub denom_idx_deg: usize,
    /// Also allow recurrence coefficient terms multiplied by (-1)^n.
    pub alternating_sign: bool,
    /// Use modular consistency checks to reject candidates before exact solving.
    ///
    /// Modular rejection is used only with a full-column-rank certificate;
    /// rank-deficient images fall back to exact rational solving.
    pub modular_prefilter: bool,
    /// Power `e` of a monomial `x^e` multiplying the left-hand factor: the
    /// rule is `x^e f(n, t) P(n) = ...`, so after division its coefficients
    /// carry the negative powers `x^(-e)` while `f` keeps its constant term
    /// 1 (0, the default, is the historical form).  Row generation divides
    /// exactly by `x^e f(n, t)`; a row that is not divisible is the typed
    /// error [`RecurrenceEvaluationError::NonPolynomialQuotient`].  The
    /// modular prefilter is skipped when `e > 0`.
    pub leader_x_power: usize,
}

impl Default for RecurrenceOptions {
    fn default() -> Self {
        Self {
            var_deg: 1,
            idx_deg: 1,
            diff_deg: 0,
            rec_len: 2,
            homogeneous: true,
            inhomo_var_deg: 1,
            inhomo_idx_deg: 1,
            denom_var_deg: 0,
            denom_idx_deg: 0,
            alternating_sign: false,
            modular_prefilter: true,
            leader_x_power: 0,
        }
    }
}

impl RecurrenceOptions {
    /// Return these options with alternating `(-1)^n` recurrence terms enabled
    /// or disabled.
    pub fn with_alternating_sign(mut self, alternating_sign: bool) -> Self {
        self.alternating_sign = alternating_sign;
        self
    }
}

// ---------------------------------------------------------------------------
// Data types
// ---------------------------------------------------------------------------

/// A polynomial in two variables (n, t).
///
/// Stored as `coeffs[i][j]` = coefficient of n^i t^j.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct BivarPoly {
    /// Coefficient array: `coeffs[i][j]` is the coefficient of `n^i t^j`. Rows may have
    /// different lengths; missing entries are zero.
    pub coeffs: Vec<Vec<BigRational>>,
}

// The row-slice entry points also serve callers with borrowed coefficient matrices.
#[doc(hidden)]
pub fn bivariate_variable_width(rows: &[Vec<BigRational>]) -> usize {
    rows.iter().map(Vec::len).max().unwrap_or(0)
}

#[doc(hidden)]
pub fn bivariate_variable_coefficient(rows: &[Vec<BigRational>], power: usize) -> Vec<BigRational> {
    let mut column = rows
        .iter()
        .map(|row| row.get(power).cloned().unwrap_or_default())
        .collect();
    crate::vec_poly::strip_trailing_zeros(&mut column);
    column
}

#[doc(hidden)]
pub fn add_bivariate_rows(
    left: &[Vec<BigRational>],
    right: &[Vec<BigRational>],
) -> Vec<Vec<BigRational>> {
    let height = left.len().max(right.len());
    let mut rows = left.to_vec();
    rows.resize_with(height, Vec::new);
    for (sum, rhs) in rows.iter_mut().zip(right) {
        if sum.len() < rhs.len() {
            sum.resize(rhs.len(), BigRational::zero());
        }
        for (target, value) in sum.iter_mut().zip(rhs) {
            *target = exact_algebra::rational::add_big_rationals(target, value);
        }
    }
    rows
}

impl BivarPoly {
    /// Construct from integer rows, with entry `[i][j]` the coefficient of `n^i x^j`.
    pub fn from_integer_rows(rows: &[&[i64]]) -> Self {
        Self::from_coefficients_normalized(rational_rows_from_integers(rows))
    }

    /// Construct the sum of the monomials `(index power, variable power, coefficient)`.
    /// Repeated powers add. The result retains the largest supplied powers in each variable.
    ///
    /// # Panics
    ///
    /// Panics if the powers require a coefficient matrix too large to represent.
    pub fn from_integer_monomials(monomials: &[(usize, usize, i64)]) -> Self {
        let height = monomials
            .iter()
            .map(|m| m.0)
            .max()
            .unwrap_or(0)
            .checked_add(1)
            .expect("index power too large for a coefficient matrix");
        let width = monomials
            .iter()
            .map(|m| m.1)
            .max()
            .unwrap_or(0)
            .checked_add(1)
            .expect("variable power too large for a coefficient matrix");
        let mut rows = vec![vec![BigRational::zero(); width]; height];
        for &(i, j, coefficient) in monomials {
            rows[i][j] += BigInt::from(coefficient);
        }
        Self { coeffs: rows }
    }

    /// Construct a rectangular coefficient matrix, padding ragged rows with
    /// exact zeros. Empty input is normalized to the zero polynomial.
    pub fn from_coefficients_normalized(mut coeffs: Vec<Vec<BigRational>>) -> Self {
        let width = bivariate_variable_width(&coeffs).max(1);
        if coeffs.is_empty() {
            coeffs.push(Vec::new());
        }
        for row in &mut coeffs {
            row.resize(width, BigRational::zero());
        }
        Self { coeffs }
    }

    pub(super) fn coefficient(&self, i: usize, j: usize) -> Option<&BigRational> {
        self.coeffs.get(i).and_then(|row| row.get(j))
    }

    /// Remove trailing zero coefficients and high zero rows. Zero has no rows.
    pub fn normalized(mut self) -> Self {
        for row in &mut self.coeffs {
            crate::vec_poly::strip_trailing_zeros(row);
        }
        while self.coeffs.last().is_some_and(Vec::is_empty) {
            self.coeffs.pop();
        }
        self
    }

    /// Coefficientwise sum, retaining the stored extent of each row.
    pub fn add(&self, other: &Self) -> Self {
        Self {
            coeffs: add_bivariate_rows(&self.coeffs, &other.coeffs),
        }
    }

    /// Coefficient of the given variable power as a stripped polynomial in the index.
    pub fn variable_coefficient(&self, power: usize) -> Vec<BigRational> {
        bivariate_variable_coefficient(&self.coeffs, power)
    }

    /// Stored width in the polynomial variable, including explicitly padded zeros.
    pub fn variable_width(&self) -> usize {
        bivariate_variable_width(&self.coeffs)
    }

    #[doc(hidden)]
    pub fn normalized_coefficients(&self) -> Vec<Vec<BigRational>> {
        Self::from_coefficients_normalized(self.coeffs.clone()).coeffs
    }

    /// Substitute `n + shift` for the recurrence index `n`.
    ///
    /// The coefficients are brought to a common denominator once, shifted
    /// with integer arithmetic and reduced once per coefficient.
    pub fn shift_index(&self, shift: i64) -> Self {
        let width = self.variable_width().max(1);
        let mut shifted = vec![vec![BigInt::zero(); width]; self.coeffs.len().max(1)];
        let (scale, integers) =
            crate::vec_poly::clear_denominators_with_scale_iter(self.coeffs.iter().flatten());
        let shift = BigInt::from(shift);
        let mut power = vec![BigInt::one()];
        let mut integers = integers.into_iter();

        for (n_degree, row) in self.coeffs.iter().enumerate() {
            debug_assert_eq!(power.len(), n_degree + 1);
            for (variable_degree, coefficient) in integers.by_ref().take(row.len()).enumerate() {
                if coefficient.is_zero() {
                    continue;
                }
                for (new_n_degree, factor) in power.iter().enumerate() {
                    if !factor.is_zero() {
                        shifted[new_n_degree][variable_degree] += &coefficient * factor;
                    }
                }
            }

            let mut next_power = vec![BigInt::zero(); power.len() + 1];
            for (degree, coefficient) in power.iter().enumerate() {
                next_power[degree] += coefficient * &shift;
                next_power[degree + 1] += coefficient;
            }
            power = next_power;
        }

        let shifted = shifted
            .into_iter()
            .map(|row| {
                row.into_iter()
                    .map(|value| {
                        if scale.is_one() {
                            BigRational::from_integer(value)
                        } else {
                            exact_algebra::rational::reduced_big_rational(value, scale.clone())
                        }
                    })
                    .collect()
            })
            .collect();
        Self::from_coefficients_normalized(shifted)
    }

    /// The former rational [`Self::shift_index`], kept as the test oracle.
    #[cfg(test)]
    fn shift_index_oracle(&self, shift: i64) -> Self {
        let width = self.variable_width().max(1);
        let mut shifted = vec![vec![BigRational::zero(); width]; self.coeffs.len().max(1)];
        let shift = BigRational::from_integer(BigInt::from(shift));
        let mut power = vec![BigRational::one()];

        for (n_degree, row) in self.coeffs.iter().enumerate() {
            debug_assert_eq!(power.len(), n_degree + 1);
            for (variable_degree, coefficient) in row.iter().enumerate() {
                for (new_n_degree, factor) in power.iter().enumerate() {
                    shifted[new_n_degree][variable_degree] += coefficient * factor;
                }
            }

            let mut next_power = vec![BigRational::zero(); power.len() + 1];
            for (degree, coefficient) in power.iter().enumerate() {
                next_power[degree] += coefficient * &shift;
                next_power[degree + 1] += coefficient;
            }
            power = next_power;
        }

        Self::from_coefficients_normalized(shifted)
    }

    pub(super) fn negated(mut self) -> Self {
        for row in &mut self.coeffs {
            for coefficient in row {
                *coefficient = -coefficient.clone();
            }
        }
        self
    }
}

/// Extra sign factor attached to one recurrence term.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum RecurrenceSign {
    /// No extra sign factor.
    #[default]
    None,
    /// Multiply the term by (-1)^n.
    AlternatingN,
}

impl RecurrenceSign {
    #[doc(hidden)]
    pub fn from_family_index(sign_idx: usize) -> Self {
        match sign_idx {
            0 => Self::None,
            1 => Self::AlternatingN,
            _ => unreachable!("invalid recurrence sign family"),
        }
    }
}

/// One term in a recurrence: sign(n) * coeff(n,t) * D^d P_{n-r}(t).
#[derive(Debug, Clone)]
pub struct RecurrenceTerm {
    /// Recurrence offset r (P_{n-r}).
    pub offset: usize,
    /// Derivative order d.
    pub deriv_order: usize,
    /// Optional multiplicative sign factor.
    pub sign: RecurrenceSign,
    /// Coefficient polynomial c(n,t).
    pub coeff: BivarPoly,
}

impl RecurrenceTerm {
    /// Construct an ordinary non-alternating recurrence term.
    pub fn new(offset: usize, deriv_order: usize, coeff: BivarPoly) -> Self {
        Self {
            offset,
            deriv_order,
            sign: RecurrenceSign::None,
            coeff,
        }
    }

    /// Return this term with a different sign factor.
    pub fn with_sign(mut self, sign: RecurrenceSign) -> Self {
        self.sign = sign;
        self
    }

    /// True when this term is multiplied by `(-1)^n`.
    pub fn is_alternating(&self) -> bool {
        self.sign == RecurrenceSign::AlternatingN
    }
}

/// A polynomial recurrence found by `find_polynomial_recurrence`.
#[derive(Debug, Clone)]
pub struct Recurrence {
    /// RHS terms: each is c(n,t) D^d P_{n-r}.
    pub terms: Vec<RecurrenceTerm>,
    /// LHS factor f(n,t) if non-trivial (None means f = 1).
    pub denominator: Option<BivarPoly>,
    /// Inhomogeneous additive term g(n,t), if present.
    pub inhomogeneous: Option<BivarPoly>,
}

/// A Weyl-algebra operator in normal order,
/// `sum_d coefficients[d](n,x) D_x^d`.
///
/// Putting every derivative to the right is no loss of generality because
/// `D_x x = x D_x + 1`.  The representation is therefore directly usable by
/// exact linear recurrence fitting.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WeylOperator {
    /// Polynomial coefficient multiplying each derivative order.
    pub coefficients: Vec<BivarPoly>,
}

impl WeylOperator {
    /// Construct a normal-ordered Weyl operator.
    pub fn new(coefficients: Vec<BivarPoly>) -> Self {
        Self { coefficients }
    }

    /// The zero operator.
    pub fn zero() -> Self {
        Self {
            coefficients: Vec::new(),
        }
    }

    /// The identity operator.
    pub fn identity() -> Self {
        Self {
            coefficients: vec![BivarPoly {
                coeffs: vec![vec![BigRational::one()]],
            }],
        }
    }

    /// True when all normal-form coefficients vanish.
    pub fn is_zero(&self) -> bool {
        self.coefficients.iter().all(BivarPoly::is_zero)
    }
}

// ---------------------------------------------------------------------------
// BivarPoly helpers
// ---------------------------------------------------------------------------

impl BivarPoly {
    /// True when all coefficients are zero.
    pub fn is_zero(&self) -> bool {
        self.coeffs
            .iter()
            .all(|row| row.iter().all(|c| c.is_zero()))
    }

    /// True when the polynomial equals the constant 1.
    pub fn is_one(&self) -> bool {
        if !self.coefficient(0, 0).is_some_and(|c| c.is_one()) {
            return false;
        }
        for (i, row) in self.coeffs.iter().enumerate() {
            for (j, c) in row.iter().enumerate() {
                if i == 0 && j == 0 {
                    if !c.is_one() {
                        return false;
                    }
                } else if !c.is_zero() {
                    return false;
                }
            }
        }
        true
    }

    /// True when the polynomial is a single monomial.
    pub(super) fn is_monomial(&self) -> bool {
        let count = self
            .coeffs
            .iter()
            .flat_map(|row| row.iter())
            .filter(|c| !c.is_zero())
            .count();
        count <= 1
    }

    /// Number of non-zero terms.
    pub(super) fn num_terms(&self) -> usize {
        self.coeffs
            .iter()
            .flat_map(|row| row.iter())
            .filter(|c| !c.is_zero())
            .count()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn constant(value: i64) -> BivarPoly {
        BivarPoly {
            coeffs: vec![vec![BigRational::from_integer(BigInt::from(value))]],
        }
    }

    #[test]
    fn index_shifts_match_the_rational_oracle() {
        let mut state = 0x5EED_B501u64;
        let mut next = |bound: u64| {
            state = exact_algebra::test_random::lcg64(state);
            (state >> 33) % bound
        };
        for round in 0..300 {
            let rows = next(6) as usize;
            let coeffs: Vec<Vec<BigRational>> = (0..rows)
                .map(|_| {
                    (0..next(5) as usize)
                        .map(|_| {
                            let numerator =
                                BigInt::from(next(1 << 21) as i64 - (1 << 20)).pow(1 + round % 3);
                            let denominator = if next(2) == 0 {
                                BigInt::one()
                            } else {
                                BigInt::from(1 + next(1 << 12)).pow(1 + round % 4)
                            };
                            if next(4) == 0 {
                                BigRational::zero()
                            } else {
                                BigRational::new(numerator, denominator)
                            }
                        })
                        .collect()
                })
                .collect();
            let poly = BivarPoly { coeffs };
            for shift in [-3, -1, 0, 1, 2, 7] {
                assert_eq!(poly.shift_index(shift), poly.shift_index_oracle(shift));
            }
        }
    }

    #[test]
    fn weyl_operator_zero_detection() {
        // The canonical zero, explicit zero coefficients (also ragged and nested), and
        // nonzero operators in any derivative slot.
        assert!(WeylOperator::zero().is_zero());
        assert!(WeylOperator::new(vec![constant(0), constant(0)]).is_zero());
        let ragged_zero = BivarPoly {
            coeffs: vec![vec![], vec![BigRational::zero(), BigRational::zero()]],
        };
        assert!(WeylOperator::new(vec![ragged_zero]).is_zero());
        assert!(!WeylOperator::identity().is_zero());
        assert!(!WeylOperator::new(vec![constant(0), constant(0), constant(3)]).is_zero());
        // A nonzero entry hidden at high degree in the second variable.
        let hidden = BivarPoly {
            coeffs: vec![
                vec![BigRational::zero()],
                vec![BigRational::zero(), BigRational::zero(), BigRational::one()],
            ],
        };
        assert!(!WeylOperator::new(vec![hidden]).is_zero());
    }
}

#[cfg(test)]
mod bivariate_shape_tests {
    use super::*;

    #[test]
    fn integer_constructors_combine_duplicates_and_preserve_dimensions() {
        let polynomial = BivarPoly::from_integer_monomials(&[(1, 0, 3), (0, 1, 5), (1, 0, -3)]);
        assert_eq!(polynomial, BivarPoly::from_integer_rows(&[&[0, 5], &[]]));
        assert_eq!(
            BivarPoly::from_integer_monomials(&[]),
            BivarPoly::from_integer_rows(&[])
        );
    }

    #[test]
    fn ragged_rows_and_zero_shapes() {
        let q = crate::recurrence::algebra::q;
        let p = BivarPoly {
            coeffs: vec![vec![], vec![q(1), q(0)], vec![]],
        };
        assert_eq!(p.variable_width(), 2);
        assert_eq!(p.variable_coefficient(0), [q(0), q(1)]);
        assert!(p.variable_coefficient(1).is_empty());
        assert_eq!(p.clone().normalized().coeffs, [vec![], vec![q(1)]]);
        let negative = BivarPoly {
            coeffs: vec![vec![], vec![q(-1)]],
        };
        let sum = p.add(&negative);
        assert_eq!(sum.coeffs, [vec![], vec![q(0); 2], vec![]]);
        assert!(sum.normalized().coeffs.is_empty());
    }
}
