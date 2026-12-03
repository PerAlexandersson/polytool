//! Sparse integer polynomials in at most four variables.

use crate::BigRational as Q;
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};
use std::collections::{BTreeMap, HashMap};
use std::fmt;

/// Maximum number of variables of a [`SparseIntegerPolynomial`].
pub const MAXIMUM_VARIABLES: usize = 4;
const FIELD_BITS: u32 = 16;
const FIELD_MASK: u64 = 0xFFFF;

/// Exponent vector packed into one word, variable 0 in the most significant
/// field, so that integer order is the lexicographic monomial order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct Monomial(u64);

impl Monomial {
    const ONE: Self = Self(0);

    fn shift(variable: usize) -> u32 {
        FIELD_BITS * (MAXIMUM_VARIABLES - 1 - variable) as u32
    }

    fn variable(variable: usize, exponent: u32) -> Self {
        assert!(u64::from(exponent) <= FIELD_MASK, "exponent overflow");
        Self(u64::from(exponent) << Self::shift(variable))
    }

    fn exponent(self, variable: usize) -> u32 {
        ((self.0 >> Self::shift(variable)) & FIELD_MASK) as u32
    }

    fn with_exponent(self, variable: usize, exponent: u32) -> Self {
        assert!(u64::from(exponent) <= FIELD_MASK, "exponent overflow");
        let shift = Self::shift(variable);
        Self((self.0 & !(FIELD_MASK << shift)) | (u64::from(exponent) << shift))
    }

    fn divides(self, other: Self) -> bool {
        (0..MAXIMUM_VARIABLES).all(|v| self.exponent(v) <= other.exponent(v))
    }
}

/// A polynomial with integer coefficients in at most four variables.
///
/// Terms are stored sparsely in ascending lexicographic order with variable 0
/// most significant; zero coefficients never occur. Exponents are at most
/// 65535 per variable (checked). Variables are identified by index only; the
/// caller assigns names (for example `a`, `y`, `R`, `ε`).
#[derive(Clone, PartialEq, Eq, Hash, Default)]
pub struct SparseIntegerPolynomial {
    terms: Vec<(Monomial, BigInt)>,
}

impl fmt::Debug for SparseIntegerPolynomial {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.display_with(&["v0", "v1", "v2", "v3"]))
    }
}

impl SparseIntegerPolynomial {
    fn from_map(map: HashMap<Monomial, BigInt>) -> Self {
        let mut terms: Vec<(Monomial, BigInt)> =
            map.into_iter().filter(|(_, c)| !c.is_zero()).collect();
        terms.sort_unstable_by_key(|(m, _)| *m);
        Self { terms }
    }

    fn from_btree(map: BTreeMap<Monomial, BigInt>) -> Self {
        Self {
            terms: map.into_iter().filter(|(_, c)| !c.is_zero()).collect(),
        }
    }

    /// The zero polynomial.
    pub fn zero() -> Self {
        Self::default()
    }

    /// The constant polynomial `c`.
    pub fn constant(c: BigInt) -> Self {
        if c.is_zero() {
            Self::zero()
        } else {
            Self {
                terms: vec![(Monomial::ONE, c)],
            }
        }
    }

    /// The constant polynomial one.
    pub fn one() -> Self {
        Self::constant(BigInt::one())
    }

    /// The monomial `variable^exponent`.
    ///
    /// # Panics
    ///
    /// Panics if `variable >= 4` or the exponent exceeds 65535.
    pub fn variable_power(variable: usize, exponent: u32) -> Self {
        assert!(variable < MAXIMUM_VARIABLES, "at most four variables");
        Self {
            terms: vec![(Monomial::variable(variable, exponent), BigInt::one())],
        }
    }

    /// The variable itself.
    pub fn variable(variable: usize) -> Self {
        Self::variable_power(variable, 1)
    }

    /// Build from `(exponents, coefficient)` pairs; repeated exponents add up.
    pub fn from_terms(terms: impl IntoIterator<Item = ([u32; MAXIMUM_VARIABLES], BigInt)>) -> Self {
        let mut map = HashMap::new();
        for (exponents, coefficient) in terms {
            let mut monomial = Monomial::ONE;
            for (v, &e) in exponents.iter().enumerate() {
                monomial = monomial.with_exponent(v, e);
            }
            *map.entry(monomial).or_insert_with(BigInt::zero) += coefficient;
        }
        Self::from_map(map)
    }

    /// Terms as `(exponents, coefficient)` in ascending lexicographic order.
    pub fn terms(&self) -> impl Iterator<Item = ([u32; MAXIMUM_VARIABLES], &BigInt)> + '_ {
        self.terms
            .iter()
            .map(|(m, c)| (std::array::from_fn(|v| m.exponent(v)), c))
    }

    /// Whether this is the zero polynomial.
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    /// The constant value when the polynomial has no variable.
    pub fn as_constant(&self) -> Option<BigInt> {
        match self.terms.as_slice() {
            [] => Some(BigInt::zero()),
            [(m, c)] if *m == Monomial::ONE => Some(c.clone()),
            _ => None,
        }
    }

    /// Number of nonzero terms.
    pub fn term_count(&self) -> usize {
        self.terms.len()
    }

    /// Degree in one variable; zero for the zero polynomial.
    pub fn degree_in(&self, variable: usize) -> u32 {
        self.terms
            .iter()
            .map(|(m, _)| m.exponent(variable))
            .max()
            .unwrap_or(0)
    }

    /// Total degree; zero for the zero polynomial.
    pub fn total_degree(&self) -> u32 {
        self.terms
            .iter()
            .map(|(m, _)| (0..MAXIMUM_VARIABLES).map(|v| m.exponent(v)).sum())
            .max()
            .unwrap_or(0)
    }

    /// Largest coefficient size in bits.
    pub fn maximum_coefficient_bits(&self) -> u64 {
        self.terms.iter().map(|(_, c)| c.bits()).max().unwrap_or(0)
    }

    /// Whether the polynomial involves the variable.
    pub fn involves(&self, variable: usize) -> bool {
        self.degree_in(variable) > 0
    }

    /// Sum.
    pub fn add(&self, other: &Self) -> Self {
        let mut map: BTreeMap<Monomial, BigInt> = self.terms.iter().cloned().collect();
        for (m, c) in &other.terms {
            *map.entry(*m).or_insert_with(BigInt::zero) += c;
        }
        Self::from_btree(map)
    }

    /// Difference.
    pub fn subtract(&self, other: &Self) -> Self {
        let mut map: BTreeMap<Monomial, BigInt> = self.terms.iter().cloned().collect();
        for (m, c) in &other.terms {
            *map.entry(*m).or_insert_with(BigInt::zero) -= c;
        }
        Self::from_btree(map)
    }

    /// Negation.
    pub fn negate(&self) -> Self {
        Self {
            terms: self.terms.iter().map(|(m, c)| (*m, -c)).collect(),
        }
    }

    /// Multiply every coefficient by an integer.
    pub fn scale(&self, factor: &BigInt) -> Self {
        if factor.is_zero() {
            return Self::zero();
        }
        Self {
            terms: self.terms.iter().map(|(m, c)| (*m, c * factor)).collect(),
        }
    }

    /// Product.
    ///
    /// # Panics
    ///
    /// Panics if an exponent of the product would exceed 65535.
    pub fn multiply(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        for v in 0..MAXIMUM_VARIABLES {
            assert!(
                u64::from(self.degree_in(v)) + u64::from(other.degree_in(v)) <= FIELD_MASK,
                "exponent overflow"
            );
        }
        // Many term pairs have the same product monomial. Reserving one
        // bucket per pair can allocate gigabytes for a modest final support
        // (for example, two dense univariate polynomials). Start linearly in
        // the input sizes and let the map grow with the actual support.
        let left = self.terms.len();
        let right = other.terms.len();
        let capacity = left
            .saturating_mul(right)
            .min(left.saturating_add(right).saturating_mul(2));
        let mut map: HashMap<Monomial, BigInt> = HashMap::with_capacity(capacity);
        for (m1, c1) in &self.terms {
            for (m2, c2) in &other.terms {
                let entry = map
                    .entry(Monomial(m1.0 + m2.0))
                    .or_insert_with(BigInt::zero);
                *entry += c1 * c2;
            }
        }
        Self::from_map(map)
    }

    /// Multiply by a monomial `variable^exponent`.
    pub fn multiply_by_variable_power(&self, variable: usize, exponent: u32) -> Self {
        if exponent == 0 {
            return self.clone();
        }
        assert!(
            u64::from(self.degree_in(variable)) + u64::from(exponent) <= FIELD_MASK,
            "exponent overflow"
        );
        let shift = Monomial::variable(variable, exponent).0;
        Self {
            terms: self
                .terms
                .iter()
                .map(|(m, c)| (Monomial(m.0 + shift), c.clone()))
                .collect(),
        }
    }

    /// Nonnegative integer power.
    pub fn power(&self, exponent: u32) -> Self {
        let mut result = Self::one();
        let mut base = self.clone();
        let mut e = exponent;
        while e > 0 {
            if e & 1 == 1 {
                result = result.multiply(&base);
            }
            e >>= 1;
            if e > 0 {
                base = base.multiply(&base);
            }
        }
        result
    }

    /// Exact quotient by a nonzero polynomial, or `None` when the division is
    /// not exact over the integers.
    ///
    /// Lexicographic division by a single polynomial leaves a zero remainder
    /// exactly when the divisor divides the dividend, and every intermediate
    /// leading term is then divisible by the divisor's leading term.
    ///
    /// # Panics
    ///
    /// Panics if `divisor` is zero.
    pub fn divide_exact(&self, divisor: &Self) -> Option<Self> {
        let (divisor_monomial, divisor_coefficient) =
            divisor.terms.last().cloned().expect("nonzero divisor");
        if divisor.terms.len() == 1 {
            // Monomial divisor: divide term by term.
            let mut terms = Vec::with_capacity(self.terms.len());
            for (m, c) in &self.terms {
                if !divisor_monomial.divides(*m) {
                    return None;
                }
                let (quotient, remainder) = c.div_rem(&divisor_coefficient);
                if !remainder.is_zero() {
                    return None;
                }
                terms.push((Monomial(m.0 - divisor_monomial.0), quotient));
            }
            return Some(Self { terms });
        }
        let mut remainder: BTreeMap<Monomial, BigInt> = self.terms.iter().cloned().collect();
        let mut quotient: HashMap<Monomial, BigInt> = HashMap::new();
        while let Some((&leading_monomial, leading_coefficient)) = remainder.last_key_value() {
            if !divisor_monomial.divides(leading_monomial) {
                return None;
            }
            let (factor, rest) = leading_coefficient.div_rem(&divisor_coefficient);
            if !rest.is_zero() {
                return None;
            }
            let shift = Monomial(leading_monomial.0 - divisor_monomial.0);
            for (m, c) in &divisor.terms {
                let key = Monomial(m.0 + shift.0);
                let entry = remainder.entry(key).or_insert_with(BigInt::zero);
                *entry -= &factor * c;
                if entry.is_zero() {
                    remainder.remove(&key);
                }
            }
            quotient.insert(shift, factor);
        }
        Some(Self::from_map(quotient))
    }

    /// Partial derivative in one variable.
    pub fn derivative(&self, variable: usize) -> Self {
        let mut terms = Vec::new();
        for (m, c) in &self.terms {
            let e = m.exponent(variable);
            if e > 0 {
                terms.push((m.with_exponent(variable, e - 1), c * BigInt::from(e)));
            }
        }
        terms.sort_unstable_by_key(|(m, _)| *m);
        Self { terms }
    }

    /// Coefficients as polynomials in the other variables:
    /// `self = Σ_j result[j] · variable^j`.
    pub fn coefficients_in(&self, variable: usize) -> Vec<Self> {
        let mut result = vec![Vec::new(); self.degree_in(variable) as usize + 1];
        if self.is_zero() {
            return vec![Self::zero()];
        }
        for (m, c) in &self.terms {
            let e = m.exponent(variable) as usize;
            result[e].push((m.with_exponent(variable, 0), c.clone()));
        }
        result
            .into_iter()
            .map(|mut terms| {
                terms.sort_unstable_by_key(|(m, _)| *m);
                Self { terms }
            })
            .collect()
    }

    /// Taylor coefficients in one variable: `self(…, v + h, …) = Σ_j T_j h^j`,
    /// with `T_j = ∂_v^j self / j!` (integer coefficients).
    pub fn taylor_coefficients(&self, variable: usize) -> Vec<Self> {
        let degree = self.degree_in(variable) as usize;
        let mut result = vec![HashMap::new(); degree + 1];
        for (m, c) in &self.terms {
            let e = m.exponent(variable) as usize;
            let mut binomial = BigInt::one();
            for (j, slot) in result.iter_mut().enumerate().take(e + 1) {
                if j > 0 {
                    binomial = binomial * BigInt::from(e + 1 - j) / BigInt::from(j);
                }
                let entry = slot
                    .entry(m.with_exponent(variable, (e - j) as u32))
                    .or_insert_with(BigInt::zero);
                *entry += c * &binomial;
            }
        }
        result.into_iter().map(Self::from_map).collect()
    }

    /// Substitute an integer value for one variable.
    pub fn substitute_integer(&self, variable: usize, value: &BigInt) -> Self {
        let mut powers: Vec<BigInt> = vec![BigInt::one()];
        let mut map: HashMap<Monomial, BigInt> = HashMap::new();
        for (m, c) in &self.terms {
            let e = m.exponent(variable) as usize;
            while powers.len() <= e {
                let next = powers.last().expect("nonempty") * value;
                powers.push(next);
            }
            *map.entry(m.with_exponent(variable, 0))
                .or_insert_with(BigInt::zero) += c * &powers[e];
        }
        Self::from_map(map)
    }

    /// Replace `variable²` by `variable`, when every exponent of it is even.
    pub fn substitute_square(&self, variable: usize) -> Option<Self> {
        let mut terms = Vec::with_capacity(self.terms.len());
        for (m, c) in &self.terms {
            let e = m.exponent(variable);
            if e % 2 == 1 {
                return None;
            }
            terms.push((m.with_exponent(variable, e / 2), c.clone()));
        }
        terms.sort_unstable_by_key(|(m, _)| *m);
        Some(Self { terms })
    }

    /// Rename variables: variable `v` becomes `mapping[v]` (a permutation or
    /// an injection into unused slots).
    pub fn rename_variables(&self, mapping: [usize; MAXIMUM_VARIABLES]) -> Self {
        let mut terms: Vec<(Monomial, BigInt)> = self
            .terms
            .iter()
            .map(|(m, c)| {
                let mut renamed = Monomial::ONE;
                for (v, &target) in mapping.iter().enumerate() {
                    let e = m.exponent(v);
                    if e > 0 {
                        renamed = renamed.with_exponent(target, renamed.exponent(target) + e);
                    }
                }
                (renamed, c.clone())
            })
            .collect();
        terms.sort_unstable_by_key(|(m, _)| *m);
        let mut map: BTreeMap<Monomial, BigInt> = BTreeMap::new();
        for (m, c) in terms {
            *map.entry(m).or_insert_with(BigInt::zero) += c;
        }
        Self::from_btree(map)
    }

    /// Positive gcd of the coefficients (zero for the zero polynomial).
    pub fn content(&self) -> BigInt {
        self.terms.iter().fold(BigInt::zero(), |g, (_, c)| g.gcd(c))
    }

    /// Divide by the positive content; signs of values are unchanged.
    pub fn primitive_part(&self) -> Self {
        let content = self.content();
        if content.is_zero() || content.is_one() {
            return self.clone();
        }
        Self {
            terms: self.terms.iter().map(|(m, c)| (*m, c / &content)).collect(),
        }
    }

    /// Exact value at a rational point (one value per variable slot).
    pub fn evaluate(&self, point: &[Q; MAXIMUM_VARIABLES]) -> Q {
        let mut powers: [Vec<Q>; MAXIMUM_VARIABLES] = std::array::from_fn(|_| vec![Q::one()]);
        let mut total = Q::zero();
        for (m, c) in &self.terms {
            let mut value = Q::from_integer(c.clone());
            for (v, list) in powers.iter_mut().enumerate() {
                let e = m.exponent(v) as usize;
                if e == 0 {
                    continue;
                }
                while list.len() <= e {
                    let next = list.last().expect("nonempty") * &point[v];
                    list.push(next);
                }
                value *= &list[e];
            }
            total += value;
        }
        total
    }

    /// Sign at a rational point.
    pub fn sign_at(&self, point: &[Q; MAXIMUM_VARIABLES]) -> i8 {
        let value = self.evaluate(point);
        if value.is_positive() {
            1
        } else if value.is_negative() {
            -1
        } else {
            0
        }
    }

    /// Infix rendering with the given variable names (highest terms first).
    pub fn display_with<'a>(&'a self, names: &'a [&'a str]) -> impl fmt::Display + 'a {
        DisplayWith {
            polynomial: self,
            names,
        }
    }

    /// SMT-LIB 2 term with the given variable names.
    pub fn to_smtlib(&self, names: &[&str]) -> String {
        fn integer(c: &BigInt) -> String {
            if c.is_negative() {
                format!("(- {})", c.magnitude())
            } else {
                c.to_string()
            }
        }
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut pieces = Vec::with_capacity(self.terms.len());
        for (m, c) in self.terms.iter().rev() {
            let mut factors = Vec::new();
            if !c.is_one() || *m == Monomial::ONE {
                factors.push(integer(c));
            }
            for (v, name) in names.iter().enumerate().take(MAXIMUM_VARIABLES) {
                for _ in 0..m.exponent(v) {
                    factors.push((*name).to_string());
                }
            }
            pieces.push(if factors.len() == 1 {
                factors.pop().expect("one factor")
            } else {
                format!("(* {})", factors.join(" "))
            });
        }
        if pieces.len() == 1 {
            pieces.pop().expect("one term")
        } else {
            format!("(+ {})", pieces.join(" "))
        }
    }
}

struct DisplayWith<'a> {
    polynomial: &'a SparseIntegerPolynomial,
    names: &'a [&'a str],
}

impl fmt::Display for DisplayWith<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.polynomial.terms.is_empty() {
            return f.write_str("0");
        }
        for (index, (m, c)) in self.polynomial.terms.iter().rev().enumerate() {
            let negative = c.is_negative();
            if index == 0 {
                if negative {
                    f.write_str("-")?;
                }
            } else {
                f.write_str(if negative { " - " } else { " + " })?;
            }
            let magnitude = c.magnitude();
            let mut factors = Vec::new();
            for (v, name) in self.names.iter().enumerate().take(MAXIMUM_VARIABLES) {
                match m.exponent(v) {
                    0 => {}
                    1 => factors.push((*name).to_string()),
                    e => factors.push(format!("{name}^{e}")),
                }
            }
            if factors.is_empty() {
                write!(f, "{magnitude}")?;
            } else if magnitude.is_one() {
                write!(f, "{}", factors.join("*"))?;
            } else {
                write!(f, "{magnitude}*{}", factors.join("*"))?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(terms: &[([u32; 4], i64)]) -> SparseIntegerPolynomial {
        SparseIntegerPolynomial::from_terms(terms.iter().map(|&(e, c)| (e, BigInt::from(c))))
    }

    #[test]
    fn overlapping_product_support_and_cancellations_remain_exact() {
        // For even n, homogenizing the geometric-series identity gives
        // (sum x^i y^(n-i)) (sum (-x)^i y^(n-i))
        //   = sum x^(2i) y^(2n-2i).
        // Here 16,641 term pairs yield only 257 intermediate monomials,
        // with every odd x-exponent cancelling out of the final result.
        let n = 128;
        let left =
            SparseIntegerPolynomial::from_terms((0..=n).map(|i| ([i, n - i, 0, 0], BigInt::one())));
        let right = SparseIntegerPolynomial::from_terms((0..=n).map(|i| {
            (
                [i, n - i, 0, 0],
                if i % 2 == 0 {
                    BigInt::one()
                } else {
                    -BigInt::one()
                },
            )
        }));
        let expected = SparseIntegerPolynomial::from_terms(
            (0..=n).map(|i| ([2 * i, 2 * (n - i), 0, 0], BigInt::one())),
        );
        assert_eq!(left.multiply(&right), expected);
        assert_eq!(right.multiply(&left), expected);
    }

    #[test]
    fn arithmetic_division_and_calculus() {
        let a = p(&[([1, 0, 0, 0], 1), ([0, 1, 0, 0], 2), ([0, 0, 0, 0], -3)]);
        let b = p(&[([0, 0, 2, 0], 1), ([1, 0, 1, 0], -1)]);
        let product = a.multiply(&b);
        assert_eq!(product.divide_exact(&a), Some(b.clone()));
        assert_eq!(product.divide_exact(&b), Some(a.clone()));
        assert_eq!(
            product
                .add(&SparseIntegerPolynomial::one())
                .divide_exact(&a),
            None
        );
        assert_eq!(a.subtract(&a), SparseIntegerPolynomial::zero());
        assert_eq!(a.power(3), a.multiply(&a).multiply(&a));
        // d/dR of R^2 - a R is 2R - a.
        assert_eq!(b.derivative(2), p(&[([0, 0, 1, 0], 2), ([1, 0, 0, 0], -1)]));
        // Taylor coefficients in R: T_0 = b, T_1 = b', T_2 = 1.
        let taylor = b.taylor_coefficients(2);
        assert_eq!(taylor[0], b);
        assert_eq!(taylor[1], b.derivative(2));
        assert_eq!(taylor[2], SparseIntegerPolynomial::one());
        let point = [
            Q::from_integer(2.into()),
            Q::new(1.into(), 2.into()),
            Q::from_integer(3.into()),
            Q::zero(),
        ];
        assert_eq!(
            product.evaluate(&point),
            a.evaluate(&point) * b.evaluate(&point)
        );
        assert_eq!(
            b.substitute_integer(2, &BigInt::from(3)).evaluate(&point),
            b.evaluate(&point)
        );
        let even = p(&[([0, 4, 0, 0], 1), ([1, 2, 0, 0], 3)]);
        assert_eq!(
            even.substitute_square(1),
            Some(p(&[([0, 2, 0, 0], 1), ([1, 1, 0, 0], 3)]))
        );
        assert_eq!(a.substitute_square(1), None);
        assert_eq!(b.coefficients_in(2).len(), 3);
        assert_eq!(
            format!("{}", b.display_with(&["a", "y", "R", "e"])),
            "-a*R + R^2"
        );
        assert_eq!(
            b.to_smtlib(&["a", "y", "R", "e"]),
            "(+ (* (- 1) a R) (* R R))"
        );
    }
}
