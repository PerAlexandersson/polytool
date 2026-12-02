//! Polynomials with Gaussian-integer coefficients, stored as real and
//! imaginary parts.

use super::polynomial::SparseIntegerPolynomial as P;
use num_bigint::BigInt;

/// `real + i·imaginary` with integer polynomial parts in the same variables.
///
/// The variables are real; conjugation conjugates coefficients only.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct SparseGaussianPolynomial {
    /// Real part.
    pub real: P,
    /// Imaginary part.
    pub imaginary: P,
}

impl SparseGaussianPolynomial {
    /// Build from parts.
    pub fn new(real: P, imaginary: P) -> Self {
        Self { real, imaginary }
    }

    /// A real polynomial.
    pub fn from_real(real: P) -> Self {
        Self {
            real,
            imaginary: P::zero(),
        }
    }

    /// Zero.
    pub fn zero() -> Self {
        Self::default()
    }

    /// Whether both parts vanish.
    pub fn is_zero(&self) -> bool {
        self.real.is_zero() && self.imaginary.is_zero()
    }

    /// Sum.
    pub fn add(&self, other: &Self) -> Self {
        Self::new(
            self.real.add(&other.real),
            self.imaginary.add(&other.imaginary),
        )
    }

    /// Difference.
    pub fn subtract(&self, other: &Self) -> Self {
        Self::new(
            self.real.subtract(&other.real),
            self.imaginary.subtract(&other.imaginary),
        )
    }

    /// Product (three real multiplications).
    pub fn multiply(&self, other: &Self) -> Self {
        if self.imaginary.is_zero() && other.imaginary.is_zero() {
            return Self::from_real(self.real.multiply(&other.real));
        }
        if self.imaginary.is_zero() {
            return Self::new(
                self.real.multiply(&other.real),
                self.real.multiply(&other.imaginary),
            );
        }
        if other.imaginary.is_zero() {
            return Self::new(
                self.real.multiply(&other.real),
                self.imaginary.multiply(&other.real),
            );
        }
        let ac = self.real.multiply(&other.real);
        let bd = self.imaginary.multiply(&other.imaginary);
        let cross = self
            .real
            .add(&self.imaginary)
            .multiply(&other.real.add(&other.imaginary));
        Self::new(ac.subtract(&bd), cross.subtract(&ac).subtract(&bd))
    }

    /// Coefficientwise complex conjugate.
    pub fn conjugate(&self) -> Self {
        Self::new(self.real.clone(), self.imaginary.negate())
    }

    /// `|self|² = real² + imaginary²` (variables real).
    pub fn norm_squared(&self) -> P {
        self.real
            .multiply(&self.real)
            .add(&self.imaginary.multiply(&self.imaginary))
    }

    /// Multiply by an integer.
    pub fn scale(&self, factor: &BigInt) -> Self {
        Self::new(self.real.scale(factor), self.imaginary.scale(factor))
    }

    /// Multiply by a real polynomial.
    pub fn multiply_real(&self, factor: &P) -> Self {
        Self::new(self.real.multiply(factor), self.imaginary.multiply(factor))
    }

    /// Multiply by `variable^exponent`.
    pub fn multiply_by_variable_power(&self, variable: usize, exponent: u32) -> Self {
        Self::new(
            self.real.multiply_by_variable_power(variable, exponent),
            self.imaginary
                .multiply_by_variable_power(variable, exponent),
        )
    }

    /// Exact quotient by a nonzero real polynomial.
    pub fn divide_exact_by_real(&self, divisor: &P) -> Option<Self> {
        Some(Self::new(
            self.real.divide_exact(divisor)?,
            self.imaginary.divide_exact(divisor)?,
        ))
    }

    /// Partial derivative in a real variable.
    pub fn derivative(&self, variable: usize) -> Self {
        Self::new(
            self.real.derivative(variable),
            self.imaginary.derivative(variable),
        )
    }

    /// Evaluate a univariate polynomial with integer coefficients (ascending)
    /// at `self` by Horner's rule.
    pub fn evaluate_integer_polynomial(&self, coefficients: &[BigInt]) -> Self {
        coefficients
            .iter()
            .rev()
            .fold(Self::zero(), |accumulator, c| {
                accumulator
                    .multiply(self)
                    .add(&Self::from_real(P::constant(c.clone())))
            })
    }
}
