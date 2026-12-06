//! Polynomial arithmetic on plain coefficient vectors `&[C]` (ascending
//! degree: `p[i]` is the coefficient of `t^i`), generic over [`CoeffRing`].
//!
//! The kernel lives in `exact_algebra::vec_poly` (with the trait in
//! `exact_algebra::coefficient_ring`), below both Polytool and the
//! combinatorics crates, and is re-exported here unchanged. It provides
//! normalization ([`trim`], [`strip_trailing_zeros`]), the ring operations,
//! powers, composition, derivative, reversal, the Wronskian, exact division by
//! `t - a`, sums, products with linear factors, evaluation at fractions,
//! clearing denominators and the permanent of a polynomial matrix. For a
//! normalizing wrapper type with the same operations, use
//! [`Polynomial<C>`](crate::polynomial::Polynomial); the characteristic
//! polynomial of an integer matrix
//! ([`characteristic_polynomial_bigint`](crate::linalg::characteristic_polynomial_bigint))
//! is returned in this coefficient-vector format.
//!
//! # Conventions
//!
//! - **Inputs** may carry trailing zeros, and the empty slice is accepted as
//!   the zero polynomial.
//! - **Outputs** of the arithmetic functions are *canonical*: trailing zeros
//!   are removed, and the zero polynomial is returned as the one-element
//!   vector `[0]` (not as an empty vector).  [`trim`] produces this form;
//!   [`strip_trailing_zeros`] instead produces the empty-vector form used by
//!   [`Polynomial::coeffs`](crate::polynomial::Polynomial::coeffs).
//! - [`degree`] of the zero polynomial is `None`.
//! - The fixed-width coefficient types `i64`, `i128` and `Ratio<i64>` use
//!   checked arithmetic, so every function **panics on overflow** (in debug
//!   and release builds alike); use `BigInt` coefficients when values may
//!   exceed the machine range.
//!
//! ```
//! use num_bigint::BigInt;
//! use polytool::vec_poly;
//!
//! // (1 + t)^3 = 1 + 3t + 3t^2 + t^3
//! assert_eq!(vec_poly::pow(&[1i64, 1], 3), vec![1, 3, 3, 1]);
//!
//! // The same code works for BigInt coefficients.
//! let p: Vec<BigInt> = vec![BigInt::from(-1), BigInt::from(0), BigInt::from(1)];
//! let dp = vec_poly::derivative(&p);
//! assert_eq!(dp, vec![BigInt::from(0), BigInt::from(2)]);
//!
//! // Zero is canonically `[0]`.
//! assert_eq!(vec_poly::sub(&[1i64, 2], &[1, 2]), vec![0]);
//! ```
//!
//! [`CoeffRing`]: crate::polynomial::CoeffRing

pub use exact_algebra::vec_poly::*;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wronskian_sign_for_interlacing_pairs() {
        // Products of linear factors with interlacing integer roots.
        let from_roots =
            |roots: &[i64]| roots.iter().fold(vec![1i64], |acc, &r| mul(&acc, &[-r, 1]));
        let pairs: [(&[i64], &[i64]); 4] = [
            (&[0], &[-1, 1]),
            (&[-2, 1], &[-3, 0, 2]),
            (&[-1, 0], &[0, 1]), // same degree, f's roots to the left
            (&[-2, -2], &[-3, -2, 0]),
        ];
        for (f_roots, g_roots) in pairs {
            let f = from_roots(f_roots);
            let g = from_roots(g_roots);
            assert_eq!(crate::check_weak_interlacing(&f, &g), Some(true));
            let w = wronskian(&f, &g);
            for x in -40i64..=40 {
                assert!(evaluate(&w, &x) <= 0, "f = {f:?}, g = {g:?}, x = {x}");
            }
        }
    }
}
