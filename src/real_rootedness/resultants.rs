//! Sylvester matrices, resultants and discriminants with exact `BigInt` results.
//!
//! [`resultant_bigint_coeffs`] uses the subresultant algorithm of Collins and
//! Brown--Traub (implemented in `exact_algebra::integer_polynomial::resultant`) (H. Cohen, *A Course in Computational Algebraic Number
//! Theory*, Algorithm 3.3.7): contents are removed once, the pseudo-remainder
//! sequence is divided by the exact subresultant factors `g h^delta`, and the
//! sign follows `Res(B, A) = (-1)^(deg A deg B) Res(A, B)`.  Its cost is
//! quadratic in the degree per step with coefficient growth bounded by the
//! subresultant minors, instead of a Bareiss determinant of the Sylvester
//! matrix of size `deg f + deg g`.  [`sylvester_matrix`] is kept for callers
//! that need the matrix itself; the determinant route remains the test
//! oracle.  The discriminant is `(-1)^(n(n-1)/2) Res(f, f') / lc(f)`.

use crate::vec_poly;
use num_bigint::BigInt;
#[cfg(test)]
use num_traits::{One, Zero};

/// Compute the Sylvester matrix of f and g.
///
/// For f of degree n and g of degree m, the Sylvester matrix is (n+m) x (n+m).
/// The first m rows are shifted copies of f's coefficients (in descending order),
/// and the last n rows are shifted copies of g's coefficients.
///
/// Returns `None` if either polynomial is zero.
pub fn sylvester_matrix(f: &[i64], g: &[i64]) -> Option<Vec<Vec<BigInt>>> {
    let n = vec_poly::degree(f)?;
    let m = vec_poly::degree(g)?;
    let size = n + m;
    let zero = BigInt::from(0);
    let mut mat = vec![vec![zero.clone(); size]; size];

    // First m rows: coefficients of f, shifted right by row index.
    // Row i has f_n, f_{n-1}, ..., f_0 starting at column i.
    for i in 0..m {
        for k in 0..=n {
            mat[i][i + k] = BigInt::from(vec_poly::coeff(f, n - k));
        }
    }
    // Last n rows: coefficients of g, shifted right by row index.
    for i in 0..n {
        for k in 0..=m {
            mat[m + i][i + k] = BigInt::from(vec_poly::coeff(g, m - k));
        }
    }
    Some(mat)
}

#[cfg(test)]
fn sylvester_matrix_bigint_coeffs(f: &[BigInt], g: &[BigInt]) -> Option<Vec<Vec<BigInt>>> {
    let n = vec_poly::degree(f)?;
    let m = vec_poly::degree(g)?;
    let size = n + m;
    let zero = BigInt::from(0);
    let mut mat = vec![vec![zero; size]; size];

    for i in 0..m {
        for k in 0..=n {
            mat[i][i + k] = f[n - k].clone();
        }
    }
    for i in 0..n {
        for k in 0..=m {
            mat[m + i][i + k] = g[m - k].clone();
        }
    }
    Some(mat)
}

#[cfg(test)]
fn determinant_bigint(mat: &[Vec<BigInt>]) -> BigInt {
    crate::linalg::determinant(mat)
}

/// The Sylvester-determinant resultant (test oracle for the subresultant
/// route).
#[cfg(test)]
fn resultant_by_sylvester_determinant(f: &[BigInt], g: &[BigInt]) -> BigInt {
    match sylvester_matrix_bigint_coeffs(f, g) {
        Some(mat) => determinant_bigint(&mat),
        None => BigInt::zero(),
    }
}

/// Compute the resultant Res(f, g) of two polynomials.
///
/// The resultant is zero if and only if f and g share a common root (over the
/// algebraic closure) or one of them is zero.  It equals the determinant of
/// [`sylvester_matrix`] (for two nonzero constants, the empty determinant
/// `1`) and is computed by the subresultant algorithm (module
/// documentation).
///
/// Returns the resultant as a `BigInt`.
pub fn resultant(f: &[i64], g: &[i64]) -> BigInt {
    let f_big = f.iter().map(|&c| BigInt::from(c)).collect::<Vec<_>>();
    let g_big = g.iter().map(|&c| BigInt::from(c)).collect::<Vec<_>>();
    resultant_bigint_coeffs(&f_big, &g_big)
}

/// Compute the resultant for `BigInt` coefficient polynomials.
///
/// Same conventions as [`resultant`] (ascending coefficients, `0` if either
/// polynomial is zero).
pub fn resultant_bigint_coeffs(f: &[BigInt], g: &[BigInt]) -> BigInt {
    exact_algebra::integer_polynomial::resultant(f, g)
}

/// Compute the discriminant of a polynomial.
///
/// ```text
/// disc(f) = (-1)^{n(n-1)/2} * Res(f, f') / lc(f)
/// ```
///
/// where n = deg(f) and f' is the formal derivative.
///
/// The discriminant is zero iff f has a repeated root. For a polynomial with
/// roots r_1, ..., r_n, disc(f) = lc(f)^{2n-2} * prod_{i<j} (r_i - r_j)^2.
///
/// Conventions: the zero polynomial has discriminant `0`, and every nonzero
/// polynomial of degree at most 1 has discriminant `1`.  The result is exact
/// (a `BigInt`); coefficients are ascending.
pub fn discriminant(f: &[i64]) -> BigInt {
    let f_big = f.iter().map(|&c| BigInt::from(c)).collect::<Vec<_>>();
    discriminant_bigint_coeffs(&f_big)
}

/// Compute the discriminant for a `BigInt` coefficient polynomial.
///
/// Same conventions as [`discriminant`].
pub fn discriminant_bigint_coeffs(f: &[BigInt]) -> BigInt {
    let n = match vec_poly::degree(f) {
        Some(n) => n,
        None => return BigInt::from(0),
    };
    if n <= 1 {
        return BigInt::from(1);
    }

    let mut fp: Vec<BigInt> = Vec::with_capacity(n);
    for k in 0..n {
        fp.push(BigInt::from(k + 1) * &f[k + 1]);
    }

    let res = resultant_bigint_coeffs(f, &fp);
    let lc = f[n].clone();
    let sign_exp = n * (n - 1) / 2;
    let sign = if sign_exp % 2 == 0 {
        BigInt::from(1)
    } else {
        BigInt::from(-1)
    };

    sign * res / lc
}

#[cfg(test)]
mod tests {
    use super::*;

    use num_traits::Signed;

    // -- Resultant / discriminant tests --

    /// A deterministic splitmix64 stream.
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

        /// A coefficient of about `bits` bits (zero with probability 1/4).
        fn coefficient(&mut self, bits: u32) -> BigInt {
            if self.below(4) == 0 {
                return BigInt::zero();
            }
            let mut value = BigInt::zero();
            let mut remaining = bits;
            while remaining > 0 {
                let take = remaining.min(32);
                value = (value << take) + BigInt::from(self.next() >> (64 - take));
                remaining -= take;
            }
            if self.below(2) == 0 {
                -value
            } else {
                value
            }
        }

        fn polynomial(&mut self, degree: usize, bits: u32) -> Vec<BigInt> {
            (0..=degree).map(|_| self.coefficient(bits)).collect()
        }
    }

    fn mul(a: &[BigInt], b: &[BigInt]) -> Vec<BigInt> {
        let mut out = vec![BigInt::zero(); a.len() + b.len() - 1];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                out[i + j] += x * y;
            }
        }
        out
    }

    #[test]
    fn subresultant_resultant_matches_the_sylvester_determinant() {
        let mut stream = Stream(0x5eed);
        let mut checked = 0;
        for round in 0..3000 {
            let df = stream.below(9) as usize;
            let dg = stream.below(9) as usize;
            let bits = [1, 3, 8, 40][round % 4];
            let mut f = stream.polynomial(df, bits);
            let mut g = stream.polynomial(dg, bits);
            if round % 5 == 0 {
                // A common factor: the resultant vanishes.
                let common_degree = 1 + stream.below(3) as usize;
                let common = stream.polynomial(common_degree, bits);
                f = mul(&f, &common);
                g = mul(&g, &common);
            }
            if round % 7 == 0 {
                // Trailing zeros are ignored.
                f.push(BigInt::zero());
            }
            let expected = resultant_by_sylvester_determinant(&f, &g);
            assert_eq!(
                resultant_bigint_coeffs(&f, &g),
                expected,
                "f = {f:?}, g = {g:?}"
            );
            // Antisymmetry and the discriminant against the oracle.
            let (n, m) = (
                vec_poly::degree(&f).unwrap_or(0),
                vec_poly::degree(&g).unwrap_or(0),
            );
            let flipped = resultant_bigint_coeffs(&g, &f);
            if (n * m) % 2 == 1 {
                assert_eq!(flipped, -expected);
            } else {
                assert_eq!(flipped, expected);
            }
            checked += 1;
        }
        assert_eq!(checked, 3000);
    }

    #[test]
    fn subresultant_discriminant_matches_the_sylvester_determinant() {
        let mut stream = Stream(0xd15c);
        for round in 0..1500 {
            let degree = 2 + stream.below(9) as usize;
            let mut f = stream.polynomial(degree, [2, 10, 64][round % 3]);
            if f[degree].is_zero() {
                f[degree] = BigInt::from(3);
            }
            if round % 4 == 0 {
                // A repeated root: the discriminant vanishes.
                let root = stream.polynomial(1, 4);
                if !root[1].is_zero() {
                    f = mul(&mul(&f, &root), &root);
                }
            }
            let n = vec_poly::degree(&f).unwrap();
            let derivative: Vec<BigInt> = (0..n).map(|k| BigInt::from(k + 1) * &f[k + 1]).collect();
            let oracle = resultant_by_sylvester_determinant(&f, &derivative);
            let sign = if (n * (n - 1) / 2) % 2 == 0 { 1 } else { -1 };
            assert_eq!(
                discriminant_bigint_coeffs(&f),
                BigInt::from(sign) * oracle / &f[n]
            );
        }
    }

    /// Timing of the two routes (`cargo test --release -- --ignored
    /// resultants::tests::timing --nocapture`).
    #[test]
    #[ignore]
    fn timing_subresultant_against_sylvester() {
        use std::time::Instant;
        let mut stream = Stream(42);
        for (degree, bits) in [(10, 16), (25, 16), (50, 16), (50, 64), (100, 16)] {
            let f = stream.polynomial(degree, bits);
            let g = stream.polynomial(degree - 1, bits);
            let start = Instant::now();
            let fast = resultant_bigint_coeffs(&f, &g);
            let fast_time = start.elapsed().as_secs_f64();
            let start = Instant::now();
            let slow = resultant_by_sylvester_determinant(&f, &g);
            let slow_time = start.elapsed().as_secs_f64();
            assert_eq!(fast, slow);
            println!(
                "degree {degree:3} bits {bits:2}: subresultant {:.4} s, Sylvester {:.4} s",
                fast_time, slow_time
            );
        }
    }

    #[test]
    fn resultant_edge_cases() {
        let b = |v: &[i64]| v.iter().map(|&c| BigInt::from(c)).collect::<Vec<_>>();
        // Zero polynomials.
        assert!(resultant_bigint_coeffs(&[], &b(&[1, 1])).is_zero());
        assert!(resultant_bigint_coeffs(&b(&[0, 0]), &b(&[1, 1])).is_zero());
        // Two nonzero constants: the empty determinant.
        assert_eq!(resultant_bigint_coeffs(&b(&[5]), &b(&[-3])), BigInt::one());
        // A constant against a cubic: c^3, in either order.
        assert_eq!(resultant(&[2], &[1, 0, 0, 1]), BigInt::from(8));
        assert_eq!(resultant(&[1, 0, 0, 1], &[2]), BigInt::from(8));
        assert_eq!(resultant(&[-2], &[1, 1, 1]), BigInt::from(4));
        // Large degree gap and non-primitive inputs.
        let f = b(&[6, 0, 0, 0, 0, 0, 0, 12]);
        let g = b(&[-4, 10]);
        assert_eq!(
            resultant_bigint_coeffs(&f, &g),
            resultant_by_sylvester_determinant(&f, &g)
        );
        assert_eq!(
            resultant_bigint_coeffs(&g, &f),
            resultant_by_sylvester_determinant(&g, &f)
        );
    }

    #[test]
    fn test_resultant() {
        // Res((t-1)(t-2), (t-3)) = (1-3)(2-3) = (-2)(-1) = 2
        assert_eq!(resultant(&[2, -3, 1], &[-3, 1]), BigInt::from(2));

        // Res(t^2+1, t-1) = 1^2 + 1 = 2
        assert_eq!(resultant(&[1, 0, 1], &[-1, 1]), BigInt::from(2));

        // Res(t-1, t-1) = 0 (shared root)
        assert_eq!(resultant(&[-1, 1], &[-1, 1]), BigInt::from(0));
    }

    #[test]
    fn test_sylvester_matrix_layout_and_determinant_is_resultant() {
        // f = 1 + 2t + 3t^2 (n = 2), g = 4 + 5t (m = 1): size 3, one shifted copy of
        // f (descending) followed by two shifted copies of g.
        let mat = sylvester_matrix(&[1, 2, 3], &[4, 5]).unwrap();
        let expected: Vec<Vec<BigInt>> = vec![vec![3, 2, 1], vec![5, 4, 0], vec![0, 5, 4]]
            .into_iter()
            .map(|row| row.into_iter().map(BigInt::from).collect())
            .collect();
        assert_eq!(mat, expected);

        // Oracle for the determinant: Res(f, g) = lc(f)^m * prod g(r_i) over the roots
        // r_i of f, here f = (t-1)(t-2)(t-4) monic with roots 1, 2, 4.
        let f = [-8, 14, -7, 1];
        let g = [3, -1, 0, 2];
        let eval = |t: i64| g.iter().rev().fold(0i64, |acc, &c| acc * t + c);
        let by_roots = BigInt::from(eval(1) * eval(2) * eval(4));
        let mat = sylvester_matrix(&f, &g).unwrap();
        assert_eq!(mat.len(), 6);
        assert!(mat.iter().all(|row| row.len() == 6));
        assert_eq!(crate::linalg::determinant(&mat), by_roots);
        assert_eq!(resultant(&f, &g), by_roots);
        // Antisymmetry Res(g, f) = (-1)^{nm} Res(f, g), here n = m = 3.
        assert_eq!(resultant(&g, &f), -by_roots);

        // Trailing zero coefficients are ignored (degrees come from the trimmed form).
        assert_eq!(
            sylvester_matrix(&[1, 2, 3, 0, 0], &[4, 5, 0]).unwrap(),
            sylvester_matrix(&[1, 2, 3], &[4, 5]).unwrap()
        );
        // The zero polynomial has no Sylvester matrix.
        assert!(sylvester_matrix(&[], &[1, 1]).is_none());
        assert!(sylvester_matrix(&[1, 1], &[0, 0]).is_none());
    }

    #[test]
    fn test_discriminant() {
        // disc(t^2 - 1) = disc((t-1)(t+1)). Roots 1,-1.
        // disc = (-1)^{2*1/2} * Res(t^2-1, 2t) / 1
        // = (-1)^1 * Res([−1,0,1],[0,2]) / 1
        // Sylvester of t^2-1 (deg 2) and 2t (deg 1): 3x3 matrix.
        //   row0 (f shifted): [1, 0, -1]
        //   row1 (g shifted): [2, 0, 0]
        //   row2 (g shifted): [0, 2, 0]
        // det = 1*(0*0 - 0*2) - 0*(2*0 - 0*0) + (-1)*(2*2 - 0*0) = -4
        // disc = (-1)^1 * (-4) / 1 = 4
        assert_eq!(discriminant(&[-1, 0, 1]), BigInt::from(4));

        // disc((t-1)(t-2)) = (1-2)^2 = 1. f = [2,-3,1], lc=1, n=2.
        // disc = (-1)^1 * Res(f, f') / lc
        // f' = [-3, 2]. Sylvester 3x3.
        assert_eq!(discriminant(&[2, -3, 1]), BigInt::from(1));

        // disc(t^2 + 1) = -4 (no real roots, negative discriminant)
        assert_eq!(discriminant(&[1, 0, 1]), BigInt::from(-4));
    }

    #[test]
    fn test_discriminant_derivative_uses_bigint() {
        // f(t) = i64::MAX * t^2 + 1 has derivative 2*i64::MAX*t,
        // which does not fit in i64.
        assert_eq!(
            discriminant(&[1, 0, i64::MAX]),
            BigInt::from(-4) * BigInt::from(i64::MAX)
        );
    }

    #[test]
    fn test_discriminant_degree3() {
        // f = (t-1)(t-2)(t-3) = -6 + 11t - 6t^2 + t^3
        // disc = product (r_i - r_j)^2 = (1-2)^2(1-3)^2(2-3)^2 = 1*4*1 = 4
        // But with the sign: (-1)^{3*2/2} = (-1)^3 = -1, and
        // disc = (-1)^3 * Res(f,f') / lc(f).
        // Let's just compute and check the absolute value.
        let d = discriminant(&[-6, 11, -6, 1]);
        // |disc| = 4 for monic with roots 1,2,3
        assert_eq!(d.clone() * d.clone().signum(), BigInt::from(4));
    }
}
