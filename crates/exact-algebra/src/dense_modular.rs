//! Modular arithmetic on `u64` residues and CRT reconstruction of leading
//! principal minors, and a multimodular determinant
//! ([`modular_determinant_bigint`]).
//!
//! [`modular_leading_principal_minors_bigint`]
//! combines determinants modulo word-sized primes until the Hadamard bounds
//! certify the reconstruction. Residue operations live in
//! [`crate::modular_arithmetic`].

mod row_echelon;
pub use row_echelon::{
    reduced_row_echelon_modulo_prime, ModularMatrixDimensionsError, ModularRowEchelon,
};

use crate::chinese_remainder::ChineseRemainderAccumulator;
use crate::modular_arithmetic::PrimeField64;
use crate::parallel::{self, WorkEstimate};
use crate::primes::DescendingPrimes;
use num_bigint::BigInt;
use num_traits::One;

/// Compute leading principal determinants by modular determinant computation
/// and Chinese remaindering.
///
/// For a square integer matrix, this returns the determinant of each leading
/// principal submatrix.  Each determinant is computed modulo a sequence of
/// large primes and reconstructed by CRT once the accumulated modulus exceeds
/// twice a Hadamard bound for every leading minor.
///
/// Unlike no-pivot Bareiss elimination, this method can handle
/// zero Bareiss pivots because each leading determinant is computed separately
/// with modular pivoting.  It is intended as a comparison/large-entry path, not
/// as a replacement for the simpler Bareiss implementation.
pub fn modular_leading_principal_minors_bigint(mat: &[Vec<BigInt>]) -> Option<Vec<BigInt>> {
    const MAX_MODULAR_PRIMES: usize = 256;

    let n = mat.len();
    if mat.iter().any(|row| row.len() != n) {
        return None;
    }
    if n == 0 {
        return Some(Vec::new());
    }

    let hadamard_squared_bounds = leading_principal_hadamard_squared_bounds(mat)?;
    let mut reconstruction = ChineseRemainderAccumulator::new(n);
    let mut primes = DescendingPrimes::new((1u64 << 61) - 1).take(MAX_MODULAR_PRIMES);
    // Every prime is below 2^61, so the modulus squared of `k` primes is below 2^(122 k):
    // at least this many primes are needed, and the first window never overshoots.
    let largest_bound_bits = hadamard_squared_bounds
        .iter()
        .map(BigInt::bits)
        .max()
        .unwrap_or(0);
    let mut window_size = prime_window_size(largest_bound_bits, 122);
    let work_per_prime = per_prime_work_microseconds(n, mat);
    loop {
        let window: Vec<_> = primes.by_ref().take(window_size).collect();
        if window.is_empty() {
            return None;
        }
        let images = parallel::ordered_map(
            &window,
            WorkEstimate::per_item_microseconds(work_per_prime),
            |prime| leading_principal_minors_mod_prime(mat, prime.get()),
        );
        for (prime, modular_minors) in window.into_iter().zip(&images) {
            reconstruction.combine_prime(modular_minors, prime).ok()?;
            if reconstruction
                .certifies_symmetric_squared_bounds(&hadamard_squared_bounds)
                .ok()?
            {
                return reconstruction
                    .reconstruct_symmetric_with_squared_bounds(&hadamard_squared_bounds)
                    .ok();
            }
        }
        // Past the lower bound, add one prime at a time: nothing is computed in vain.
        window_size = 1;
    }
}

/// A lower bound on the number of primes needed to certify a squared bound of `bound_bits`
/// bits when the square of one prime is below `2^bits_per_prime_squared`: the first window
/// of a multimodular loop, so that no image is computed in vain. At least one.
fn prime_window_size(bound_bits: u64, bits_per_prime_squared: u64) -> usize {
    usize::try_from(bound_bits / bits_per_prime_squared)
        .unwrap_or(usize::MAX)
        .max(1)
}

/// Estimated microseconds of one modular image (elimination plus reduction) of a square
/// matrix of order `n`.
fn per_prime_work_microseconds(n: usize, mat: &[Vec<BigInt>]) -> u64 {
    let n = n as u64;
    let words = mat
        .iter()
        .flatten()
        .map(|entry| entry.bits().div_ceil(64))
        .max()
        .unwrap_or(1)
        .max(1);
    (n * n * n / 400)
        .saturating_add(n * n * words / 50)
        .saturating_add(1)
}

/// Largest modulus used by the multimodular determinant: primes are taken in
/// descending order starting just below `2^62`.
const DETERMINANT_PRIME_START: u64 = (1u64 << 62) - 1;

/// Compute the determinant of a square integer matrix by multimodular
/// elimination and Chinese remaindering.
///
/// The determinant is computed modulo primes just below `2^62` by Gaussian
/// elimination with row pivoting (zero pivots are harmless).  The number of
/// primes is fixed in advance by the Hadamard bound: reconstruction stops once
/// `modulus^2 > 4 * prod_i |row_i|^2` (squared Euclidean row norms, so no
/// square roots), which makes the symmetric CRT representative the exact
/// determinant.  There is no early-termination heuristic.
///
/// Returns `None` only for a non-square input or an exhausted prime budget
/// (the budget is derived from the bound and is never reached in practice).
/// The `0 x 0` matrix has determinant `1`.
pub fn modular_determinant_bigint(mat: &[Vec<BigInt>]) -> Option<BigInt> {
    let n = mat.len();
    if mat.iter().any(|row| row.len() != n) {
        return None;
    }
    if n == 0 {
        return Some(BigInt::one());
    }
    modular_determinant_core(mat, false)
}

/// Like [`modular_determinant_bigint`], but only for matrices whose leading
/// principal minors of orders `1..n-1` are certified nonzero.
///
/// The certificate is one pivot-free elimination modulo the first prime: a
/// minor that is nonzero modulo a prime is nonzero over `Z`.  Returns `None`
/// for non-square input, and also whenever some such minor vanishes modulo
/// that prime (it may or may not vanish over `Z`); callers must then fall back
/// to an exact method.  This lets a no-pivot Bareiss routine keep its
/// "`None` on a zero non-final pivot" contract.
pub fn modular_determinant_with_nonzero_leading_minors_bigint(
    mat: &[Vec<BigInt>],
) -> Option<BigInt> {
    let n = mat.len();
    if mat.iter().any(|row| row.len() != n) {
        return None;
    }
    if n == 0 {
        return Some(BigInt::one());
    }
    modular_determinant_core(mat, true)
}

fn modular_determinant_core(mat: &[Vec<BigInt>], require_nonzero_leading: bool) -> Option<BigInt> {
    let n = mat.len();
    let mut squared_bound = BigInt::one();
    for row in mat {
        let row_square_sum: BigInt = row.iter().map(|entry| entry * entry).sum();
        squared_bound *= row_square_sum;
    }
    // Each prime exceeds 2^61, so this many primes always suffice.
    let prime_budget = usize::try_from(squared_bound.bits() / 122).ok()? + 3;

    let mut reconstruction = ChineseRemainderAccumulator::new(1);
    let mut primes = DescendingPrimes::new(DETERMINANT_PRIME_START).take(prime_budget);
    // Every prime is below 2^62, so at least this many are needed.
    let mut window_size = prime_window_size(squared_bound.bits(), 124);
    let work_per_prime = per_prime_work_microseconds(n, mat);
    let mut index = 0usize;
    loop {
        let window: Vec<_> = primes.by_ref().take(window_size).collect();
        if window.is_empty() {
            return None;
        }
        let indexed: Vec<_> = window.iter().enumerate().collect();
        let first_index = index;
        let images = parallel::ordered_map(
            &indexed,
            WorkEstimate::per_item_microseconds(work_per_prime),
            |&(offset, prime)| {
                let field = PrimeField64::from_modulus(prime.get());
                let reduced: Vec<Vec<u64>> =
                    mat.iter().map(|row| field.reduce_bigints(row)).collect();
                if require_nonzero_leading && first_index + offset == 0 {
                    determinant_mod_prime_no_pivot(&reduced, &field)
                } else {
                    Some(determinant_mod_prime_prefix(&reduced, n, &field))
                }
            },
        );
        for (prime, image) in window.iter().zip(images) {
            index += 1;
            reconstruction.combine_prime(&[image?], *prime).ok()?;
            if reconstruction
                .certifies_symmetric_squared_bounds(std::slice::from_ref(&squared_bound))
                .ok()?
            {
                return reconstruction
                    .reconstruct_symmetric_with_squared_bounds(std::slice::from_ref(&squared_bound))
                    .ok()?
                    .pop();
            }
        }
        window_size = 1;
    }
}

/// Determinant modulo a prime by pivot-free elimination; `None` when a
/// non-final pivot is zero.
fn determinant_mod_prime_no_pivot(mat: &[Vec<u64>], field: &PrimeField64) -> Option<u64> {
    let n = mat.len();
    let mut a = mat.to_vec();
    let mut det = 1u64;
    for k in 0..n {
        let pivot = a[k][k];
        det = field.mul(det, pivot);
        if k + 1 == n {
            break;
        }
        let inverse = field.inverse(pivot)?;
        let (pivot_rows, below) = a.split_at_mut(k + 1);
        let pivot_row = &pivot_rows[k];
        for row in below {
            if row[k] == 0 {
                continue;
            }
            let factor = field.mul(row[k], inverse);
            for (target, &source) in row[(k + 1)..].iter_mut().zip(&pivot_row[(k + 1)..]) {
                *target = field.sub_mul(*target, factor, source);
            }
        }
    }
    Some(det)
}

fn leading_principal_hadamard_squared_bounds(mat: &[Vec<BigInt>]) -> Option<Vec<BigInt>> {
    let n = mat.len();
    let mut bounds = Vec::with_capacity(n);
    for k in 1..=n {
        let mut product = BigInt::one();
        for row in &mat[..k] {
            let row_square_sum: BigInt = row[..k].iter().map(|entry| entry * entry).sum();
            product *= row_square_sum;
        }
        bounds.push(product);
    }
    Some(bounds)
}

fn leading_principal_minors_mod_prime(mat: &[Vec<BigInt>], prime: u64) -> Vec<u64> {
    let field = PrimeField64::from_modulus(prime);
    let reduced: Vec<Vec<u64>> = mat.iter().map(|row| field.reduce_bigints(row)).collect();
    if let Some(minors) = leading_principal_minors_mod_prime_bareiss(&reduced, &field) {
        return minors;
    }

    let n = mat.len();
    (1..=n)
        .map(|prefix_size| determinant_mod_prime_prefix(&reduced, prefix_size, &field))
        .collect()
}

fn leading_principal_minors_mod_prime_bareiss(
    mat: &[Vec<u64>],
    field: &PrimeField64,
) -> Option<Vec<u64>> {
    let n = mat.len();
    let mut a = mat.to_vec();
    let mut denom = 1u64;
    let mut minors = Vec::with_capacity(n);

    for k in 0..n {
        let pivot = a[k][k];
        if pivot == 0 {
            if k == n - 1 {
                minors.push(0);
                break;
            }
            return None;
        }
        minors.push(pivot);
        if k == n - 1 {
            break;
        }

        let denom_inverse = field.inverse(denom)?;
        let (pivot_rows, below) = a.split_at_mut(k + 1);
        let pivot_row = &pivot_rows[k];
        // (target * pivot - row_factor * source) / denom, with the division
        // folded into the two multipliers so each entry needs one reduction.
        let scaled_pivot = field.mul(pivot, denom_inverse);
        for row in below {
            let scaled_factor = field.mul(row[k], denom_inverse);
            for (target, &source) in row[(k + 1)..].iter_mut().zip(&pivot_row[(k + 1)..]) {
                *target = field.mul_sub_mul(*target, scaled_pivot, scaled_factor, source);
            }
        }
        denom = pivot;
    }

    Some(minors)
}

fn determinant_mod_prime_prefix(mat: &[Vec<u64>], size: usize, field: &PrimeField64) -> u64 {
    let mut a: Vec<Vec<u64>> = mat
        .iter()
        .take(size)
        .map(|row| row.iter().take(size).copied().collect())
        .collect();
    let mut det = 1u64;
    let mut sign_is_negative = false;

    for k in 0..size {
        let Some(pivot_row) = (k..size).find(|&i| a[i][k] != 0) else {
            return 0;
        };
        if pivot_row != k {
            a.swap(k, pivot_row);
            sign_is_negative = !sign_is_negative;
        }
        let pivot = a[k][k];
        det = field.mul(det, pivot);
        let inverse = field.inverse(pivot).expect("nonzero pivot modulo prime");
        let (pivot_rows, below) = a.split_at_mut(k + 1);
        let pivot_row = &pivot_rows[k];
        for row in &mut below[..size - k - 1] {
            if row[k] == 0 {
                continue;
            }
            let factor = field.mul(row[k], inverse);
            for (target, &source) in row[(k + 1)..size].iter_mut().zip(&pivot_row[(k + 1)..size]) {
                *target = field.sub_mul(*target, factor, source);
            }
        }
    }

    if sign_is_negative && det != 0 {
        field.modulus() - det
    } else {
        det
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::test_support::{bareiss_leading_principal_minors_bigint, bi, bi_mat};

    #[test]
    fn test_modular_leading_principal_minors_match_bareiss() {
        let m = bi_mat(&[&[4, 2, 1], &[2, 5, 3], &[1, 3, 6]]);
        let bareiss = bareiss_leading_principal_minors_bigint(&m).unwrap();
        let modular = modular_leading_principal_minors_bigint(&m).unwrap();
        assert_eq!(modular, bareiss);
    }

    #[test]
    fn test_modular_leading_principal_minors_handles_zero_bareiss_pivot() {
        let m = bi_mat(&[&[0, 1], &[1, 0]]);
        assert_eq!(bareiss_leading_principal_minors_bigint(&m), None);
        assert_eq!(
            modular_leading_principal_minors_bigint(&m),
            Some(vec![bi(0), bi(-1)])
        );
    }
}

#[cfg(test)]
mod original_reference {
    use num_bigint::BigInt;
    use num_traits::{One, Signed, ToPrimitive, Zero};

    /// Compute leading principal determinants by modular determinant computation
    /// and Chinese remaindering.
    ///
    /// For a square integer matrix, this returns the determinant of each leading
    /// principal submatrix.  Each determinant is computed modulo a sequence of
    /// large primes and reconstructed by CRT once the accumulated modulus exceeds
    /// twice a Hadamard bound for every leading minor.
    ///
    /// Unlike [`bareiss_leading_principal_minors_bigint`], this method can handle
    /// zero Bareiss pivots because each leading determinant is computed separately
    /// with modular pivoting.  It is intended as a comparison/large-entry path, not
    /// as a replacement for the simpler Bareiss implementation.
    fn original_modular_leading_principal_minors_bigint(
        mat: &[Vec<BigInt>],
    ) -> Option<Vec<BigInt>> {
        const MAX_MODULAR_PRIMES: usize = 256;

        let n = mat.len();
        if mat.iter().any(|row| row.len() != n) {
            return None;
        }
        if n == 0 {
            return Some(Vec::new());
        }

        let hadamard_squared_bounds = leading_principal_hadamard_squared_bounds(mat)?;
        let mut residues = vec![BigInt::zero(); n];
        let mut modulus = BigInt::one();
        let mut prime_search_start = (1u64 << 61) - 1;

        for _ in 0..MAX_MODULAR_PRIMES {
            let prime = previous_prime_at_or_below(prime_search_start)?;
            prime_search_start = prime.saturating_sub(2);
            let modular_minors = leading_principal_minors_mod_prime(mat, prime);
            crt_update_residues(&mut residues, &mut modulus, &modular_minors, prime)?;

            if crt_modulus_certifies_bounds(&modulus, &hadamard_squared_bounds) {
                return Some(
                    residues
                        .into_iter()
                        .map(|r| symmetric_residue(r, &modulus))
                        .collect(),
                );
            }
        }

        None
    }

    fn leading_principal_hadamard_squared_bounds(mat: &[Vec<BigInt>]) -> Option<Vec<BigInt>> {
        let n = mat.len();
        let mut bounds = Vec::with_capacity(n);
        for k in 1..=n {
            let mut product = BigInt::one();
            for row in &mat[..k] {
                let row_square_sum: BigInt = row[..k].iter().map(|entry| entry * entry).sum();
                product *= row_square_sum;
            }
            bounds.push(product);
        }
        Some(bounds)
    }

    fn crt_modulus_certifies_bounds(modulus: &BigInt, squared_bounds: &[BigInt]) -> bool {
        let modulus_squared = modulus * modulus;
        squared_bounds.iter().all(|bound| {
            let threshold = BigInt::from(4) * bound;
            modulus_squared > threshold
        })
    }

    fn symmetric_residue(residue: BigInt, modulus: &BigInt) -> BigInt {
        if &residue * BigInt::from(2) > *modulus {
            residue - modulus
        } else {
            residue
        }
    }

    fn crt_update_residues(
        residues: &mut [BigInt],
        modulus: &mut BigInt,
        modular_values: &[u64],
        prime: u64,
    ) -> Option<()> {
        let modulus_mod_prime = bigint_mod_u64(modulus, prime);
        let inverse = mod_inverse_prime(modulus_mod_prime, prime)?;
        let old_modulus = modulus.clone();

        for (residue, &value_mod_prime) in residues.iter_mut().zip(modular_values.iter()) {
            let residue_mod_prime = bigint_mod_u64(residue, prime);
            let correction = if value_mod_prime >= residue_mod_prime {
                value_mod_prime - residue_mod_prime
            } else {
                prime - (residue_mod_prime - value_mod_prime)
            };
            let t = mul_mod_u64(correction, inverse, prime);
            *residue += &old_modulus * BigInt::from(t);
        }

        *modulus = old_modulus * BigInt::from(prime);
        Some(())
    }

    fn bigint_mod_u64(value: &BigInt, modulus: u64) -> u64 {
        let modulus_big = BigInt::from(modulus);
        let mut reduced = value % &modulus_big;
        if reduced.is_negative() {
            reduced += &modulus_big;
        }
        reduced.to_u64().expect("reduced residue should fit in u64")
    }

    fn leading_principal_minors_mod_prime(mat: &[Vec<BigInt>], prime: u64) -> Vec<u64> {
        let reduced: Vec<Vec<u64>> = mat
            .iter()
            .map(|row| {
                row.iter()
                    .map(|entry| bigint_mod_u64(entry, prime))
                    .collect()
            })
            .collect();
        if let Some(minors) = leading_principal_minors_mod_prime_bareiss(&reduced, prime) {
            return minors;
        }

        let n = mat.len();
        (1..=n)
            .map(|prefix_size| determinant_mod_prime_prefix(&reduced, prefix_size, prime))
            .collect()
    }

    fn leading_principal_minors_mod_prime_bareiss(
        mat: &[Vec<u64>],
        prime: u64,
    ) -> Option<Vec<u64>> {
        let n = mat.len();
        let mut a = mat.to_vec();
        let mut denom = 1u64;
        let mut minors = Vec::with_capacity(n);

        for k in 0..n {
            let pivot = a[k][k];
            if pivot == 0 {
                if k == n - 1 {
                    minors.push(0);
                    break;
                }
                return None;
            }
            minors.push(pivot);
            if k == n - 1 {
                break;
            }

            let denom_inverse = mod_inverse_prime(denom, prime)?;
            for i in (k + 1)..n {
                for j in (k + 1)..n {
                    let left = mul_mod_u64(a[i][j], pivot, prime);
                    let right = mul_mod_u64(a[i][k], a[k][j], prime);
                    let numerator = sub_mod_u64(left, right, prime);
                    a[i][j] = mul_mod_u64(numerator, denom_inverse, prime);
                }
            }
            denom = pivot;
        }

        Some(minors)
    }

    fn determinant_mod_prime_prefix(mat: &[Vec<u64>], size: usize, prime: u64) -> u64 {
        let mut a: Vec<Vec<u64>> = mat
            .iter()
            .take(size)
            .map(|row| row.iter().take(size).copied().collect())
            .collect();
        let mut det = 1u64;
        let mut sign_is_negative = false;

        for k in 0..size {
            let Some(pivot_row) = (k..size).find(|&i| a[i][k] != 0) else {
                return 0;
            };
            if pivot_row != k {
                a.swap(k, pivot_row);
                sign_is_negative = !sign_is_negative;
            }
            let pivot = a[k][k];
            det = mul_mod_u64(det, pivot, prime);
            let inverse = mod_inverse_prime(pivot, prime).expect("nonzero pivot modulo prime");
            let (pivot_rows, below) = a.split_at_mut(k + 1);
            let pivot_row = &pivot_rows[k];
            for row in &mut below[..size - k - 1] {
                if row[k] == 0 {
                    continue;
                }
                let factor = mul_mod_u64(row[k], inverse, prime);
                for (target, &source) in
                    row[(k + 1)..size].iter_mut().zip(&pivot_row[(k + 1)..size])
                {
                    let sub = mul_mod_u64(factor, source, prime);
                    *target = sub_mod_u64(*target, sub, prime);
                }
            }
        }

        if sign_is_negative && det != 0 {
            prime - det
        } else {
            det
        }
    }

    fn mul_mod_u64(a: u64, b: u64, modulus: u64) -> u64 {
        if modulus <= u32::MAX as u64 {
            return (a * b) % modulus;
        }
        ((a as u128 * b as u128) % modulus as u128) as u64
    }

    fn sub_mod_u64(a: u64, b: u64, modulus: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            modulus - (b - a)
        }
    }

    fn pow_mod_u64(mut base: u64, mut exponent: u64, modulus: u64) -> u64 {
        let mut result = 1u64;
        while exponent > 0 {
            if exponent & 1 == 1 {
                result = mul_mod_u64(result, base, modulus);
            }
            base = mul_mod_u64(base, base, modulus);
            exponent >>= 1;
        }
        result
    }

    fn mod_inverse_prime(value: u64, prime: u64) -> Option<u64> {
        (value != 0).then(|| pow_mod_u64(value, prime - 2, prime))
    }

    fn previous_prime_at_or_below(mut n: u64) -> Option<u64> {
        if n < 2 {
            return None;
        }
        if n == 2 {
            return Some(2);
        }
        if n & 1 == 0 {
            n -= 1;
        }
        while n >= 3 {
            if is_prime_u64(n) {
                return Some(n);
            }
            n = n.saturating_sub(2);
        }
        None
    }

    fn is_prime_u64(n: u64) -> bool {
        if n < 2 {
            return false;
        }
        for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
            if n == p {
                return true;
            }
            if n % p == 0 {
                return false;
            }
        }

        let mut d = n - 1;
        let mut s = 0;
        while d & 1 == 0 {
            d /= 2;
            s += 1;
        }

        for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
            if a >= n {
                continue;
            }
            let mut x = pow_mod_u64(a, d, n);
            if x == 1 || x == n - 1 {
                continue;
            }
            let mut probably_prime_for_base = false;
            for _ in 1..s {
                x = mul_mod_u64(x, x, n);
                if x == n - 1 {
                    probably_prime_for_base = true;
                    break;
                }
            }
            if !probably_prime_for_base {
                return false;
            }
        }
        true
    }

    #[test]
    fn accumulator_matches_original_on_random_and_adversarial_matrices() {
        use super::modular_leading_principal_minors_bigint as moved;
        let mut state = 7u64;
        for size in 0..=7 {
            for case in 0..80 {
                let mut matrix = vec![vec![BigInt::zero(); size]; size];
                for row in &mut matrix {
                    for entry in row {
                        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                        *entry = BigInt::from(((state >> 33) % 41) as i64 - 20);
                        if case % 7 == 0 {
                            *entry <<= 130;
                        }
                    }
                }
                if size > 1 && case % 5 == 0 {
                    matrix[1] = matrix[0].clone();
                }
                if size > 0 && case % 3 == 0 {
                    matrix[0][0] = BigInt::zero();
                }
                assert_eq!(
                    moved(&matrix),
                    original_modular_leading_principal_minors_bigint(&matrix),
                    "size {size}, case {case}"
                );
            }
        }
        for prime in [2_305_843_009_213_693_951u64, 2_305_843_009_213_693_921] {
            let p = BigInt::from(prime);
            let matrix = vec![vec![p.clone(), BigInt::one()], vec![BigInt::one(), -p]];
            assert_eq!(
                moved(&matrix),
                original_modular_leading_principal_minors_bigint(&matrix)
            );
        }
        let ragged = vec![vec![], vec![BigInt::one()]];
        assert_eq!(
            moved(&ragged),
            original_modular_leading_principal_minors_bigint(&ragged)
        );
        let too_large = vec![vec![BigInt::one() << 16_000usize]];
        let actual = moved(&too_large);
        assert_eq!(actual, None);
        assert_eq!(
            actual,
            original_modular_leading_principal_minors_bigint(&too_large)
        );
    }
}
