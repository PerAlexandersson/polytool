//! Eulerian rows with a negative second lag (A157153 through A157156).
//!
//! [`negative_lag_euler_recurrence`] gives the unscaled differential rule for
//! [`crate::recurrence`]. The generators clear denominators one row at a time.

use super::{BigInt, BigRational, BivarPoly, Recurrence, RecurrenceTerm};
use num_traits::{One, Zero};

/// Differential recurrence for the Eulerian family with a negative second lag.
///
/// Start at index zero with `P_0 = 1` and `P_1 = 1 + x`. With `θ = x d/dx`,
/// the rule for `n >= 2` is
///
/// ```text
/// P_n = (1 + (1 + m(n−1))x + m(1−x)θ) P_{n−1}
///       − m x (1+θ)(n−1−θ) P_{n−2}.
/// ```
///
/// Parameters `m = 2, 3, 4, 5` give A157153 through A157156 respectively.
/// For integer rows at a rational parameter, see [`negative_lag_euler_scaled_rows`].
pub fn negative_lag_euler_recurrence(m: &BigRational) -> Recurrence {
    let term = |offset, order, coefficients| {
        RecurrenceTerm::new(
            offset,
            order,
            BivarPoly::from_coefficients_normalized(coefficients),
        )
    };
    let zero = BigRational::zero();
    let one = BigRational::one();
    let mut terms = vec![term(
        1,
        0,
        vec![vec![one.clone(), one - m], vec![zero.clone(), m.clone()]],
    )];
    if !m.is_zero() {
        // Expanding θ² = x d/dx + x² d²/dx² gives (3−n)mx² on P'_{n−2}.
        terms.push(term(1, 1, vec![vec![zero.clone(), m.clone(), -m]]));
        terms.push(term(
            2,
            0,
            vec![vec![zero.clone(), m.clone()], vec![zero.clone(), -m]],
        ));
        terms.push(term(
            2,
            1,
            vec![
                vec![zero.clone(), zero.clone(), m * BigInt::from(3)],
                vec![zero.clone(), zero.clone(), -m],
            ],
        ));
        terms.push(term(
            2,
            2,
            vec![vec![zero.clone(), zero.clone(), zero, m.clone()]],
        ));
    }
    Recurrence {
        terms,
        denominator: None,
        inhomogeneous: None,
    }
}

/// Generate `D^n P_n(x)` for `n = 0..=max_n` and `m = N/D` in lowest terms.
///
/// Here `D` is positive and `P_n` is defined by [`negative_lag_euler_recurrence`].
/// Each integer row lists the coefficients in ascending degree order. For an
/// integer parameter the scale is one.
///
/// ```
/// use num_bigint::BigInt;
/// use polytool::{recurrence::BigRational, sequences::negative_lag_euler_scaled_rows};
///
/// let m = BigRational::new(3.into(), 2.into());
/// let rows = negative_lag_euler_scaled_rows(&m, 2);
/// assert_eq!(rows[0], [1].map(BigInt::from));
/// assert_eq!(rows[1], [2, 2].map(BigInt::from));
/// assert_eq!(rows[2], [4, 14, 4].map(BigInt::from));
/// ```
///
/// # Panics
///
/// Panics if `max_n + 1` overflows `usize`.
pub fn negative_lag_euler_scaled_rows(m: &BigRational, max_n: usize) -> Vec<Vec<BigInt>> {
    negative_lag_euler_scaled_rows_iter(m)
        .take(max_n.checked_add(1).expect("row count overflows usize"))
        .collect()
}

/// Lazy version of [`negative_lag_euler_scaled_rows`], starting at `n = 0`.
///
/// Item `n` is the full coefficient vector of `D^n P_n`. The iterator retains
/// only the first half (including any middle coefficient) of the last two rows.
/// For `m = N/D`, the scaled entries satisfy
///
/// ```text
/// T(n,k) = (D + N(n−k)) T(n−1,k−1) + (D + Nk) T(n−1,k)
///          − ND k(n−k) T(n−2,k−1).
/// ```
pub fn negative_lag_euler_scaled_rows_iter(m: &BigRational) -> impl Iterator<Item = Vec<BigInt>> {
    let numerator = m.numer().clone();
    let denominator = m.denom().clone();
    let lag = &numerator * &denominator;
    let mut previous = Vec::<BigInt>::new();
    let mut earlier = Vec::<BigInt>::new();
    (0usize..).map(move |n| {
        let mut half = Vec::with_capacity(n / 2 + 1);
        half.push(if n == 0 {
            BigInt::one()
        } else {
            &denominator * &previous[0]
        });
        for k in 1..=n / 2 {
            let j = n - k;
            // Reflection k ↔ n−k preserves the rule and both seeds. When
            // k = n/2 the previous row's entry k reflects to k−1.
            let left = (&denominator + &numerator * j) * &previous[k - 1];
            let right = (&denominator + &numerator * k) * &previous[k.min(j - 1)];
            let correction = (&lag * k * j) * &earlier[k - 1];
            half.push(left + right - correction);
        }
        earlier = std::mem::replace(&mut previous, half);
        let mut row = Vec::with_capacity(n + 1);
        row.extend(previous.iter().cloned());
        row.extend(previous[..n.div_ceil(2)].iter().rev().cloned());
        row
    })
}

/// A certified number of strictly interlacing zeros at **each** end of every
/// pair of consecutive negative-lag Euler rows starting at `first_degree`.
///
/// For `m >= 1`, returns `Some(j)`. In each degree `n >= first_degree` the
/// `j` zeros nearest zero are simple and negative. Their moduli in rows
/// `n + 1` and `n` alternate strictly, starting with the smaller one in
/// row `n + 1`. The reciprocal zeros satisfy the reversed inequalities.
/// Zero is an inconclusive bound. There is no claim about the middle zeros.
/// Returns `None` if `m < 1` or the row length would overflow `usize`.
///
/// This uses exact coefficient ratios in one row and a uniform bound on
/// their subsequent changes. See `doc/negative-euler-finite.md` for the
/// induction, the circle estimates and the proof of strict interlacing.
///
/// ```
/// use polytool::{BigRational, sequences::negative_lag_euler_interlacing_bound};
/// let m = BigRational::from_integer(2.into());
/// assert_eq!(negative_lag_euler_interlacing_bound(&m, 100), Some(7));
/// ```
pub fn negative_lag_euler_interlacing_bound(m: &BigRational, first_degree: usize) -> Option<usize> {
    if m < &BigRational::one() || first_degree == usize::MAX {
        return None;
    }
    let row = negative_lag_euler_scaled_rows_iter(m).nth(first_degree)?;
    let threshold = (m.numer() * first_degree + m.denom() * 2u8) * 256u16;
    // The common row scale cancels from both inequalities. The first
    // ratio test also covers j = 1 by strict log-concavity.
    let count = row
        .windows(3)
        .take_while(|triple| {
            let (a, b, c) = (&triple[0], &triple[1], &triple[2]);
            c * m.numer() >= b * &threshold && b * b * 2u8 >= a * c * 9u8
        })
        .count();
    Some(count)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{recurrence::rational_rows_from_integers, vec_poly};

    #[test]
    fn scaled_rows_match_rational_differential_recurrence() {
        let seeds = rational_rows_from_integers(&[&[1], &[1, 1]]);
        for (a, b) in [
            (0, 1),
            (1, 1),
            (2, 1),
            (3, 1),
            (4, 1),
            (5, 1),
            (6, 4),
            (-2, 3),
        ] {
            let m = BigRational::new(a.into(), b.into());
            let expected = negative_lag_euler_recurrence(&m)
                .generate_rows_rational(&seeds, 0, 13)
                .unwrap();
            let scaled = negative_lag_euler_scaled_rows(&m, 12);
            assert_eq!(scaled.len(), expected.len());
            let mut scale = BigInt::one();
            for (n, row) in scaled.into_iter().enumerate() {
                assert_eq!(row.len(), n + 1);
                let unscaled: Vec<_> = row
                    .into_iter()
                    .map(|c| BigRational::new(c, scale.clone()))
                    .collect();
                assert_eq!(unscaled, expected[n], "m = {m}, n = {n}");
                scale *= m.denom();
            }
        }
    }

    #[test]
    fn interlacing_at_both_ends() {
        let bound = |a: i32, b: i32, n| {
            negative_lag_euler_interlacing_bound(&BigRational::new(a.into(), b.into()), n)
        };
        assert_eq!(bound(1, 2, 100), None);
        assert_eq!(bound(2, 1, usize::MAX), None);
        for n in 0..=3 {
            assert_eq!(bound(2, 1, n), Some(0));
        }
        // Even m = 1, which has nonreal zeros, admits an exterior bound.
        assert_eq!(bound(1, 1, 30), Some(1));
        assert_eq!(bound(2, 1, 30), Some(2));
        assert_eq!(bound(3, 1, 60), Some(5));
        assert_eq!(bound(3, 2, 100), Some(7));
    }

    #[test]
    fn signed_centers() {
        // At even n the top gamma coefficient is (−1)^(n/2) P_n(−1).
        for (a, b, n, expected) in [
            (2, 1, 8, 25_792_i64),
            (3, 1, 8, 552_240),
            (4, 1, 8, 4_382_592),
            (5, 1, 8, 21_340_000),
            (4, 3, 14, -3_551_202_263_040),
        ] {
            let m = BigRational::new(a.into(), b.into());
            let row = negative_lag_euler_scaled_rows_iter(&m).nth(n).unwrap();
            let value = vec_poly::evaluate(&row, &-BigInt::one());
            let signed = if n % 4 == 0 { value } else { -value };
            assert_eq!(signed, BigInt::from(expected), "m = {m}, n = {n}");
        }
    }
}
