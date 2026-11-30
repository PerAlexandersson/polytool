//! Row-wise clearing of rational denominators with exact integer scales.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;

/// Return `(integer_row, scale)` with `integer_row = scale * row`.
/// Inputs must be canonical rationals (with positive denominators).
/// The scale is the positive least common multiple of the denominators; an
/// empty row has scale one. No primitive-content normalization is performed.
pub fn clear_row_denominators(row: &[BigRational]) -> (Vec<BigInt>, BigInt) {
    let scale = crate::rational::least_common_denominator(row);
    // Scale one keeps every numerator as it is (also for a raw `n / -1`).
    let entries = if scale.is_one() {
        row.iter().map(|entry| entry.numer().clone()).collect()
    } else {
        crate::rational::scale_to_integers(row.iter(), &scale)
    };
    (entries, scale)
}

/// The former [`clear_row_denominators`] with num-integer lcms, kept as the test oracle.
#[cfg(test)]
fn clear_row_denominators_oracle(row: &[BigRational]) -> (Vec<BigInt>, BigInt) {
    use num_integer::Integer;
    let mut scale = BigInt::one();
    for entry in row {
        if !entry.denom().is_one() {
            scale = scale.lcm(entry.denom());
        }
    }
    let entries = if scale.is_one() {
        row.iter().map(|entry| entry.numer().clone()).collect()
    } else {
        row.iter()
            .map(|entry| entry.numer() * (&scale / entry.denom()))
            .collect()
    };
    (entries, scale)
}

/// Clear each row independently, returning integer rows and positive row scales.
/// Rows may have different lengths; this operation does not validate matrix shape.
pub fn clear_matrix_row_denominators(
    matrix: &[Vec<BigRational>],
) -> (Vec<Vec<BigInt>>, Vec<BigInt>) {
    matrix.iter().map(|row| clear_row_denominators(row)).unzip()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn row_clearing_matches_the_lcm_oracle() {
        let mut state = 0x5EED_0D01u64;
        let mut next = |bound: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % bound
        };
        for round in 0..2_000 {
            let length = next(9) as usize;
            let row: Vec<BigRational> = (0..length)
                .map(|_| {
                    let bits = [4, 20, 31][round % 3];
                    let numerator = BigInt::from(next(1 << 31) as i64 - (1 << 30))
                        * BigInt::from(next(1 << 31)).pow(round as u32 % 4);
                    let denominator = BigInt::from(1 + next(1 << bits))
                        * BigInt::from(1 + next(1 << bits)).pow(round as u32 % 5);
                    BigRational::new(numerator, denominator)
                })
                .collect();
            assert_eq!(
                clear_row_denominators(&row),
                clear_row_denominators_oracle(&row)
            );
        }
        // Raw negative denominators keep the formula of the oracle.
        let raw = |n: i64, d: i64| BigRational::new_raw(n.into(), d.into());
        for row in [
            vec![raw(1, -1)],
            vec![raw(3, -1), raw(1, 2)],
            vec![raw(1, -2), raw(5, 3)],
        ] {
            assert_eq!(
                clear_row_denominators(&row),
                clear_row_denominators_oracle(&row)
            );
        }
    }

    #[test]
    fn exact_scales_and_empty_rows() {
        let row = vec![
            BigRational::new((-1).into(), 6.into()),
            BigRational::new(1.into(), 4.into()),
        ];
        let (integers, scale) = clear_row_denominators(&row);
        assert_eq!(scale, BigInt::from(12));
        assert_eq!(integers, vec![BigInt::from(-2), BigInt::from(3)]);
        for (x, y) in row.iter().zip(&integers) {
            assert_eq!(
                x * &BigRational::from_integer(scale.clone()),
                BigRational::from_integer(y.clone())
            );
        }
        assert_eq!(clear_row_denominators(&[]), (vec![], BigInt::one()));
        let (_, scales) = clear_matrix_row_denominators(&[row, vec![]]);
        assert_eq!(scales, vec![BigInt::from(12), BigInt::from(1)]);
    }
}
