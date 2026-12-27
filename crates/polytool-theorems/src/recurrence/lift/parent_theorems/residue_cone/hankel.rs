//! Two-Hankel test on the reduced auxiliary transfer N/D.
//!
//! The transfer recovered by `system.rs` is reduced over Q[z] and
//! normalized to D(0) = 1. With m = max(1, deg D, 1 + deg N) and the
//! power-series moments g_0, ..., g_(2m) of N/D, the corollary in
//! doc/ellipsoidal-residues.md (two Hankel matrices as a certificate)
//! accepts when H = (g_(i+j)) is positive definite and 2sH - H_2, with
//! H_2 = (g_(i+j+2)), is positive semidefinite. Both are decided by exact
//! rational inertia. A failed test proves nothing.

use super::*;
use crate::recurrence::generating_function::RationalGeneratingSeries;
use exact_algebra::inertia::{symmetric_inertia, Inertia};

/// The reduced transfer, its moments and the inertia of both matrices.
pub(super) struct HankelTest {
    /// Reduced numerator, trimmed, ascending in z; never zero.
    pub(super) numerator: Vec<Q>,
    /// Reduced denominator, trimmed, ascending in z, constant term one.
    pub(super) denominator: Vec<Q>,
    /// Matrix dimension m = max(1, deg D, 1 + deg N).
    pub(super) dimension: usize,
    /// The moments g_0, ..., g_(2m).
    pub(super) moments: Vec<Q>,
    /// Inertia of H.
    pub(super) hankel: Inertia,
    /// Inertia of 2sH - H_2.
    pub(super) bound: Inertia,
}

impl HankelTest {
    /// H is positive definite: all m eigenvalues are positive.
    pub(super) fn positive_definite(&self) -> bool {
        self.dimension > 0 && self.hankel.positive == self.dimension
    }

    /// 2sH - H_2 is positive semidefinite, including singular and zero matrices.
    pub(super) fn bounded(&self) -> bool {
        self.dimension > 0
            && self.bound.negative == 0
            && self.bound.positive + self.bound.zero == self.dimension
    }

    /// Both conditions of the corollary.
    pub(super) fn accepted(&self) -> bool {
        self.positive_definite() && self.bounded()
    }
}

/// Cancel the gcd of N and D and normalize D(0) = 1. `None` for a zero
/// numerator, a zero denominator or a pole at zero.
pub(super) fn reduce(numerator: &[Q], denominator: &[Q]) -> Option<(Vec<Q>, Vec<Q>)> {
    let numerator = vec_poly::trim(numerator);
    if vec_poly::is_zero(&numerator) {
        return None;
    }
    let series = RationalGeneratingSeries::new(&numerator, &vec_poly::trim(denominator)).ok()?;
    let (numerator, denominator) = series.coefficients().ok()?;
    (!numerator.is_empty() && denominator.first().is_some_and(One::is_one))
        .then_some((numerator, denominator))
}

/// Run the test on the transfer N/D, which need not be reduced. `None`
/// when the transfer is zero or invalid, the dimension exceeds
/// `max_dimension`, or an exact helper rejects its input.
pub(super) fn test(
    numerator: &[Q],
    denominator: &[Q],
    s: &Q,
    max_dimension: usize,
) -> Option<HankelTest> {
    let (numerator, denominator) = reduce(numerator, denominator)?;
    let dimension = (denominator.len() - 1).max(numerator.len()).max(1);
    if dimension > max_dimension {
        return None;
    }
    let count = dimension.checked_mul(2)?.checked_add(1)?;
    let mut moments: Vec<Q> = Vec::with_capacity(count);
    for k in 0..count {
        let mut value = vec_poly::coeff(&numerator, k);
        for i in 1..=k.min(dimension) {
            let factor = vec_poly::coeff(&denominator, i);
            if !factor.is_zero() {
                value -= factor * &moments[k - i];
            }
        }
        moments.push(value);
    }
    let matrix = |shift: usize| -> Vec<Vec<Q>> {
        (0..dimension)
            .map(|i| {
                (0..dimension)
                    .map(|j| moments[i + j + shift].clone())
                    .collect()
            })
            .collect()
    };
    let hankel = matrix(0);
    let twice = s * int(2);
    let bound: Vec<Vec<Q>> = hankel
        .iter()
        .zip(matrix(2))
        .map(|(row, shifted)| {
            row.iter()
                .zip(shifted)
                .map(|(a, b)| &twice * a - b)
                .collect()
        })
        .collect();
    Some(HankelTest {
        hankel: symmetric_inertia(&hankel).ok()?,
        bound: symmetric_inertia(&bound).ok()?,
        numerator,
        denominator,
        dimension,
        moments,
    })
}

/// "(positive, negative, zero)" of an inertia triple.
pub(super) fn triple(inertia: &Inertia) -> String {
    format!(
        "({}, {}, {})",
        inertia.positive, inertia.negative, inertia.zero
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(values: &[i64]) -> Vec<Q> {
        values.iter().map(|&x| int_q(x)).collect()
    }

    fn int_q(x: i64) -> Q {
        Q::from_integer(BigInt::from(x))
    }

    fn half() -> Q {
        Q::new(BigInt::from(1), BigInt::from(2))
    }

    fn run(numerator: &[i64], denominator: &[i64], s: &Q) -> Option<HankelTest> {
        test(&v(numerator), &v(denominator), s, 32)
    }

    fn inertia(value: &Inertia) -> (usize, usize, usize) {
        (value.positive, value.negative, value.zero)
    }

    #[test]
    fn main_transfer_is_accepted_with_equality() {
        let result = run(&[3, 4], &[1, 0, -2], &int_q(1)).unwrap();
        assert_eq!(result.dimension, 2);
        assert_eq!(result.moments, v(&[3, 4, 6, 8, 12]));
        assert_eq!(inertia(&result.hankel), (2, 0, 0));
        // 2H - H_2 is the zero matrix.
        assert_eq!(inertia(&result.bound), (0, 0, 2));
        assert!(result.accepted());
    }

    #[test]
    fn a_smaller_s_makes_the_bound_negative_definite() {
        let result = run(&[3, 4], &[1, 0, -2], &half()).unwrap();
        assert!(result.positive_definite());
        assert_eq!(inertia(&result.bound), (0, 2, 0));
        assert!(!result.bounded());
        assert!(!result.accepted());
    }

    #[test]
    fn a_singular_semidefinite_bound_is_accepted() {
        let result = run(&[2, -1], &[1, -1], &half()).unwrap();
        assert_eq!(result.dimension, 2);
        // H = [[2,1],[1,1]], M = diag(1,0).
        assert_eq!(result.moments, v(&[2, 1, 1, 1, 1]));
        assert_eq!(inertia(&result.hankel), (2, 0, 0));
        assert_eq!(inertia(&result.bound), (1, 0, 1));
        assert!(result.accepted());
    }

    #[test]
    fn a_constant_transfer_uses_dimension_one() {
        let result = run(&[3], &[1], &int_q(1)).unwrap();
        assert_eq!(result.dimension, 1);
        assert_eq!(result.moments, v(&[3, 0, 0]));
        assert!(result.accepted());
    }

    #[test]
    fn redundant_states_are_cancelled_before_the_matrix_test() {
        let base = run(&[3, 4], &[1, 0, -2], &int_q(1)).unwrap();
        let reduced = run(&[3, 7, 4], &[1, 1, -2, -2], &int_q(1)).unwrap();
        assert_eq!(reduced.numerator, v(&[3, 4]));
        assert_eq!(reduced.denominator, v(&[1, 0, -2]));
        assert_eq!(reduced.dimension, 2);
        assert!(reduced.accepted());
        // A rational multiple with trailing zeros has the same canonical form.
        let factor = Q::new(BigInt::from(-5), BigInt::from(3));
        let scaled = |values: &[i64]| {
            let mut out: Vec<Q> = v(values).iter().map(|x| x * &factor).collect();
            out.extend([Q::zero(), Q::zero()]);
            out
        };
        let rescaled = test(&scaled(&[3, 7, 4]), &scaled(&[1, 1, -2, -2]), &int_q(1), 32).unwrap();
        assert_eq!(rescaled.numerator, base.numerator);
        assert_eq!(rescaled.denominator, base.denominator);
        assert_eq!(rescaled.moments, base.moments);
        assert!(rescaled.accepted());
        // Without cancellation the size-three Hankel matrix is singular.
        assert_eq!(
            inertia(&symmetric_inertia(&[v(&[3, 4, 6]), v(&[4, 6, 8]), v(&[6, 8, 12]),]).unwrap()),
            (2, 0, 1)
        );
    }

    #[test]
    fn an_indefinite_hankel_matrix_is_rejected() {
        let result = run(&[1], &[1, 0, 1], &int_q(1)).unwrap();
        assert_eq!(inertia(&result.hankel), (1, 1, 0));
        assert!(!result.positive_definite());
        assert!(!result.accepted());
    }

    #[test]
    fn the_numerator_degree_sets_the_dimension() {
        // Using only deg D = 0 would test the 1x1 matrix [1] and pass.
        let result = run(&[1, 40], &[1], &int_q(1)).unwrap();
        assert_eq!(result.dimension, 2);
        assert_eq!(result.moments, v(&[1, 40, 0, 0, 0]));
        assert_eq!(inertia(&result.hankel), (1, 1, 0));
        assert!(!result.accepted());
    }

    #[test]
    fn zero_and_negative_transfers_give_no_certificate() {
        assert!(run(&[], &[1, 0, -2], &int_q(1)).is_none());
        assert!(run(&[0, 0], &[1], &int_q(1)).is_none());
        assert!(run(&[1], &[0, 1], &int_q(1)).is_none());
        assert!(run(&[1], &[], &int_q(1)).is_none());
        for numerator in [[-3, 4], [0, 1]] {
            let result = run(&numerator, &[1, 0, -2], &int_q(1)).unwrap();
            assert!(!result.positive_definite(), "{numerator:?}");
            assert!(!result.accepted());
        }
        // The dimension cap is enforced after reduction.
        assert!(test(&v(&[1, 0, 1]), &v(&[1]), &int_q(1), 2).is_none());
        assert!(test(&v(&[1, 0, 1]), &v(&[1]), &int_q(1), 3).is_some());
    }

    #[test]
    fn strict_and_semidefinite_predicates_differ() {
        let build = |hankel: (usize, usize, usize), bound: (usize, usize, usize)| HankelTest {
            numerator: v(&[1]),
            denominator: v(&[1]),
            dimension: 2,
            moments: Vec::new(),
            hankel: Inertia {
                positive: hankel.0,
                negative: hankel.1,
                zero: hankel.2,
            },
            bound: Inertia {
                positive: bound.0,
                negative: bound.1,
                zero: bound.2,
            },
        };
        let cases = [
            (v(&[1, 1, 1, 1]), (1, 0, 1)),
            (v(&[0, 0, 0, 0]), (0, 0, 2)),
            (v(&[0, 1, 1, 0]), (1, 1, 0)),
            (v(&[2, 1, 1, 1]), (2, 0, 0)),
        ];
        for (entries, expected) in cases {
            let matrix = vec![entries[..2].to_vec(), entries[2..].to_vec()];
            let found = inertia(&symmetric_inertia(&matrix).unwrap());
            assert_eq!(found, expected);
            // Singular semidefinite matrices pass only the non-strict test.
            let as_hankel = build(found, (2, 0, 0));
            let as_bound = build((2, 0, 0), found);
            let semidefinite = expected.1 == 0;
            let definite = expected.0 == 2;
            assert_eq!(as_hankel.positive_definite(), definite, "{expected:?}");
            assert_eq!(as_bound.bounded(), semidefinite, "{expected:?}");
        }
        // A zero pivot with a nonzero remaining row is indefinite.
        assert_eq!(
            inertia(&symmetric_inertia(&[v(&[0, 1]), v(&[1, 5])]).unwrap()),
            (1, 1, 0)
        );
    }

    #[test]
    fn invalid_matrices_are_helper_errors() {
        assert!(symmetric_inertia(&[v(&[1, 2]), v(&[3, 1])]).is_err());
        assert!(symmetric_inertia(&[v(&[1, 2])]).is_err());
    }
}
