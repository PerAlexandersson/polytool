//! Realize the auxiliary transfer function over Q in blocks of size one
//! and two, with Jordan chains for multiplicities. See doc/auxiliary-systems.md.

use super::*;
use crate::factorization::irreducible_factorization_rational_coeffs_with_budget;
use crate::linalg::solve_full_rank_square_linear_system;

type Realization = (Vec<Vec<Q>>, Vec<Q>);

// A rational upper bound for sqrt(n/d), exact on rational squares.
// Rounding sqrt(nd * 2^32) up gives relative error at most 2^-16.
fn upper_sqrt(value: &Q) -> Q {
    let square = (value.numer() * value.denom()) << 32usize;
    let mut root = square.sqrt();
    if &root * &root != square {
        root += 1;
    }
    Q::new(root, value.denom() << 16usize)
}

fn block(factor: &[BigInt]) -> Option<Vec<Vec<Q>>> {
    match factor {
        [b, a] => Some(vec![vec![Q::new(-b, a.clone())]]),
        [c, b, a] => {
            // With center r and delta = r² - c/a, choose U² = delta I
            // and U 1 = (u,-u). The two rows of rI+U have maximum
            // absolute row sum |r|+u because u² >= |delta|.
            let r = Q::new(-b, a + a);
            let delta = &r * &r - Q::new(c.clone(), a.clone());
            let u = upper_sqrt(&delta.abs());
            if u.is_zero() {
                return None;
            }
            let v = (&u + delta / &u) / int(2);
            let off = u - &v;
            Some(vec![vec![&r + &v, off.clone()], vec![-off, r - v]])
        }
        _ => None,
    }
}

/// Recover W(z)=N(z)/D(z)=w^T(I-zA)^(-1)1. The input lengths include
/// any trailing zeros, so the reciprocal polynomial keeps zero modes.
pub(super) fn recover(den: &[Q], num: &[Q]) -> Option<Realization> {
    let m = num.len();
    if m == 0 || den.len() != m + 1 || !den[0].is_one() {
        return None;
    }
    let characteristic: Vec<_> = den.iter().rev().cloned().collect();
    let factors =
        irreducible_factorization_rational_coeffs_with_budget(&characteristic, 256).ok()?;
    let mut matrix = vec![vec![Q::zero(); m]; m];
    let mut start = 0;
    for (factor, multiplicity) in factors.factors {
        let base = block(&factor)?;
        let size = base.len();
        // Scale a Jordan link to keep a unit row norm for a pure
        // delay. Other repeated factors use a half-unit link.
        let link = if factor[0].is_zero() {
            Q::one()
        } else {
            Q::one() / int(2)
        };
        for j in 0..multiplicity {
            for (i, row) in base.iter().enumerate() {
                let target = &mut matrix[start + i];
                target[start..start + size].clone_from_slice(row);
                if j + 1 < multiplicity {
                    target[start + size + i] = link.clone();
                }
            }
            start += size;
        }
    }

    // K_i = [z^i] D(z)(I-zA)^(-1)1. Since D = det(I-zA), these
    // m equations determine the entire polynomial numerator.
    let mut columns = vec![Q::one(); m];
    let mut equations = Vec::with_capacity(m);
    for c in den.iter().take(m).skip(1) {
        let next = matrix
            .iter()
            .map(|row| {
                row.iter()
                    .zip(&columns)
                    .fold(c.clone(), |acc, (a, v)| acc + a * v)
            })
            .collect();
        equations.push(columns);
        columns = next;
    }
    equations.push(columns);
    let weights = solve_full_rank_square_linear_system(&equations, num)?;
    Some((matrix, weights))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Compare 2m+1 moments independently, by multiplying by the
    // denominator in the original power series coordinates.
    fn checked(den: &[Q], num: &[Q]) -> Realization {
        let (a, w) = recover(den, num).unwrap();
        let mut v = vec![Q::one(); num.len()];
        let dot = |row: &[Q], x: &[Q]| -> Q { row.iter().zip(x).map(|(r, t)| r * t).sum() };
        let mut moments = Vec::new();
        for _ in 0..=2 * num.len() {
            moments.push(dot(&w, &v));
            v = a.iter().map(|row| dot(row, &v)).collect();
        }
        let product = vec_poly::mul(den, &moments);
        for i in 0..moments.len() {
            assert_eq!(vec_poly::coeff(&product, i), vec_poly::coeff(num, i));
        }
        (a, w)
    }

    #[test]
    fn rational_modes_and_zero_modes() {
        let (a, w) = checked(&[int(1), -int(3) / int(2), -int(1)], &[int(3), -int(1)]);
        assert!(a[1][0].is_zero() && a[0][1].is_zero());
        for i in 0..2 {
            assert_eq!(w[i], if a[i][i] == int(2) { int(2) } else { int(1) });
        }
        checked(&[int(1), int(0), int(0), int(0)], &[int(3), int(2), int(1)]);
    }

    #[test]
    fn rational_blocks_for_quadratic_factors() {
        let (a, w) = checked(&[int(1), int(0), int(1) / int(4)], &[int(2), int(0)]);
        assert_eq!(w, vec![int(1), int(1)]);
        assert_eq!(a[0], vec![int(0), int(1) / int(2)]);
        let (a, _) = checked(&[int(1), int(0), -int(2)], &[int(3), int(1)]);
        for row in a {
            assert!(row.iter().map(Signed::abs).sum::<Q>() < int(3) / int(2));
        }
    }

    #[test]
    fn repeated_factors_and_higher_degree_rejection() {
        checked(&[int(1), -int(1), int(1) / int(4)], &[int(1), int(0)]);
        checked(
            &[int(1), int(0), int(2), int(0), int(1)],
            &[int(2), int(1), int(3), int(4)],
        );
        assert!(recover(
            &[int(1), int(0), int(0), -int(2)],
            &[int(1), int(0), int(0)]
        )
        .is_none());
    }
}
