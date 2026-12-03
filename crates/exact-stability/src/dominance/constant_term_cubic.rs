//! Classification of nonreal specializations of a monic constant-term cubic.

use crate::BigRational as Q;
use num_traits::{One, Signed, Zero};

fn integer(n: i64) -> Q {
    Q::from_integer(n.into())
}

/// Dominance for the family `t³ + αt² + βt + γ − x`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ConstantTermCubicClassification {
    /// Every nonreal parameter has a unique simple dominant root.
    UniqueSimpleDominantRoot,
    /// The given conjugate parameter values have distinct dominant roots.
    NonrealDominantTie(ConstantTermCubicWitness),
}

/// Either parameter `x = real_part ± i sqrt(imaginary_part_squared)` witnesses a tie.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ConstantTermCubicWitness {
    /// Angular parameter `q = 1 − 4h²` of the equal-modulus pair.
    pub ratio_parameter: Q,
    /// Real part of the parameter, including the translation by γ.
    pub real_part: Q,
    /// Positive square of its imaginary part.
    pub imaginary_part_squared: Q,
}

impl ConstantTermCubicWitness {
    /// Check Vieta's identities and the modulus comparison for explicit roots.
    ///
    /// Write the pair as `z(h ± i sqrt(1−h²))`, with sum `S = 2hz`,
    /// product `Z = S²/(1−q)`, and third root `ν = −α−S`.
    /// From `β = Z + Sν` we reconstruct `S = u + i sqrt(d)`. We multiply
    /// in this quadratic extension to check β and `Zν = x−γ` (up to
    /// conjugation), then compare `|ν|²` with `|z|²`. Strictly positive
    /// `d` and `0 < h < 1` give two distinct roots. At α = β = 0 the
    /// three cube roots of i are distinct and all have modulus one.
    pub fn verify(&self, alpha: &Q, beta: &Q, gamma: &Q) -> bool {
        let q = &self.ratio_parameter;
        if alpha.is_zero() && beta.is_zero() {
            return q.is_zero() && &self.real_part == gamma && self.imaginary_part_squared.is_one();
        }
        if q.is_zero()
            || q <= &integer(-3)
            || q >= &Q::one()
            || !self.imaginary_part_squared.is_positive()
        {
            return false;
        }
        let four_h_squared = Q::one() - q;
        let u = alpha * &four_h_squared / (integer(2) * q);
        let d = -beta * &four_h_squared / q - &u * &u;
        if !d.is_positive() {
            return false;
        }
        // Coefficients of 1 and i√d in Z. Those of ν are (w, −1).
        let z_real = (&u * &u - &d) / &four_h_squared;
        let z_imaginary = integer(2) * &u / &four_h_squared;
        let w = -alpha - &u;
        let pair_modulus_squared = (&u * &u + &d) / &four_h_squared;
        let product_real = &z_real * &w + &d * &z_imaginary;
        let product_imaginary = &z_imaginary * &w - &z_real;
        &z_real + &u * &w + &d == *beta
            && (&z_imaginary + &w - &u).is_zero()
            && gamma + product_real == self.real_part
            && &d * &product_imaginary * product_imaginary == self.imaginary_part_squared
            && &w * &w + d <= pair_modulus_squared
    }
}

/// Classify `t³ + αt² + βt + γ − x` for all nonreal parameters.
pub fn classify_constant_term_cubic(
    alpha: &Q,
    beta: &Q,
    gamma: &Q,
) -> ConstantTermCubicClassification {
    use ConstantTermCubicClassification::*;
    let a2 = alpha * alpha;
    if (alpha.is_zero() && beta.is_positive())
        || (!alpha.is_zero() && beta >= &(-&a2) && beta * integer(3) <= a2)
    {
        return UniqueSimpleDominantRoot;
    }
    if alpha.is_zero() && beta.is_zero() {
        return NonrealDominantTie(ConstantTermCubicWitness {
            ratio_parameter: Q::zero(),
            real_part: gamma.clone(),
            imaginary_part_squared: Q::one(),
        });
    }
    let q = if beta.is_negative() {
        (Q::one() - &a2 / beta) / integer(2)
    } else {
        -(&a2 / (integer(4) * beta - &a2) + &a2 / beta) / integer(2)
    };
    let one_minus_q = Q::one() - &q;
    let d = -&a2 * &one_minus_q - integer(4) * beta * &q;
    let u = -alpha * (&a2 * &one_minus_q + beta * &q * (integer(3) - &q)) / (integer(2) * q.pow(3));
    let v = one_minus_q * d * (&a2 + beta * &q).pow(2) / (integer(4) * q.pow(6));
    NonrealDominantTie(ConstantTermCubicWitness {
        ratio_parameter: q,
        real_part: gamma + u,
        imaginary_part_squared: v,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_traits::ToPrimitive;

    fn fraction(n: i64, d: i64) -> Q {
        Q::new(n.into(), d.into())
    }

    #[test]
    fn published_witnesses_and_tampering() {
        for (a, b, q, real, imaginary_squared) in [
            (1, 1, fraction(-1, 2), integer(-1), integer(3)),
            (
                1,
                -2,
                fraction(3, 4),
                fraction(100, 27),
                fraction(16 * 23, 729),
            ),
            (0, -1, fraction(1, 2), integer(0), integer(4)),
        ] {
            let (a, b, g) = (integer(a), integer(b), fraction(7, 3));
            let witness = ConstantTermCubicWitness {
                ratio_parameter: q,
                real_part: &g + real,
                imaginary_part_squared: imaginary_squared,
            };
            assert!(witness.verify(&a, &b, &g));
            let mut altered = witness.clone();
            altered.real_part += Q::one();
            assert!(!altered.verify(&a, &b, &g));
            let mut altered = witness.clone();
            altered.imaginary_part_squared += Q::one();
            assert!(!altered.verify(&a, &b, &g));
            let mut altered = witness;
            altered.ratio_parameter = Q::zero();
            assert!(!altered.verify(&a, &b, &g));
        }
    }

    #[test]
    fn boundaries_and_pure_cube() {
        for a in [integer(1), integer(-2), fraction(1, 5)] {
            let a2 = &a * &a;
            for b in [-&a2, &a2 / integer(3)] {
                assert_eq!(
                    classify_constant_term_cubic(&a, &b, &Q::zero()),
                    ConstantTermCubicClassification::UniqueSimpleDominantRoot
                );
            }
        }
        let g = integer(5);
        let ConstantTermCubicClassification::NonrealDominantTie(mut w) =
            classify_constant_term_cubic(&Q::zero(), &Q::zero(), &g)
        else {
            panic!("pure cube")
        };
        assert!(w.verify(&Q::zero(), &Q::zero(), &g));
        w.ratio_parameter = Q::one();
        assert!(!w.verify(&Q::zero(), &Q::zero(), &g));
    }

    // Sample pair angles. Solve the imaginary and real parts of Vieta's
    // second identity for z; test the third modulus and the parameter product.
    fn angle_scan(a: f64, b: f64) -> bool {
        if a == 0.0 && b == 0.0 {
            return true;
        }
        (1..8192).any(|j| {
            let h = f64::from(j) / 8192.0;
            let q = 1.0 - 4.0 * h * h;
            if q.abs() < 1e-12 {
                return false;
            }
            let u = a * h / q;
            let v2 = u * u - (b + 2.0 * a * h * u) / q;
            if v2 <= 0.0 {
                return false;
            }
            let v = v2.sqrt();
            let (w, t) = (-a - 2.0 * h * u, -2.0 * h * v);
            let imaginary_product = (u * u - v2) * t + 2.0 * u * v * w;
            w * w + t * t < u * u + v2 && imaginary_product.abs() > 1e-8
        })
    }

    #[test]
    fn random_rationals_against_angle_scan() {
        let mut state = 48271_u64;
        let mut next = || {
            state = (state * 48271) % 2147483647;
            fraction((state % 17) as i64 - 8, (state % 3 + 1) as i64)
        };
        for _ in 0..120 {
            let (a, b, g) = (next(), next(), next());
            let tie = match classify_constant_term_cubic(&a, &b, &g) {
                ConstantTermCubicClassification::UniqueSimpleDominantRoot => false,
                ConstantTermCubicClassification::NonrealDominantTie(w) => {
                    assert!(w.verify(&a, &b, &g));
                    true
                }
            };
            assert_eq!(
                tie,
                angle_scan(a.to_f64().unwrap(), b.to_f64().unwrap()),
                "a={a}, b={b}"
            );
        }
    }
}
