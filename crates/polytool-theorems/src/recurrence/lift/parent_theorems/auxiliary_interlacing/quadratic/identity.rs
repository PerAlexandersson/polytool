//! Apply a differential recurrence to G=(U+V sqrt(D))/H exactly.
//! Biv uses the index slot for z and the variable slot for x.

use super::*;
use crate::recurrence::implicit::algebra::Biv;
use crate::recurrence::lift::hadamard_factor::annihilator::bivariate_exact_quotient;

struct Radical {
    d: Biv,
    h: Biv,
    hd: Biv,
}

pub(super) fn motzkin(p: &Parameters) -> [Biv; 4] {
    let z = Biv::monomial(1, 0, Q::one());
    let az = Biv::from_variable_polynomial(&p.a).multiply(&z);
    let bz = Biv::from_variable_polynomial(&p.b).multiply(&z);
    let d = Biv::one()
        .subtract(&az)
        .power(2)
        .subtract(&Biv::monomial(2, 1, int(4) * &p.c));
    let h = bz
        .subtract(&Biv::from_variable_polynomial(&p.delta()).multiply(&z.power(2)))
        .scale(&int(2));
    let u = Biv::one().subtract(&az).add(&bz.scale(&int(2)));
    [u, Biv::constant(-Q::one()), d, h]
}

impl Radical {
    // One component N * D^r / (H (H D)^k), with r=0 or r=1/2.
    // Differentiate and raise k by one. For the index operator use
    // theta_z + shift, where the lag has already been applied.
    fn apply(&self, n: &Biv, k: usize, r: &Q, index_shift: Option<&Q>) -> Biv {
        let derivative = |v: &Biv| {
            if index_shift.is_some() {
                Biv::new(
                    v.rows()
                        .iter()
                        .enumerate()
                        .map(|(i, row)| scale(row, &int(i)))
                        .collect(),
                )
            } else {
                v.variable_derivative()
            }
        };
        let mut dn = derivative(n);
        if let Some(shift) = index_shift {
            dn = dn.add(&n.scale(shift));
        }
        let correction = self
            .h
            .multiply(&derivative(&self.d))
            .scale(&(r - int(k)))
            .subtract(&self.d.multiply(&derivative(&self.h)).scale(&int(k + 1)));
        self.hd.multiply(&dn).add(&n.multiply(&correction))
    }
}

// Certify the residual for absolute indices first+i and coefficients
// [z^(degree+i)] (U+V sqrt(D))/H. Test the rational and radical
// parts separately, including the case V=0 of a rational function.
pub(in super::super) fn algebraic_identity(
    [u, v, d, h]: [Biv; 4],
    shape: &RecurrenceShape,
    first: usize,
    seed_count: usize,
    degree: usize,
) -> bool {
    if d.is_zero() || h.is_zero() {
        return false;
    }
    let hd = h.multiply(&d);
    let radical = Radical { d, h, hd };
    let shift = int(first) - int(degree);
    let mut terms = shape.terms.clone();
    terms.insert((0, 0), shape.denominator.iter().map(|x| vec![-x]).collect());
    let Some(max) = terms.iter().map(|((_, d), poly)| d + poly.len() - 1).max() else {
        return false;
    };
    let powers: Vec<_> = (0..=max).map(|k| radical.hd.power(k)).collect();
    let component = |start: &Biv, r: Q| {
        let mut sum = Biv::zero();
        for (&(lag, order), poly) in &terms {
            let mut n = start.multiply(&Biv::monomial(lag, 0, Q::one()));
            for k in 0..order {
                n = radical.apply(&n, k, &r, None);
            }
            for (i, row) in poly.iter().enumerate() {
                if i > 0 {
                    n = radical.apply(&n, order + i - 1, &r, Some(&shift));
                }
                let coefficient = Biv::from_variable_polynomial(row);
                if !coefficient.is_zero() {
                    sum = sum.add(&coefficient.multiply(&n).multiply(&powers[max - order - i]));
                }
            }
        }
        sum
    };
    if !v.is_zero() && !component(&v, Q::one() / int(2)).is_zero() {
        return false;
    }
    let denominator = radical.h.multiply(&powers[max]);
    bivariate_exact_quotient(&component(&u, Q::zero()), &denominator)
        .is_some_and(|prefix| prefix.rows().len() <= degree + seed_count)
}
