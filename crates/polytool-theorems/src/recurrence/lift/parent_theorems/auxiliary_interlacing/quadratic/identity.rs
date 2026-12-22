//! Apply a differential recurrence to G=(U+V sqrt(D))/H exactly.
//! Biv uses the index slot for z and the variable slot for x.

use super::*;
use crate::recurrence::implicit::algebra::Biv;
use crate::recurrence::lift::hadamard_factor::annihilator::bivariate_exact_quotient;

struct Radical {
    d: Biv,
    h: Biv,
    hd: Biv,
    u: Biv,
}

impl Radical {
    fn new(p: &Parameters) -> Self {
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
        let hd = h.multiply(&d);
        Self { d, h, hd, u }
    }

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

pub(super) fn holds(
    p: &Parameters,
    shape: &RecurrenceShape,
    first: usize,
    seed_count: usize,
) -> bool {
    let radical = Radical::new(p);
    let shift = int(first) - int(p.degree);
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
    if !component(&Biv::constant(-Q::one()), Q::one() / int(2)).is_zero() {
        return false;
    }
    let denominator = radical.h.multiply(&powers[max]);
    bivariate_exact_quotient(&component(&radical.u, Q::zero()), &denominator)
        .is_some_and(|prefix| prefix.rows().len() <= p.degree + seed_count)
}
