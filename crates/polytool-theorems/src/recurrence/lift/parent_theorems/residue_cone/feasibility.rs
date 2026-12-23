//! Exact total variation bound for several auxiliary polynomials.

use super::*;

/// Decide whether some t > 0 has s > ht and
/// L²(1 + 2t + 2t²) <= 4t(1+t)(s-ht), where L is the matrix norm bound.
pub(super) fn feasible(s: &Q, h: &Q, bound: &Q) -> bool {
    if !s.is_positive() || h.is_negative() || bound.is_negative() {
        return false;
    }
    if bound.is_zero() {
        // Any sufficiently small positive t works.
        return true;
    }
    // For L > 0 the difference F(t) = RHS - LHS starts negative.
    // Thus feasibility requires a positive zero, including a possible
    // tangency. At any positive zero the equality forces s > ht.
    let coefficients = polynomial(s, h, bound);
    let integers = vec_poly::clear_denominators(&coefficients);
    crate::root_count::count_positive_roots_prs_bigint_coeffs(&integers) > 0
}

fn polynomial(s: &Q, h: &Q, bound: &Q) -> [Q; 4] {
    let square = bound * bound;
    let linear = int(4) * s - int(2) * &square;
    let cubic = -int(4) * h;
    [-square, linear.clone(), linear + &cubic, cubic]
}

// Display a small rational witness when one is readily available.
// The exact decision above does not depend on these trial values.
pub(super) fn evidence(s: &Q, h: &Q, bound: &Q) -> String {
    let p = polynomial(s, h, bound);
    for t in [Q::one(), Q::one() / int(2), Q::one() / int(4), int(2)] {
        let value = p.iter().rev().fold(Q::zero(), |v, a| v * &t + a);
        if s > &(h * &t) && !value.is_negative() {
            return format!("t={t}, RHS-LHS={value}");
        }
    }
    if bound.is_zero() {
        return "M=0, any sufficiently small t>0 works".into();
    }
    let coefficients = p
        .iter()
        .map(format_rational_coeff)
        .collect::<Vec<_>>()
        .join(", ");
    format!("RHS-LHS=[{coefficients}] in ascending order has a positive root by signed PRS")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn double_positive_root_and_nearby_parameters() {
        // F(t) = -(t-1)²(1+3t/4), so equality holds only at t = 1.
        let s = int(13) / int(16);
        let h = int(3) / int(16);
        let epsilon = Q::one() / int(10).pow(30);
        assert!(feasible(&s, &h, &Q::one()));
        assert!(!feasible(&(&s - &epsilon), &h, &Q::one()));
        assert!(feasible(&(s + epsilon), &h, &Q::one()));
    }

    #[test]
    fn zero_norm_and_degree_drops() {
        assert!(feasible(&int(1), &int(100), &int(0)));
        assert!(feasible(&int(1), &int(0), &int(0)));
        assert!(feasible(&int(3), &int(0), &int(2)));
        // At 2s = L² and h = 0 the difference is a negative constant.
        assert!(!feasible(&int(2), &int(0), &int(2)));
        assert!(!feasible(&int(1), &int(0), &int(2)));
    }

    #[test]
    fn invalid_parameters() {
        assert!(!feasible(&int(0), &int(0), &int(0)));
        assert!(!feasible(&(-int(1)), &int(0), &int(0)));
        assert!(!feasible(&int(1), &(-int(1)), &int(0)));
        assert!(!feasible(&int(1), &int(0), &(-int(1))));
    }
}
