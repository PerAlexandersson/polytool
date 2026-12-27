//! Recover B_j = A B_(j-1) + (1 - A 1) p_(j-1) from a scalar recurrence.
//! The lagged derivatives determine D, the lagged constants then give N.
//! Check the full operator and seeds, and certify w^T(I-zA)^(-1)1=N/D.
//! See doc/auxiliary-systems.md. When no tested realization satisfies the
//! matrix norm bound, the reduced transfer is tested by two Hankel
//! matrices instead (`hankel.rs`, doc/ellipsoidal-residues.md).

use super::*;

const MAX_DIMENSION: usize = 32;

struct Transfer {
    // Both polynomials are padded, including when A has zero eigenvalues.
    denominator: Vec<Q>,
    numerator: Vec<Q>,
    d: Q,
    c: Q,
    s: Q,
    ratio: Q,
}

fn entry(poly: Option<&Bivariate>, power: usize) -> Vec<Q> {
    poly.map(|p| x_column(p, power)).unwrap_or_default()
}

impl Transfer {
    fn recover(shape: &RecurrenceShape, first: usize, seeds: &[Vec<Q>], m: usize) -> Option<Self> {
        let [base, next, ..] = seeds else { return None };
        if base.len() != 1 || base[0].is_zero() || next.len() != 2 || next[0].is_zero() {
            return None;
        }
        // Normalize the input as L r^j p_j, p_0=1, p_1=1+dx.
        let ratio = &next[0] / &base[0];
        let d = &next[1] / &next[0];
        let f = &shape.denominator;
        let v = shape.terms.get(&(1, 1))?;
        let lead = f.last()? * &ratio;
        let s = vec_poly::coeff(&x_column(v, 1), f.len() - 1) / &lead;
        let c = -vec_poly::coeff(&x_column(v, 2), f.len() - 1) / &lead;
        if !d.is_positive() || !s.is_positive() || c.is_negative() {
            return None;
        }
        let mut denominator = Vec::with_capacity(m + 1);
        let mut constants = Vec::with_capacity(m + 1);
        let mut common = f.clone();
        for lag in 1..=m + 1 {
            common = vec_poly::scale(&common, &ratio);
            let a = shape.terms.get(&(lag, 0));
            let v = shape.terms.get(&(lag, 1));
            let divisor = common.last()?;
            let scalar = |col: &[Q]| vec_poly::coeff(col, f.len() - 1) / divisor;
            let constant = scalar(&entry(a, 0));
            let weight = scalar(&entry(v, 1)) / &s;
            let matches = |poly, j, expected: &[Q]| {
                vec_poly::is_zero(&vec_poly::sub(
                    &entry(poly, j),
                    &vec_poly::mul(&common, expected),
                ))
            };
            let intercept = &d - &c * (int(first) + int(lag));
            if !matches(a, 0, std::slice::from_ref(&constant))
                || !matches(a, 1, &[&weight * intercept, &weight * &c])
                || !entry(v, 0).is_empty()
                || !matches(v, 1, &[&weight * &s])
                || !matches(v, 2, &[-&weight * &c])
            {
                return None;
            }
            denominator.push(weight);
            constants.push(constant);
        }
        // a_k = D_(k-1) - D_k + N_(k-1) - N_(k-2).
        // The last lag must give N_m = 0.
        let mut numerator = Vec::with_capacity(m);
        let mut value = Q::zero();
        for i in 0..=m {
            value += &constants[i] - &denominator[i] + vec_poly::coeff(&denominator, i + 1);
            if i < m {
                numerator.push(value.clone());
            }
        }
        if !value.is_zero() || !denominator[0].is_one() {
            return None;
        }
        Some(Self {
            denominator,
            numerator,
            d,
            c,
            s,
            ratio,
        })
    }

    // Put E_j = p_j - R^0_j p_(j-1), with h=0 in R^0. For j>=1
    // verify [z^j] D sum_(i>=1) E_i z^i = [z^j] z N sum_(i>=1) (p_i-p_(i-1))z^i.
    // This also checks the transient terms that the scalar lag rule omits.
    fn check_seeds(&self, seeds: &[Vec<Q>]) -> bool {
        let derivative = [Q::zero(), self.s.clone(), -&self.c];
        let mut scale = seeds[0][0].clone();
        let mut previous = vec![Q::one()];
        let mut residuals = Vec::new();
        let mut differences = Vec::new();
        for (j, row) in seeds.iter().skip(1).enumerate() {
            scale *= &self.ratio;
            let next = vec_poly::scale(row, &(Q::one() / &scale));
            let delta = vec_poly::sub(&next, &previous);
            let linear = [Q::zero(), &self.d + &self.c * int(j)];
            let residual = vec_poly::sub(
                &delta,
                &vec_poly::add(
                    &vec_poly::mul(&linear, &previous),
                    &vec_poly::mul(&derivative, &vec_poly::derivative(&previous)),
                ),
            );
            residuals.push(residual);
            let sum = |coefficients: &[Q], rows: &[Vec<Q>]| {
                coefficients
                    .iter()
                    .zip(rows.iter().rev())
                    .filter(|(a, _)| !a.is_zero())
                    .fold(vec![Q::zero()], |out, (a, p)| {
                        vec_poly::add(&out, &vec_poly::scale(p, a))
                    })
            };
            if sum(&self.denominator, &residuals) != sum(&self.numerator, &differences) {
                return false;
            }
            differences.push(delta);
            previous = next;
        }
        true
    }

    // Companion with subdiagonal rho. The first-row feedback is
    // -D_i/rho^(i-1). The resolvent on 1 determines w explicitly.
    fn companion(&self, rho: &Q) -> Option<(Vec<Vec<Q>>, Vec<Q>)> {
        let m = self.numerator.len();
        let mut matrix = vec![vec![Q::zero(); m]; m];
        let mut power = Q::one();
        for (i, d) in self.denominator.iter().skip(1).enumerate() {
            matrix[0][i] = -d / &power;
            if i > 0 {
                matrix[i][i - 1] = rho.clone();
            }
            power *= rho;
        }
        let mut divisor = rho - matrix[0].iter().sum::<Q>();
        if divisor.is_zero() {
            return None;
        }
        let h = &self.numerator[0];
        let mut weights = Vec::with_capacity(m);
        for (i, n) in self.numerator.iter().enumerate() {
            let coefficient =
                h * &self.denominator[i + 1] + rho * n - vec_poly::coeff(&self.numerator, i + 1);
            weights.push(coefficient / &divisor);
            divisor *= rho;
        }
        Some((matrix, weights))
    }

    // Independently of how A and w were proposed, verify the vector
    // polynomial identity (I-zA) K = D 1, w^T K = N, including the last
    // coefficient. This also covers nonminimal and nilpotent systems.
    fn verifies(&self, matrix: &[Vec<Q>], weights: &[Q]) -> bool {
        let m = self.numerator.len();
        if weights.len() != m || matrix.len() != m || matrix.iter().any(|r| r.len() != m) {
            return false;
        }
        let mut k = vec![Q::one(); m];
        for (n, d) in self.numerator.iter().zip(self.denominator.iter().skip(1)) {
            let dot = |r: &[Q]| r.iter().zip(&k).map(|(a, b)| a * b).sum::<Q>();
            if dot(weights) != *n {
                return false;
            }
            k = matrix.iter().map(|r| dot(r) + d).collect();
        }
        k.iter().all(Q::is_zero)
    }
}

impl Transfer {
    // The positive-feedback Hankel corollary of doc/ellipsoidal-residues.md
    // on the reduced transfer. The unreduced transfer passed every operator
    // and seed check; the reduced one must give the same series.
    fn hankel_proof(
        &self,
        test: &hankel::HankelTest,
        mut hypotheses: Vec<LiftHypothesis>,
        rows: &[Vec<Q>],
        prefix: usize,
        base: usize,
        start: usize,
    ) -> Option<(ResidueConeCertificate, Vec<LiftHypothesis>, String)> {
        let same_series = vec_poly::trim(&vec_poly::mul(&test.numerator, &self.denominator))
            == vec_poly::trim(&vec_poly::mul(&self.numerator, &test.denominator));
        if !same_series || !test.accepted() {
            return None;
        }
        let list = |values: &[Q]| {
            values
                .iter()
                .map(format_rational_coeff)
                .collect::<Vec<_>>()
                .join(", ")
        };
        let dimension = test.dimension;
        hypotheses.push(exact_hypothesis(
            "auxiliary_transfer",
            "the lag operators and all starting rows determine the transfer N/D, \
             which equals its reduced form",
            Ok(format!(
                "operator identity checked in Q[n,x], {} starting rows checked with L={}, r={}, \
                 prefix {prefix}, rule from index {start}; recovered N=[{}], D=[{}]; reduced \
                 N=[{}], D=[{}] in ascending powers of z, with equal cross products in Q[z]",
                rows.len(),
                format_rational_coeff(&rows[0][0]),
                format_rational_coeff(&self.ratio),
                list(&self.numerator),
                list(&self.denominator),
                list(&test.numerator),
                list(&test.denominator),
            )),
        ));
        hypotheses.push(exact_hypothesis(
            "hankel_positive_definite",
            "the Hankel matrix H=(g_(i+j)) of the reduced transfer is positive definite",
            Ok(format!(
                "reduced dimension m={dimension}, moments g_0..g_{}=[{}], g_0={} > 0, \
                 inertia of H (positive, negative, zero) = {}",
                2 * dimension,
                list(&test.moments),
                format_rational_coeff(&test.moments[0]),
                hankel::triple(&test.hankel),
            )),
        ));
        let equality = if test.bound.zero == dimension {
            "2sH-H_2 is the zero matrix, so equality holds throughout".to_string()
        } else if test.bound.zero > 0 {
            format!(
                "2sH-H_2 is singular: equality holds in {} direction(s)",
                test.bound.zero
            )
        } else {
            "2sH-H_2 is positive definite".to_string()
        };
        hypotheses.push(exact_hypothesis(
            "hankel_norm_bound",
            "2sH-H_2 is positive semidefinite (equality permitted), with H_2=(g_(i+j+2))",
            Ok(format!(
                "s={}, inertia of 2sH-H_2 (positive, negative, zero) = {}; {equality}",
                format_rational_coeff(&self.s),
                hankel::triple(&test.bound),
            )),
        ));
        let normal = format!(
            "P_({base}+j) = L r^j p_j, p_0 = 1, R^0_j = 1+(d+c(j-1))x+x(s-cx)D with d={}, c={}, \
             s={}, D(z) sum_(j>=1) (p_j - R^0_j p_(j-1)) z^j = z N(z) sum_(j>=1) (p_j - p_(j-1)) z^j \
             with reduced N=[{}], D=[{}] (ascending), m={dimension}; companion realization with \
             initial vector e_0, w = H e_0 and metric H/g_0 (two Hankel matrices, \
             doc/ellipsoidal-residues.md)",
            format_rational_coeff(&self.d),
            format_rational_coeff(&self.c),
            format_rational_coeff(&self.s),
            list(&test.numerator),
            list(&test.denominator),
        );
        let strings = |values: &[Q]| values.iter().map(format_rational_coeff).collect();
        Some((
            ResidueConeCertificate::AuxiliaryHankel {
                prefix,
                d: format_rational_coeff(&self.d),
                c: format_rational_coeff(&self.c),
                s: format_rational_coeff(&self.s),
                numerator: strings(&test.numerator),
                denominator: strings(&test.denominator),
            },
            hypotheses,
            normal,
        ))
    }
}

// Negative entries in w cost their full absolute mass before the
// t-dependent term, since a positive residue can be as large as 1+t.
struct System {
    matrix: Vec<Vec<Q>>,
    weights: Vec<Q>,
    adjusted_s: Q,
    mass: Q,
    norm: Q,
    feasible: bool,
}

impl System {
    fn new(transfer: &Transfer, (matrix, weights): (Vec<Vec<Q>>, Vec<Q>)) -> Option<Self> {
        if !transfer.verifies(&matrix, &weights) {
            return None;
        }
        let norm = matrix
            .iter()
            .map(|row| row.iter().map(Q::abs).sum::<Q>())
            .max()?;
        let mass = weights.iter().map(Q::abs).sum::<Q>();
        let adjusted_s = &transfer.s + weights.iter().filter(|w| w.is_negative()).sum::<Q>();
        let feasible = feasibility::feasible(&adjusted_s, &mass, &norm);
        Some(Self {
            matrix,
            weights,
            adjusted_s,
            mass,
            norm,
            feasible,
        })
    }

    fn recover(transfer: &Transfer) -> Option<Self> {
        // Prefer the actual delay line for a polynomial transfer.
        let primary = if transfer.denominator[1..].iter().all(Q::is_zero) {
            transfer.companion(&Q::one())
        } else {
            modal::recover(&transfer.denominator, &transfer.numerator)
        };
        let mut fallback = primary.and_then(|candidate| Self::new(transfer, candidate));
        if fallback.as_ref().is_some_and(|p| p.feasible) {
            return fallback;
        }
        // Vary the coordinates: both the matrix norm and the negative
        // mass in w affect the bound, even with N/D fixed.
        for rho in [
            Q::one(),
            -Q::one(),
            Q::one() / int(2),
            -Q::one() / int(2),
            int(2),
            -int(2),
        ] {
            if let Some(system) = transfer
                .companion(&rho)
                .and_then(|candidate| Self::new(transfer, candidate))
            {
                if system.feasible {
                    return Some(system);
                }
                fallback.get_or_insert(system);
            }
        }
        fallback
    }
}

pub(super) fn recognize(
    rule: &Recurrence,
    shape: &RecurrenceShape,
    first: usize,
    seeds: &[Vec<Q>],
) -> Option<(ResidueConeCertificate, Vec<LiftHypothesis>, String)> {
    let order = shape.terms.keys().map(|&(lag, _)| lag).max()?;
    if !(3..=MAX_DIMENSION + 1).contains(&order)
        || order > seeds.len()
        || !shape.terms.contains_key(&(1, 1))
        || shape.terms.iter().any(|(&(lag, deriv), p)| {
            lag == 0 || deriv > 1 || x_degree(p).is_some_and(|degree| degree > deriv + 1)
        })
    {
        return None;
    }
    let start = first.checked_add(seeds.len())?;
    // A fitted rule can begin inside a prescribed constant prefix. Generate
    // any missing startup rows, keeping the original denominator obligation.
    let prefix = seeds
        .iter()
        .position(|row| row.len() != 1)
        .unwrap_or(seeds.len())
        .checked_sub(1)?;
    if seeds[..prefix].iter().any(|p| p[0].is_zero()) {
        return None;
    }
    let count = prefix.checked_add(order)?;
    let generated;
    let rows = if count > seeds.len() {
        first.checked_add(count)?;
        generated = rule.generate_rows_rational(seeds, first, count).ok()?;
        generated.as_slice()
    } else {
        seeds
    };
    let base = first.checked_add(prefix)?;
    let rows = &rows[prefix..];
    let transfer = Transfer::recover(shape, base, rows, order - 1)?;
    if !transfer.check_seeds(rows) {
        return None;
    }
    // Coordinate recovery is not a hypothesis of the Hankel fallback.
    let system = System::recover(&transfer);
    let mut hypotheses: Vec<_> = denominator_hypothesis(&shape.denominator, start)
        .into_iter()
        .collect();
    let list = |values: &[Q]| values.iter().map(format_rational_coeff).collect::<Vec<_>>();
    if !system.as_ref().is_some_and(|system| system.feasible) {
        let hankel = hankel::test(
            &transfer.numerator,
            &transfer.denominator,
            &transfer.s,
            MAX_DIMENSION,
        )
        .filter(hankel::HankelTest::accepted);
        if let Some(hankel) = hankel {
            return transfer.hankel_proof(&hankel, hypotheses, rows, prefix, base, start);
        }
    }
    let system = system?;
    hypotheses.push(exact_hypothesis(
        "auxiliary_system",
        "the lag operators and starting rows give the same transfer N/D as the recovered matrix",
        Ok(format!("N=[{}], D=[{}] in ascending order, (I-zA)K=D 1 and w^T K=N checked in Q[z], {} starting rows checked with L={}, r={}, rule from index {start}",
            list(&transfer.numerator).join(", "),list(&transfer.denominator).join(", "),rows.len(), rows[0][0],transfer.ratio)),
    ));
    let evidence = format!(
        "S=s-sum(w_i^-)={}, H=sum |w_i|={}, M=max row sum of |A|={}",
        system.adjusted_s, system.mass, system.norm
    );
    hypotheses.push(exact_hypothesis(
        "matrix_residue_bound",
        "some t>0 satisfies S>Ht and M^2(1+2t+2t^2) <= 4t(1+t)(S-Ht)",
        if system.feasible {
            Ok(format!(
                "{evidence}, {}",
                feasibility::evidence(&system.adjusted_s, &system.mass, &system.norm)
            ))
        } else {
            Err((
                None,
                format!("{evidence}, no tested realization satisfies this bound"),
            ))
        },
    ));
    let normal = format!("P_({base}+j) = L r^j p_j, p_0 = 1, B_0 = 1 (vector), p_j = (1+h+(d+c(j-1))x+x(s-cx)D)p_(j-1) - w^T B_(j-1), h=sum w_i, B_j=A B_(j-1)+(1-A 1)p_(j-1) (doc/auxiliary-systems.md)");
    Some((
        ResidueConeCertificate::AuxiliarySystem {
            prefix,
            d: format_rational_coeff(&transfer.d),
            c: format_rational_coeff(&transfer.c),
            s: format_rational_coeff(&transfer.s),
            matrix: system.matrix.iter().map(|row| list(row)).collect(),
            weights: list(&system.weights),
        },
        hypotheses,
        normal,
    ))
}
