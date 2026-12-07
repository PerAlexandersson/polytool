//! Differential checks of the symbolic Schur predicates against exact
//! Gaussian-rational root counts.

use super::schur::{first_order_minor_rows, radial_leading_minors, SchurVariables};
use super::*;
use crate::{check_univariate_stability, BigRational as Q, GaussianRational as G, StabilityRegion};
use num_bigint::BigInt;
use num_traits::{One, Zero};

const VARIABLES: SchurVariables = SchurVariables {
    squared_radius: 2,
    perturbation: 3,
};

fn never() -> bool {
    false
}

fn gaussian_constant(real: i64, imaginary: i64) -> SparseGaussianPolynomial {
    SparseGaussianPolynomial::new(
        SparseIntegerPolynomial::constant(real.into()),
        SparseIntegerPolynomial::constant(imaginary.into()),
    )
}

/// Ascending coefficients of `lead · Π (t - root)`.
fn from_roots(lead: (i64, i64), roots: &[(i64, i64)]) -> Vec<(i64, i64)> {
    let mut p = vec![lead];
    for &(re, im) in roots {
        let mut next = vec![(0, 0); p.len() + 1];
        for (i, &(a, b)) in p.iter().enumerate() {
            // next[i] -= p[i] * root; next[i+1] += p[i]
            next[i].0 -= a * re - b * im;
            next[i].1 -= a * im + b * re;
            next[i + 1].0 += a;
            next[i + 1].1 += b;
        }
        p = next;
    }
    p
}

fn symbolic(coefficients: &[(i64, i64)]) -> Vec<SparseGaussianPolynomial> {
    coefficients
        .iter()
        .map(|&(a, b)| gaussian_constant(a, b))
        .collect()
}

fn exact(coefficients: &[(i64, i64)]) -> Vec<G> {
    coefficients
        .iter()
        .map(|&(a, b)| G::new(Q::from_integer(a.into()), Q::from_integer(b.into())))
        .collect()
}

fn point_r(r_squared: i64) -> [Q; 4] {
    [
        Q::zero(),
        Q::zero(),
        Q::from_integer(r_squared.into()),
        Q::zero(),
    ]
}

type RootConfiguration = ((i64, i64), Vec<(i64, i64)>);

fn root_configurations() -> Vec<RootConfiguration> {
    vec![
        ((1, 0), vec![(1, 0), (0, 1)]),
        ((1, 0), vec![(1, 0), (1, 0)]),
        ((2, 1), vec![(2, 0), (0, 1), (0, 1)]),
        ((1, 0), vec![(0, 0), (0, 0), (1, 1)]),
        ((1, 0), vec![(3, 0), (0, -1), (1, 0), (-1, 0)]),
        ((1, -1), vec![(2, 1), (1, 2), (0, 0)]),
        ((1, 0), vec![(2, 0), (1, 0), (1, 0)]),
        ((3, 0), vec![(-1, 1), (1, 1), (1, -1), (0, 2)]),
    ]
}

#[test]
fn closed_disk_and_simple_boundary_chains_match_exact_counts() {
    let limits = ConstructionLimits::default();
    for (lead, roots) in root_configurations() {
        let coefficients = from_roots(lead, &roots);
        let minors =
            radial_leading_minors(&symbolic(&coefficients), VARIABLES, &limits, &never).unwrap();
        let rows =
            first_order_minor_rows(&symbolic(&coefficients), VARIABLES, &limits, &never).unwrap();
        let n = roots.len();
        for (k, minor) in minors.iter().enumerate() {
            assert_eq!(minor.degree_in(2) as usize, (k + 1) * n, "deg_R D_k");
            assert_eq!(rows[k][0], *minor, "E_k0 = D_k");
            let derivative = minor
                .derivative(2)
                .multiply_by_variable_power(2, 1)
                .scale(&BigInt::from(2));
            assert_eq!(rows[k][1], derivative, "E_k1 = 2R D_k'");
        }
        let mut builder = FormulaBuilder::new();
        let closed = closed_disk_formula(&mut builder, &minors, 2);
        let mut builder2 = FormulaBuilder::new();
        let simple = simple_boundary_closed_disk_formula(&mut builder2, &rows);
        let closed = builder.finish(["a", "y", "R", "e"], closed);
        let simple = builder2.finish(["a", "y", "R", "e"], simple);
        for r in 1..=4i64 {
            let counts = check_univariate_stability(
                &exact(&coefficients),
                &StabilityRegion::CenteredDisk {
                    center: G::zero(),
                    radius: Q::from_integer(r.into()),
                },
            )
            .unwrap()
            .counts
            .unwrap();
            let expected_closed = counts.outside == 0;
            assert_eq!(
                closed.evaluate(&point_r(r * r)),
                expected_closed,
                "{roots:?} r={r}"
            );
            let boundary: Vec<_> = roots
                .iter()
                .filter(|(a, b)| a * a + b * b == r * r)
                .collect();
            let boundary_simple = boundary
                .iter()
                .all(|root| boundary.iter().filter(|other| other == &root).count() == 1);
            assert_eq!(
                simple.evaluate(&point_r(r * r)),
                expected_closed && boundary_simple,
                "{roots:?} r={r}"
            );
        }
        // The full determinant is |c_n|^{2n} Π (R - λ_i conj λ_j).
        let full = minors.last().unwrap();
        for r_squared in [0i64, 1, 2, 5, 7] {
            let mut product = G::from(Q::from_integer(
                BigInt::from(lead.0 * lead.0 + lead.1 * lead.1).pow(n as u32),
            ));
            for &(a, b) in &roots {
                for &(c, d) in &roots {
                    let pair = G::new(
                        Q::from_integer((a * c + b * d).into()),
                        Q::from_integer((b * c - a * d).into()),
                    );
                    product = product
                        .multiply(&G::from(Q::from_integer(r_squared.into())).subtract(&pair));
                }
            }
            assert!(product.imaginary.is_zero());
            assert_eq!(full.evaluate(&point_r(r_squared)), product.real);
        }
    }
}

#[test]
fn schur_minors_report_the_order_of_an_invalid_pivot() {
    for (first, second, error) in [
        (
            gaussian_constant(0, 0),
            gaussian_constant(1, 0),
            ConstructionError::SingularLeadingMinor { size: 1 },
        ),
        (
            gaussian_constant(1, 0),
            gaussian_constant(0, 1),
            ConstructionError::NonHermitianPivot { size: 2 },
        ),
    ] {
        let matrix = vec![
            vec![first, gaussian_constant(0, 0)],
            vec![gaussian_constant(0, 0), second],
        ];
        assert_eq!(
            schur::hermitian_leading_minors(matrix, &ConstructionLimits::default(), &never),
            Err(error)
        );
    }
}

#[test]
fn reciprocal_pair_and_semidefinite_traps_are_rejected() {
    let limits = ConstructionLimits::default();
    // t^2 - 3t + 1: H(1) = 0, D_1 = R^2 - 1, D_2 = (R-1)^2 (R^2 - 7R + 1).
    let coefficients = symbolic(&[(1, 0), (-3, 0), (1, 0)]);
    let minors = radial_leading_minors(&coefficients, VARIABLES, &limits, &never).unwrap();
    let r = SparseIntegerPolynomial::variable(2);
    let one = SparseIntegerPolynomial::one();
    assert_eq!(minors[0], r.multiply(&r).subtract(&one));
    let r_minus_one = r.subtract(&one);
    let quadratic = r
        .multiply(&r)
        .subtract(&r.scale(&BigInt::from(7)))
        .add(&one);
    assert_eq!(
        minors[1],
        r_minus_one.multiply(&r_minus_one).multiply(&quadratic)
    );
    let mut builder = FormulaBuilder::new();
    let formula = closed_disk_formula(&mut builder, &minors, 2);
    assert!(!builder
        .finish(["a", "y", "R", "e"], formula)
        .evaluate(&point_r(1)));
    // (t - 2)(t - 1/2)^2 scaled: 4 (t-2)(t-1/2)^2 has a PSD Schur matrix at R = 1
    // and zero derivative on its kernel but an outside root.
    let coefficients = symbolic(&[(-2, 0), (9, 0), (-12, 0), (4, 0)]);
    let rows = first_order_minor_rows(&coefficients, VARIABLES, &limits, &never).unwrap();
    let mut builder = FormulaBuilder::new();
    let formula = simple_boundary_closed_disk_formula(&mut builder, &rows);
    assert!(!builder
        .finish(["a", "y", "R", "e"], formula)
        .evaluate(&point_r(1)));
    // t^2 + i t + 1 at R = 1 is rejected.
    let coefficients = symbolic(&[(1, 0), (0, 1), (1, 0)]);
    let minors = radial_leading_minors(&coefficients, VARIABLES, &limits, &never).unwrap();
    let mut builder = FormulaBuilder::new();
    let formula = closed_disk_formula(&mut builder, &minors, 2);
    assert!(!builder
        .finish(["a", "y", "R", "e"], formula)
        .evaluate(&point_r(1)));
}

#[test]
fn parameter_dependent_minors_are_exact_polynomials() {
    // (t - x)(t - 1) with x = a + b i: coefficients x, -(x + 1), 1.
    let a = SparseIntegerPolynomial::variable(0);
    let b = SparseIntegerPolynomial::variable(1);
    let x = SparseGaussianPolynomial::new(a.clone(), b.clone());
    let one = gaussian_constant(1, 0);
    let coefficients = vec![x.clone(), x.add(&one).scale(&BigInt::from(-1)), one];
    let limits = ConstructionLimits::default();
    let minors = radial_leading_minors(&coefficients, VARIABLES, &limits, &never).unwrap();
    // Even in b, so b^2 -> y works.
    let full = minors[1].substitute_square(1).expect("even in b");
    // At x = i (a = 0, y = 1): D_2 = (R-1)^2 (R^2 - ... ) has a double root at R = 1.
    let at = |r: i64| [Q::zero(), Q::one(), Q::from_integer(r.into()), Q::zero()];
    assert!(full.evaluate(&at(1)).is_zero());
    assert!(full.derivative(2).evaluate(&at(1)).is_zero());
    let mut builder = FormulaBuilder::new();
    let minors_y: Vec<_> = minors
        .iter()
        .map(|m| m.substitute_square(1).unwrap())
        .collect();
    let formula = closed_disk_formula(&mut builder, &minors_y, 2);
    let query = builder.finish(["a", "y", "R", "e"], formula);
    assert!(query.evaluate(&at(1)));
    assert!(!query.evaluate(&[Q::from_integer(2.into()), Q::one(), Q::one(), Q::zero()]));
    assert!(query.to_smtlib().contains("(declare-fun R () Real)"));
    let statistics = query.statistics();
    assert_eq!(statistics.variables, vec!["a", "y", "R"]);
}
