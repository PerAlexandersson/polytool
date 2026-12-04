//! The remaining deprecated names still compile and agree with their replacements.
#![allow(deprecated)]

use num_bigint::BigInt;
use polytool::*;

fn big(values: &[i64]) -> Vec<BigInt> {
    values.iter().copied().map(BigInt::from).collect()
}

#[test]
fn renamed_real_rootedness_helpers_forward() {
    assert_eq!(real_roots(&[2, -3, 1]), approximate_real_roots(&[2, -3, 1]));
}

#[test]
fn renamed_root_count_filters_forward() {
    let polynomial = big(&[1, 5, 6, 1]);
    assert_eq!(
        satisfies_newton_inequalities_bigint(&polynomial),
        satisfies_newton_inequalities_bigint_coeffs(&polynomial)
    );
    assert_eq!(
        root_count::satisfies_kurtz_condition_bigint(&polynomial),
        satisfies_kurtz_condition_bigint_coeffs(&polynomial)
    );
}

#[test]
fn renamed_total_nonnegativity_helpers_forward() {
    let pascal = vec![vec![1, 0], vec![1, 1], vec![1, 2]];
    assert_eq!(
        is_totally_nonnegative(&pascal, 2),
        is_totally_nonnegative_by_minors(&pascal, 2)
    );
    let matrix = vec![vec![vec![1, 1]]];
    for matrix in [matrix, Vec::new()] {
        assert_eq!(
            check_lace_total_nonnegative_i64(&matrix, 4, 5, 4),
            check_lace_totally_nonnegative_by_minors_i64(&matrix, 4, 5, 4)
                .map_err(|error| error.to_string())
        );
    }
}

#[test]
fn renamed_totally_nonnegative_checks_forward() {
    let pascal = vec![vec![1, 0], vec![1, 1], vec![1, 2]];
    assert_eq!(
        check_tnn_neville(&pascal),
        check_totally_nonnegative_neville(&pascal)
    );
    let bad = vec![vec![1, 2], vec![3, 4]];
    assert_eq!(
        check_tnn_neville(&bad),
        check_totally_nonnegative_neville(&bad)
    );
    let bigint_bad = vec![big(&[1, 2]), big(&[3, 4])];
    assert_eq!(
        check_tnn_neville_bigint(&bigint_bad),
        check_totally_nonnegative_neville_bigint(&bigint_bad)
    );
    let lace = vec![vec![big(&[1, 1])]];
    assert_eq!(
        check_lace_tnn_neville_bigint(&lace, 4, 5),
        check_lace_totally_nonnegative_neville_bigint(&lace, 4, 5)
    );
}
