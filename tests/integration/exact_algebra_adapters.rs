//! Shared-kernel compatibility at the library boundary (the CLI half is in
//! `crates/polytool-cli/tests/integration/exact_algebra_adapters.rs`).

#[test]
fn sparse_rows_retain_the_public_polytool_path_and_all_errors() {
    use exact_algebra::sparse_modular::SparseModRow;
    let rows = [SparseModRow::from_entries([(0, 1)], 3, 101).unwrap()];
    let result: polytool::linalg::SparseModEliminationResult =
        polytool::linalg::sparse_modular_linear_system_consistency(rows, 1, 101).unwrap();
    assert!(result.consistent);
    assert_eq!(result.solution, Some(vec![3]));
    assert!(matches!(
        polytool::linalg::sparse_modular_linear_system_consistency(Vec::new(), 0, 9),
        Err(polytool::linalg::SparseModEliminationError::ModulusNotPrime { modulus: 9 })
    ));
}
