//! Unit tests of the recurrence model that need the searches to build their input.

use super::*;
use num_traits::One;

#[test]
fn mathematica_definition_contains_initial_values_and_rule() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1],
        vec![2],
        vec![3],
        vec![5],
        vec![8],
        vec![13],
    ];
    let opts = RecurrenceOptions {
        var_deg: 0,
        idx_deg: 0,
        diff_deg: 0,
        rec_len: 2,
        homogeneous: true,
        ..Default::default()
    };
    let rec = find_polynomial_recurrence(&polys, &opts).expect("should find recurrence");
    let code = rec.to_mathematica_definition(&polys);
    assert!(code.contains("P[1, t_] := 1;"));
    assert!(code.contains("P[2, t_] := 1;"));
    assert!(
        code.contains("P[n_Integer /; n >= 3, t_] := P[n, t] = Expand[P[n - 1, t] + P[n - 2, t]];")
    );
}

#[test]
fn sage_definition_contains_derivative_rule() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1],
        vec![1, 1],
        vec![1, 4, 1],
        vec![1, 11, 11, 1],
        vec![1, 26, 66, 26, 1],
    ];
    let opts = RecurrenceOptions {
        var_deg: 2,
        idx_deg: 1,
        diff_deg: 1,
        rec_len: 1,
        homogeneous: true,
        ..Default::default()
    };
    let rec = find_polynomial_recurrence(&polys, &opts).expect("should find recurrence");
    let code = rec.to_sage_definition(&polys);
    assert!(code.contains("R.<t> = PolynomialRing(QQ)"));
    assert!(code.contains("_P_cache = {"));
    assert!(code.contains("1: R([1]),"));
    assert!(code.contains("value = R("));
    assert!(code.contains("P(n - 1).derivative(t)"));
}

#[test]
fn python_definition_contains_exact_fraction_rule() {
    let polys: Vec<Vec<i64>> = vec![vec![1], vec![1], vec![2], vec![3], vec![5], vec![8]];
    let opts = RecurrenceOptions {
        var_deg: 0,
        idx_deg: 0,
        diff_deg: 0,
        rec_len: 2,
        homogeneous: true,
        ..Default::default()
    };
    let rec = find_polynomial_recurrence(&polys, &opts).expect("should find recurrence");
    let code = rec.to_python_definition(&polys);
    assert!(code.contains("from fractions import Fraction"));
    assert!(code.contains("def P(n):"));
    assert!(code.contains("_P_cache = {"));
    assert!(code.contains("1: [1],"));
    assert!(code.contains("\"offset\": 1"));
    assert!(code.contains("_div_exact"));
}

#[test]
fn python_definition_contains_derivative_metadata() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1],
        vec![1, 1],
        vec![1, 4, 1],
        vec![1, 11, 11, 1],
        vec![1, 26, 66, 26, 1],
    ];
    let opts = RecurrenceOptions {
        var_deg: 2,
        idx_deg: 1,
        diff_deg: 1,
        rec_len: 1,
        homogeneous: true,
        ..Default::default()
    };
    let rec = find_polynomial_recurrence(&polys, &opts).expect("should find recurrence");
    let code = rec.to_python_definition(&polys);
    assert!(code.contains("\"deriv_order\": 1"));
    assert!(code.contains("ref = _derivative(P(k - term[\"offset\"]),"));
    assert!(code.contains("coeff = _bivar(term[\"coeff\"], k)"));
}

#[test]
fn recurrence_json_roundtrip_generates_rows() {
    let polys: Vec<Vec<i64>> = vec![
        vec![1],
        vec![1],
        vec![2],
        vec![3],
        vec![5],
        vec![8],
        vec![13],
        vec![21],
    ];
    let result = find_recurrence_adaptive(&polys, &AdaptiveSearchOptions::default()).unwrap();
    let rational_polys = i64_polys_to_rational(&polys);
    let initial_count = result.recurrence.max_offset();
    let recurrence_json = RecurrenceJson::from_recurrence_rational(
        &result.recurrence,
        1,
        &rational_polys[..initial_count],
        Some(RecurrenceJsonSearch {
            recurrence_text: result.recurrence.to_string(),
            source_rows: polys.len(),
            skip_prefix: 0,
            unknowns: result.num_unknowns,
            weighted_unknowns: result.weighted_unknowns,
            equations: result.num_equations,
            fit_polynomials: result.fit_polynomials,
            verification_polynomials: result.verification_polynomials,
            verification_equations: result.verification_equations,
            candidates_tried: result.candidates_tried,
            work_units: None,
            options: RecurrenceOptionsJson::from(&result.opts),
        }),
    );

    let encoded = serde_json::to_string(&recurrence_json).unwrap();
    let decoded: RecurrenceJson = serde_json::from_str(&encoded).unwrap();
    let (recurrence, first_index, initial_polys) = decoded.to_recurrence_parts().unwrap();
    let generated = recurrence
        .generate_rows_rational(&initial_polys, first_index, polys.len())
        .unwrap();
    assert_eq!(generated, rational_polys);
}

#[test]
fn recurrence_json_generates_denominator_rows() {
    let mut polys: Vec<Vec<BigRational>> = vec![vec![BigRational::one()]];
    for n in 2..=8 {
        let prev = polys.last().unwrap()[0].clone();
        polys.push(vec![prev / BigRational::from_integer(BigInt::from(n + 1))]);
    }
    let opts = RecurrenceOptions {
        var_deg: 0,
        idx_deg: 0,
        diff_deg: 0,
        rec_len: 1,
        homogeneous: true,
        denom_var_deg: 0,
        denom_idx_deg: 1,
        ..Default::default()
    };
    let recurrence =
        find_polynomial_recurrence_rational(&polys, &opts).expect("should find denominator");
    let recurrence_json =
        RecurrenceJson::from_recurrence_rational(&recurrence, 1, &polys[..1], None);
    let (recurrence, first_index, initial_polys) = recurrence_json.to_recurrence_parts().unwrap();
    let generated = recurrence
        .generate_rows_rational(&initial_polys, first_index, polys.len())
        .unwrap();
    assert_eq!(generated, polys);
}

#[test]
fn root_domain_helpers_delegate_to_the_exact_checker() {
    use std::cmp::Ordering;
    // n^2 - 5n + 7 > 0 at every integer (its minimum 3/4 is at n = 5/2), but
    // the Taylor shift at 0 has a negative coefficient.
    assert_eq!(
        index_polynomial_sign_from(&[qi(7), qi(-5), qi(1)], 0),
        Some(Ordering::Greater)
    );
    assert_eq!(
        index_polynomial_sign_from(&[qi(-7), qi(5), qi(-1)], 0),
        Some(Ordering::Less)
    );
    // (n - 2)(n - 3) vanishes at integers; 2n - 5 changes sign between them.
    assert_eq!(index_polynomial_sign_from(&[qi(6), qi(-5), qi(1)], 0), None);
    assert_eq!(index_polynomial_sign_from(&[qi(-5), qi(2)], 0), None);
    // f(m, x) = (2m - 5) + (2m - 5) x: nonzero at every integer m, with no
    // coefficient of constant sign; (m - 3)(1 + x) vanishes at m = 3.
    let f = BivarPoly::from_coefficients_normalized(vec![vec![qi(-5), qi(-5)], vec![qi(2), qi(2)]]);
    assert!(bivariate_leader_nonvanishing(&f, 0));
    let g = BivarPoly::from_coefficients_normalized(vec![vec![qi(-3), qi(-3)], vec![qi(1), qi(1)]]);
    assert!(!bivariate_leader_nonvanishing(&g, 0));
    assert!(bivariate_leader_nonvanishing(&g, 4));
}

fn qi(value: i64) -> BigRational {
    BigRational::from_integer(value.into())
}
