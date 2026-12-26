//! Tests of `recurrence::check_hypergeometric_row_theorem` and its parent
//! route: row-hypergeometric catalog families in the identity coordinates,
//! after the reversal, with a valuation, with seed rows that do not follow
//! the rule and with a non-hypergeometric first coefficient; families outside
//! the multiplier scheme (not real-rooted, alternating, not hypergeometric);
//! bilateral multiplier rows (a non-OEIS family, its near misses and a tamper
//! test); and replay with tampered reports and parent records.

use polytool::oeis;
use polytool::recurrence::{
    check_hypergeometric_row_theorem, check_recorded_parent_proof,
    find_recurrence_adaptive_rational, prove_parent_real_rootedness, AdaptiveSearchOptions,
    BigRational, BivarPoly, LiftHypothesisStatus, ParentRecurrenceRecord, RealRootednessTheorem,
    RealRootednessTheoremOptions, RealRootednessTheoremReport, RealRootednessTheoremStatus,
    Recurrence, RecurrenceTerm, VeroneseParentProofRoute, VeroneseParentProofStatus,
};

use crate::common::q;

fn catalog_report(id: &str) -> RealRootednessTheoremReport {
    let family = oeis::by_id(id).expect("catalog family");
    let (rule, seeds) = family.recurrence_parts().expect("catalog recurrence");
    check_hypergeometric_row_theorem(
        &rule,
        family.recurrence_first_index,
        &seeds,
        &RealRootednessTheoremOptions::default(),
    )
    .expect("the check runs")
}

/// The proved report of a catalog family, replayed, with its region
/// `(-inf, 0)` or `(-inf, 0]`, and the parent provers proving the family by
/// this route (no earlier route proves these families), with a replayable
/// record.
fn assert_proved(id: &str, closed_at_zero: bool) -> RealRootednessTheoremReport {
    let report = catalog_report(id);
    assert_eq!(
        report.status,
        RealRootednessTheoremStatus::Proved,
        "{id}: {:?}",
        report.open_hypotheses()
    );
    assert_eq!(report.theorem, RealRootednessTheorem::HypergeometricRow);
    report.verify().unwrap_or_else(|e| panic!("{id}: {e}"));
    let region = report
        .conclusion
        .as_ref()
        .and_then(|c| c.root_region.clone())
        .expect("a root region")
        .at(0)
        .unwrap();
    assert!(region.lower.is_none());
    assert_eq!(region.upper, Some(q(0)));
    assert_eq!(region.upper_closed, closed_at_zero, "{id}");
    let family = oeis::by_id(id).unwrap();
    let (rule, seeds) = family.recurrence_parts().unwrap();
    let record = ParentRecurrenceRecord {
        rule: &rule,
        seeds: &seeds,
        first_index: family.recurrence_first_index,
    };
    let proof =
        prove_parent_real_rootedness(&record, family.recurrence_first_index, &[], true).unwrap();
    assert_eq!(proof.status, VeroneseParentProofStatus::Proved, "{id}");
    // Rows proportional to powers of one polynomial (A124860, A128540) are
    // proved earlier in the cascade by the Liu--Wang three-term route.
    assert!(
        matches!(
            proof.route,
            Some(
                VeroneseParentProofRoute::HypergeometricRow
                    | VeroneseParentProofRoute::LiuWangThreeTerm
            )
        ),
        "{id}: {:?}",
        proof.route
    );
    check_recorded_parent_proof(&record, family.recurrence_first_index, &[], true, &proof).unwrap();
    report
}

#[test]
fn jacobi_interpolation_rows_are_proved() {
    // A330798: sum_k binom(n, k) (2n + 1)_k / (n + 2)_k x^k, the base
    // binom(n, k) with the paired polynomial (k + n + 2) ... (k + 2n), from
    // n = 1 on (the pair has negative length at n = 0, checked exactly).
    let report = assert_proved("A330798", false);
    let names: Vec<&str> = report.hypotheses.iter().map(|h| h.name.as_str()).collect();
    assert!(names.contains(&"row_relation"));
    assert!(names.iter().any(|name| name.starts_with("pair_")));
    assert!(report.normal_form.contains("(k + 2 n)"));
}

#[test]
fn identity_coordinate_families_are_proved() {
    // binom(n, k) (k + 1)(k + 2)(k + 3) / 6: a pair of length 3 (Laguerre).
    assert_proved("A124848", false);
    // binom(n, k) binom(2n, n - k): a reciprocal rising factorial.
    assert_proved("A110608", false);
    assert_proved("A286785", false);
    assert_proved("A123160", false);
    // Jacobsthal--Pascal rows: the first coefficient is not hypergeometric
    // in n, its two-lag scalar recurrence has positive coefficients.
    assert_proved("A124860", false);
    assert_proved("A376827", false);
}

#[test]
fn reversed_and_shifted_families_are_proved() {
    // The reversal at the degree d(n), with the degree bound of the rule.
    assert_proved("A119308", false);
    assert_proved("A357613", false);
    // Rows divisible by x (valuation 1): closed at 0.
    assert_proved("A253283", true);
    assert_proved("A359363", true);
    // Valuation n - 1, a third seed row that does not follow the rule.
    assert_proved("A128540", true);
}

/// `sum_k binom(n, k) 2^k s x^k (2k + 1) ... (2n - 1) (3(n - k) + r) ... (3n - 3 + r)`
/// for the sign `s` and the offset `r` (`r = 1`: `k -> 1/(1/2)_k` and
/// `k -> 1/(1/3)_(n - k)` after scaling, no OEIS entry), by the rule
/// `f(n) P_n = c_0 P_(n-1) + c_1 P'_(n-1)` that the rows satisfy.
fn bilateral_family(sign: i64, offset: i64) -> (Recurrence, Vec<Vec<BigRational>>) {
    let rule = match (sign, offset) {
        (1, 1) => crate::common::rule(
            &[
                (1, 0, &[&[-7, -35], &[20, 90], &[-12, -54]]),
                (1, 1, &[&[0, 14, -21], &[0, -24, 36]]),
            ],
            Some(&[&[7], &[-6]]),
        ),
        (-1, 1) => crate::common::rule(
            &[
                (1, 0, &[&[-7, 35], &[20, -90], &[-12, 54]]),
                (1, 1, &[&[0, 14, 21], &[0, -24, -36]]),
            ],
            Some(&[&[7], &[-6]]),
        ),
        (1, -2) => crate::common::rule(
            &[
                (1, 0, &[&[-13, -104], &[32, 144], &[-12, -54]]),
                (1, 1, &[&[0, 26, -39], &[0, -24, 36]]),
            ],
            Some(&[&[13], &[-6]]),
        ),
        _ => unreachable!(),
    };
    (rule, vec![vec![q(1)]])
}

fn bilateral_report(sign: i64, offset: i64) -> RealRootednessTheoremReport {
    let (rule, seeds) = bilateral_family(sign, offset);
    check_hypergeometric_row_theorem(&rule, 0, &seeds, &RealRootednessTheoremOptions::default())
        .unwrap()
}

#[test]
fn bilateral_multiplier_rows_are_proved() {
    // A non-OEIS family: reciprocal rising factorials in k and in n - k with
    // non-integer offsets on both sides, so neither one-sided coordinate
    // matches.
    let (rule, seeds) = bilateral_family(1, 1);
    let rows = rule.generate_rows_rational(&seeds, 0, 4).unwrap();
    assert_eq!(rows[2], vec![q(3), q(24), q(4)]);
    let report = bilateral_report(1, 1);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    report.verify().unwrap();
    let names: Vec<&str> = report.hypotheses.iter().map(|h| h.name.as_str()).collect();
    assert!(names.iter().any(|name| name.starts_with("co_reciprocal_")));
    assert!(names.iter().any(|name| name.starts_with("reciprocal_")));
    assert!(report
        .lean_declarations
        .iter()
        .any(|name| name == "RealRooted.IsPFPolynomial.reverse"));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(conclusion.interlacing.is_none() && !conclusion.simple_roots);
    let region = conclusion.root_region.as_ref().unwrap().at(0).unwrap();
    assert!(region.lower.is_none() && region.upper == Some(q(0)) && !region.upper_closed);
    // A catalog family: two-sided Jensen-type rows (A111910: k -> 1/((3/2)_k
    // (2)_k) on both sides).
    let report = assert_proved("A111910", false);
    assert!(report
        .hypotheses
        .iter()
        .any(|h| h.name.starts_with("co_reciprocal_")));
}

#[test]
fn bilateral_near_misses_are_not_proved() {
    // The scale: x -> -x makes the coefficients alternate.
    let report = bilateral_report(-1, 1);
    assert!(!report.is_proved());
    // The co-reciprocal offset: k -> 1/(-2/3)_(n - k) has b + 1 < 0.
    let report = bilateral_report(1, -2);
    assert!(!report.is_proved());
    for report in [bilateral_report(-1, 1), bilateral_report(1, -2)] {
        assert!(report.hypotheses.iter().any(
            |h| h.name == "multiplier_matching" && h.status == LiftHypothesisStatus::Unresolved
        ));
        report.verify().unwrap();
    }
}

#[test]
fn tampered_bilateral_reports_are_rejected() {
    let report = bilateral_report(1, 1);
    assert!(crate::common::tampered(&report, |value| {
        let hypotheses = value["hypotheses"].as_array_mut().unwrap();
        let co = hypotheses
            .iter_mut()
            .find(|h| h["name"].as_str().unwrap().starts_with("co_reciprocal_"))
            .unwrap();
        co["evidence"] = "b(n) + 1 = 1".into();
    }));
    assert!(crate::common::tampered(&report, |value| {
        value["lean_declarations"] = serde_json::json!([]);
    }));
}

#[test]
fn triangle_squares_and_odd_sections_replay() {
    use polytool::recurrence::RowInterlacing;
    for (id, model, simple) in [
        ("A318397", "nu=0, M(n)=n, reversed=false", false),
        ("A095801", "nu=1", false),
        ("A367177", "reversed=true", false),
        ("A108759", "odd binomial section", true),
    ] {
        let report = assert_proved(id, false);
        assert!(report.normal_form.contains(model), "{}", report.normal_form);
        assert!(report.lean_declarations.is_empty());
        let conclusion = report.conclusion.as_ref().unwrap();
        assert_eq!(conclusion.interlacing, Some(RowInterlacing::Weak));
        assert_eq!(conclusion.simple_roots, simple);
        assert!(crate::common::tampered(&report, |value| {
            let ratio = value["hypotheses"]
                .as_array_mut()
                .unwrap()
                .iter_mut()
                .find(|h| h["name"] == "structured_row_ratio")
                .unwrap();
            ratio["evidence"] = "changed ratio".into();
        }));
    }
}

#[test]
fn scaled_triangle_square_outside_the_catalog() {
    // M_2(1)^2 with t replaced by a*t. See doc/triangle-powers.md.
    let check = |a: i64, lag: i64| {
        let poly = |rows: &[&[i64]]| {
            BivarPoly::from_coefficients_normalized(
                rows.iter()
                    .map(|r| r.iter().copied().map(q).collect())
                    .collect(),
            )
        };
        let rule = Recurrence {
            terms: vec![
                RecurrenceTerm::new(1, 0, poly(&[&[36, 9 * a], &[30, 20 * a], &[4, 6 * a]])),
                RecurrenceTerm::new(1, 1, poly(&[&[0, 18, -18 * a], &[0, 8, -8 * a]])),
                RecurrenceTerm::new(
                    2,
                    0,
                    poly(&[&[0, 12 * a, -3 * a * a], &[], &[0, -12 * a, lag * a * a]]),
                ),
            ],
            denominator: Some(poly(&[&[24], &[10], &[1]])),
            inhomogeneous: None,
        };
        let report = check_hypergeometric_row_theorem(
            &rule,
            0,
            &[vec![q(1)], vec![q(2), q(a)]],
            &Default::default(),
        )
        .unwrap();
        report.verify().unwrap();
        report
    };
    let report = check(3, 3);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert!(report.normal_form.contains("nu=2"));
    assert!(!check(-3, 3).is_proved());
    assert!(!check(3, 4).is_proved());
}

#[test]
fn families_outside_the_scheme_are_not_proved() {
    // The Eulerian numbers: no hypergeometric row relation.
    let report = catalog_report("A008292");
    assert_eq!(report.status, RealRootednessTheoremStatus::NotApplicable);
}

#[test]
fn a_hypergeometric_family_that_is_not_real_rooted_is_not_proved() {
    // sum_k binom(n, k) binom(2k, k) x^k: 1 + 4x + 6x^2 at n = 2 has no real
    // root; the factor (k - 1/2) has no partner.
    let binomial = |n: i64, k: i64| -> i64 { (0..k).fold(1i64, |acc, i| acc * (n - i) / (i + 1)) };
    let rows: Vec<Vec<BigRational>> = (0..16)
        .map(|n| {
            (0..=n)
                .map(|k| q(binomial(n, k) * binomial(2 * k, k)))
                .collect()
        })
        .collect();
    let fit = find_recurrence_adaptive_rational(&rows, &AdaptiveSearchOptions::default())
        .expect("a recurrence");
    let rule = fit.recurrence;
    let seeds = rows[..rule.max_offset()].to_vec();
    let report = check_hypergeometric_row_theorem(
        &rule,
        0,
        &seeds,
        &RealRootednessTheoremOptions::default(),
    )
    .unwrap();
    assert!(!report.is_proved(), "{:?}", report.status);
}

#[test]
fn alternating_rows_fail_the_scale() {
    // P_n = (1 - x) P_(n-1): the ratio -(n + 1 - k)/k has the wrong sign.
    let rule = Recurrence {
        terms: vec![RecurrenceTerm::new(
            1,
            0,
            BivarPoly::from_coefficients_normalized(vec![vec![q(1), q(-1)]]),
        )],
        denominator: None,
        inhomogeneous: None,
    };
    let report = check_hypergeometric_row_theorem(
        &rule,
        0,
        &[vec![q(1)]],
        &RealRootednessTheoremOptions::default(),
    )
    .unwrap();
    assert!(!report.is_proved());
}

#[test]
fn tampered_reports_and_records_are_rejected() {
    let report = assert_proved("A124848", false);
    let mut tampered = report.clone();
    tampered.normal_form.push_str(" (edited)");
    assert!(tampered.verify().is_err());
    let mut tampered = report.clone();
    tampered.hypotheses[0].evidence = "trust me".into();
    assert!(tampered.verify().is_err());
    let mut tampered = report.clone();
    if let Some(conclusion) = tampered.conclusion.as_mut() {
        conclusion.root_region = None;
    }
    assert!(tampered.verify().is_err());

    // A parent record claiming this route for a family it does not prove.
    let family = oeis::by_id("A130749").unwrap();
    let (rule, seeds) = family.recurrence_parts().unwrap();
    let record = ParentRecurrenceRecord {
        rule: &rule,
        seeds: &seeds,
        first_index: family.recurrence_first_index,
    };
    let mut proof =
        prove_parent_real_rootedness(&record, family.recurrence_first_index, &[], true).unwrap();
    // A genuine auxiliary proof must not replay under a different label.
    assert_eq!(proof.status, VeroneseParentProofStatus::Proved);
    assert_eq!(
        proof.route,
        Some(VeroneseParentProofRoute::AuxiliaryInterlacing)
    );
    check_recorded_parent_proof(&record, family.recurrence_first_index, &[], true, &proof).unwrap();
    proof.route = Some(VeroneseParentProofRoute::HypergeometricRow);
    assert!(
        check_recorded_parent_proof(&record, family.recurrence_first_index, &[], true, &proof)
            .is_err()
    );
}

#[test]
fn terminating_three_f_two_catalog_families_replay() {
    use polytool::recurrence::RowInterlacing;
    for (id, strict, reversed, closed) in [
        ("A087727", false, false, false),
        ("A109955", true, false, false),
        ("A127893", true, false, false),
        ("A193636", true, true, false),
        ("A206294", true, false, true),
        ("A318107", false, true, false),
    ] {
        let report = assert_proved(id, closed);
        let certificate = report.hypergeometric_three_f_two_certificate().unwrap();
        assert_eq!(certificate.strict_parameters, strict, "{id}");
        assert_eq!(certificate.reversed, reversed, "{id}");
        let conclusion = report.conclusion.as_ref().unwrap();
        assert_eq!(
            conclusion.interlacing,
            Some(if strict && !closed {
                RowInterlacing::Strict
            } else {
                RowInterlacing::Weak
            }),
            "{id}"
        );
        assert_eq!(conclusion.simple_roots, strict, "{id}");
        let mut tampered = serde_json::to_value(&report).unwrap();
        tampered["certificate"]["hypergeometric_row"]["scale"] = "-1".into();
        let tampered: RealRootednessTheoremReport = serde_json::from_value(tampered).unwrap();
        assert!(tampered.verify().is_err(), "{id}");
    }
}

#[test]
fn terminating_three_f_two_positive_roots_and_region_requests() {
    use polytool::recurrence::RowInterlacing;
    // Characteristic rows of a three-banded positive production matrix.
    let rule = Recurrence {
        terms: vec![
            RecurrenceTerm::new(
                1,
                0,
                BivarPoly::from_coefficients_normalized(vec![vec![q(-3), q(1)]]),
            ),
            RecurrenceTerm::new(
                2,
                0,
                BivarPoly::from_coefficients_normalized(vec![vec![q(-3)]]),
            ),
            RecurrenceTerm::new(
                3,
                0,
                BivarPoly::from_coefficients_normalized(vec![vec![q(-1)]]),
            ),
        ],
        denominator: None,
        inhomogeneous: None,
    };
    let seeds = vec![vec![q(1)], vec![q(-2), q(1)], vec![q(3), q(-5), q(1)]];
    let options = RealRootednessTheoremOptions::default();
    let report = check_hypergeometric_row_theorem(&rule, 0, &seeds, &options).unwrap();
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    report.verify().unwrap();
    let conclusion = report.conclusion.as_ref().unwrap();
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
    assert!(conclusion.simple_roots);
    let region = conclusion.root_region.as_ref().unwrap().at(0).unwrap();
    assert_eq!(region.lower, Some(q(0)));
    assert!(region.upper.is_none() && !region.lower_closed);
    for (requested, expected) in [
        (region, true),
        (
            polytool::real_rootedness::RealInterval {
                lower: None,
                lower_closed: false,
                upper: Some(q(0)),
                upper_closed: false,
            },
            false,
        ),
    ] {
        let report = check_hypergeometric_row_theorem(
            &rule,
            0,
            &seeds,
            &RealRootednessTheoremOptions {
                root_region: Some(requested),
                ..options.clone()
            },
        )
        .unwrap();
        assert_eq!(report.is_proved(), expected);
        report.verify().unwrap();
    }
}

#[test]
fn quartic_row_relations_use_the_fitted_operator_as_a_pivot() {
    for id in [
        "A056940", "A140982", "A142470", "A155497", "A155516", "A202750", "A278880", "A370232",
    ] {
        let report = assert_proved(id, false);
        let relation = report
            .hypotheses
            .iter()
            .find(|h| h.name == "row_relation")
            .unwrap();
        assert_eq!(
            relation.status,
            LiftHypothesisStatus::Verified,
            "{id}: {}",
            relation.evidence
        );
        assert!(report.is_proved(), "{id}: {:?}", report.open_hypotheses());
        let conclusion = report.conclusion.unwrap();
        assert!(conclusion.simple_roots, "{id}");
        assert_eq!(
            conclusion.interlacing,
            Some(polytool::recurrence::RowInterlacing::Strict),
            "{id}"
        );
    }
}

#[test]
fn adaptive_search_and_exact_replay_for_scaled_fifth_powers() {
    use polytool::numeric::binomial_bigrational;
    // The fitter pads each term to the full rectangular coefficient grid.
    let rows: Vec<Vec<BigRational>> = (0..32)
        .map(|n| {
            (0..=n)
                .map(|k| binomial_bigrational(n, k).pow(5) * q(3).pow(k as i32))
                .collect()
        })
        .collect();
    let options = AdaptiveSearchOptions {
        max_rec_len: 1,
        min_var_deg: 5,
        max_var_deg: 5,
        min_idx_deg: 4,
        max_idx_deg: 4,
        min_diff_deg: 4,
        max_diff_deg: 4,
        try_denominator: true,
        max_denom_idx_deg: 4,
        max_denom_var_deg: 0,
        fit_extra_rows: 16,
        ..Default::default()
    };
    let mut rule = find_recurrence_adaptive_rational(&rows, &options)
        .unwrap()
        .recurrence;
    let check = |rule: &Recurrence, first, seeds: &[Vec<BigRational>]| {
        check_hypergeometric_row_theorem(
            rule,
            first,
            seeds,
            &RealRootednessTheoremOptions {
                maximum_start_delay: 0,
                ..Default::default()
            },
        )
        .unwrap()
    };
    let report = check(&rule, 1, &rows[..1]);
    assert!(report.is_proved(), "{}", report.normal_form);
    assert!(report
        .hypotheses
        .iter()
        .any(|h| h.name == "binomial_power_identity"));
    assert_eq!(
        report.conclusion.as_ref().unwrap().interlacing,
        Some(polytool::recurrence::RowInterlacing::Strict)
    );
    report.verify().unwrap();
    assert!(check(&rule, 5, &rows[4..7]).is_proved());
    let mut wrong = rows[..4].to_vec();
    wrong[1][1] += q(1);
    assert!(!check(&rule, 1, &wrong).is_proved());
    // This leaves the fitted parameters at the first output unchanged.
    rule.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&[&[0, -2], &[0, 1]]),
    ));
    assert!(!check(&rule, 1, &rows[..1]).is_proved());
}

// For g(t) = t^2 + 3t + 1 the adjacent ratio is (n+1-k)/(k g(k)).
// The two irrational roots of g defeat a rational linear-factor search.
fn irrational_multiplier_rule() -> Recurrence {
    crate::common::rule(
        &[
            (1, 0, &[&[1, 1], &[3], &[1]]),
            (1, 1, &[&[0, 4], &[0, 1]]),
            (1, 2, &[&[0, 0, 1]]),
        ],
        Some(&[&[1], &[3], &[1]]),
    )
}

fn diagonal_report(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_hypergeometric_row_theorem(
        rule,
        first,
        seeds,
        &RealRootednessTheoremOptions {
            maximum_start_delay: 0,
            ..Default::default()
        },
    )
    .unwrap()
}

#[test]
fn recover_irrational_multipliers_on_both_edges_and_replay() {
    let seeds = [vec![q(1)]];
    let rule = irrational_multiplier_rule();
    let reversed = crate::common::rule(
        &[
            (1, 0, &[&[1, -1], &[0, 3], &[0, 3]]),
            (1, 1, &[&[0], &[0, 0, -3]]),
            (1, 2, &[&[0, 0, 0, 1]]),
        ],
        Some(&[&[1], &[3], &[1]]),
    );
    let rows = rule.generate_rows_rational(&seeds, 0, 12).unwrap();
    let reversed_rows = reversed.generate_rows_rational(&seeds, 0, 12).unwrap();
    for (n, (p, r)) in rows.iter().zip(&reversed_rows).enumerate() {
        assert!(p.iter().eq(r.iter().rev()));
        for k in 1..=n {
            let j = k as i64;
            assert_eq!(
                p[k].clone() * q(j * (j * j + 3 * j + 1)),
                p[k - 1].clone() * q((n + 1 - k) as i64)
            );
        }
    }
    for (rule, first, initial) in [
        (&rule, 0, seeds.as_slice()),
        (&reversed, 0, seeds.as_slice()),
        (&rule, 4, &rows[4..7]),
    ] {
        let mut report = diagonal_report(rule, first, initial);
        assert!(report.is_proved(), "{report:?}");
        assert!(report
            .hypotheses
            .iter()
            .any(|h| h.name == "diagonal_identity"));
        let c = report.conclusion.as_ref().unwrap();
        assert_eq!(
            c.interlacing,
            Some(polytool::recurrence::RowInterlacing::Strict)
        );
        assert_eq!(c.interlacing_from, Some(first + 1));
        assert!(c.simple_roots);
        report.verify().unwrap();
        report.normal_form.push('0');
        assert!(report.verify().is_err());
    }
}

#[test]
fn certify_lag_two_after_clearing_row_scales() {
    // Add a shifted copy of the rule to itself, then multiply row n by
    // (-1)^n n!. The checker must recover rho(n) = -n and check both seeds.
    let rule = crate::common::rule(
        &[
            (1, 0, &[&[0], &[-2, -1], &[-2]]),
            (1, 1, &[&[0], &[0, -4], &[0, -1]]),
            (1, 2, &[&[0], &[0, 0, -1]]),
            (2, 0, &[&[0], &[1, -1], &[-2, 1], &[0], &[1]]),
            (2, 1, &[&[0], &[0, -3], &[0, 2], &[0, 1]]),
            (2, 2, &[&[0], &[0, 0, -1], &[0, 0, 1]]),
        ],
        Some(&[&[1], &[3], &[1]]),
    );
    let mut seeds = [vec![q(1)], vec![q(-1), q(-1) / q(5)]];
    let report = diagonal_report(&rule, 0, &seeds);
    assert!(
        report.is_proved(),
        "{} {:?}",
        report.normal_form,
        report.open_hypotheses()
    );
    assert!(report
        .hypotheses
        .iter()
        .any(|h| h.name == "constant_term_ratio" && h.evidence.contains("-n")));
    report.verify().unwrap();
    seeds[0][0] = q(2);
    assert!(!diagonal_report(&rule, 0, &seeds).is_proved());
}

#[test]
fn a_fit_on_all_sampled_rows_is_not_an_identity() {
    let mut rule = irrational_multiplier_rule();
    let seeds = [vec![q(1)]];
    let original = rule.generate_rows_rational(&seeds, 0, 16).unwrap();
    // Add x (n-1)...(n-14) P_(n-1). Every row used for interpolation
    // and both extra rows still match, but the bivariate identity fails.
    let mut polynomial = vec![1_i64];
    for j in 1..=14 {
        polynomial.push(0);
        for i in (0..polynomial.len()).rev() {
            polynomial[i] = if i == 0 { 0 } else { polynomial[i - 1] } - j * polynomial[i];
        }
    }
    let columns: Vec<_> = polynomial.into_iter().map(|c| vec![0, c]).collect();
    let coeffs: Vec<_> = columns.iter().map(Vec::as_slice).collect();
    rule.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&coeffs),
    ));
    let altered = rule.generate_rows_rational(&seeds, 0, 16).unwrap();
    assert_eq!(altered[..15], original[..15]);
    assert_ne!(altered[15], original[15]);
    assert!(!diagonal_report(&rule, 0, &seeds).is_proved());
}

#[test]
fn recover_repeated_irrational_roots_beyond_the_quartic_fit() {
    // Replace g by g^2. The ratio has degree five and the two real
    // irrational roots of g occur with multiplicity two.
    let rule = crate::common::rule(
        &[
            (1, 0, &[&[1, 1], &[6], &[11], &[6], &[1]]),
            (1, 1, &[&[0, 24], &[0, 18], &[0, 7], &[0, 1]]),
            (1, 2, &[&[0, 0, 36], &[0, 0, 9], &[0, 0, 1]]),
            (1, 3, &[&[0, 0, 0, 12], &[0, 0, 0, 1]]),
            (1, 4, &[&[0, 0, 0, 0, 1]]),
        ],
        Some(&[&[1], &[6], &[11], &[6], &[1]]),
    );
    let report = diagonal_report(&rule, 0, &[vec![q(1)]]);
    assert!(report.is_proved());
    assert!(report.normal_form.contains("A(t) = t^5"));
    report.verify().unwrap();
}

#[test]
fn a_positive_quadratic_with_nonreal_roots_is_insufficient() {
    // g(t)=t^2+1 still gives an exact identity and positive coefficients.
    let rule = crate::common::rule(
        &[
            (1, 0, &[&[1, 1], &[0], &[1]]),
            (1, 1, &[&[0, 1], &[0, 1]]),
            (1, 2, &[&[0, 0, 1]]),
        ],
        Some(&[&[1], &[0], &[1]]),
    );
    assert!(!diagonal_report(&rule, 0, &[vec![q(1)]]).is_proved());
}

#[test]
fn jensen_product_with_a_common_zero_and_cancelled_factor() {
    let mut report = assert_proved("A390725", true);
    assert!(report.normal_form.contains("Jensen product with a=2, b=2"));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(conclusion.simple_roots);
    assert_eq!(
        conclusion.interlacing,
        Some(polytool::recurrence::RowInterlacing::Weak)
    );
    report.normal_form = report.normal_form.replace("a=2", "a=3");
    assert!(report.verify().is_err());
}

#[test]
fn jensen_product_with_distinct_parameters_and_no_cancellation() {
    // M=n, a=1, b=3, argument 3x. With theta=xD and p(z)=z^2(z+2)^2
    // use (n-theta)J_n = n J_(n-1) to obtain the recurrence
    // p(n)/n J_n = [(p(n)-p(theta))/(n-theta) + 3x(2theta+3)(2theta+4)] J_(n-1).
    let mut rec = crate::common::rule(
        &[
            (1, 0, &[&[0, 36], &[4], &[4], &[1]]),
            (1, 1, &[&[0, 9, 54], &[0, 5], &[0, 1]]),
            (1, 2, &[&[0, 0, 7, 12], &[0, 0, 1]]),
            (1, 3, &[&[0, 0, 0, 1]]),
        ],
        Some(&[&[0], &[4], &[4], &[1]]),
    );
    let seeds = [vec![q(1)]];
    let rows = rec.generate_rows_rational(&seeds, 0, 4).unwrap();
    assert_eq!(rows[2], [q(1), q(8), q(45) / q(4)]);
    let check = |r: &Recurrence| {
        check_hypergeometric_row_theorem(r, 0, &seeds, &Default::default()).unwrap()
    };
    let report = check(&rec);
    assert!(
        report.is_proved(),
        "{:?} {:?}",
        report.normal_form,
        report.open_hypotheses()
    );
    assert!(report.normal_form.contains("a=1, b=3"));
    assert!(report.normal_form.contains("argument scale=3"));
    assert_eq!(
        report.conclusion.as_ref().unwrap().interlacing,
        Some(polytool::recurrence::RowInterlacing::Strict)
    );
    report.verify().unwrap();
    rec.terms.pop();
    assert!(!check(&rec).is_proved());
}
