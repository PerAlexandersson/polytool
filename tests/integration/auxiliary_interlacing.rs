//! Discovery and replay for recovered auxiliary interlacing sequences.
use crate::common::q;
use polytool::recurrence::*;

type Rows = Vec<Vec<BigRational>>;

fn term(lag: usize, order: usize, rows: &[&[i64]]) -> RecurrenceTerm {
    RecurrenceTerm::new(
        lag,
        order,
        BivarPoly::from_coefficients_normalized(
            rows.iter()
                .map(|r| r.iter().copied().map(q).collect())
                .collect(),
        ),
    )
}

fn check(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_auxiliary_interlacing_theorem(rule, first, seeds, &Default::default()).unwrap()
}

fn denominator(v: &[i64]) -> Option<BivarPoly> {
    Some(BivarPoly::from_coefficients_normalized(
        v.iter().map(|&x| vec![q(x)]).collect(),
    ))
}

#[test]
fn discovery_replays_the_three_identities() {
    for id in ["A130749", "A142706", "A111595"] {
        let entry = polytool::oeis::by_id(id).unwrap();
        let (rule, seeds) = entry.recurrence_parts().unwrap();
        let first = entry.recurrence_first_index;
        let proof = check(&rule, first, &seeds);
        assert!(
            proof.is_proved(),
            "{id}: {} {:?}",
            proof.normal_form,
            proof.open_hypotheses()
        );
        proof.verify().unwrap();
        let record = RecurrenceJson::from_recurrence_rational(&rule, first, &seeds, None);
        let discovery = discover_recurrence_proofs(&record, &Default::default()).unwrap();
        assert_eq!(discovery.status, "proved", "{id}");
        discovery.verify().unwrap();
        let parent = ParentRecurrenceRecord {
            rule: &rule,
            seeds: &seeds,
            first_index: first,
        };
        let report = prove_parent_real_rootedness(&parent, first, &[], true).unwrap();
        if id == "A111595" {
            // Its nonnegative roots prevent use as a nonpositive-rooted parent.
            assert_eq!(report.route, None);
        } else {
            assert_eq!(
                report.route,
                Some(VeroneseParentProofRoute::AuxiliaryInterlacing),
                "{id}"
            );
        }
        check_recorded_parent_proof(&parent, first, &[], true, &report).unwrap();
    }
}

#[test]
fn recover_narayana_from_a_shifted_start_and_reject_a_finite_fit() {
    let entry = polytool::oeis::by_id("A130749").unwrap();
    let (mut rule, seeds) = entry.recurrence_parts().unwrap();
    let first = entry.recurrence_first_index;
    let report = check(&rule, first, &seeds);
    let Some(AuxiliaryInterlacingCertificate::Quadratic {
        a,
        b,
        c,
        first_degree,
        scale,
    }) = report.auxiliary_interlacing_certificate()
    else {
        panic!("{}", report.normal_form)
    };
    assert_eq!(a, &["2", "1"]);
    assert_eq!(b, &["1", "0"]);
    assert_eq!((c.as_str(), *first_degree, scale.as_str()), ("1", 2, "1"));
    assert_eq!(
        report.conclusion.as_ref().unwrap().interlacing,
        Some(RowInterlacing::Strict)
    );
    assert!(crate::common::tampered(&report, |value| {
        value["certificate"]["auxiliary_interlacing"]["b"][0] = "2".into();
    }));
    let rows = rule.generate_rows_rational(&seeds, first, 10).unwrap();
    assert!(check(&rule, first + 6, &rows[6..8]).is_proved());
    let mut invalid = rows[..7].to_vec();
    invalid[6][2] += q(1);
    assert!(!check(&rule, first, &invalid).is_proved());
    // At the two fitted outputs n=3,4 the added term vanishes.
    rule.terms.push(term(1, 0, &[&[12], &[-7], &[1]]));
    assert_eq!(
        rule.generate_rows_rational(&seeds, first, 4).unwrap(),
        rows[..4]
    );
    assert!(!check(&rule, first, &seeds).is_proved());
}

#[test]
fn quadratic_three_lags_and_a_nonconstant_b() {
    // A=1+2x, B=x, C=2x. Here Delta=x(x-1) has a zero at the
    // endpoint and B is negative throughout the open negative ray.
    let mut rule = Recurrence {
        terms: vec![
            term(1, 0, &[&[-2, -1], &[1, 5]]),
            term(2, 0, &[&[1, -9, 10], &[1, 6, -8]]),
            term(3, 0, &[&[2, -10, 16, -8], &[-1, 5, -8, 4]]),
        ],
        denominator: denominator(&[1, 1]),
        inhomogeneous: None,
    };
    let mut seeds: Rows = vec![vec![q(-2)], vec![q(-2), q(-2)], vec![q(-2), q(-8), q(-2)]];
    let report = check(&rule, 0, &seeds);
    assert!(report.is_proved(), "{}", report.normal_form);
    report.verify().unwrap();
    // A=2+2x, B=1, C=x. The same kind of identity holds, but
    // Delta=1+x is negative to the left of -1.
    rule.terms = vec![
        term(1, 0, &[&[-1, -1], &[5, 5]]),
        term(2, 0, &[&[10, 12, 10], &[-8, -12, -8]]),
        term(3, 0, &[&[-8, -16, -16, -8], &[4, 8, 8, 4]]),
    ];
    seeds[1] = vec![q(-2), q(-4)];
    seeds[2] = vec![q(-2), q(-10), q(-8)];
    assert!(!check(&rule, 0, &seeds).is_proved());
}

#[test]
fn shifted_hermite_square_with_negative_slope() {
    // s=4, x-origin=x-3, slope=-2, lambda=3.
    let mut rule = Recurrence {
        terms: vec![
            term(1, 0, &[&[6, -2]]),
            term(1, 1, &[&[18, -6]]),
            term(2, 0, &[&[225], &[-90], &[9]]),
        ],
        denominator: None,
        inhomogeneous: None,
    };
    let seeds = [vec![q(2)], vec![q(12), q(-4)]];
    let report = check(&rule, 4, &seeds);
    assert!(report.is_proved());
    report.verify().unwrap();
    let conclusion = report.conclusion.unwrap();
    assert_eq!(conclusion.interlacing, None);
    assert!(!conclusion.simple_roots);
    let ray = conclusion.root_region.unwrap().at(0).unwrap();
    assert_eq!(ray.upper, Some(q(3)));
    assert!(ray.upper_closed);
    let opts = RealRootednessTheoremOptions {
        root_region: Some(ray),
        ..Default::default()
    };
    assert!(
        !check_auxiliary_interlacing_theorem(&rule, 4, &seeds, &opts)
            .unwrap()
            .is_proved()
    );
    rule.terms[2] = term(2, 0, &[&[226], &[-90], &[9]]);
    assert!(!check(&rule, 4, &seeds).is_proved());
}
#[test]
fn recover_eulerian_primitive_from_lag_derivative() {
    let entry = polytool::oeis::by_id("A142706").unwrap();
    let (rule, seeds) = entry.recurrence_parts().unwrap();
    let report = check(&rule, entry.recurrence_first_index, &seeds);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    report.verify().unwrap();
    let conclusion = report.conclusion.as_ref().unwrap();
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
    assert_eq!(conclusion.interlacing_from, Some(2));
    assert!(conclusion.simple_roots);
    assert!(crate::common::tampered(&report, |value| {
        let initial = &mut value["certificate"]["auxiliary_interlacing"]["initial"];
        assert_eq!(*initial, serde_json::json!(["1", "11", "11", "1"]));
        initial[0] = "2".into();
    }));
}

#[test]
fn primitive_recognition_needs_both_seeds_and_the_operator() {
    // At s=7 take F_s=(x+1)(x+2), then F_n=(3+2x)F_(n-1)+2x F'_(n-1).
    let mut rule = Recurrence {
        terms: vec![
            term(1, 0, &[&[8, 4]]),
            term(1, 1, &[&[0, 2]]),
            term(2, 0, &[&[-15, -12, -4]]),
            term(2, 1, &[&[0, -6, -4]]),
        ],
        denominator: None,
        inhomogeneous: None,
    };
    let seeds = [vec![q(3), q(2)], vec![q(19), q(26), q(6)]];
    let report = check(&rule, 7, &seeds);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    report.verify().unwrap();
    let mut changed = seeds.clone();
    changed[1][0] = q(21); // The recovered x^2+3x+3 has nonreal roots.
    assert!(!check(&rule, 7, &changed).is_proved());
    changed = seeds.clone();
    changed[1][1] = q(27); // The recovered derivative is not the first seed.
    assert!(!check(&rule, 7, &changed).is_proved());
    rule.terms[2] = term(2, 0, &[&[-15, -12, -3]]);
    assert!(!check(&rule, 7, &seeds).is_proved());
}

#[test]
fn primitive_requires_degree_growth_for_all_indices() {
    // The primitive is valid initially but b=5 and k=1 give zero
    // leading growth once the input degree reaches five.
    let rule = Recurrence {
        terms: vec![
            term(1, 0, &[&[7, 8]]),
            term(1, 1, &[&[0, 1, -1]]),
            term(2, 0, &[&[-12, -24, -20]]),
            term(2, 1, &[&[0, -3, -2, 5]]),
        ],
        denominator: None,
        inhomogeneous: None,
    };
    let seeds = [vec![q(3), q(2)], vec![q(22), q(34), q(9)]];
    let report = check(&rule, 7, &seeds);
    assert!(!report.is_proved());
    assert!(report
        .hypotheses
        .iter()
        .any(|h| h.name == "primitive_growth" && h.status != LiftHypothesisStatus::Verified));
    report.verify().unwrap();
}

#[test]
fn quadratic_boundary_preserves_strict_interlacing() {
    // A=3+3x, B=2+x, C=x. Delta=2(1+x)^2, so the auxiliary and
    // target polynomials share a zero at -1 on every even step.
    let rule = Recurrence {
        terms: vec![
            term(1, 0, &[&[-3, -3], &[10, 10]]),
            term(1, 1, &[&[-2, -4, -2]]),
            term(2, 0, &[&[48, 88, 48], &[-33, -62, -33]]),
            term(2, 1, &[&[12, 36, 36, 12]]),
            term(3, 0, &[&[-94, -230, -226, -90], &[36, 92, 92, 36]]),
            term(3, 1, &[&[-18, -64, -92, -64, -18]]),
        ],
        denominator: denominator(&[1, 1]),
        inhomogeneous: None,
    };
    let seeds = vec![vec![q(1)], vec![q(1), q(2)], vec![q(1), q(5), q(4)]];
    let report = check(&rule, 0, &seeds);
    assert!(report.is_proved(), "{}", report.normal_form);
    report.verify().unwrap();
    assert_eq!(
        report.conclusion.unwrap().interlacing,
        Some(RowInterlacing::Strict)
    );
}

#[test]
fn reindexed_primitive_checks_the_whole_prefix() {
    // The full A142706 triangle starts two rows before the fitted rule.
    let rule = Recurrence {
        terms: vec![
            term(1, 0, &[&[-2, 2], &[3, -4], &[0, 2]]),
            term(1, 1, &[&[0, -1, 1], &[0, 1, -1]]),
            term(2, 0, &[&[], &[-2, 4, -2], &[0, -2, 3], &[0, 0, -1]]),
            term(2, 1, &[&[], &[0, -1, 2, -1], &[0, 0, -1, 1]]),
        ],
        denominator: denominator(&[-1, 1]),
        inhomogeneous: None,
    };
    let mut seeds = vec![
        vec![q(1)],
        vec![q(4), q(2)],
        vec![q(11), q(22), q(3)],
        vec![q(26), q(132), q(78), q(4)],
    ];
    let report = check(&rule, 1, &seeds);
    assert!(report.is_proved(), "{}", report.normal_form);
    report.verify().unwrap();
    let Some(AuxiliaryInterlacingCertificate::Primitive { initial }) =
        report.auxiliary_interlacing_certificate()
    else {
        panic!("no primitive")
    };
    assert_eq!(initial, &["1", "1"]);
    seeds[3][2] += q(1);
    assert!(!check(&rule, 1, &seeds).is_proved());
}

#[test]
fn perturbed_and_rational_families_use_full_identities() {
    for id in ["A080721", "A108558", "A208513", "A210039", "A277513"] {
        let entry = polytool::oeis::by_id(id).unwrap();
        let (rule, seeds) = entry.recurrence_parts().unwrap();
        let first = entry.recurrence_first_index;
        let report = check(&rule, first, &seeds);
        assert!(
            report.is_proved(),
            "{id}: {} {:?}",
            report.normal_form,
            report.open_hypotheses()
        );
        report.verify().unwrap();
        let result = report.conclusion.unwrap();
        assert_eq!(result.simple_roots, !matches!(id, "A080721" | "A108558"));
        assert_eq!(
            result.interlacing,
            matches!(id, "A210039" | "A277513").then_some(RowInterlacing::Weak)
        );
        let mut more = rule.generate_rows_rational(&seeds, first, 8).unwrap();
        assert!(check(&rule, first, &more).is_proved());
        more[7][0] += q(1);
        assert!(!check(&rule, first, &more).is_proved());
    }
}

#[test]
fn real_substitutions_keep_both_sides_of_the_origin() {
    for id in ["A118433", "A225678", "A291977"] {
        let entry = polytool::oeis::by_id(id).unwrap();
        let (rule, seeds) = entry.recurrence_parts().unwrap();
        let first = entry.recurrence_first_index;
        let report = check(&rule, first, &seeds);
        assert!(
            report.is_proved(),
            "{id}: {} {:?}",
            report.normal_form,
            report.open_hypotheses()
        );
        report.verify().unwrap();
        let result = report.conclusion.unwrap();
        assert!(result.simple_roots);
        let region = result.root_region.unwrap().at(0).unwrap();
        assert!(region.lower.is_none() && region.upper.is_none());
        assert_eq!(result.interlacing, None);
        let mut more = rule.generate_rows_rational(&seeds, first, 8).unwrap();
        assert!(check(&rule, first, &more).is_proved());
        more[6][0] += q(1);
        assert!(!check(&rule, first, &more).is_proved());
        let record = RecurrenceJson::from_recurrence_rational(&rule, first, &seeds, None);
        let discovery = discover_recurrence_proofs(&record, &Default::default()).unwrap();
        assert_eq!(discovery.status, "proved", "{id}");
        discovery.verify().unwrap();
    }
}

#[test]
fn trigonometric_boundaries_and_extra_terms() {
    let entry = polytool::oeis::by_id("A108558").unwrap();
    let (mut rule, mut seeds) = entry.recurrence_parts().unwrap();
    let first = entry.recurrence_first_index;
    // The operator also annihilates the perturbation with lambda=-2.
    seeds[2] = vec![q(1), q(10), q(1)];
    seeds[3] = vec![q(1), q(21), q(21), q(1)];
    seeds[4] = vec![q(1), q(36), q(86), q(36), q(1)];
    let report = check(&rule, first, &seeds);
    assert!(report.is_proved(), "{}", report.normal_form);
    assert!(report.conclusion.as_ref().unwrap().simple_roots);
    assert!(crate::common::tampered(&report, |v| {
        v["certificate"]["auxiliary_interlacing"]["lambda"] = "2".into();
    }));
    rule.terms.push(term(1, 0, &[&[0, 1]]));
    assert!(!check(&rule, first, &seeds).is_proved());
    let (cheb, _) = polytool::oeis::by_id("A208513")
        .unwrap()
        .recurrence_parts()
        .unwrap();
    // At level -2 the second-degree polynomial has a double root.
    assert!(!check(
        &cheb,
        0,
        &[vec![q(4)], vec![q(4), q(1)], vec![q(4), q(4), q(1)]]
    )
    .is_proved());
}

#[test]
fn conjugate_powers_require_the_quadratic_seed_identity() {
    let entry = polytool::oeis::by_id("A118433").unwrap();
    let (rule, mut seeds) = entry.recurrence_parts().unwrap();
    seeds[2][0] = q(-2);
    assert!(!check(&rule, entry.recurrence_first_index, &seeds).is_proved());
}
