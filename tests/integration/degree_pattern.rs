//! The degree-pattern theorem (`check_degree_pattern_theorem`): plateaus of
//! the degree, each hypothesis with a near miss, and the certificate replay.

use crate::common::{hypothesis, q, row, tampered};
use num_bigint::BigInt;
use polytool::real_rootedness::RealInterval;
use polytool::recurrence::{
    check_degree_pattern_theorem, check_liu_wang_theorem, discover_recurrence_proofs, BigRational,
    LiftHypothesisStatus, RealRootednessTheoremOptions, RealRootednessTheoremReport,
    RealRootednessTheoremStatus, Recurrence, RecurrenceJson, RowInterlacing,
};

/// `f(n) P_n = B(n, x) P_(n-1) + A(n, x) P'_(n-1)`; rows by the power of `n`.
fn rule(b: &[&[i64]], a: &[&[i64]], f: Option<&[&[i64]]>) -> Recurrence {
    crate::common::rule(&[(1, 0, b), (1, 1, a)], f)
}

/// `P_n = (3 + 2 (n - 1) x) P_(n-1) + x (5 - 3 x) P'_(n-1)`, `P_0 = 2`: the top
/// terms cancel at `n = 1 (mod 3)`, degrees `0, 0, 1, 2, 2, 3, 4, 4, ...`.
fn two_thirds_growth() -> (Recurrence, Vec<Vec<BigRational>>) {
    (
        rule(&[&[3, -2], &[0, 2]], &[&[0, 5, -3]], None),
        vec![row(&[2])],
    )
}

fn check(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_degree_pattern_theorem(rule, first, seeds, &Default::default()).unwrap()
}

/// The report proves nothing, and hypothesis `name` fails at index `witness`
/// (`None`: it is unresolved).
fn assert_rejected(report: &RealRootednessTheoremReport, name: &str, witness: Option<i64>) {
    assert!(!report.is_proved());
    assert!(report.conclusion.is_none());
    let expected = match witness {
        Some(n) => LiftHypothesisStatus::Failed {
            witness: Some(BigInt::from(n)),
        },
        None => LiftHypothesisStatus::Unresolved,
    };
    assert_eq!(hypothesis(report, name).status, expected, "{report:?}");
}

fn assert_claims_hold_on_rows(
    report: &RealRootednessTheoremReport,
    rule: &Recurrence,
    seeds: &[Vec<BigRational>],
    first: usize,
) {
    let conclusion = report.conclusion.as_ref().unwrap();
    let law = &report.degree_pattern_certificate().unwrap().degree_law;
    let rows = rule.generate_rows_rational(seeds, first, 24).unwrap();
    let integer: Vec<Vec<BigInt>> = rows
        .iter()
        .map(|p| polytool::vec_poly::clear_denominators(p))
        .collect();
    for (i, p) in integer.iter().enumerate() {
        assert!(polytool::is_real_rooted_bigint_coeffs(p));
        assert_eq!(law.degree_at(first + i), polytool::vec_poly::degree(p));
        if conclusion
            .interlacing_from
            .is_some_and(|from| first + i >= from)
        {
            assert_eq!(
                polytool::check_weak_interlacing_bigint_coeffs(&integer[i - 1], p),
                Some(true)
            );
        }
    }
}

#[test]
fn plateaus_of_period_three_are_proved_for_every_index() {
    let (rule, seeds) = two_thirds_growth();
    assert!(
        !check_liu_wang_theorem(&rule, 0, &seeds, &Default::default())
            .unwrap()
            .is_proved()
    );
    let report = check(&rule, 0, &seeds);
    assert!(report.is_proved(), "{report:?}");
    report.verify().unwrap();
    assert_claims_hold_on_rows(&report, &rule, &seeds, 0);
    let conclusion = report.conclusion.as_ref().unwrap();
    assert_eq!(
        conclusion.root_region.as_ref().unwrap().to_string(),
        "(-inf, 0)"
    );
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Weak));
    assert_eq!(conclusion.interlacing_from, Some(3));
    let law = &report.degree_pattern_certificate().unwrap().degree_law;
    let period = law.degree_law.as_ref().unwrap();
    assert_eq!((period.period, period.growth_per_period), (3, 2));
    assert_eq!(law.degree_at(3000), Some(2000));

    // Discovery reaches the route and its report replays.
    let record = RecurrenceJson::from_recurrence_rational(&rule, 0, &seeds, None);
    let discovery = discover_recurrence_proofs(&record, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    assert_eq!(
        discovery.summary().route.as_deref(),
        Some("degree_pattern"),
        "{:?}",
        discovery.summary()
    );
    discovery.verify().unwrap();
}

#[test]
fn zero_roots_and_repeated_roots_give_the_closed_region_and_weak_interlacing() {
    // P_n = (2 n - 1) x P_(n-1) + x (5 - 3 x) P'_(n-1), P_4 = x (1 + x)^2.
    let rule = rule(&[&[0, -1], &[0, 2]], &[&[0, 5, -3]], None);
    let seeds = vec![row(&[0, 1, 2, 1])];
    let report = check(&rule, 4, &seeds);
    assert!(report.is_proved(), "{report:?}");
    report.verify().unwrap();
    assert_claims_hold_on_rows(&report, &rule, &seeds, 4);
    let conclusion = report.conclusion.as_ref().unwrap();
    assert_eq!(
        conclusion.root_region.as_ref().unwrap().to_string(),
        "(-inf, 0]"
    );
    assert!(!conclusion.simple_roots);
    assert_eq!(conclusion.interlacing_from, Some(5));
    // The open ray is not certified.
    let options = RealRootednessTheoremOptions {
        root_region: Some(RealInterval {
            lower: None,
            lower_closed: false,
            upper: Some(q(0)),
            upper_closed: false,
        }),
        ..Default::default()
    };
    let open = check_degree_pattern_theorem(&rule, 4, &seeds, &options).unwrap();
    assert_rejected(&open, "requested_root_region", None);
}

#[test]
fn each_hypothesis_has_a_rejected_near_miss() {
    let (good, seeds) = two_thirds_growth();

    // A_n = (5 - n) x (5 - 3 x) is positive on (-inf, 0) from n = 6 on.
    let sign = rule(&[&[3, -2], &[0, 2]], &[&[0, 25, -15], &[0, -5, 3]], None);
    assert_rejected(
        &check(&sign, 0, &seeds),
        "derivative_coefficient_nonpositive",
        Some(6),
    );

    // [x] B_n = n - 1: the top multiplier is n - 1 - 3 deg P_(n-1), which is
    // 0, 1, -1 at n = 1, 2, 3, so lead P_3 < 0.
    let negative = rule(&[&[3, -1], &[0, 1]], &[&[0, 5, -3]], None);
    let report = check(&negative, 0, &seeds);
    assert_rejected(&report, "degree_pattern", Some(3));

    // B_n(0) = 7 - n is negative from n = 8 on.
    let coefficients = rule(&[&[7, -2], &[-1, 2]], &[&[0, 5, -3]], None);
    let report = check(&coefficients, 0, &seeds);
    assert_rejected(&report, "degree_pattern", Some(8));
    assert!(hypothesis(&report, "degree_pattern")
        .evidence
        .contains("coefficient_multiplier_0_low"));

    // Seeds: not real-rooted; a positive root; a bad earlier row.
    for seed in [row(&[1, 1, 1]), row(&[-1, 1])] {
        assert_rejected(
            &check(&good, 2, &[seed]),
            "seed_real_rooted_nonnegative",
            Some(2),
        );
    }
    assert_rejected(
        &check(&good, 2, &[row(&[-1, 1]), row(&[2])]),
        "earlier_seeds",
        Some(2),
    );

    // The left-hand factor n - 4 vanishes at an index of the rule.
    let factor = rule(&[&[3, -2], &[0, 2]], &[&[0, 5, -3]], Some(&[&[-4], &[1]]));
    assert_rejected(&check(&factor, 0, &seeds), "left_factor_nonzero", Some(4));

    // A step of two is outside the form.
    let quadratic = rule(&[&[3, 0, 1]], &[&[0, 5, -3]], None);
    assert_eq!(
        check(&quadratic, 0, &seeds).status,
        RealRootednessTheoremStatus::NotApplicable
    );
}

#[test]
fn changed_certificates_do_not_replay() {
    let (rule, seeds) = two_thirds_growth();
    let report = check(&rule, 0, &seeds);
    let law = "/certificate/degree_pattern/degree_law";
    for (path, value) in [
        (format!("{law}/degree_law/growth_per_period"), 3.into()),
        (format!("{law}/degree_law/base_degrees/2"), 2.into()),
        (format!("{law}/route"), "cone".into()),
        (format!("{law}/hypotheses/1/evidence"), "exact".into()),
        (
            format!("{law}/recurrence/initial_polynomials/0/0"),
            "3".into(),
        ),
        ("/conclusion/interlacing_from".into(), 2.into()),
        ("/conclusion/simple_roots".into(), true.into()),
    ] {
        let value: serde_json::Value = value;
        assert!(
            tampered(&report, |json| *json.pointer_mut(&path).unwrap() =
                value.clone()),
            "{path}"
        );
    }
    let mut missing = report.clone();
    missing.certificate = None;
    assert!(missing.verify().is_err());

    // The certificate of another family fails on its own, too.
    let certificate = report.degree_pattern_certificate().unwrap();
    certificate.verify(&rule, 0, &seeds).unwrap();
    assert!(certificate.verify(&rule, 0, &[row(&[3])]).is_err());
    let mut changed = certificate.clone();
    changed.degree_law.degree_law.as_mut().unwrap().base_degrees[2] = 2;
    assert!(changed.verify(&rule, 0, &seeds).is_err());
}
