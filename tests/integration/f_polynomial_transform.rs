//! The f-polynomial transform (`check_f_polynomial_transform_theorem`): a
//! family proved only after the change of variable, each hypothesis with a
//! near miss, and the certificate replay.

use crate::common::{hypothesis, q, row, tampered};
use num_bigint::BigInt;
use num_traits::Zero;
use polytool::real_rootedness::RealInterval;
use polytool::recurrence::{
    check_f_polynomial_transform_theorem, discover_recurrence_proofs_with_stages, BigRational,
    CatalogLiftOptions, LiftHypothesisStatus, RealRootednessTheorem, RealRootednessTheoremOptions,
    RealRootednessTheoremReport, RealRootednessTheoremStatus, Recurrence, RecurrenceJson,
};
use polytool::vec_poly;

/// `f(n) P_n = B(n, x) P_(n-1) + A(n, x) P'_(n-1)`; rows by the power of `n`.
fn rule(b: &[&[i64]], a: &[&[i64]], f: Option<&[&[i64]]>) -> Recurrence {
    crate::common::rule(&[(1, 0, b), (1, 1, a)], f)
}

/// `P_n = (5 + 5x + (n - 1) x^2) P_(n-1) + x (1 + x)(2 - x) P'_(n-1)`, `P_0 = 1`.
/// Here `d_n = n` and `Q_n = (5 + 2 (n - 1) t) Q_(n-1) + t (2 - 3t) Q'_(n-1)`,
/// whose degree grows twice in three steps.
fn transformed_two_thirds_growth() -> (Recurrence, Vec<Vec<BigRational>>) {
    (
        rule(&[&[5, 5, -1], &[0, 0, 1]], &[&[0, 2, 1, -1]], None),
        vec![row(&[1])],
    )
}

fn check(rule: &Recurrence, seeds: &[Vec<BigRational>]) -> RealRootednessTheoremReport {
    check_f_polynomial_transform_theorem(rule, 0, seeds, &Default::default()).unwrap()
}

/// `(1 + x)^d Q(x / (1 + x))`.
fn f_polynomial(d: usize, h: &[BigRational]) -> Vec<BigRational> {
    let one_plus_x = row(&[1, 1]);
    vec_poly::trim(&h.iter().enumerate().fold(Vec::new(), |sum, (k, c)| {
        let mut term = vec![q(0); k];
        term.extend(vec_poly::scale(&vec_poly::pow(&one_plus_x, d - k), c));
        vec_poly::add(&sum, &term)
    }))
}

#[test]
fn a_family_is_proved_through_its_transform() {
    let (rule, seeds) = transformed_two_thirds_growth();
    let report = check(&rule, &seeds);
    assert!(report.is_proved(), "{report:?}");
    report.verify().unwrap();
    let certificate = report.f_polynomial_transform_certificate().unwrap();
    assert_eq!(
        certificate.transformed_proof.theorem,
        RealRootednessTheorem::DegreePattern
    );
    let conclusion = report.conclusion.as_ref().unwrap();
    assert_eq!(
        conclusion.root_region.as_ref().unwrap().to_string(),
        "[-1, 0)"
    );
    assert!(!conclusion.simple_roots && conclusion.interlacing.is_none());

    // The rows are the transforms of the rows of the stored family.
    let (inner, first, inner_seeds) = certificate
        .transformed_proof
        .recurrence
        .to_recurrence_parts()
        .unwrap();
    let region = RealInterval {
        lower: Some(q(-1)),
        lower_closed: true,
        upper: Some(q(0)),
        upper_closed: false,
    };
    let rows = rule.generate_rows_rational(&seeds, 0, 16).unwrap();
    let transformed = inner
        .generate_rows_rational(&inner_seeds, first, 16)
        .unwrap();
    for (n, (p, h)) in rows.iter().zip(&transformed).enumerate() {
        assert_eq!(vec_poly::trim(p), f_polynomial(n, h), "P_{n}");
        assert!(polytool::is_real_rooted_bigint_coeffs(
            &vec_poly::clear_denominators(p)
        ));
        assert!(!p[0].is_zero());
    }

    // The requested region must contain the transported one.
    let with_region = |root_region| {
        let options = RealRootednessTheoremOptions {
            root_region: Some(root_region),
            ..Default::default()
        };
        check_f_polynomial_transform_theorem(&rule, 0, &seeds, &options).unwrap()
    };
    let wider = with_region(RealInterval {
        lower: Some(q(-2)),
        ..region.clone()
    });
    assert!(wider.is_proved(), "{wider:?}");
    wider.verify().unwrap();
    let narrower = with_region(region);
    assert!(!narrower.is_proved());
    assert_eq!(
        hypothesis(&narrower, "requested_root_region").status,
        LiftHypothesisStatus::Unresolved
    );

    // Discovery reaches the route and its report replays. (With the closures
    // on, dividing the rows by a power of 1 + x gives another proof first.)
    let record = RecurrenceJson::from_recurrence_rational(&rule, 0, &seeds, None);
    let discovery = discover_recurrence_proofs_with_stages(
        &record,
        &Default::default(),
        &Default::default(),
        &CatalogLiftOptions::disabled(),
    )
    .unwrap();
    assert_eq!(
        discovery.summary().route.as_deref(),
        Some("f_polynomial_transform"),
        "{:?}",
        discovery.summary()
    );
    discovery.verify().unwrap();
}

#[test]
fn each_hypothesis_has_a_rejected_near_miss() {
    let (good, seeds) = transformed_two_thirds_growth();
    let rejected = |rule: &Recurrence, seeds: &[Vec<BigRational>], name: &str, at: Option<i64>| {
        let report = check(rule, seeds);
        assert!(!report.is_proved() && report.conclusion.is_none());
        let expected = match at {
            Some(n) => LiftHypothesisStatus::Failed {
                witness: Some(BigInt::from(n)),
            },
            None => LiftHypothesisStatus::Unresolved,
        };
        assert_eq!(hypothesis(&report, name).status, expected, "{report:?}");
    };

    // x (1 + 2x)(2 - x) is not divisible by 1 + x.
    let factor = rule(&[&[5, 5, -2], &[0, 0, 2]], &[&[0, 2, 3, -2]], None);
    let report = check(&factor, &seeds);
    assert_eq!(report.status, RealRootednessTheoremStatus::NotApplicable);

    // The top terms cancel only for d_n = n, and P_1 = 1 + x + x^2 is larger.
    rejected(
        &good,
        &[row(&[1]), row(&[1, 1, 1])],
        "seed_degrees",
        Some(1),
    );

    // The left-hand factor n - 4 vanishes at an index of the rule.
    let vanishing = rule(
        &[&[5, 5, -1], &[0, 0, 1]],
        &[&[0, 2, 1, -1]],
        Some(&[&[-4], &[1]]),
    );
    rejected(&vanishing, &seeds, "left_factor_nonzero", Some(4));

    // P_2 is not real-rooted for P_n = (5 + x + (n - 1) x^2) P_(n-1) + ...
    let open = rule(&[&[5, 1, -1], &[0, 0, 1]], &[&[0, 2, 1, -1]], None);
    let rows = open.generate_rows_rational(&seeds, 0, 8).unwrap();
    assert!(rows
        .iter()
        .any(|p| !polytool::is_real_rooted_bigint_coeffs(&vec_poly::clear_denominators(p))));
    rejected(&open, &seeds, "transformed_theorem", None);
}

#[test]
fn changed_certificates_do_not_replay() {
    let (rule, seeds) = transformed_two_thirds_growth();
    let report = check(&rule, &seeds);
    let root = "/certificate/f_polynomial_transform";
    for (path, value) in [
        (format!("{root}/schedule/first_degree"), 1.into()),
        (format!("{root}/maximum_start_delay"), 17.into()),
        (
            format!("{root}/transformed_proof/recurrence/initial_polynomials/0/0"),
            "2".into(),
        ),
        (
            format!("{root}/transformed_proof/certificate/degree_pattern/degree_law/route"),
            "cone".into(),
        ),
        ("/conclusion/simple_roots".into(), true.into()),
    ] {
        let value: serde_json::Value = value;
        assert!(
            tampered(&report, |json| *json.pointer_mut(&path).unwrap() =
                value.clone()),
            "{path}"
        );
    }

    let certificate = report.f_polynomial_transform_certificate().unwrap();
    certificate.verify(&rule, 0, &seeds).unwrap();
    assert!(certificate.verify(&rule, 0, &[row(&[2])]).is_err());
    // A constant degree bound is not preserved by the first step of the rule.
    let mut constant = certificate.clone();
    constant.schedule.step = 0;
    let error = constant.verify(&rule, 0, &seeds).unwrap_err().to_string();
    assert!(error.contains("degree_bound_preserved"), "{error}");
}
