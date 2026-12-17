//! Product representations by residue class
//! (`check_product_representation_theorem`): parity-dependent product
//! families stored with a general rule, a near miss for each hypothesis, the
//! catalog evidence and the certificate replay.

use crate::common::{catalog, hypothesis, q, q_from_str, row, rule, tampered};
use num_bigint::BigInt;
use polytool::recurrence::{
    check_product_representation_theorem, discover_recurrence_proofs_with_stages, BigRational,
    BivarPoly, CatalogLiftOptions, LiftHypothesisStatus, RealRootednessTheorem,
    RealRootednessTheoremReport, RealRootednessTheoremStatus, Recurrence, RecurrenceJson,
    RecurrenceTerm,
};
use polytool::vec_poly;

fn check(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_product_representation_theorem(rule, first, seeds, &Default::default()).unwrap()
}

/// `P_n = 2 P_(n-1) + (2n - 2)(x + 2n - 3) P_(n-2)`, `P_0 = 1`, `P_1 = 2`:
/// `P_n = 2n P_(n-1)` for odd `n` and `P_n = (x + 2n - 1) P_(n-1)` for even
/// `n` (a lag-one product whose multiplier depends on the parity).
fn parity_lag_one() -> (Recurrence, Vec<Vec<BigRational>>) {
    (
        rule(
            &[(1, 0, &[&[2]]), (2, 0, &[&[6, -2], &[-10, 2], &[4]])],
            None,
        ),
        vec![row(&[1]), row(&[2])],
    )
}

/// `P_n = -2x P_(n-1) + (((n-1)(n-2) + kappa) x^2 - w) P_(n-2)`, `P_1 = 1`,
/// `P_2 = -2x`: `P_n = (v(n) x^2 - w) P_(n-2)` for odd `n` and
/// `(n - 2) P_n = n (v(n-1) x^2 - w) P_(n-2)` for even `n`,
/// `v(n) = n (n - 1) + kappa` (a lag-two product; the lag-one ratio has the
/// denominator `x` on the odd class).
fn parity_lag_two(kappa: i64, w: i64) -> (Recurrence, Vec<Vec<BigRational>>) {
    (
        rule(
            &[
                (1, 0, &[&[0, -2]]),
                (2, 0, &[&[-w, 0, 2 + kappa], &[0, 0, -3], &[0, 0, 1]]),
            ],
            None,
        ),
        vec![row(&[1]), row(&[0, -2])],
    )
}

#[test]
fn parity_dependent_product_families_are_proved() {
    let (rule, seeds) = parity_lag_one();
    let report = check(&rule, 0, &seeds);
    assert!(report.is_proved(), "{report:?}");
    report.verify().unwrap();
    let certificate = report.product_representation_certificate().unwrap();
    assert_eq!((certificate.modulus, certificate.lag), (2, 1));
    assert_eq!(certificate.product_proofs.len(), 2);
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(conclusion.interlacing.is_none() && !conclusion.simple_roots);
    assert_eq!(
        report.lean_declarations,
        ["RealRooted.productSequence_splits"]
    );
    // The rows are the products.
    let rows = rule.generate_rows_rational(&seeds, 0, 18).unwrap();
    let mut product = row(&[1]);
    for (n, p) in rows.iter().enumerate().skip(1) {
        let factor = if n % 2 == 1 {
            row(&[2 * n as i64])
        } else {
            row(&[2 * n as i64 - 1, 1])
        };
        product = vec_poly::mul(&product, &factor);
        assert_eq!(vec_poly::trim(p), product, "P_{n}");
    }

    let (rule, seeds) = parity_lag_two(5, 3);
    let report = check(&rule, 1, &seeds);
    assert!(report.is_proved(), "{report:?}");
    report.verify().unwrap();
    let certificate = report.product_representation_certificate().unwrap();
    assert_eq!((certificate.modulus, certificate.lag), (2, 2));
    // B_0(n) = n - 2 on the even class.
    assert_eq!(certificate.classes[0].scalar, ["-2", "1"]);

    // Discovery reaches the route last and its report replays.
    let record = RecurrenceJson::from_recurrence_rational(&rule, 1, &seeds, None);
    let discovery = discover_recurrence_proofs_with_stages(
        &record,
        &Default::default(),
        &Default::default(),
        &CatalogLiftOptions::disabled(),
    )
    .unwrap();
    assert_eq!(discovery.status, "proved");
    assert_eq!(
        discovery.summary().route.as_deref(),
        Some("product_representation"),
        "{:?}",
        discovery.summary()
    );
    discovery.verify().unwrap();
}

#[test]
fn the_catalog_evidence_is_proved() {
    for (id, modulus, lag) in [("A060523", 2, 1), ("A137477", 2, 2)] {
        let (rule, first, seeds) = catalog(id);
        let report = check(&rule, first, &seeds);
        assert!(report.is_proved(), "{id}: {report:?}");
        report.verify().unwrap();
        let certificate = report.product_representation_certificate().unwrap();
        assert_eq!(
            (certificate.modulus, certificate.lag),
            (modulus, lag),
            "{id}"
        );
        let record = RecurrenceJson::from_recurrence_rational(&rule, first, &seeds, None);
        let discovery = discover_recurrence_proofs_with_stages(
            &record,
            &Default::default(),
            &Default::default(),
            &CatalogLiftOptions::disabled(),
        )
        .unwrap();
        assert_eq!(
            discovery.summary().route.as_deref(),
            Some("product_representation"),
            "{id}"
        );
        assert_eq!(discovery.real_rooted_from_index, Some(first), "{id}");
    }
}

#[test]
fn each_hypothesis_has_a_rejected_near_miss() {
    let status = |report: &RealRootednessTheoremReport, name: &str| {
        assert!(
            !report.is_proved() && report.conclusion.is_none(),
            "{report:?}"
        );
        hypothesis(report, name).status.clone()
    };
    let failed = |at: Option<i64>| LiftHypothesisStatus::Failed {
        witness: at.map(BigInt::from),
    };

    // v(n) = n (n - 1) - 7: the odd-class quotient -x^2 - 1 at n = 3 has a
    // negative discriminant, every later one a positive discriminant.
    let (negative, seeds) = parity_lag_two(-7, 1);
    let report = check(&negative, 1, &seeds);
    assert_eq!(report.status, RealRootednessTheoremStatus::HypothesisFailed);
    assert_eq!(status(&report, "product_theorem_0"), failed(None));
    let proof = &report
        .product_representation_certificate()
        .unwrap()
        .product_proofs[0];
    assert_eq!(
        hypothesis(proof, "multiplier_discriminant").status,
        failed(Some(1))
    );
    report.verify().unwrap();

    // A perturbation that vanishes on every generated row: the fitted
    // relation holds on the rows but the identity with the rule fails.
    let (good, seeds) = parity_lag_one();
    let mut vanishing = vec![q(1)];
    for j in 2..=40 {
        vanishing = vec_poly::mul(&vanishing, &[q(-j), q(1)]);
    }
    let mut perturbed = good.clone();
    perturbed.terms.push(RecurrenceTerm::new(
        2,
        0,
        BivarPoly::from_coefficients_normalized(vanishing.into_iter().map(|c| vec![c]).collect()),
    ));
    let report = check(&perturbed, 0, &seeds);
    assert_eq!(status(&report, "ratio_identity_0"), failed(None));
    assert_eq!(
        hypothesis(&report, "product_theorem").status,
        LiftHypothesisStatus::Unresolved
    );
    report.verify().unwrap();

    // The rows scaled by prod 1/(j - 41): the left-hand factor and the odd
    // ratio denominator n - 41 vanish at n = 41 (t = 20 on the odd class).
    let scaled = rule(
        &[
            (1, 0, &[&[-84], &[2]]),
            (2, 0, &[&[6, -2], &[-10, 2], &[4]]),
        ],
        Some(&[&[1722], &[-83], &[1]]),
    );
    let report = check(&scaled, 0, &[row(&[1]), vec![q_from_str("-1/20")]]);
    assert_eq!(status(&report, "left_factor_nonzero"), failed(Some(41)));
    assert_eq!(
        status(&report, "ratio_denominator_nonzero_1"),
        failed(Some(20))
    );
    assert_eq!(
        hypothesis(&report, "ratio_denominator_nonzero_0").status,
        LiftHypothesisStatus::Verified
    );

    // Rows without a product structure, and a rule that is a product itself.
    let (three_term, seeds) = (
        rule(&[(1, 0, &[&[1, 1]]), (2, 0, &[&[-1]])], None),
        vec![row(&[1]), row(&[1, 1])],
    );
    assert_eq!(
        check(&three_term, 0, &seeds).status,
        RealRootednessTheoremStatus::NotApplicable
    );
    let product = rule(&[(1, 0, &[&[0, 1], &[1]])], None);
    assert_eq!(
        check(&product, 0, &[row(&[1])]).status,
        RealRootednessTheoremStatus::NotApplicable
    );
}

#[test]
fn changed_certificates_do_not_replay() {
    let (rule, seeds) = parity_lag_two(5, 3);
    let report = check(&rule, 1, &seeds);
    assert!(report.is_proved());
    let root = "/certificate/product_representation";
    for (path, value) in [
        (format!("{root}/classes/1/ratio_numerator/0/0"), "2".into()),
        (format!("{root}/classes/0/multiplier/2/0"), "1".into()),
        (format!("{root}/classes/0/scalar/0"), "-1".into()),
        (format!("{root}/ratio_start"), 7.into()),
        (format!("{root}/maximum_start_delay"), 17.into()),
        (
            format!("{root}/product_proofs/1/recurrence/initial_polynomials/0/1"),
            "-3".into(),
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
    let certificate = report.product_representation_certificate().unwrap();
    certificate.verify(&rule, 1, &seeds).unwrap();
    assert!(certificate
        .verify(&rule, 1, &[row(&[1]), row(&[0, 2])])
        .is_err());
    assert_eq!(report.theorem, RealRootednessTheorem::ProductRepresentation);
}
