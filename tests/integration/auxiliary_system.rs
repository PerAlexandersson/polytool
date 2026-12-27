//! Recover hidden polynomial systems, including negative weights,
//! a cubic transfer, and a residue inequality attained only at equality.

use crate::common::{hypothesis, q, rows, rule, tampered};
use polytool::recurrence::*;

fn check(
    rec: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_residue_cone_theorem(rec, first, seeds, &Default::default()).unwrap()
}

fn diagonal() -> (Recurrence, Vec<Vec<BigRational>>) {
    // The two hidden updates are (B+P)/2 and (3P-C)/2. The output
    // subtracts 2B-C. Their transfer is (1+3z/2)/(1-z^2/4).
    let rec = rule(
        &[
            (1, 0, &[&[8], &[0, 4]]),
            (1, 1, &[&[0, 12, -4]]),
            (2, 0, &[&[3]]),
            (3, 0, &[&[-7, 2], &[0, -1]]),
            (3, 1, &[&[0, -3, 1]]),
        ],
        Some(&[&[4]]),
    );
    (rec, rows(&[&[1], &[1, 1], &[1, 7, 1]]))
}

#[test]
fn signed_weights_recovered_from_scalar_rule_and_replayed() {
    let (rec, seeds) = diagonal();
    let report = check(&rec, 0, &seeds);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    report.verify().unwrap();
    let Some(ResidueConeCertificate::AuxiliarySystem {
        matrix, weights, ..
    }) = report.residue_cone_certificate()
    else {
        panic!("missing matrix")
    };
    assert_eq!(matrix.len(), 2);
    for i in 0..2 {
        assert_eq!(matrix[i][1 - i], "0");
        match matrix[i][i].as_str() {
            "1/2" => assert_eq!(weights[i], "2"),
            "-1/2" => assert_eq!(weights[i], "-1"),
            _ => panic!("expected a diagonal realization"),
        }
    }
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(conclusion.simple_roots);
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
    assert_eq!(conclusion.interlacing_from, Some(1));
    for field in ["matrix", "weights"] {
        assert!(tampered(&report, |v| {
            let item = &mut v["certificate"]["residue_cone"][field][0];
            if field == "matrix" {
                item[0] = "7".into();
            } else {
                *item = "7".into();
            }
        }));
    }
    let input = RecurrenceJson::from_recurrence_rational(&rec, 0, &seeds, None);
    let discovery = discover_recurrence_proofs(&input, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    discovery.verify().unwrap();
}

#[test]
fn irreducible_cubic_feedback_needs_no_factorization() {
    // D=1-z^3/4, N=(16+13z+7z^2)/64. Recovered via companion coordinates.
    let rec = rule(
        &[
            (1, 0, &[&[80], &[0, 64]]),
            (1, 1, &[&[0, 64, -64]]),
            (2, 0, &[&[-3]]),
            (3, 0, &[&[10]]),
            (4, 0, &[&[-23, 48], &[0, -16]]),
            (4, 1, &[&[0, -16, 16]]),
        ],
        Some(&[&[64]]),
    );
    let seeds = vec![
        vec![q(1)],
        vec![q(1), q(1)],
        vec![q(1), q(17) / q(4), q(1)],
        vec![q(1), q(801) / q(64), q(47) / q(4), q(1)],
    ];
    let report = check(&rec, 0, &seeds);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert!(matches!(report.residue_cone_certificate(),
        Some(ResidueConeCertificate::AuxiliarySystem{matrix,weights,..})
            if matrix[0][2]=="1/4" && weights==&["1/16","1/8","1/16"]));
    report.verify().unwrap();
}

#[test]
fn three_delays_at_a_double_root_of_the_bound() {
    // S=13/16, H=3/16, M=1. The cubic equals -(1-t)^2(1+3t/4).
    let rec = rule(
        &[
            (1, 0, &[&[19], &[0, 16]]),
            (1, 1, &[&[0, 13, -16]]),
            (2, 0, &[&[-1]]),
            (3, 0, &[&[-1]]),
            (4, 0, &[&[-1]]),
        ],
        Some(&[&[16]]),
    );
    let mut seeds = rows(&[&[1], &[1, 1], &[1, 4, 1]]);
    seeds.push(vec![q(1), q(175) / q(16), q(173) / q(16), q(1)]);
    let report = check(&rec, 0, &seeds);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert!(matches!(report.residue_cone_certificate(),
        Some(ResidueConeCertificate::AuxiliarySystem{matrix,weights,..})
            if matrix.len()==3 && weights.iter().all(|w| w=="1/16")));
    report.verify().unwrap();
    // The last seed has a correct constant and leading term, but violates
    // the initial coefficient of the transfer identity.
    seeds[3][2] += q(1);
    assert!(!check(&rec, 0, &seeds).is_proved());
}

#[test]
fn normalization_prefix_redundant_seeds_and_a_late_singular_index() {
    let (mut rec, seeds) = diagonal();
    let mut data = rec.generate_rows_rational(&seeds, 0, 6).unwrap();
    data.insert(0, vec![q(3)]);
    let r = -q(2);
    for (i, p) in data.iter_mut().skip(1).enumerate() {
        for value in p {
            *value *= q(-7) * r.clone().pow(i as i32);
        }
    }
    rec = rec.shift_index(-5);
    for term in &mut rec.terms {
        let mut coeff = term.coeff.normalized_coefficients();
        for row in &mut coeff {
            for value in row {
                *value *= r.clone().pow(term.offset as i32);
            }
        }
        term.coeff = BivarPoly::from_coefficients_normalized(coeff);
    }
    let report = check(&rec, 4, &data);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert_eq!(
        report.conclusion.as_ref().unwrap().interlacing_from,
        Some(6)
    );
    report.verify().unwrap();
    data[6][3] += q(1);
    assert!(!check(&rec, 4, &data).is_proved());
    data[6][3] -= q(1);
    // Multiplying the entire rule by n-101 must not cancel the zero.
    let singular = |p: &BivarPoly| {
        let c = p.normalized_coefficients();
        let width = c.iter().map(Vec::len).max().unwrap();
        let mut out = vec![vec![q(0); width]; c.len() + 1];
        for (i, row) in c.iter().enumerate() {
            for (j, a) in row.iter().enumerate() {
                out[i][j] -= q(101) * a;
                out[i + 1][j] += a;
            }
        }
        BivarPoly::from_coefficients_normalized(out)
    };
    for term in &mut rec.terms {
        term.coeff = singular(&term.coeff);
    }
    rec.denominator = rec.denominator.as_ref().map(singular);
    let failed = check(&rec, 4, &data);
    assert!(!failed.is_proved());
    assert!(matches!(
        hypothesis(&failed, "left_factor_nonzero").status,
        LiftHypothesisStatus::Failed { .. }
    ));
}

#[test]
fn an_exact_transfer_without_a_bound_is_inconclusive() {
    // Same hidden matrix as the first test, with s=1/16. Every
    // realization has norm >= 1/2, but 2s < (1/2)^2.
    let rec = rule(
        &[
            (1, 0, &[&[128], &[0, 64]]),
            (1, 1, &[&[0, 4, -64]]),
            (2, 0, &[&[48]]),
            (3, 0, &[&[-112, 32], &[0, -16]]),
            (3, 1, &[&[0, -1, 16]]),
        ],
        Some(&[&[64]]),
    );
    let seeds = vec![
        vec![q(1)],
        vec![q(1), q(1)],
        vec![q(1), q(65) / q(16), q(1)],
    ];
    let report = check(&rec, 0, &seeds);
    assert!(!report.is_proved());
    assert_eq!(
        hypothesis(&report, "auxiliary_system").status,
        LiftHypothesisStatus::Verified
    );
    assert!(matches!(
        hypothesis(&report, "matrix_residue_bound").status,
        LiftHypothesisStatus::Failed { .. }
    ));
    report.verify().unwrap();
}

// ---------------------------------------------------------------------------
// Two Hankel matrices of the reduced transfer (doc/ellipsoidal-residues.md)
// ---------------------------------------------------------------------------

/// The scalar rule of the transfer (3+4z)/(1-2z^2) with parameters d, c, s,
/// and its seeds p_0 = 1, p_1 = 1+dx, p_2 = 1+(5d+c+s)x+d^2x^2.
fn hankel_family(d: i64, c: i64, s: i64) -> (Recurrence, Vec<Vec<BigRational>>) {
    let rec = rule(
        &[
            (1, 0, &[&[4, d - c], &[0, c]]),
            (1, 1, &[&[0, s, -c]]),
            (2, 0, &[&[3]]),
            (3, 0, &[&[-6, -2 * (d - 3 * c)], &[0, -2 * c]]),
            (3, 1, &[&[0, -2 * s, 2 * c]]),
        ],
        None,
    );
    let seeds = rows(&[&[1], &[1, d], &[1, 5 * d + c + s, d * d]]);
    (rec, seeds)
}

fn hankel_fixture() -> (Recurrence, Vec<Vec<BigRational>>) {
    let rec = rule(
        &[
            (1, 0, &[&[4], &[0, 1]]),
            (1, 1, &[&[0, 1, -1]]),
            (2, 0, &[&[3]]),
            (3, 0, &[&[-6, 4], &[0, -2]]),
            (3, 1, &[&[0, -2, 2]]),
        ],
        None,
    );
    let seeds = rows(&[&[1], &[1, 1], &[1, 7, 1]]);
    let (family, family_seeds) = hankel_family(1, 1, 1);
    assert_eq!(family_seeds, seeds);
    assert_eq!(
        family.generate_rows_rational(&seeds, 0, 8).unwrap(),
        rec.generate_rows_rational(&seeds, 0, 8).unwrap()
    );
    (rec, seeds)
}

fn expected_hankel(prefix: usize) -> ResidueConeCertificate {
    let strings = |values: &[&str]| values.iter().map(|v| v.to_string()).collect();
    ResidueConeCertificate::AuxiliaryHankel {
        prefix,
        d: "1".into(),
        c: "1".into(),
        s: "1".into(),
        numerator: strings(&["3", "4"]),
        denominator: strings(&["1", "0", "-2"]),
    }
}

/// A saved report edited as JSON either fails to deserialize or fails replay.
fn rejected(report: &RealRootednessTheoremReport, edit: impl Fn(&mut serde_json::Value)) -> bool {
    let mut value = serde_json::to_value(report).unwrap();
    edit(&mut value);
    match serde_json::from_value::<RealRootednessTheoremReport>(value) {
        Err(_) => true,
        Ok(report) => report.verify().is_err(),
    }
}

fn assert_hankel_hypotheses_verified(report: &RealRootednessTheoremReport) {
    for name in [
        "auxiliary_transfer",
        "hankel_positive_definite",
        "hankel_norm_bound",
    ] {
        assert_eq!(
            hypothesis(report, name).status,
            LiftHypothesisStatus::Verified,
            "{name}"
        );
    }
}

/// Prepend a nonzero constant row, rescale the following rows by L r^j
/// with L = -7, r = -2, and start the rule at absolute index 4.
fn normalized_and_shifted(
    rec: &Recurrence,
    seeds: &[Vec<BigRational>],
    count: usize,
    constant: BigRational,
) -> (Recurrence, Vec<Vec<BigRational>>) {
    let mut data = rec.generate_rows_rational(seeds, 0, count).unwrap();
    data.insert(0, vec![constant]);
    let r = -q(2);
    for (i, p) in data.iter_mut().skip(1).enumerate() {
        for value in p {
            *value *= q(-7) * r.clone().pow(i as i32);
        }
    }
    let mut rec = rec.shift_index(-5);
    for term in &mut rec.terms {
        let mut coeff = term.coeff.normalized_coefficients();
        for row in &mut coeff {
            for value in row {
                *value *= r.clone().pow(term.offset as i32);
            }
        }
        term.coeff = BivarPoly::from_coefficients_normalized(coeff);
    }
    (rec, data)
}

#[test]
fn hankel_certificate_beyond_the_matrix_norm_bound() {
    let (rec, seeds) = hankel_fixture();
    assert_eq!(
        rec.generate_rows_rational(&seeds, 0, 4).unwrap()[3],
        vec![q(1), q(39), q(20), q(1)]
    );
    let report = check(&rec, 0, &seeds);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert_eq!(report.residue_cone_certificate(), Some(&expected_hankel(0)));
    assert_eq!(
        serde_json::to_value(report.residue_cone_certificate().unwrap()).unwrap(),
        serde_json::json!({
            "method": "auxiliary_hankel",
            "prefix": 0,
            "d": "1",
            "c": "1",
            "s": "1",
            "numerator": ["3", "4"],
            "denominator": ["1", "0", "-2"]
        })
    );
    assert_hankel_hypotheses_verified(&report);
    let positive = &hypothesis(&report, "hankel_positive_definite").evidence;
    assert!(positive.contains("m=2"), "{positive}");
    assert!(positive.contains("[3, 4, 6, 8, 12]"), "{positive}");
    assert!(positive.contains("(2, 0, 0)"), "{positive}");
    let bound = &hypothesis(&report, "hankel_norm_bound").evidence;
    assert!(
        bound.contains("(0, 0, 2)") && bound.contains("equality"),
        "{bound}"
    );
    assert!(report.normal_form.contains("doc/ellipsoidal-residues.md"));
    assert!(report.normal_form.contains("e_0"));
    let conclusion = report.conclusion.as_ref().unwrap();
    assert!(conclusion.simple_roots);
    assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
    assert_eq!(conclusion.interlacing_from, Some(1));
    assert_eq!(
        conclusion.root_region,
        Some(RootInterval::from_real(
            &polytool::real_rootedness::RealInterval {
                lower: None,
                lower_closed: false,
                upper: Some(q(0)),
                upper_closed: false,
            }
        ))
    );
    report.verify().unwrap();
    let saved = serde_json::to_string(&report).unwrap();
    let restored: RealRootednessTheoremReport = serde_json::from_str(&saved).unwrap();
    assert_eq!(restored, report);
    restored.verify().unwrap();

    let input = RecurrenceJson::from_recurrence_rational(&rec, 0, &seeds, None);
    let discovery = discover_recurrence_proofs(&input, &Default::default()).unwrap();
    assert_eq!(discovery.status, "proved");
    assert!(discovery
        .attempts
        .iter()
        .any(|a| a.is_proved() && a.residue_cone_certificate() == Some(&expected_hankel(0))));
    discovery.verify().unwrap();
    let parent = ParentRecurrenceRecord {
        rule: &rec,
        seeds: &seeds,
        first_index: 0,
    };
    let proof = prove_parent_real_rootedness(&parent, 0, &[], true).unwrap();
    assert_eq!(
        proof.route,
        Some(VeroneseParentProofRoute::ResidueCone),
        "{proof:?}"
    );
    check_recorded_parent_proof(&parent, 0, &[], true, &proof).unwrap();
}

#[test]
fn hankel_certificate_rejects_tampering() {
    let (rec, seeds) = hankel_fixture();
    let report = check(&rec, 0, &seeds);
    assert!(report.is_proved());
    let cert = |v: &mut serde_json::Value| v["certificate"]["residue_cone"].take();
    let set = |field: &'static str, value: serde_json::Value| {
        move |v: &mut serde_json::Value| {
            let mut inner = cert(v);
            inner[field] = value.clone();
            v["certificate"]["residue_cone"] = inner;
        }
    };
    use serde_json::json;
    for (field, value) in [
        ("d", json!("2")),
        ("c", json!("0")),
        ("s", json!("2")),
        ("prefix", json!(1)),
        ("numerator", json!(["3", "5"])),
        ("denominator", json!(["1", "1", "-2"])),
        ("method", json!("auxiliary_system")),
        ("method", json!("signed_residues")),
        // Malformed, noncanonical or non-string entries.
        ("d", json!(1)),
        ("d", json!("2/2")),
        ("d", json!("one")),
        ("s", json!("1.0")),
        ("numerator", json!([3, 4])),
        ("numerator", json!("3")),
        ("numerator", json!([["3"], ["4"]])),
        ("numerator", json!(["6/2", "4"])),
        ("numerator", json!([])),
        ("denominator", json!([])),
        ("denominator", json!(["2", "0", "-4"])),
        ("denominator", json!(["1", "0", "-2", "0"])),
        ("prefix", json!("0")),
        ("prefix", json!(-1)),
        ("unexpected", json!("1")),
    ] {
        assert!(
            rejected(&report, set(field, value.clone())),
            "{field}: {value}"
        );
    }
    // Both arrays emptied at once must not become a dimension-zero success.
    assert!(rejected(&report, |v| {
        let inner = &mut v["certificate"]["residue_cone"];
        inner["numerator"] = json!([]);
        inner["denominator"] = json!([]);
    }));
    // Keep the certificate but change the recurrence or one seed.
    let mut altered = rec.clone();
    altered.terms[2] = rule(&[(2, 0, &[&[4]])], None).terms[0].clone();
    let mut changed_seeds = seeds.clone();
    changed_seeds[2][1] = q(8);
    for (other, other_seeds) in [(&altered, &seeds), (&rec, &changed_seeds)] {
        assert!(!check(other, 0, other_seeds).is_proved());
        let record = RecurrenceJson::from_recurrence_rational(other, 0, other_seeds, None);
        assert!(rejected(&report, |v| {
            v["recurrence"] = serde_json::to_value(&record).unwrap();
        }));
    }
}

#[test]
fn hankel_redundant_rows_normalization_and_prefix() {
    let (rec, seeds) = hankel_fixture();
    // Every supplied row is checked, not only the identifying ones.
    let mut long = rec.generate_rows_rational(&seeds, 0, 8).unwrap();
    let report = check(&rec, 0, &long);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert_eq!(report.residue_cone_certificate(), Some(&expected_hankel(0)));
    report.verify().unwrap();
    long[7][3] += q(1);
    let failed = check(&rec, 0, &long);
    assert!(!failed.is_proved());
    assert!(!matches!(
        failed.residue_cone_certificate(),
        Some(ResidueConeCertificate::AuxiliaryHankel { .. })
    ));

    let (shifted, mut data) = normalized_and_shifted(&rec, &seeds, 6, q(3));
    let report = check(&shifted, 4, &data);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert_eq!(report.residue_cone_certificate(), Some(&expected_hankel(1)));
    assert_eq!(
        report.conclusion.as_ref().unwrap().interlacing_from,
        Some(6)
    );
    report.verify().unwrap();
    data[6][3] += q(1);
    assert!(!check(&shifted, 4, &data).is_proved());
}

#[test]
fn hankel_matrices_do_not_cancel_a_vanishing_left_factor() {
    // Multiply the whole rule, including its implicit left factor one, by
    // n - 101. Only three rows are supplied, so the route generates the
    // missing startup row and keeps the obligation from index 7. The rule
    // holds from index 7 when the constant row is L/r = 7/2, the scaled
    // value of p_(-1) = 1 in the lag-three term at j = 2.
    let (rec, seeds) = hankel_fixture();
    let (shifted, data) = normalized_and_shifted(&rec, &seeds, 2, q(7) / q(2));
    assert_eq!(data.len(), 3);
    let singular = |p: &BivarPoly| {
        let c = p.normalized_coefficients();
        let width = c.iter().map(Vec::len).max().unwrap();
        let mut out = vec![vec![q(0); width]; c.len() + 1];
        for (i, row) in c.iter().enumerate() {
            for (j, a) in row.iter().enumerate() {
                out[i][j] -= q(101) * a;
                out[i + 1][j] += a;
            }
        }
        BivarPoly::from_coefficients_normalized(out)
    };
    let unchanged = check(&shifted, 4, &data);
    assert!(unchanged.is_proved(), "{:?}", unchanged.open_hypotheses());
    assert_eq!(
        unchanged.residue_cone_certificate(),
        Some(&expected_hankel(1))
    );
    let mut multiplied = shifted.clone();
    for term in &mut multiplied.terms {
        term.coeff = singular(&term.coeff);
    }
    assert!(multiplied.denominator.is_none());
    multiplied.denominator = Some(singular(&BivarPoly::from_coefficients_normalized(vec![
        vec![q(1)],
    ])));
    let failed = check(&multiplied, 4, &data);
    assert!(!failed.is_proved());
    assert_eq!(failed.residue_cone_certificate(), Some(&expected_hankel(1)));
    assert_hankel_hypotheses_verified(&failed);
    let factor = hypothesis(&failed, "left_factor_nonzero");
    assert!(
        matches!(factor.status, LiftHypothesisStatus::Failed { .. }),
        "{factor:?}"
    );
    assert!(factor.statement.contains("n >= 7"), "{}", factor.statement);
    failed.verify().unwrap();
    // The same at the original start, where no row is generated.
    let mut plain = rec.clone();
    for term in &mut plain.terms {
        term.coeff = singular(&term.coeff);
    }
    plain.denominator = multiplied.denominator.clone();
    let plain_report = check(&plain, 0, &seeds);
    assert!(!plain_report.is_proved());
    assert_eq!(
        plain_report.residue_cone_certificate(),
        Some(&expected_hankel(0))
    );
    assert_hankel_hypotheses_verified(&plain_report);
    let factor = hypothesis(&plain_report, "left_factor_nonzero");
    assert!(matches!(factor.status, LiftHypothesisStatus::Failed { .. }));
    assert!(factor.statement.contains("n >= 3"), "{}", factor.statement);
    plain_report.verify().unwrap();
    // An unproved report cannot be relabeled as proved.
    let proved_status = serde_json::to_value(&unchanged).unwrap()["status"].clone();
    assert!(rejected(&failed, |v| {
        v["status"] = proved_status.clone();
        for h in v["hypotheses"].as_array_mut().unwrap() {
            h["status"] = serde_json::json!({"kind": "verified"});
        }
    }));
}

#[test]
fn hankel_certificate_after_cancelling_a_redundant_state() {
    // Unreduced transfer (3+7z+4z^2)/(1+z-2z^2-2z^3) = (3+4z)/(1-2z^2).
    let rec = rule(
        &[
            (1, 0, &[&[3], &[0, 1]]),
            (1, 1, &[&[0, 1, -1]]),
            (2, 0, &[&[7, -1], &[0, 1]]),
            (2, 1, &[&[0, 1, -1]]),
            (3, 0, &[&[-3, 4], &[0, -2]]),
            (3, 1, &[&[0, -2, 2]]),
            (4, 0, &[&[-6, 6], &[0, -2]]),
            (4, 1, &[&[0, -2, 2]]),
        ],
        None,
    );
    let mut seeds = rows(&[&[1], &[1, 1], &[1, 7, 1], &[1, 39, 20, 1]]);
    let report = check(&rec, 0, &seeds);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert_eq!(report.residue_cone_certificate(), Some(&expected_hankel(0)));
    let transfer = &hypothesis(&report, "auxiliary_transfer").evidence;
    assert!(
        transfer.contains("recovered N=[3, 7, 4], D=[1, 1, -2, -2]"),
        "{transfer}"
    );
    report.verify().unwrap();
    let (fixture, fixture_seeds) = hankel_fixture();
    assert_eq!(
        rec.generate_rows_rational(&seeds, 0, 9).unwrap(),
        fixture
            .generate_rows_rational(&fixture_seeds, 0, 9)
            .unwrap()
    );
    // The higher-order operator also checks the fourth seed.
    seeds[3][1] += q(1);
    assert!(!check(&rec, 0, &seeds).is_proved());
}

#[test]
fn hankel_parameter_boundaries() {
    // c = 0 is allowed.
    let (rec, seeds) = hankel_family(1, 0, 1);
    let report = check(&rec, 0, &seeds);
    assert!(report.is_proved(), "{:?}", report.open_hypotheses());
    assert!(matches!(
        report.residue_cone_certificate(),
        Some(ResidueConeCertificate::AuxiliaryHankel { c, .. }) if c == "0"
    ));
    report.verify().unwrap();
    // d <= 0, s <= 0 and c < 0 are outside the recognizer.
    for (d, c, s) in [(0, 1, 1), (-1, 1, 1), (1, 1, 0), (1, 1, -1), (1, -1, 1)] {
        let (rec, seeds) = hankel_family(d, c, s);
        let report = check(&rec, 0, &seeds);
        assert!(
            !matches!(
                report.residue_cone_certificate(),
                Some(ResidueConeCertificate::AuxiliaryHankel { .. })
            ),
            "{d} {c} {s}"
        );
        report.verify().unwrap();
    }
    // With s = 1/2 the same transfer gives 2sH - H_2 = -H.
    let rec = rule(
        &[
            (1, 0, &[&[8], &[0, 2]]),
            (1, 1, &[&[0, 1, -2]]),
            (2, 0, &[&[6]]),
            (3, 0, &[&[-12, 8], &[0, -4]]),
            (3, 1, &[&[0, -2, 4]]),
        ],
        Some(&[&[2]]),
    );
    let seeds = vec![vec![q(1)], vec![q(1), q(1)], vec![q(1), q(13) / q(2), q(1)]];
    let report = check(&rec, 0, &seeds);
    assert!(!report.is_proved());
    assert!(!matches!(
        report.residue_cone_certificate(),
        Some(ResidueConeCertificate::AuxiliaryHankel { .. })
    ));
    assert_eq!(
        hypothesis(&report, "auxiliary_system").status,
        LiftHypothesisStatus::Verified
    );
    report.verify().unwrap();
}

#[test]
fn a_polynomial_transfer_with_an_indefinite_hankel_matrix_is_not_certified() {
    // N = 1+40z, D = 1: the dimension is 2, not deg D = 0.
    let rec = rule(
        &[
            (1, 0, &[&[2], &[0, 1]]),
            (1, 1, &[&[0, 1, -1]]),
            (2, 0, &[&[39]]),
            (3, 0, &[&[-40]]),
        ],
        None,
    );
    let seeds = rows(&[&[1], &[1, 1], &[1, 5, 1]]);
    let next = rec.generate_rows_rational(&seeds, 0, 4).unwrap();
    assert_eq!(next[3], vec![q(1), q(57), q(14), q(1)]);
    let report = check(&rec, 0, &seeds);
    assert!(!report.is_proved());
    assert!(!matches!(
        report.residue_cone_certificate(),
        Some(ResidueConeCertificate::AuxiliaryHankel { .. })
    ));
    report.verify().unwrap();
    let input = RecurrenceJson::from_recurrence_rational(&rec, 0, &seeds, None);
    let discovery = discover_recurrence_proofs(&input, &Default::default()).unwrap();
    assert_ne!(discovery.status, "proved");
}
