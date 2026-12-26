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
