//! Recover graph matching enumerators from stationary rules and check replay.
use crate::common::{q, rule, tampered};
use polytool::recurrence::*;

fn check(
    rule: &Recurrence,
    first: usize,
    seeds: &[Vec<BigRational>],
) -> RealRootednessTheoremReport {
    check_auxiliary_interlacing_theorem(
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
fn recover_matching_transfers_and_reject_altered_certificates() {
    for (id, new_vertices) in [("A046741", 2), ("A100898", 1), ("A101350", 1)] {
        let entry = polytool::oeis::by_id(id).unwrap();
        let (rule, seeds) = entry.recurrence_parts().unwrap();
        let first = entry.recurrence_first_index;
        let report = check(&rule, first, &seeds);
        assert!(report.is_proved(), "{id}: {}", report.normal_form);
        let Some(AuxiliaryInterlacingCertificate::Matchings {
            new_vertices: actual,
            weight,
            ..
        }) = report.auxiliary_interlacing_certificate()
        else {
            panic!("{}: {}", id, report.normal_form)
        };
        assert_eq!(*actual, new_vertices);
        assert_eq!(weight, "1");
        let conclusion = report.conclusion.as_ref().unwrap();
        assert!(conclusion.simple_roots, "{id}");
        assert_eq!(
            conclusion.interlacing,
            (new_vertices == 1).then_some(RowInterlacing::Weak)
        );
        assert_eq!(
            conclusion.interlacing_from,
            match id {
                "A100898" => Some(1),
                "A101350" => Some(2),
                _ => None,
            }
        );
        report.verify().unwrap();
        assert!(tampered(&report, |v| {
            v["certificate"]["auxiliary_interlacing"]["edge_mask"] = 0.into();
        }));
        let record = RecurrenceJson::from_recurrence_rational(&rule, first, &seeds, None);
        let discovery = discover_recurrence_proofs(&record, &Default::default()).unwrap();
        assert_eq!(discovery.status, "proved");
        discovery.verify().unwrap();
    }
}

#[test]
fn shifted_scaled_fan_and_extra_seeds() {
    // At index 7 start the fan with a single vertex. Use weight 3/2
    // and overall multiplier -2. Clear the denominators with 4(n+1).
    let rule = rule(
        &[
            (1, 0, &[&[8], &[8]]),
            (2, 0, &[&[-4, 12], &[-4, 12]]),
            (3, 0, &[&[0, -12], &[0, -12]]),
            (4, 0, &[&[0, 0, -9], &[0, 0, -9]]),
        ],
        Some(&[&[4], &[4]]),
    );
    let seeds = crate::common::rows(&[&[-2], &[-2, -3], &[-2, -9], &[-2, -15, -9]]);
    let mut rows = rule.generate_rows_rational(&seeds, 7, 10).unwrap();
    let proof = check(&rule, 7, &rows);
    assert!(proof.is_proved(), "{}", proof.normal_form);
    let Some(AuxiliaryInterlacingCertificate::Matchings { weight, scale, .. }) =
        proof.auxiliary_interlacing_certificate()
    else {
        panic!("{}", proof.normal_form)
    };
    assert_eq!((weight.as_str(), scale.as_str()), ("3/2", "-2"));
    assert_eq!(proof.conclusion.as_ref().unwrap().interlacing_from, Some(8));
    proof.verify().unwrap();
    rows[9][2] += q(1);
    assert!(!check(&rule, 7, &rows).is_proved());
}

#[test]
fn identical_residual_samples_without_stationarity_do_not_suffice() {
    let entry = polytool::oeis::by_id("A101350").unwrap();
    let (mut rule, seeds) = entry.recurrence_parts().unwrap();
    let rows = rule.generate_rows_rational(&seeds, 0, 9).unwrap();
    // Add (n-4)(n-5)(n-6)(n-7) x P_(n-1). The four zeros by
    // themselves cannot give a Cayley-Hamilton induction.
    rule.terms.push(RecurrenceTerm::new(
        1,
        0,
        BivarPoly::from_integer_rows(&[&[0, 840], &[0, -638], &[0, 179], &[0, -22], &[0, 1]]),
    ));
    let altered = rule.generate_rows_rational(&seeds, 0, 9).unwrap();
    assert_eq!(rows[..8], altered[..8]);
    assert_ne!(rows[8], altered[8]);
    assert!(!check(&rule, 0, &seeds).is_proved());
}
