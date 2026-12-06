//! Tests of the exact BKW certification.

use super::*;
use crate::parallel::{with_interruption_flag, InterruptionFlag};

#[test]
fn an_interrupted_certification_returns_the_budget_error() {
    // P_n = x P_(n-1) - x^2 P_(n-3): a sparse pencil and a finite row search.
    let record: RecurrenceJson = serde_json::from_value(serde_json::json!({
        "schema": "polytool.recurrence.v1",
        "first_index": 0,
        "initial_polynomials": [["1"], ["0", "1"], ["0", "0", "1"]],
        "recurrence": {"terms": [
            {"offset": 1, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["0", "1"]]}},
            {"offset": 3, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["0", "0", "-1"]]}}
        ]}
    }))
    .unwrap();
    let options = CertificationOptions {
        maximum_row_index: 24,
        ..Default::default()
    };
    let reference = certify_recurrence(&record, &options).unwrap();
    assert!(reference.pencil.is_some());
    assert_eq!(reference.checked_through, Some(24));
    let flag = InterruptionFlag::new();
    // A flag without a request changes nothing.
    let idle = with_interruption_flag(&flag, || certify_recurrence(&record, &options));
    assert_eq!(idle.unwrap(), reference);
    flag.request_interruption();
    let interrupted = with_interruption_flag(&flag, || certify_recurrence(&record, &options));
    assert!(
        matches!(&interrupted, Err(RecurrenceError::BudgetExhausted(message))
            if message.contains("interrupted")),
        "{interrupted:?}"
    );
    // A replay stops the same way and never accepts the report.
    let replay = with_interruption_flag(&flag, || reference.verify());
    assert!(matches!(replay, Err(RecurrenceError::BudgetExhausted(_))));
}

#[test]
fn row_budget_counts_only_the_affordable_prefix_and_preserves_a_witness() {
    // At shifted index 5 the seed 1 costs two bits. The seed x costs three more.
    let record = serde_json::from_value(serde_json::json!({
        "schema": "polytool.recurrence.v1", "first_index": 5,
        "initial_polynomials": [["1"], ["0","1"], ["0","0","1"], ["0","0","0","1"]],
        "recurrence": {"terms": [
            {"offset":3,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["0","0","0","1"]]}},
            {"offset":4,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["0","0","0","-1"]]}}
        ]}
    }))
    .unwrap();
    let options = CertificationOptions {
        maximum_row_index: 24,
        ..Default::default()
    };
    for (budget, checked) in [
        (0, None),
        (2, Some(5)),
        (4, Some(5)),
        (5, Some(6)),
        (107, Some(15)),
    ] {
        let scan = certify_recurrence_with_row_budget(&record, &options, Some(budget)).unwrap();
        assert_eq!(scan.exhausted_row_work_budget, Some(budget));
        assert_eq!(scan.checked_through, checked);
        assert!(scan.first_failing_row.is_none());
        assert_eq!(scan.result, "inconclusive");
        scan.verify().unwrap();
    }
    let full = certify_recurrence(&record, &options).unwrap();
    assert_eq!(full.first_failing_row.as_ref().unwrap().index, 16);
    // The witness is the last affordable row, even when its window looks ahead.
    let affordable = certify_recurrence_with_row_budget(&record, &options, Some(108)).unwrap();
    assert_eq!(affordable, full);
    let exactly_one = CertificationOptions {
        maximum_row_index: 5,
        ..options
    };
    let scan = certify_recurrence_with_row_budget(&record, &exactly_one, Some(2)).unwrap();
    assert_eq!(scan.checked_through, Some(5));
    assert_eq!(scan.exhausted_row_work_budget, None);
}

#[test]
fn independent_limit_witness_refutes_even_with_an_empty_row_budget() {
    // The pencil for P_n = x P_(n-1) + P_(n-2) has a nonreal tie.
    let record = serde_json::from_value(serde_json::json!({
        "schema": "polytool.recurrence.v1", "first_index": 0,
        "initial_polynomials": [["1"], ["0", "1"]],
        "recurrence": {"terms": [
            {"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["0","1"]]}},
            {"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["1"]]}}
        ]}
    }))
    .unwrap();
    let report = certify_recurrence_with_row_budget(&record, &Default::default(), Some(0)).unwrap();
    assert_eq!(report.result, "refuted");
    assert_eq!(report.limit_set_status, LimitSetStatus::NonrealLimitSet);
    assert_eq!(report.checked_through, None);
    assert!(report.first_failing_row.is_none());
    assert!(report.reason.contains("not refuted within budget"));
    report.verify().unwrap();
}
