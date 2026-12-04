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
