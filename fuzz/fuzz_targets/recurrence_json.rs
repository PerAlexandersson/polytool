//! `polytool.recurrence.v1` records: decoding, validation and the first rows
//! never panic (errors are fine).
#![no_main]

use libfuzzer_sys::fuzz_target;
use polytool::recurrence::RecurrenceJson;

fuzz_target!(|data: &[u8]| {
    let Ok(record) = serde_json::from_slice::<RecurrenceJson>(data) else {
        return;
    };
    let Ok((recurrence, first_index, seeds)) = record.to_recurrence_parts() else {
        return;
    };
    // A few rows only: the input size bounds every degree and coefficient.
    let _ = recurrence.generate_rows_rational(&seeds, first_index, seeds.len() + 3);
});
