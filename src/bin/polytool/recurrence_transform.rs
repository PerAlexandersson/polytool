//! `polytool recurrence transform`: exact coordinate changes of a polynomial
//! sequence, transport of its defining recurrence, and exact replay.

use crate::input::error_text;
use crate::input::read_stdin_or_exit;
use crate::json_out::print_json_result;
use polytool::recurrence::{
    transform_recurrence, verify_recurrence_transform, RecurrenceTransformReport,
    RecurrenceTransformRequest,
};
use polytool_json::{FromJson, ToJson};
use serde_json::json;

pub(crate) fn cmd_recurrence_transform(args: &[String]) {
    let arguments = crate::cli::arguments::Arguments::parse("recurrence transform", args);
    let verify = arguments.switch("verify");
    let compact = arguments.switch("compact");
    let input = read_stdin_or_exit();
    let outcome = if verify {
        RecurrenceTransformReport::from_json_str(&input)
            .map_err(error_text)
            .and_then(|report| {
                verify_recurrence_transform(&report).map_err(error_text)?;
                Ok(json!({
                    "verified": true,
                    "transported": report.transported.is_some(),
                    "independent_search": report.independent_search.is_some(),
                }))
            })
    } else {
        RecurrenceTransformRequest::from_json_str(&input)
            .map_err(error_text)
            .and_then(|request| transform_recurrence(&request).map_err(error_text))
            .and_then(|report| report.to_json_value().map_err(error_text))
    };
    print_json_result(outcome, compact);
}
