//! `polytool recurrence search-representations`: the bounded queue search
//! over equivalent representations (coordinate changes, transported and
//! certified relations, fits) with exact replay.

use crate::input::error_text;
use crate::input::read_stdin_or_exit;
use crate::json_out::print_json_result;
use crate::verify::{replay_command_report, SummaryFormat};
use polytool::recurrence::{
    search_representations, RepresentationSearchRequest, RECURRENCE_REPRESENTATION_SEARCH_SCHEMA,
};
use polytool_json::{FromJson, ToJson};

pub(crate) fn cmd_recurrence_search_representations(args: &[String]) {
    let arguments =
        crate::cli::arguments::Arguments::parse("recurrence search-representations", args);
    let verify = arguments.switch("verify");
    let compact = arguments.switch("compact");
    let input = read_stdin_or_exit();
    if verify {
        replay_command_report(
            &input,
            &[RECURRENCE_REPRESENTATION_SEARCH_SCHEMA],
            SummaryFormat::json(compact),
        );
    }
    let outcome = RepresentationSearchRequest::from_json_str(&input)
        .map_err(error_text)
        .and_then(|request| search_representations(&request).map_err(error_text))
        .and_then(|report| report.to_json_value().map_err(error_text));
    print_json_result(outcome, compact);
}
