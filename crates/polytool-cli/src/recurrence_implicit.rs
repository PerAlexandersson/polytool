//! `polytool recurrence implicit`: diagonal maps and derivative antecedents,
//! implicit differential relations with reconstruction data, uniqueness
//! arguments, reconstruction certificates and exact replay.

use crate::input::error_text;
use crate::input::read_stdin_or_exit;
use crate::json_out::print_json_result;
use polytool::recurrence::{
    assess_generating_description, implicit_transform_recurrence_with_root_domain,
    parse_implicit_transform_input, search_implicit_relations, verify_implicit_relation_search,
    verify_recurrence_implicit, GeneratingDescription, ImplicitRelationSearchReport,
    ImplicitRelationSearchRequest, ImplicitTransformReport,
};
use polytool_json::{FromJson, ToJson};
use serde_json::json;

pub(crate) fn cmd_recurrence_implicit(args: &[String]) {
    let arguments = crate::cli::arguments::Arguments::parse("recurrence implicit", args);
    let verify = arguments.switch("verify");
    let assess = arguments.switch("assess");
    let search = arguments.switch("search");
    let compact = arguments.switch("compact");
    if [verify, assess, search]
        .iter()
        .filter(|flag| **flag)
        .count()
        > 1
    {
        eprintln!("give at most one of --verify, --assess and --search");
        std::process::exit(2);
    }
    let input = read_stdin_or_exit();
    // `--verify` replays either report; the schema identifier tells them apart.
    let verify_search = verify && is_search_report(&input);
    let outcome = if search {
        ImplicitRelationSearchRequest::from_json_str(&input)
            .map_err(error_text)
            .and_then(|request| search_implicit_relations(&request).map_err(error_text))
            .and_then(|report| report.to_json_value().map_err(error_text))
    } else if verify_search {
        ImplicitRelationSearchReport::from_json_str(&input)
            .map_err(error_text)
            .and_then(|report| {
                verify_implicit_relation_search(&report).map_err(error_text)?;
                Ok(json!({
                    "verified": true,
                    "results": report
                        .results
                        .iter()
                        .map(|r| json!({"status": r.status, "evidence": r.evidence}))
                        .collect::<Vec<_>>(),
                }))
            })
    } else if verify {
        ImplicitTransformReport::from_json_str(&input)
            .map_err(error_text)
            .and_then(|report| {
                verify_recurrence_implicit(&report).map_err(error_text)?;
                Ok(json!({
                    "verified": true,
                    "assessment": report.assessment.status,
                    "independent_search": report
                        .independent_search
                        .as_ref()
                        .map(|s| s.evidence.clone()),
                }))
            })
    } else if assess {
        GeneratingDescription::from_json_str(&input)
            .map_err(error_text)
            .and_then(|description| assess_generating_description(&description).map_err(error_text))
            .and_then(|assessment| assessment.to_json_value().map_err(error_text))
    } else {
        serde_json::from_str::<serde_json::Value>(&input)
            .map_err(error_text)
            .and_then(|value| parse_implicit_transform_input(value).map_err(error_text))
            .and_then(|(request, root_domain)| {
                implicit_transform_recurrence_with_root_domain(&request, root_domain.as_ref())
                    .map_err(error_text)
            })
            .and_then(|report| report.to_json_value().map_err(error_text))
    };
    print_json_result(outcome, compact);
}

/// True when `input` is a JSON object whose `schema` names an implicit-relation
/// search report (`polytool.recurrence-implicit-search.v1`).
fn is_search_report(input: &str) -> bool {
    serde_json::from_str::<serde_json::Value>(input).is_ok_and(|value| {
        value["schema"]
            .as_str()
            .is_some_and(|schema| schema == polytool::recurrence::RECURRENCE_IMPLICIT_SEARCH_SCHEMA)
    })
}
