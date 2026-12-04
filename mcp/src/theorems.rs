//! Conditional theorem matches (`polytool::renewal`) for MCP recurrence tools.

use crate::parsing::{invalid_params, validate_mcp_text};
use polytool::recurrence::{
    AdaptiveSearchOptions, AdaptiveSearchResult, BigRational, RecurrenceJson,
};
use polytool::renewal::{match_recurrence_theorems, RecurrenceTheoremReport};
use polytool_json::{FromJson, ToJson};
use rmcp::ErrorData as McpError;
use std::collections::BTreeMap;

/// Additive `theorem_matches` field of a found recurrence: rows after
/// `skip_prefix` are labeled from 1, as in its `recurrence_json`.  `None` when
/// no theorem matches, so the field is omitted.
pub(crate) fn search_theorem_matches(
    result: &AdaptiveSearchResult,
    polynomials: &[Vec<BigRational>],
    search: &AdaptiveSearchOptions,
) -> Option<Vec<serde_json::Value>> {
    let searched = polynomials.get(search.skip_prefix..).unwrap_or(&[]);
    let matches = match_recurrence_theorems(&result.recurrence, 1, searched).theorem_matches;
    (!matches.is_empty()).then(|| {
        matches
            .iter()
            .map(|m| m.to_json_value().expect("serialize theorem match"))
            .collect()
    })
}

/// `polytool.recurrence-theorems.v1` report for a supplied recurrence record.
pub(crate) fn supplied_theorem_report(
    recurrence_json: &str,
) -> Result<BTreeMap<String, serde_json::Value>, McpError> {
    validate_mcp_text(recurrence_json, "recurrence JSON").map_err(invalid_params)?;
    let record = RecurrenceJson::from_json_str(recurrence_json)
        .map_err(|error| invalid_params(format!("failed to parse recurrence JSON: {error}")))?;
    let report = RecurrenceTheoremReport::for_supplied(&record)
        .map_err(|error| invalid_params(format!("invalid recurrence JSON: {error}")))?;
    let serde_json::Value::Object(fields) =
        report.to_json_value().expect("serialize theorem report")
    else {
        unreachable!("theorem report is an object")
    };
    Ok(fields.into_iter().collect())
}

pub(crate) fn discover_proofs(
    input: &crate::requests::DiscoverRecurrenceProofsRequest,
    store: &crate::report_store::ReportStore,
) -> Result<BTreeMap<String, serde_json::Value>, McpError> {
    use polytool::recurrence::{
        discover_recurrence_proofs_with_stage_options, AffineCoordinateOptions,
        AlternativeRepresentationOptions, CatalogLiftOptions, RealRootednessTheoremOptions,
        RecurrenceProofStageOptions,
    };
    crate::report_store::validate_selection(input.select.as_deref(), None)
        .map_err(invalid_params)?;
    if input.detail == crate::Detail::Full && input.select.is_some() {
        return Err(invalid_params(
            "select requires detail:summary; full returns unchanged evidence",
        ));
    }
    let record = match (&input.recurrence_json, &input.oeis_id) {
        (Some(text), None) => {
            validate_mcp_text(text, "recurrence JSON").map_err(invalid_params)?;
            RecurrenceJson::from_json_str(text)
                .map_err(|e| invalid_params(format!("invalid recurrence JSON: {e}")))?
        }
        (None, Some(id)) => catalog_record(id)?,
        _ => {
            return Err(invalid_params(
                "expected exactly one of recurrence_json or oeis_id",
            ))
        }
    };
    let (rule, _, seeds) = record
        .to_recurrence_parts()
        .map_err(|e| invalid_params(e.to_string()))?;
    crate::recurrence_options::validate_recurrence_for_generation(&rule, &seeds)?;
    let maximum_start_delay = input.maximum_start_delay.unwrap_or(3);
    if maximum_start_delay > 16 {
        return Err(invalid_params("maximum_start_delay must be at most 16"));
    }
    let mut alternative = AlternativeRepresentationOptions::default();
    if let Some(candidates) = input.max_representation_candidates {
        if candidates > 2000 {
            return Err(invalid_params(
                "max_representation_candidates must be at most 2000",
            ));
        }
        alternative.max_candidates = candidates;
    }
    let mut lifts = CatalogLiftOptions::default();
    if let Some(candidates) = input.max_lift_candidates {
        if candidates > 100 {
            return Err(invalid_params("max_lift_candidates must be at most 100"));
        }
        lifts.max_candidates = candidates;
    }
    let mut affine = AffineCoordinateOptions::default();
    if let Some(coordinates) = input.max_affine_coordinates {
        if coordinates > 64 {
            return Err(invalid_params("max_affine_coordinates must be at most 64"));
        }
        affine.max_coordinates = coordinates;
    }
    let mut report = discover_recurrence_proofs_with_stage_options(
        &record,
        &RealRootednessTheoremOptions {
            maximum_start_delay,
            ..Default::default()
        },
        &RecurrenceProofStageOptions {
            alternative_representations: alternative,
            catalog_lifts: lifts,
            affine_coordinates: affine,
        },
    )
    .map_err(|e| invalid_params(e.to_string()))?;
    if input.refute.unwrap_or(false) {
        report
            .refute_if_possible()
            .map_err(|e| invalid_params(e.to_string()))?;
    }
    let bytes = report
        .to_json_string()
        .expect("serialize proof report")
        .into_bytes();
    let report = std::sync::Arc::new(report);
    let handle = store.store_report(&bytes, || {
        crate::report_cache::CachedReport::RecurrenceProofDiscovery(std::sync::Arc::clone(&report))
    });
    let value = match input.detail {
        crate::Detail::Full => report.to_json_value(),
        crate::Detail::Summary => report.summary().to_json_value(),
    }
    .expect("serialize proof view");
    let serde_json::Value::Object(fields) = value else {
        unreachable!()
    };
    let mut fields: BTreeMap<_, _> = fields.into_iter().collect();
    if input.detail == crate::Detail::Summary {
        if let Some(handle) = handle {
            fields.insert("report".into(), handle);
        }
        if let Some(pointers) = &input.select {
            let value = report.to_json_value().unwrap();
            let (selected, truncated) = crate::report_store::selected(&value, pointers, 8192);
            fields.insert("selected".into(), selected);
            fields.insert("truncated".into(), serde_json::json!(truncated));
        }
    }
    Ok(fields)
}

pub(crate) fn catalog_record(id: &str) -> Result<RecurrenceJson, McpError> {
    polytool::oeis::by_id(id)
        .ok_or_else(|| invalid_params(format!("unknown bundled OEIS sequence: {id}")))?
        .recurrence_json()
        .map_err(|e| invalid_params(e.to_string()))
}

pub(crate) fn verify_proofs(text: &str) -> Result<BTreeMap<String, serde_json::Value>, McpError> {
    validate_mcp_text(text, "proof report JSON").map_err(invalid_params)?;
    verify_stored_proofs(text)
}

// Stored reports have a separate bounded read limit; do not apply the inline
// one-MiB request cap to content loaded and hash-checked by the server.
pub(crate) fn verify_stored_proofs(
    text: &str,
) -> Result<BTreeMap<String, serde_json::Value>, McpError> {
    use polytool::recurrence::RecurrenceProofDiscoveryReport;
    let report = RecurrenceProofDiscoveryReport::from_json_str(text)
        .map_err(|e| invalid_params(e.to_string()))?;
    verify_proof_report(&report)
}

/// Replay a parsed (or cached) proof-discovery report.
pub(crate) fn verify_proof_report(
    report: &polytool::recurrence::RecurrenceProofDiscoveryReport,
) -> Result<BTreeMap<String, serde_json::Value>, McpError> {
    let (rule, _, seeds) = report
        .recurrence
        .to_recurrence_parts()
        .map_err(|e| invalid_params(e.to_string()))?;
    crate::recurrence_options::validate_recurrence_for_generation(&rule, &seeds)?;
    if report.maximum_start_delay > 16 {
        return Err(invalid_params("maximum_start_delay must be at most 16"));
    }
    report.verify().map_err(|e| {
        invalid_params(format!(
            "report replay failed (older reports may need to be recomputed): {e}"
        ))
    })?;
    Ok(BTreeMap::from([
        ("verified".into(), serde_json::json!(true)),
        ("status".into(), serde_json::json!(report.status)),
        ("lean_replay".into(), serde_json::json!(report.lean_replay)),
    ]))
}

#[cfg(test)]
mod tests {
    use crate::requests::{FindRecurrenceRequest, RationalCoefficientInput};
    use crate::{PolynomialToolsServer, RecurrenceTheoremsRequest};
    use rmcp::{handler::server::wrapper::Parameters, Json};

    #[test]
    fn general_proof_discovery_and_replay_share_the_library_certificate() {
        use crate::{DiscoverRecurrenceProofsRequest, VerifyRecurrenceProofsRequest};
        let server = PolynomialToolsServer::new();
        let record = serde_json::json!({
            "schema":"polytool.recurrence.v1", "first_index":0,
            "initial_polynomials":[["1"]],
            "recurrence":{"terms":[{"offset":1,"deriv_order":0,"sign":"none",
                "coeff":{"coeffs":[["1","1"],["1"]]}}]}
        });
        let Json(report) = server
            .discover_recurrence_proofs(Parameters(DiscoverRecurrenceProofsRequest {
                recurrence_json: Some(record.to_string()),
                detail: crate::Detail::Full,
                maximum_start_delay: Some(0),
                max_representation_candidates: None,
                max_lift_candidates: None,
                max_affine_coordinates: None,
                ..Default::default()
            }))
            .unwrap();
        assert_eq!(report["status"], "proved");
        assert_eq!(report["trivially_real_rooted"], true);
        assert_eq!(report["trivially_real_rooted_if_rule_holds"], true);
        assert_eq!(report["lean_replay"], "not_attempted");
        let Json(verified) = server
            .verify_recurrence_proofs(Parameters(VerifyRecurrenceProofsRequest {
                report_json: Some(serde_json::to_string(&report).unwrap()),
                report_id: None,
            }))
            .unwrap();
        assert_eq!(verified["verified"], true);
        let mut tampered = report;
        tampered.insert("status".into(), serde_json::json!("not_proved"));
        assert!(server
            .verify_recurrence_proofs(Parameters(VerifyRecurrenceProofsRequest {
                report_json: Some(serde_json::to_string(&tampered).unwrap()),
                report_id: None,
            }))
            .is_err());
        assert!(server
            .discover_recurrence_proofs(Parameters(DiscoverRecurrenceProofsRequest {
                recurrence_json: Some(record.to_string()),
                detail: crate::Detail::Full,
                maximum_start_delay: Some(17),
                max_representation_candidates: None,
                max_lift_candidates: None,
                max_affine_coordinates: None,
                ..Default::default()
            }))
            .is_err());
        assert!(server
            .discover_recurrence_proofs(Parameters(DiscoverRecurrenceProofsRequest {
                recurrence_json: Some(record.to_string()),
                detail: crate::Detail::Full,
                maximum_start_delay: None,
                max_representation_candidates: None,
                max_lift_candidates: Some(101),
                max_affine_coordinates: None,
                ..Default::default()
            }))
            .is_err());
        assert!(server
            .discover_recurrence_proofs(Parameters(DiscoverRecurrenceProofsRequest {
                recurrence_json: Some(record.to_string()),
                detail: crate::Detail::Full,
                maximum_start_delay: None,
                max_representation_candidates: None,
                max_lift_candidates: None,
                max_affine_coordinates: Some(65),
                ..Default::default()
            }))
            .is_err());
    }

    fn rows(text: &[&[i64]]) -> Vec<Vec<RationalCoefficientInput>> {
        text.iter()
            .map(|row| row.iter().map(|&c| c.into()).collect())
            .collect()
    }

    #[test]
    fn find_recurrence_reports_conditional_renewal_match() {
        let server = PolynomialToolsServer::new();
        // 1/(1 - x(1 + 3tx + 2t^2x^2)): R = (1+z)(1+2z), ell = 1.
        let Json(found) = server
            .find_recurrence(Parameters(FindRecurrenceRequest {
                include_code: Some(true),
                coefficients: Some(rows(&[
                    &[1],
                    &[1],
                    &[1, 3],
                    &[1, 6, 2],
                    &[1, 9, 13],
                    &[1, 12, 33, 12],
                    &[1, 15, 62, 63, 4],
                    &[1, 18, 100, 180, 66],
                    &[1, 21, 147, 390, 321, 36],
                    &[1, 24, 203, 720, 985, 360, 8],
                ])),
                max_var_deg: Some(2),
                max_idx_deg: Some(0),
                max_rec_len: Some(3),
                ..Default::default()
            }))
            .unwrap();
        let matches = found.theorem_matches.expect("theorem match");
        assert_eq!(matches.len(), 1);
        assert_eq!(matches[0]["theorem"], "weighted_renewal_window");
        assert_eq!(matches[0]["status"], "conditional_theorem_match");
        assert_eq!(matches[0]["window"]["max_step"], 1);
        assert_eq!(matches[0]["boundary"]["status"], "canonical_after_relabel");
        assert_eq!(matches[0]["proof_status"], "paper_proof_not_lean_checked");
        // The finite-fit fields are unchanged and separate.
        assert!(found.fit_polynomials.is_some());

        let Json(report) = server
            .recurrence_theorems(Parameters(RecurrenceTheoremsRequest {
                recurrence_json: found.recurrence_json.unwrap(),
            }))
            .unwrap();
        assert_eq!(report["schema"], "polytool.recurrence-theorems.v1");
        assert_eq!(report["finite_evidence"]["source"], "supplied_recurrence");
        assert_eq!(report["theorem_matches"][0]["window"]["max_step"], 1);
        assert_eq!(
            report["rejected_theorems"][0]["theorem"],
            "fixed_delay_predecessor_window"
        );
    }

    #[test]
    fn non_matching_and_invalid_records() {
        let server = PolynomialToolsServer::new();
        let Json(fibonacci) = server
            .find_recurrence(Parameters(FindRecurrenceRequest {
                include_code: Some(true),
                coefficients: Some(rows(&[&[1], &[1], &[2], &[3], &[5], &[8], &[13]])),
                ..Default::default()
            }))
            .unwrap();
        assert!(fibonacci.found);
        assert!(fibonacci.theorem_matches.is_none());
        let value = serde_json::to_value(&fibonacci).unwrap();
        assert!(value.get("theorem_matches").is_none());
        let Json(report) = server
            .recurrence_theorems(Parameters(RecurrenceTheoremsRequest {
                recurrence_json: fibonacci.recurrence_json.unwrap(),
            }))
            .unwrap();
        assert_eq!(report["theorem_matches"], serde_json::json!([]));
        assert_eq!(report["rejected_theorems"].as_array().unwrap().len(), 2);
        assert!(server
            .recurrence_theorems(Parameters(RecurrenceTheoremsRequest {
                recurrence_json: "{}".into(),
            }))
            .is_err());
    }
}
