//! One replay entry point: the registry of the report schemas that the front ends write, and
//! [`verify_report`], which replays a report by dispatching on its `schema` key.
//!
//! The command-line program (`polytool verify`), the MCP server (`verify_report`) and the web
//! application (`verify_report`) all call [`verify_report`], so a report replays with the same
//! verifier and the same summary everywhere. The summary is a JSON object with the replayed
//! `schema`, `verified` and a few fields of the report (its status, counts), listed per schema
//! in [`REPORT_SCHEMAS`]. A failed replay is an error, never `verified: false`, except for the
//! stability report, whose verifier answers with a verdict.
//!
//! Services (the MCP server and the web page) pass [`ReplayOptions::service`]: the limits
//! embedded in a report must then lie within the service ceilings that the producing tool
//! enforces, and schemas without a service contract are refused (their replay may run far
//! longer than any service request). The command line replays every registered schema.
//!
//! ```
//! use polytool_json::replay::{verify_report, ReplayOptions, REPORT_SCHEMAS};
//!
//! let error = verify_report(serde_json::json!({"schema": "polytool.none.v1"}),
//!     &ReplayOptions::command_line()).unwrap_err();
//! assert!(error.to_string().contains("no replay for schema polytool.none.v1"));
//! assert!(REPORT_SCHEMAS.iter().any(|entry| entry.schema == "polytool.recurrence-transform.v1"
//!     && entry.replay.is_some()));
//! ```

use crate::FromJson;
use polytool_proofs::bkw::certified::CertificationReport;
use polytool_proofs::bkw::effective::EffectiveBkwReport;
use polytool_proofs::exponential_rows::{check_exponential_rows, ExponentialRowsReport};
use polytool_proofs::recurrence::{
    verify_implicit_relation_search, verify_interlacing_refinements, verify_matrix_orbit,
    verify_recurrence_implicit, verify_recurrence_spaces, verify_recurrence_transform,
    verify_representation_search, verify_root_enclosures, ImplicitRelationSearchReport,
    ImplicitTransformReport, InterlacingRefinementReport, LeadingCoefficientCertificate,
    MatrixOrbitReport, RecurrenceProofDiscoveryReport, RecurrenceSpaceRequest, RecurrenceSpaces,
    RecurrenceTransformReport, RepresentationSearchLimits, RepresentationSearchReport,
    RootEnclosureReport, TransformLimits, EQUIVALENT_DESCRIPTION_LABEL,
};
use polytool_proofs::renewal::RecurrenceTheoremReport;
use serde_json::{json, Map, Value};
use std::fmt;

/// Who replays a report, and with which extra input.
#[derive(Clone, Debug, Default)]
pub struct ReplayOptions {
    /// Enforce the service ceilings on the embedded limits and refuse the schemas that
    /// have no service contract (the MCP server and the web application).
    pub service: bool,
    /// An independently supplied request that a `polytool.recurrence-spaces.v1` report must
    /// have been computed from; without it the report's own request is used.
    pub expected_request: Option<Value>,
}

impl ReplayOptions {
    /// The command line: every registered schema, no service ceilings.
    pub fn command_line() -> Self {
        Self::default()
    }

    /// A service (MCP server, web application): service ceilings, service schemas only.
    pub fn service() -> Self {
        Self {
            service: true,
            ..Self::default()
        }
    }
}

/// The result of a replay.
#[derive(Clone, Debug, PartialEq)]
pub struct ReplaySummary {
    /// `{"schema", "verified", ...}`: the replayed schema, the verdict and the summary
    /// fields of the schema.
    pub fields: Map<String, Value>,
    /// How the replay ended.
    pub outcome: ReplayOutcome,
}

/// How a successful replay ended (a failed replay is a [`ReplayError`]).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ReplayOutcome {
    /// Every claim of the report was recomputed and agrees.
    Verified,
    /// The verifier answered that the report does not verify (stability reports only).
    NotVerified,
    /// Every completed claim agrees, and the report marks some claims incomplete
    /// (recurrence spaces with incomplete shapes).
    Incomplete,
}

/// A report that could not be replayed: malformed, unknown, refused or altered.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ReplayError(pub String);

impl fmt::Display for ReplayError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(&self.0)
    }
}

impl std::error::Error for ReplayError {}

impl From<String> for ReplayError {
    fn from(message: String) -> Self {
        Self(message)
    }
}

impl From<&str> for ReplayError {
    fn from(message: &str) -> Self {
        Self(message.to_string())
    }
}

fn error_text(error: impl fmt::Display) -> ReplayError {
    ReplayError(error.to_string())
}

/// A replay function: the report as JSON, the options, the summary fields after `schema`
/// and `verified`.
pub type Verifier =
    fn(Value, &ReplayOptions) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError>;

/// How a registered schema replays.
#[derive(Clone, Copy, Debug)]
pub struct Replay {
    /// The verifier.
    pub verifier: Verifier,
    /// Whether services may replay it (within their ceilings); otherwise the command line only.
    pub service: bool,
}

/// One machine-readable document that Polytool writes.
#[derive(Clone, Copy, Debug)]
pub struct ReportSchema {
    /// The `schema` identifier, `polytool.<name>.v<N>`.
    pub schema: &'static str,
    /// The command-line spelling that writes it (`None` for MCP-only documents).
    pub command: Option<&'static str>,
    /// The MCP tool that returns it, if any.
    pub tool: Option<&'static str>,
    /// How a document of this schema replays, if it does.
    pub replay: Option<Replay>,
}

const fn document(
    schema: &'static str,
    command: Option<&'static str>,
    tool: Option<&'static str>,
) -> ReportSchema {
    ReportSchema {
        schema,
        command,
        tool,
        replay: None,
    }
}

const fn replayable(
    schema: &'static str,
    command: &'static str,
    tool: Option<&'static str>,
    verifier: Verifier,
    service: bool,
) -> ReportSchema {
    ReportSchema {
        schema,
        command: Some(command),
        tool,
        replay: Some(Replay { verifier, service }),
    }
}

/// Every top-level document schema, in the order of `polytool help json-schemas`.
pub const REPORT_SCHEMAS: &[ReportSchema] = &[
    document("polytool.commands.v1", Some("help --json"), None),
    document(
        "polytool.recurrence.v1",
        Some("recurrence find --json"),
        Some("find_recurrence"),
    ),
    document(
        "polytool.recurrence-representations.v1",
        Some("recurrence find --representations --json"),
        Some("find_recurrence"),
    ),
    replayable(
        "polytool.recurrence-spaces.v1",
        "recurrence spaces",
        Some("find_recurrence_spaces"),
        replay_recurrence_spaces,
        true,
    ),
    replayable(
        "polytool.recurrence-theorems.v1",
        "recurrence theorems",
        Some("recurrence_theorems"),
        replay_recurrence_theorems,
        true,
    ),
    replayable(
        "polytool.recurrence-leading-coefficient.v1",
        "recurrence degree",
        None,
        replay_leading_coefficient,
        false,
    ),
    replayable(
        "polytool.recurrence-proof-discovery.v1",
        "recurrence prove",
        Some("discover_recurrence_proofs"),
        replay_proof_discovery,
        true,
    ),
    document(
        "polytool.recurrence-proof-summary.v1",
        None,
        Some("discover_recurrence_proofs"),
    ),
    replayable(
        "polytool.bkw-certification.v1",
        "bkw certify",
        Some("bkw_certify"),
        replay_bkw_certification,
        false,
    ),
    replayable(
        "polytool.effective-bkw.v1",
        "bkw effective",
        None,
        replay_effective_bkw,
        false,
    ),
    document(
        "polytool.bkw-dominance.v1",
        Some("bkw dominance"),
        Some("bkw_dominance"),
    ),
    document(
        "polytool.recurrence-veronese-lifts.v1",
        Some("recurrence veronese-lifts"),
        Some("find_veronese_section_lifts"),
    ),
    document(
        "polytool.recurrence-veronese-certificate.v1",
        Some("recurrence veronese-lifts"),
        Some("certify_veronese_section_lift"),
    ),
    replayable(
        "polytool.recurrence-transform.v1",
        "recurrence transform",
        Some("transform_recurrence"),
        replay_recurrence_transform,
        true,
    ),
    replayable(
        "polytool.recurrence-implicit.v1",
        "recurrence implicit",
        Some("transform_recurrence_implicit"),
        replay_recurrence_implicit,
        true,
    ),
    replayable(
        "polytool.recurrence-implicit-search.v1",
        "recurrence implicit --search",
        Some("search_implicit_relations"),
        replay_implicit_relation_search,
        true,
    ),
    replayable(
        "polytool.recurrence-representation-search.v1",
        "recurrence search-representations",
        Some("search_recurrence_representations"),
        replay_representation_search,
        true,
    ),
    replayable(
        "polytool.root-enclosures.v1",
        "root-enclosures",
        Some("exact_root_enclosures"),
        replay_root_enclosures,
        true,
    ),
    replayable(
        "polytool.interlacing-refinement.v1",
        "interlacing-refine",
        Some("discover_interlacing_refinements"),
        replay_interlacing_refinement,
        true,
    ),
    replayable(
        "polytool.matrix-orbit.v1",
        "matrix-orbit",
        Some("matrix_orbit"),
        replay_matrix_orbit,
        true,
    ),
    replayable(
        "polytool.exp-rows.v1",
        "exp-rows --json",
        Some("generate_exponential_rows"),
        replay_exponential_rows,
        false,
    ),
    replayable(
        "polytool.stability.v1",
        "stability --format full",
        Some("stability_univariate"),
        replay_stability,
        false,
    ),
    document(
        "polytool.families.v2",
        Some("families list --json"),
        Some("list_families"),
    ),
    document(
        "polytool.family.v2",
        Some("families show"),
        Some("get_family"),
    ),
    document(
        "polytool.family-rows.v2",
        Some("families generate --json"),
        Some("generate_family_rows"),
    ),
    document(
        "polytool.oeis-rows.v1",
        Some("families generate --format rows-json"),
        None,
    ),
    document(
        "polytool.oeis-text.v1",
        Some("recurrence generate --format oeis-json"),
        None,
    ),
    document("polytool.oeis-add.v1", Some("oeis add"), None),
    document("polytool.oeis-check.v1", Some("oeis check"), None),
    document("polytool.oeis-evidence.v1", Some("oeis evidence"), None),
    document(
        "polytool.brenti-recognize.v1",
        Some("brenti-recognize --json"),
        Some("recognize_brenti_strip_digraph"),
    ),
    document(
        "polytool.pf-network.v1",
        Some("pf-network --json"),
        Some("recognize_pf_network"),
    ),
    document(
        "polytool.left-production.v1",
        Some("left-production --json"),
        Some("check_left_production_matrix"),
    ),
    document(
        "polytool.tnn-network.v1",
        Some("tnn-network --json"),
        Some("check_tnn_network"),
    ),
    document("polytool.pf-pencil.v1", Some("pf-pencil --json"), None),
    document(
        "polytool.bench.real-rootedness.v2",
        Some("bench real-rootedness --json"),
        None,
    ),
];

/// The registry entry of `schema`.
pub fn report_schema(schema: &str) -> Option<&'static ReportSchema> {
    REPORT_SCHEMAS.iter().find(|entry| entry.schema == schema)
}

/// The `schema` key of a report.
pub fn report_schema_key(report: &Value) -> Result<&str, ReplayError> {
    report
        .get("schema")
        .and_then(Value::as_str)
        .ok_or_else(|| ReplayError::from("the report has no schema field"))
}

/// Replay `report`, dispatching on its `schema` key.
///
/// An unknown or non-replayable schema, a schema without a service contract under
/// [`ReplayOptions::service`], limits above the service ceilings, a malformed report and a
/// report whose recomputation differs are all errors.
pub fn verify_report(report: Value, options: &ReplayOptions) -> Result<ReplaySummary, ReplayError> {
    let schema = report_schema_key(&report)?.to_string();
    let replay = report_schema(&schema)
        .and_then(|entry| entry.replay)
        .ok_or_else(|| ReplayError(format!("no replay for schema {schema}")))?;
    if options.service && !replay.service {
        return Err(ReplayError(format!(
            "schema {schema} replays only with the command line (`polytool verify`)"
        )));
    }
    if options.expected_request.is_some() && schema != "polytool.recurrence-spaces.v1" {
        return Err(ReplayError(format!(
            "an expected request applies only to polytool.recurrence-spaces.v1 reports, \
             not {schema}"
        )));
    }
    let (extra, outcome) = (replay.verifier)(report, options)?;
    let mut fields = Map::new();
    fields.insert("schema".into(), json!(schema));
    fields.insert(
        "verified".into(),
        json!(outcome != ReplayOutcome::NotVerified),
    );
    fields.extend(extra);
    Ok(ReplaySummary { fields, outcome })
}

fn parse<T: FromJson>(report: Value) -> Result<T, ReplayError> {
    T::from_json_value(report).map_err(error_text)
}

fn summary(value: Value) -> Map<String, Value> {
    match value {
        Value::Object(fields) => fields,
        _ => unreachable!("summaries are objects"),
    }
}

fn verified(value: Value) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    Ok((summary(value), ReplayOutcome::Verified))
}

fn check_transform_limits(
    limits: &TransformLimits,
    options: &ReplayOptions,
) -> Result<(), ReplayError> {
    if options.service {
        limits
            .check_ceiling(&TransformLimits::default())
            .map_err(error_text)?;
    }
    Ok(())
}

fn replay_recurrence_transform(
    report: Value,
    options: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: RecurrenceTransformReport = parse(report)?;
    check_transform_limits(&report.request.limits, options)?;
    verify_recurrence_transform(&report).map_err(error_text)?;
    verified(json!({
        "transported": report.transported.is_some(),
        "independent_search": report.independent_search.is_some(),
        "root_domain": report.root_domain.is_some(),
    }))
}

fn replay_recurrence_implicit(
    report: Value,
    options: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: ImplicitTransformReport = parse(report)?;
    check_transform_limits(&report.request.limits, options)?;
    verify_recurrence_implicit(&report).map_err(error_text)?;
    verified(json!({
        "assessment": report.assessment.status,
        "independent_search": report.independent_search.as_ref().map(|search| &search.evidence),
        "root_domain": report.root_domain.is_some(),
    }))
}

fn replay_implicit_relation_search(
    report: Value,
    options: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: ImplicitRelationSearchReport = parse(report)?;
    if options.service {
        report
            .request
            .limits
            .check_ceiling(&Default::default())
            .map_err(error_text)?;
    }
    verify_implicit_relation_search(&report).map_err(error_text)?;
    verified(json!({
        "results": report
            .results
            .iter()
            .map(|result| json!({"status": result.status, "evidence": result.evidence}))
            .collect::<Vec<_>>(),
    }))
}

fn replay_representation_search(
    report: Value,
    options: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: RepresentationSearchReport = parse(report)?;
    if options.service {
        report
            .request
            .limits
            .check_ceiling(&RepresentationSearchLimits::service_ceiling())
            .map_err(error_text)?;
    }
    verify_representation_search(&report).map_err(error_text)?;
    let equivalent = report
        .representations
        .iter()
        .flat_map(|node| &node.descriptions)
        .filter(|description| description.label == EQUIVALENT_DESCRIPTION_LABEL)
        .count();
    verified(json!({
        "status": report.status,
        "representations": report.representations.len(),
        "descriptions": report.ranked.len(),
        "equivalent_descriptions": equivalent,
    }))
}

fn replay_recurrence_spaces(
    report: Value,
    options: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: RecurrenceSpaces = parse(report)?;
    let request = match &options.expected_request {
        Some(value) => {
            RecurrenceSpaceRequest::from_json_value(value.clone()).map_err(error_text)?
        }
        None => report.request.clone(),
    };
    if options.service {
        request
            .limits
            .check_ceiling(&Default::default())
            .map_err(error_text)?;
    }
    verify_recurrence_spaces(&request, &report).map_err(error_text)?;
    let incomplete = report
        .results
        .iter()
        .filter(|result| result.certificate.is_none())
        .count();
    let outcome = if incomplete > 0 {
        ReplayOutcome::Incomplete
    } else {
        ReplayOutcome::Verified
    };
    Ok((
        summary(json!({"verified_completed_claims": true, "incomplete_shapes": incomplete})),
        outcome,
    ))
}

fn replay_root_enclosures(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: RootEnclosureReport = parse(report)?;
    verify_root_enclosures(&report).map_err(error_text)?;
    verified(json!({"polynomials": report.items.len()}))
}

fn replay_recurrence_theorems(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: RecurrenceTheoremReport = parse(report)?;
    if report.finite_evidence.source != "supplied_recurrence" {
        return Err(ReplayError(format!(
            "only supplied_recurrence reports can be replayed; a {} report needs the fitted rows",
            report.finite_evidence.source
        )));
    }
    let recomputed =
        RecurrenceTheoremReport::for_supplied(&report.recurrence_json).map_err(error_text)?;
    if recomputed != report {
        return Err("theorem report differs from the exact recomputation".into());
    }
    verified(json!({"theorem_matches": report.theorem_matches.len()}))
}

/// Replay a parsed proof-discovery report (the MCP server also replays cached ones).
pub fn verify_proof_discovery(
    report: &RecurrenceProofDiscoveryReport,
) -> Result<ReplaySummary, ReplayError> {
    if report.maximum_start_delay > 16 {
        return Err("maximum_start_delay must be at most 16".into());
    }
    report.verify().map_err(|error| {
        ReplayError(format!(
            "report replay failed (older reports may need to be recomputed): {error}"
        ))
    })?;
    let mut fields = Map::new();
    fields.insert("schema".into(), json!(report.schema));
    fields.insert("verified".into(), json!(true));
    fields.insert("status".into(), json!(report.status));
    fields.insert("lean_replay".into(), json!(report.lean_replay));
    Ok(ReplaySummary {
        fields,
        outcome: ReplayOutcome::Verified,
    })
}

fn replay_proof_discovery(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: RecurrenceProofDiscoveryReport = parse(report)?;
    let mut summary = verify_proof_discovery(&report)?;
    summary.fields.remove("schema");
    summary.fields.remove("verified");
    Ok((summary.fields, summary.outcome))
}

fn replay_interlacing_refinement(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: InterlacingRefinementReport = parse(report)?;
    verify_interlacing_refinements(&report).map_err(error_text)?;
    verified(json!({"status": report.status, "lean_replay": report.lean_replay}))
}

fn replay_matrix_orbit(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: MatrixOrbitReport = parse(report)?;
    verify_matrix_orbit(&report).map_err(error_text)?;
    verified(json!({"status": report.status, "lean_replay": report.lean_replay}))
}

fn replay_bkw_certification(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: CertificationReport = parse(report)?;
    report.verify().map_err(error_text)?;
    verified(json!({"result": report.result}))
}

fn replay_effective_bkw(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let report: EffectiveBkwReport = parse(report)?;
    report.verify().map_err(error_text)?;
    verified(json!({"status": report.status}))
}

fn replay_leading_coefficient(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let certificate: LeadingCoefficientCertificate = parse(report)?;
    // The bounds of `recurrence degree`: the replay may rerun the search.
    if certificate.options.sample_rows > 400 {
        return Err("--count must be at most 400".into());
    }
    if certificate.options.maximum_period == 0 || certificate.options.maximum_period > 24 {
        return Err("--max-period must be between 1 and 24".into());
    }
    certificate.verify().map_err(error_text)?;
    verified(json!({"status": certificate.status}))
}

fn replay_exponential_rows(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    let saved: ExponentialRowsReport = parse(report)?;
    let replay = check_exponential_rows(&saved.request).map_err(error_text)?;
    if replay != saved {
        return Err("report does not replay".into());
    }
    verified(json!({}))
}

fn replay_stability(
    report: Value,
    _: &ReplayOptions,
) -> Result<(Map<String, Value>, ReplayOutcome), ReplayError> {
    use polytool::stability::parse::ParseLimits;
    // The caps of the `stability` command.
    let limits = ParseLimits {
        max_degree: 2000,
        max_coefficient_bits: 1_000_000,
        max_literal_bytes: 16 * 1024 * 1024,
    };
    let verified = polytool::stability::wire::verify_report(&report, limits).map_err(error_text)?;
    let outcome = if verified {
        ReplayOutcome::Verified
    } else {
        ReplayOutcome::NotVerified
    };
    Ok((Map::new(), outcome))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_schema_is_registered_once_and_well_formed() {
        let mut seen = std::collections::BTreeSet::new();
        for entry in REPORT_SCHEMAS {
            assert!(seen.insert(entry.schema), "{} twice", entry.schema);
            assert!(entry.schema.starts_with("polytool."), "{}", entry.schema);
            assert!(
                entry.command.is_some() || entry.tool.is_some(),
                "{} has no producer",
                entry.schema
            );
            if entry.replay.is_some() {
                assert!(entry.command.is_some(), "{} replays", entry.schema);
            }
        }
    }

    #[test]
    fn unknown_missing_and_refused_schemas_are_errors() {
        let options = ReplayOptions::command_line();
        let missing = verify_report(json!({"items": []}), &options).unwrap_err();
        assert_eq!(missing.0, "the report has no schema field");
        let unknown = verify_report(json!({"schema": "polytool.oeis-rows.v1"}), &options);
        assert!(unknown.unwrap_err().0.contains("no replay"));
        let refused = verify_report(
            json!({"schema": "polytool.effective-bkw.v1"}),
            &ReplayOptions::service(),
        )
        .unwrap_err();
        assert!(refused.0.contains("command line"), "{refused}");
        let malformed =
            verify_report(json!({"schema": "polytool.matrix-orbit.v1"}), &options).unwrap_err();
        assert!(malformed.0.contains("missing field"), "{malformed}");
        let misplaced = verify_report(
            json!({"schema": "polytool.matrix-orbit.v1"}),
            &ReplayOptions {
                expected_request: Some(json!({})),
                ..ReplayOptions::command_line()
            },
        )
        .unwrap_err();
        assert!(misplaced.0.contains("expected request"), "{misplaced}");
    }
}
