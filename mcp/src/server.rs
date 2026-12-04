//! The MCP server: the tool router with one method per tool, and the
//! `ServerHandler` metadata.

use crate::family::{
    check_family_lace, family_consecutive_pairs, family_failure_message, family_markdown,
    family_recurrence_response, family_report, family_source_and_polynomials,
    generated_sequence_polynomials_bigint,
};
use crate::limits::{
    MCP_MAX_COEFFICIENTS_PER_POLYNOMIAL, MCP_MAX_COEFFICIENT_TEXT_BYTES, MCP_MAX_CYCLIC_ORDER,
    MCP_MAX_RECURRENCE_ROWS, MCP_MAX_SEQUENCE_N, MCP_MAX_TOTAL_COEFFICIENTS,
};
use crate::parsing::{
    bigint_strings, collect_rational_polynomials_or_errors, invalid_params,
    normalize_bigint_polynomial, parse_bigint_batch, parse_bigint_coefficient,
    parse_bigint_coefficients, parse_bigint_matrix, parse_error_summary, parse_rational,
    parse_recurrence_batch_rational, parse_required_bigint_polynomial, validate_mcp_text,
};
use crate::planar_network::{
    brenti_recognition_response, left_production_response, pf_network_response,
    tnn_network_response,
};
use crate::recurrence_options::{
    apply_recurrence_options, recurrence_failure_response, validate_recurrence_for_generation,
};
use crate::report_items::{
    bigint_matrix_strings, coefficient_tests_item, cyclic_sequence_item_response,
    cyclic_sieving_report_item, displayed, format_rational, hstar_inequalities_item,
    interlacing_pair_has_interlacing, interlacing_pair_item, interlacing_result,
    oeis_sequence_summary, orbit_decomposition_item, orbit_sizes_check_item, parse_bigint_items,
    parse_items, polynomial_properties_item_bigint,
};
use crate::requests::{
    AssessGeneratingDescriptionToolRequest, RecurrenceImplicitToolRequest,
    VerifyRecurrenceImplicitToolRequest,
};
use crate::requests::{
    BicyclicSievingRequest, BigIntPolynomialBatchInput, BigIntPolynomialPairRequest,
    BrentiRecognitionRequest, CheckPolynomialFamilyRequest, CyclicSievingRequest,
    CyclicSievingSequenceRequest, EhrhartHstarMode, EhrhartHstarRequest, FindRecurrenceRequest,
    GenerateOeisRowsRequest, GenerateRecurrenceRowsRequest, GenerateSequenceRequest,
    GetOeisSequenceRequest, HStarInequalitiesRequest, ListOeisSequencesRequest,
    RecurrenceSpacesToolRequest, TotallyNonnegativeNetworkRequest,
    VerifyRecurrenceSpacesToolRequest,
};
use crate::requests::{ImplicitRelationSearchToolRequest, VerifyImplicitRelationSearchToolRequest};
use crate::requests::{
    RecurrenceRepresentationSearchToolRequest, VerifyRecurrenceRepresentationSearchToolRequest,
};
use crate::requests::{
    RecurrenceTransformToolRequest, RootEnclosuresToolRequest, VerifyRecurrenceTransformToolRequest,
};
use crate::responses::{
    BicyclicSievingResponse, BrentiRecognitionResponse, CheckPolynomialFamilyResponse,
    CoefficientTestsResponse, CyclicSievingResponse, CyclicSievingSequenceResponse,
    DecompositionItem, DecompositionReport, DecompositionResponse, DiscriminantItem,
    DiscriminantResponse, EhrhartHstarResponse, FindRecurrenceResponse, GenerateOeisRowsResponse,
    GenerateRecurrenceRowsResponse, GenerateSequenceResponse, GetOeisSequenceResponse,
    HStarInequalitiesResponse, InterlacingPairResult, InterlacingProfileItem,
    InterlacingProfileResponse, InterlacingSequenceResponse, ListOeisSequencesResponse,
    MagicBasisReport, OeisPolynomialRow, ParsePolynomialsResponse, PolynomialPropertiesItem,
    PolynomialPropertiesResponse, RealRootsItem, RealRootsResponse, RecurrenceSearchStatus,
    ResultantResponse, TotallyNonnegativeNetworkResponse,
};
use num_bigint::BigInt;
use polytool::recurrence::{
    find_recurrence_adaptive_rational_with_budget, find_recurrence_representations_rational,
    format_rational_coeff, AdaptiveSearchOutcome, BigRational, RecurrenceJson,
};
use polytool::*;
use polytool_json::{FromJson, ToJson};
use rmcp::{
    handler::server::{router::tool::ToolRouter, wrapper::Parameters},
    model::{Implementation, ServerCapabilities, ServerConfig},
    tool, tool_handler, tool_router, ErrorData as McpError, Json, ServerHandler,
};
use serde_json::json;
use std::collections::BTreeMap;

#[derive(Debug, Clone)]
pub struct PolynomialToolsServer {
    pub(crate) tool_router: std::sync::Arc<ToolRouter<Self>>,
    report_store: crate::report_store::ReportStore,
    /// One permit per concurrently running tool computation (`crate::tool_execution`).
    pub(crate) tool_call_slots: std::sync::Arc<tokio::sync::Semaphore>,
    /// Whether the test-only tools of `crate::tool_execution` are enabled.
    pub(crate) test_hooks: bool,
}

#[tool_router(router = tool_router)]
impl PolynomialToolsServer {
    /// Builds a server with the report store configured from the environment.
    /// An invalid setting is reported on standard error and the defaults are
    /// used; the `polytool-mcp` binary refuses to start instead.
    pub fn new() -> Self {
        let config = crate::ReportStoreConfig::from_env().unwrap_or_else(|error| {
            eprintln!("polytool-mcp: report-store environment ignored: {error}");
            crate::ReportStoreConfig::default()
        });
        Self::with_report_store(config)
    }

    /// Builds a server with this report store, at most one tool computation per available
    /// CPU at a time, and the test-only tools enabled when `POLYTOOL_MCP_TEST_HOOKS=1`.
    pub fn with_report_store(config: crate::ReportStoreConfig) -> Self {
        Self {
            tool_router: std::sync::Arc::new(Self::tool_router()),
            report_store: crate::report_store::ReportStore::new(config),
            tool_call_slots: std::sync::Arc::new(tokio::sync::Semaphore::new(
                crate::tool_execution::default_max_concurrent_tool_calls(),
            )),
            test_hooks: crate::tool_execution::test_hooks_enabled(),
        }
    }

    /// This server with at most `count` tool computations running at once (at least one);
    /// later calls wait for a slot. `tool_help` never waits.
    pub fn with_max_concurrent_tool_calls(mut self, count: usize) -> Self {
        self.tool_call_slots = std::sync::Arc::new(tokio::sync::Semaphore::new(count.max(1)));
        self
    }

    #[tool(
        description = "Generate exact n![z^n]exp(A+tB) rows and check roots/interlacing in process. request uses factorial-normalized block weights; finite successes are evidence only. JSON <=65536 bytes, rows <=512, rank <=1000, generated degree <=256, checked degree <=64, total coefficients <=65536, coefficient bits <=256, composition depth <=4 and composed rank <=128. Returns polytool.exp-rows.v1 with symbolic evidence levels and exact replayable failure certificates."
    )]
    pub fn generate_exponential_rows(
        &self,
        Parameters(request): Parameters<crate::ExponentialRowsToolRequest>,
    ) -> Result<Json<serde_json::Value>, McpError> {
        crate::exponential_rows::run(request).map(Json)
    }

    #[tool(
        description = "List curated OEIS and submission-bound families. Filter ID/title or proof status; pages 1..100, default 50. Statuses are external attestations or finite evidence, not proofs checked by this tool."
    )]
    pub fn list_families(
        &self,
        Parameters(input): Parameters<crate::ListFamiliesRequest>,
    ) -> Result<Json<serde_json::Value>, McpError> {
        crate::families::list(input).map(Json)
    }
    #[tool(
        description = "Show one bundled family's curated metadata, canonical generator, proof references, public pinned Lean links and OEIS submission state."
    )]
    pub fn get_family(
        &self,
        Parameters(input): Parameters<crate::GetFamilyRequest>,
    ) -> Result<Json<serde_json::Value>, McpError> {
        crate::families::show(input).map(Json)
    }
    #[tool(
        description = "Generate exact integer coefficient rows for one bundled family. Count 1..64, default 8; ascending powers, starting at first_row. Response at most 1 MiB. No proof claim."
    )]
    pub fn generate_family_rows(
        &self,
        Parameters(input): Parameters<crate::GenerateFamilyRowsRequest>,
    ) -> Result<Json<serde_json::Value>, McpError> {
        crate::families::generate(input).map(Json)
    }
    #[tool(
        description = "Export one bundled family as copyable OEIS draft blocks, oeis-contributions TOML skeleton and b-file text. Count 1..64, default 12; output <=1 MiB. No writes or submissions. Review placeholders before use."
    )]
    pub fn export_family_oeis(
        &self,
        Parameters(input): Parameters<crate::GenerateFamilyRowsRequest>,
    ) -> Result<Json<serde_json::Value>, McpError> {
        crate::families::export(input).map(Json)
    }

    #[tool(description = "Parse and format one or more dense univariate polynomials.")]
    pub fn parse_polynomials(
        &self,
        Parameters(input): Parameters<BigIntPolynomialBatchInput>,
    ) -> Result<Json<ParsePolynomialsResponse>, McpError> {
        let batch = parse_bigint_batch(&input)?;
        Ok(Json(ParsePolynomialsResponse {
            items: parse_items(&batch),
        }))
    }

    #[tool(
        description = "Count roots exactly in half-planes, disks, exteriors or Gaussian Möbius images. Accepts exact expressions with I or ascending Gaussian coefficient arrays. Returns compact counts/verdict/meaning; detail:full includes replay certificates. Configured report storage returns report_id for read_report. Degree <=32, coefficient bits <=256, batch <=512; floats rejected. See tool_help for syntax, conventions and limits."
    )]
    pub fn stability_univariate(
        &self,
        Parameters(input): Parameters<crate::stability::StabilityUnivariateRequest>,
    ) -> Result<Json<serde_json::Value>, McpError> {
        crate::stability::response(input, &self.report_store).map(Json)
    }

    #[tool(description = "Read a tool's syntax and limits.")]
    pub fn tool_help(
        &self,
        Parameters(input): Parameters<crate::requests::ToolHelpRequest>,
    ) -> Result<Json<serde_json::Value>, McpError> {
        match input.tool.as_str() {
            "generate_exponential_rows" => Ok(Json(
                json!({"tool":input.tool,"help":include_str!("../../doc/cli-exp-rows.md")}),
            )),
            "stability_univariate" => Ok(Json(
                json!({"tool":input.tool,"help":crate::stability::HELP}),
            )),
            "parallelism" => Ok(Json(
                json!({"tool":input.tool,"help":crate::parallel_setting::HELP}),
            )),
            "discover_interlacing_refinements" => Ok(Json(json!({
                "tool":input.tool,
                "help":include_str!("../../doc/interlacing-refinements.md")
            }))),
            name => {
                let tool = self.tool_router.get(name).ok_or_else(|| {
                    invalid_params(format!(
                        "unknown tool `{name}`; tool_help accepts every tool name of tools/list and the topic parallelism"
                    ))
                })?;
                Ok(Json(json!({
                    "tool": name,
                    "help": tool.description,
                    "input_schema": tool.input_schema,
                })))
            }
        }
    }

    #[tool(
        description = "Check a polynomial family in one exact batch: properties, consecutive interlacing, optional finite Lace TNN, and optional recurrence search."
    )]
    pub fn check_polynomial_family(
        &self,
        Parameters(input): Parameters<CheckPolynomialFamilyRequest>,
    ) -> Result<Json<CheckPolynomialFamilyResponse>, McpError> {
        let (source, polynomials) = family_source_and_polynomials(&input)?;
        let polynomials = match polynomials {
            Ok(polynomials) => polynomials,
            Err(parse_errors) => {
                let first_failure = Some("one or more polynomials failed to parse".to_string());
                let mut markdown = String::new();
                markdown.push_str("# Polynomial family check\n\n");
                markdown.push_str(&format!("- Source: `{source}`\n"));
                markdown.push_str("- Required checks: failed\n");
                markdown.push_str("- First failure: one or more polynomials failed to parse\n\n");
                markdown.push_str("## Parse errors\n\n");
                for item in &parse_errors {
                    markdown.push_str(&format!(
                        "- polynomial {}: {}\n",
                        item.index,
                        item.error.as_deref().unwrap_or("parse error")
                    ));
                }
                return Ok(Json(CheckPolynomialFamilyResponse {
                    source,
                    item_count: 0,
                    all_required_checks_passed: false,
                    first_failure,
                    parse_errors,
                    items: Vec::new(),
                    consecutive_pairs: Vec::new(),
                    lace: None,
                    recurrence: None,
                    markdown,
                }));
            }
        };

        let options = input.options.as_ref();
        let find_recurrence = options.and_then(|o| o.find_recurrence).unwrap_or(false);
        let recurrence_search = if find_recurrence {
            Some(apply_recurrence_options(input.recurrence_options.clone())?)
        } else {
            None
        };
        let check_consecutive_interlacing = options
            .and_then(|o| o.check_consecutive_interlacing)
            .unwrap_or(true);

        let items: Vec<_> = polynomials
            .iter()
            .cloned()
            .enumerate()
            .map(|(index, polynomial)| family_report(index, polynomial))
            .collect();

        let consecutive_pairs = if check_consecutive_interlacing {
            family_consecutive_pairs(&polynomials)
        } else {
            Vec::new()
        };

        let lace = input
            .lace
            .as_ref()
            .map(|request| check_family_lace(&polynomials, request));

        let recurrence = recurrence_search
            .as_ref()
            .map(|(search, budget)| family_recurrence_response(&polynomials, search, *budget));

        let first_failure = family_failure_message(
            &items,
            &consecutive_pairs,
            lace.as_ref(),
            recurrence.as_ref(),
            options,
        );
        let all_required_checks_passed = first_failure.is_none();
        let markdown = family_markdown(
            &source,
            all_required_checks_passed,
            first_failure.as_deref(),
            &items,
            &consecutive_pairs,
            lace.as_ref(),
            recurrence.as_ref(),
        );

        Ok(Json(CheckPolynomialFamilyResponse {
            source,
            item_count: items.len(),
            all_required_checks_passed,
            first_failure,
            parse_errors: Vec::new(),
            items,
            consecutive_pairs,
            lace,
            recurrence,
            markdown,
        }))
    }

    #[tool(
        description = "Check real-rootedness, gamma-positivity, unimodality, and concavity properties."
    )]
    pub fn polynomial_properties(
        &self,
        Parameters(input): Parameters<BigIntPolynomialBatchInput>,
    ) -> Result<Json<PolynomialPropertiesResponse>, McpError> {
        let batch = parse_bigint_batch(&input)?;
        let items = batch
            .into_iter()
            .enumerate()
            .map(|(index, item)| match item {
                Ok(polynomial) => polynomial_properties_item_bigint(index, polynomial),
                Err(error) => PolynomialPropertiesItem {
                    index,
                    ok: false,
                    error: Some(error),
                    polynomial: None,
                    real_rooted: None,
                    simple_roots: None,
                    palindromic: None,
                    gamma_positive: None,
                    gamma_coefficients: None,
                    unimodal: None,
                    log_concave: None,
                    ultra_log_concave: None,
                },
            })
            .collect();
        Ok(Json(PolynomialPropertiesResponse { items }))
    }

    #[tool(
        description = "Check Newton inequalities and Kurtz's sufficient real-rootedness criterion for each polynomial."
    )]
    pub fn coefficient_tests(
        &self,
        Parameters(input): Parameters<BigIntPolynomialBatchInput>,
    ) -> Result<Json<CoefficientTestsResponse>, McpError> {
        let batch = parse_bigint_batch(&input)?;
        let items = batch
            .into_iter()
            .enumerate()
            .map(|(index, item)| coefficient_tests_item(index, item))
            .collect();
        Ok(Json(CoefficientTestsResponse { items }))
    }

    #[tool(
        description = "Check named Ehrhart h*-vector inequalities, including Stanley, Hibi, Balletti-Higashitani, and Stapledon-derived checks."
    )]
    pub fn hstar_inequalities(
        &self,
        Parameters(input): Parameters<HStarInequalitiesRequest>,
    ) -> Result<Json<HStarInequalitiesResponse>, McpError> {
        if input
            .dimension
            .is_some_and(|dimension| dimension > MCP_MAX_COEFFICIENTS_PER_POLYNOMIAL)
        {
            return Err(invalid_params(format!(
                "`dimension` may be at most {MCP_MAX_COEFFICIENTS_PER_POLYNOMIAL}"
            )));
        }
        let batch = parse_bigint_batch(&BigIntPolynomialBatchInput {
            polynomials: input.polynomials,
            text: input.text,
        })?;
        let items = batch
            .into_iter()
            .enumerate()
            .map(|(index, item)| hstar_inequalities_item(index, item, input.dimension))
            .collect();
        Ok(Json(HStarInequalitiesResponse { items }))
    }

    #[tool(
        description = "Check strict and weak interlacing for a pair of polynomials with arbitrary-size integer coefficients."
    )]
    pub fn check_interlacing_pair(
        &self,
        Parameters(input): Parameters<BigIntPolynomialPairRequest>,
    ) -> Result<Json<InterlacingPairResult>, McpError> {
        let p = normalize_bigint_polynomial(parse_required_bigint_polynomial(&input.p, "p")?);
        let q = normalize_bigint_polynomial(parse_required_bigint_polynomial(&input.q, "q")?);
        Ok(Json(interlacing_result(p, q)))
    }

    #[tool(
        description = "Check strict and weak interlacing for consecutive polynomial pairs with arbitrary-size integer coefficients."
    )]
    pub fn check_interlacing_sequence(
        &self,
        Parameters(input): Parameters<BigIntPolynomialBatchInput>,
    ) -> Result<Json<InterlacingSequenceResponse>, McpError> {
        let batch = parse_bigint_batch(&input)?;
        let items = parse_bigint_items(&batch);
        let pairs = batch
            .windows(2)
            .enumerate()
            .map(|(pair_index, pair)| {
                interlacing_pair_item(pair_index, pair_index, pair_index + 1, &pair[0], &pair[1])
            })
            .collect();
        Ok(Json(InterlacingSequenceResponse { items, pairs }))
    }

    #[tool(
        description = "For each polynomial, count backward consecutive previous interlacings until the first failure. Accepts arbitrary-size integer coefficients."
    )]
    pub fn check_interlacing_profile(
        &self,
        Parameters(input): Parameters<BigIntPolynomialBatchInput>,
    ) -> Result<Json<InterlacingProfileResponse>, McpError> {
        let batch = parse_bigint_batch(&input)?;
        let items = parse_bigint_items(&batch);
        let mut pair_index = 0;
        let profile = batch
            .iter()
            .enumerate()
            .map(|(index, item)| match item {
                Err(error) => InterlacingProfileItem {
                    index,
                    ok: false,
                    polynomial: None,
                    previous_count: index,
                    checked_previous_count: 0,
                    interlacing_previous_count: 0,
                    strict_previous_count: 0,
                    weak_previous_count: 0,
                    previous_interlacing_indices: Vec::new(),
                    previous: Vec::new(),
                    error: Some(error.clone()),
                },
                Ok(polynomial) => {
                    let mut previous = Vec::new();
                    for left_index in (0..index).rev() {
                        let pair = interlacing_pair_item(
                            pair_index,
                            left_index,
                            index,
                            &batch[left_index],
                            item,
                        );
                        pair_index += 1;
                        let interlaces = interlacing_pair_has_interlacing(&pair);
                        previous.push(pair);
                        if !interlaces {
                            break;
                        }
                    }
                    let previous_interlacing_indices = previous
                        .iter()
                        .filter(|pair| interlacing_pair_has_interlacing(pair))
                        .map(|pair| pair.left_index)
                        .collect::<Vec<_>>();
                    InterlacingProfileItem {
                        index,
                        ok: true,
                        polynomial: Some(polynomial.display.clone()),
                        previous_count: index,
                        checked_previous_count: previous.len(),
                        interlacing_previous_count: previous_interlacing_indices.len(),
                        strict_previous_count: previous
                            .iter()
                            .filter(|pair| {
                                pair.result.as_ref().and_then(|result| result.strict) == Some(true)
                            })
                            .count(),
                        weak_previous_count: previous
                            .iter()
                            .filter(|pair| {
                                pair.result.as_ref().and_then(|result| result.weak) == Some(true)
                            })
                            .count(),
                        previous_interlacing_indices,
                        previous,
                        error: None,
                    }
                }
            })
            .collect();
        Ok(Json(InterlacingProfileResponse { items, profile }))
    }

    #[tool(
        description = "Return rational midpoint representatives for isolated real roots, or real_rooted=false. Midpoints are neither roots nor certified bounds; use exact_root_enclosures for certified enclosures with multiplicities."
    )]
    pub fn real_roots(
        &self,
        Parameters(input): Parameters<BigIntPolynomialBatchInput>,
    ) -> Result<Json<RealRootsResponse>, McpError> {
        let batch = parse_bigint_batch(&input)?;
        let items = batch
            .into_iter()
            .enumerate()
            .map(|(index, item)| match item {
                Ok(polynomial) => {
                    match polytool::approximate_real_roots_bigint_coeffs(&polynomial.coefficients) {
                        Some(roots) => RealRootsItem {
                            index,
                            ok: true,
                            error: None,
                            polynomial: Some(polynomial.display),
                            real_rooted: Some(true),
                            roots: Some(roots.into_iter().map(format_rational).collect()),
                        },
                        None => RealRootsItem {
                            index,
                            ok: true,
                            error: None,
                            polynomial: Some(polynomial.display),
                            real_rooted: Some(false),
                            roots: None,
                        },
                    }
                }
                Err(error) => RealRootsItem {
                    index,
                    ok: false,
                    error: Some(error),
                    polynomial: None,
                    real_rooted: None,
                    roots: None,
                },
            })
            .collect();
        Ok(Json(RealRootsResponse { items }))
    }

    #[tool(
        description = "Search adaptively for a polynomial recurrence. Provide exactly one of `polynomials`, `coefficients`, `expressions`, or `text`. Pass search controls such as `min_recurrence_length`, `max_recurrence_length`, degree bounds (`max_variable_degree`, `max_index_degree`, ...; the older abbreviated names such as `max_rec_len` are accepted as aliases), `try_denominator`, `fit_extra_rows`, `modular_prefilter`, and `max_candidates` as top-level arguments. Legacy nested `options` is accepted; a top-level control wins when both are supplied. Set `include_code` to false for a compact result without Mathematica, Python, Sage, or recurrence JSON. When the found recurrence matches a supported interlacing theorem (weighted renewal, fixed-delay predecessor), the additive field theorem_matches lists conditional matches: exact hypotheses, conclusion, window and a finite boundary-row check. They are separate from the finite-fit evidence and never prove the recurrence for all n."
    )]
    pub fn find_recurrence(
        &self,
        Parameters(input): Parameters<FindRecurrenceRequest>,
    ) -> Result<Json<FindRecurrenceResponse>, McpError> {
        crate::parallel_setting::run(input.parallel, || {
            let recurrence_options = input.effective_options();
            let include_code = input.include_code.unwrap_or(false);
            let lean_name = input.lean_name.as_deref();
            if let Some(name) = lean_name {
                polytool::recurrence::validate_lean_recurrence_name(name)
                    .map_err(|error| invalid_params(error.to_string()))?;
            }
            let batch = parse_recurrence_batch_rational(&input)?;
            let polynomials = match collect_rational_polynomials_or_errors(batch) {
                Ok(polynomials) => polynomials,
                Err(parse_errors) => {
                    return Ok(Json(recurrence_failure_response(
                        RecurrenceSearchStatus::InvalidInput,
                        "one or more polynomials failed to parse",
                        None,
                        parse_errors,
                    )));
                }
            };
            if polynomials.len() < 3 {
                return Ok(Json(recurrence_failure_response(
                    RecurrenceSearchStatus::InvalidInput,
                    "need at least 3 polynomials",
                    None,
                    Vec::new(),
                )));
            }
            let (search, budget) = apply_recurrence_options(recurrence_options)?;
            match find_recurrence_adaptive_rational_with_budget(&polynomials, &search, budget) {
                AdaptiveSearchOutcome::Found(result) => {
                    let mut record = crate::recurrence_options::recurrence_json_record(
                        &result,
                        &polynomials,
                        &search,
                        polynomials.len(),
                    );
                    if let Some(name) = lean_name {
                        record = record.with_lean(name, &polynomials[search.skip_prefix..]);
                    }
                    let (_, first, seeds) = record.to_recurrence_parts().map_err(invalid_params)?;
                    let first = i64::try_from(first)
                        .map_err(|_| invalid_params("export index exceeds i64"))?;
                    Ok(Json(FindRecurrenceResponse {
                        status: RecurrenceSearchStatus::Found,
                        found: true,
                        recurrence: Some(result.recurrence.to_string()),
                        latex: record.latex.clone(),
                        mathematica: include_code.then(|| {
                            result
                                .recurrence
                                .to_mathematica_definition_rational_indexed(&seeds, first)
                        }),
                        sage: include_code.then(|| {
                            result
                                .recurrence
                                .to_sage_definition_rational_indexed(&seeds, first)
                        }),
                        python: include_code.then(|| {
                            result
                                .recurrence
                                .to_python_definition_rational_indexed(&seeds, first)
                        }),
                        recurrence_json: include_code.then(|| {
                            record
                                .to_json_string_pretty()
                                .expect("serialize recurrence JSON")
                        }),
                        unknowns: Some(result.num_unknowns),
                        weighted_unknowns: Some(result.weighted_unknowns),
                        equations: Some(result.num_equations),
                        fit_polynomials: Some(result.fit_polynomials),
                        verification_polynomials: Some(result.verification_polynomials),
                        candidates_tried: Some(result.candidates_tried),
                        candidates_considered: Some(result.diagnostics.considered_candidates),
                        error: None,
                        parse_errors: Vec::new(),
                        theorem_matches: crate::theorems::search_theorem_matches(
                            &result,
                            &polynomials,
                            &search,
                        ),
                        lean: include_code.then(|| record.lean.clone()).flatten(),
                        lean_reason: include_code.then(|| record.lean_reason.clone()).flatten(),
                    }))
                }
                AdaptiveSearchOutcome::NoRecurrence(summary) => {
                    Ok(Json(recurrence_failure_response(
                        RecurrenceSearchStatus::NotFound,
                        "no recurrence found within the search bounds",
                        Some(summary),
                        Vec::new(),
                    )))
                }
                AdaptiveSearchOutcome::BudgetExhausted(summary) => {
                    let error = format!(
                    "recurrence candidate budget exhausted after {} candidates; unsearched candidates remain",
                    summary.diagnostics.considered_candidates
                );
                    Ok(Json(recurrence_failure_response(
                        RecurrenceSearchStatus::BudgetExhausted,
                        error,
                        Some(summary),
                        Vec::new(),
                    )))
                }
            }
        })
    }

    #[tool(
        description = "Find several recurrence representations trading lag length against derivative order. Uses the same inputs and bounds as find_recurrence, but keeps one preferred exact fit per length/order bound pair. Returns polytool.recurrence-representations.v1: candidates with reusable recurrence_json objects, actual complexity, checked starting indices, finite-fit evidence, a nondominated frontier, and per-pair coverage. The candidate budget is global; incomplete coverage is explicit. No automatic denominator escalation. These are finite-data candidates, not all-rank certificates, a complete annihilator basis, or nonexistence proofs. include_code is accepted for request compatibility; recurrence_json is always included with exact seed/singularity metadata. Supplying lean_name requests checked Lean output or a refusal reason; without it neither Lean field is present."
    )]
    pub fn find_recurrence_representations(
        &self,
        Parameters(input): Parameters<FindRecurrenceRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        crate::parallel_setting::run(input.parallel, || {
            let (search, budget) = apply_recurrence_options(input.effective_options())?;
            let batch = parse_recurrence_batch_rational(&input)?;
            let polynomials = collect_rational_polynomials_or_errors(batch).map_err(|errors| {
                invalid_params(format!(
                    "one or more polynomials failed to parse: {}",
                    parse_error_summary(&errors)
                ))
            })?;
            let mut report =
                find_recurrence_representations_rational(&polynomials, &search, budget)
                    .map_err(invalid_params)?;
            let lean_name = input.lean_name.as_deref();
            if let Some(name) = lean_name {
                polytool::recurrence::validate_lean_recurrence_name(name)
                    .map_err(|error| invalid_params(error.to_string()))?;
            }
            for (index, item) in report.representations.iter_mut().enumerate() {
                item.recurrence_json = item
                    .recurrence_json
                    .clone()
                    .with_checked_presentation(&polynomials[search.skip_prefix..])
                    .and_then(polytool::recurrence::RecurrenceJson::with_latex)
                    .map_err(|error| invalid_params(error.to_string()))?;
                if let Some(name) = lean_name {
                    item.recurrence_json = item.recurrence_json.clone().with_lean(
                        &format!("{name}_{index}"),
                        &polynomials[search.skip_prefix..],
                    );
                }
                let (rule, _, _) = item
                    .recurrence_json
                    .to_recurrence_parts()
                    .map_err(invalid_params)?;
                let normalized = rule.normalized_presentation().map_err(invalid_params)?;
                item.recurrence = rule.to_string();
                item.latex = normalized.to_latex();
            }
            let serde_json::Value::Object(fields) =
                report.to_json_value().expect("serialize recurrence menu")
            else {
                unreachable!("recurrence report is an object")
            };
            Ok(Json(fields.into_iter().collect()))
        })
    }

    #[tool(
        description = "Compute complete bounded recurrence spaces with exact kernel/rank certificates. request is a JSON object with shapes (kind: box with length, derivative_order, index_degree, variable_degree, leading_index_degree; or kind: explicit with target_lag and monomials), domain_start (original zero-based index by default), and source {coefficients: ascending rational-string polynomial rows, seeds: exactly k rows, origin}, source_recurrence (existing recurrence.v1), or rows plus row_origin. Alternatively indexed_source uses coefficients[i][n_power][X_power] for monic pure-lag sources polynomial in n, with a replayable jet-state propagator. Shape kind automatic_variable_degree removes the RHS X-degree cap while retaining index/leader bounds. include_leader_coverage returns a sum-of-squares leader combination. Optional coefficient_rescaling {kind: factorial_power, power: m >= 1} (constant-index source only, no automatic shapes) searches Q[n] = T(P[n]) with T(X^k) = X^k/(k!)^m; each result then carries rescaling_bound, certifying the complete space from r(U+m(A+J)+1) residuals. Positive identities are conditional_on_source; rows-only positives are exact_fit. Dual negatives prove absent_in_shape from rows alone. Returns polytool.recurrence-spaces.v1, including full kernels, successors, bounded frontier, singular-rank diagnostics and explicit incomplete results. No spectral or unrestricted-order claim."
    )]
    pub fn find_recurrence_spaces(
        &self,
        Parameters(input): Parameters<RecurrenceSpacesToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "recurrence-space request")
            .map_err(invalid_params)?;
        let request: polytool::recurrence::RecurrenceSpaceRequest =
            polytool::recurrence::RecurrenceSpaceRequest::from_json_value(input.request)
                .map_err(|e| invalid_params(e.to_string()))?;
        request
            .limits
            .check_ceiling(&Default::default())
            .map_err(invalid_params)?;
        let report =
            polytool::recurrence::find_recurrence_spaces(&request).map_err(invalid_params)?;
        let serde_json::Value::Object(fields) =
            report.to_json_value().expect("serialize recurrence spaces")
        else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Replay exact recurrence-space kernel, rank and dual certificates without rerunning the full search. Supply report from find_recurrence_spaces and optionally expected_request to bind independently supplied assumptions. Without expected_request this verifies the report's internal source-conditional claims, not the truth of a guessed source. Incomplete shapes remain explicitly incomplete."
    )]
    pub fn verify_recurrence_spaces(
        &self,
        Parameters(input): Parameters<VerifyRecurrenceSpacesToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.report.to_string(), "recurrence-space report")
            .map_err(invalid_params)?;
        let report: polytool::recurrence::RecurrenceSpaces =
            polytool::recurrence::RecurrenceSpaces::from_json_value(input.report)
                .map_err(|e| invalid_params(e.to_string()))?;
        let request = match input.expected_request {
            Some(value) => {
                validate_mcp_text(&value.to_string(), "expected request")
                    .map_err(invalid_params)?;
                polytool::recurrence::RecurrenceSpaceRequest::from_json_value(value)
                    .map_err(|e| invalid_params(e.to_string()))?
            }
            None => report.request.clone(),
        };
        request
            .limits
            .check_ceiling(&Default::default())
            .map_err(invalid_params)?;
        polytool::recurrence::verify_recurrence_spaces(&request, &report)
            .map_err(invalid_params)?;
        Ok(Json(BTreeMap::from([
            ("verified_completed_claims".into(), json!(true)),
            (
                "incomplete_shapes".into(),
                json!(report
                    .results
                    .iter()
                    .filter(|r| r.certificate.is_none())
                    .count()),
            ),
        ])))
    }

    #[tool(
        description = "Apply an exact change of polynomial coordinates and transport a defining recurrence. request: {transformation: {kind: multiply_power {power} | divide_power {power} (needs x^r | P_n) | reversal {schedule} (x^(d_n) P_n(1/x)) | affine {a, b} (P_n(a x + b)) | mobius {a, b, c, e, schedule} ((c x + e)^(d_n) P_n((a x + b)/(c x + e)), ae - bc != 0) | f_polynomial {schedule} | gamma {schedule} (symmetry index d_n) | symmetric_decomposition {schedule} (P_n = a_n + x b_n)}, rationals as strings; schedule {first_index, first_degree, step, last_index?} gives d_n = first_degree + step*(n - first_index) on an explicit index domain. Source: source_recurrence (polytool.recurrence.v1 with seeds), oeis_id (bundled family) or rows with row_origin; row_count rows are generated from a source. Optional search ({} for defaults) fits independently in the new coordinates. Returns polytool.recurrence-transform.v1: exact row map, inverse and image conditions, transformed states, exact reconstruction, condition statuses (certified_all_indices from the source rule, or checked_supplied_rows), the transported rule (evidence transported_identity, with transformed seeds) and the independent fit (evidence finite_fit), kept separately. Gamma coordinates P_n = (1+x)^(d_n) G_n(x/(1+x)^2) transport a rule when the symmetric (even) and antisymmetric (odd) parts of the cleared identity are proportional, otherwise the transport error names both parts. When the independent (rank-two) parts can be stated exactly (homogeneous rule without (-1)^n factors), transported.system holds the two-relation system instead: the even part and its odd companion as implicit relations of the gamma rows (evidence transported_identity, conditional on the symmetry condition). Optional root_domain ({} for defaults, or {candidate_intervals, assumptions, default_window, max_candidate_intervals, max_observed_rows, max_observed_degree}; interval {lower?, upper?} with endpoints {value, per_index?, closed?}, an omitted end is infinite; assumption {subject: source|transformed, component?, property: real_rooted|real_rooted_in|real_roots_in, interval?, first_index?, last_index?, note?}) attaches root implications (direction, hypotheses with status, converse), claims labelled finite_exact_observation, supplied_assumption, proposed_interval, completed_recurrence_induction or certified_family_invariant, the Rolle recurrence match Q_m = s(m) D^j(g Q_(m-1)) (also g(x)(c(m) + l(m) x) and index-dependent intervals, checked symbolically; gamma transfers only inside (-inf, 1/4]) with its interval attempts, and exact root enclosures; the algebraic results never depend on it."
    )]
    pub fn transform_recurrence(
        &self,
        Parameters(input): Parameters<RecurrenceTransformToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "recurrence-transform request")
            .map_err(invalid_params)?;
        let request: polytool::recurrence::RecurrenceTransformRequest =
            polytool::recurrence::RecurrenceTransformRequest::from_json_value(input.request)
                .map_err(|e| invalid_params(e.to_string()))?;
        request
            .limits
            .check_ceiling(&Default::default())
            .map_err(invalid_params)?;
        let report =
            polytool::recurrence::transform_recurrence(&request).map_err(invalid_params)?;
        let serde_json::Value::Object(fields) = report
            .to_json_value()
            .expect("serialize recurrence transform")
        else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Replay a polytool.recurrence-transform.v1 report from transform_recurrence exactly: recompute the map, reconstruction, transported rule and independent search from the embedded request and require equality. The transported rule remains conditional on the supplied source rule."
    )]
    pub fn verify_recurrence_transform(
        &self,
        Parameters(input): Parameters<VerifyRecurrenceTransformToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.report.to_string(), "recurrence-transform report")
            .map_err(invalid_params)?;
        let report: polytool::recurrence::RecurrenceTransformReport =
            polytool::recurrence::RecurrenceTransformReport::from_json_value(input.report)
                .map_err(|e| invalid_params(e.to_string()))?;
        report
            .request
            .limits
            .check_ceiling(&Default::default())
            .map_err(invalid_params)?;
        polytool::recurrence::verify_recurrence_transform(&report).map_err(invalid_params)?;
        Ok(Json(BTreeMap::from([
            ("verified".into(), json!(true)),
            ("transported".into(), json!(report.transported.is_some())),
            (
                "independent_search".into(),
                json!(report.independent_search.is_some()),
            ),
        ])))
    }

    #[tool(
        description = "Exact real-root enclosures with multiplicities. request: {polynomials: [[ascending rational strings]], max_width?: rational (default refinement width 1/1024), interval?: {lower?, upper?} with endpoints {value, per_index?, closed?} (omitted end infinite; value + per_index * n with n = first_index + position), first_index?}. Returns polytool.root-enclosures.v1 items with degree, valuation, real_rooted, real_root_count (with multiplicity), enclosures {lower, upper, multiplicity} (lower == upper is an exact rational root; otherwise exactly one root lies strictly inside and neither endpoint is a root) and exact interval verdicts real_roots_in_interval and real_rooted_in_interval. Each verdict is exact for the given polynomial only."
    )]
    pub fn exact_root_enclosures(
        &self,
        Parameters(input): Parameters<RootEnclosuresToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "root-enclosures request")
            .map_err(invalid_params)?;
        let request: polytool::recurrence::RootEnclosureRequest =
            polytool::recurrence::RootEnclosureRequest::from_json_value(input.request)
                .map_err(|e| invalid_params(e.to_string()))?;
        let report = polytool::recurrence::root_enclosures(&request).map_err(invalid_params)?;
        let serde_json::Value::Object(fields) =
            report.to_json_value().expect("serialize root enclosures")
        else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Discover/check interlacing refinements or replay a report. request has exactly one of recurrence (recurrence.v1), source (vector Weyl system), or finite states; optional candidates and limits. Checks exact Ore intertwining, target recovery, ordered PF seed, and all quantified affine pencils separately. Index-dependent proofs use sufficient symbolic copositivity; the Euler-lag Weyl template is separate. Row fits remain finite evidence. Returns polytool.interlacing-refinement.v1. verify=true replays the saved report in request. Rust replay is not Lean replay."
    )]
    pub fn discover_interlacing_refinements(
        &self,
        Parameters(input): Parameters<crate::requests::InterlacingRefinementToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "interlacing refinement request")
            .map_err(invalid_params)?;
        let value = if input.verify {
            let report: polytool::recurrence::InterlacingRefinementReport =
                polytool::recurrence::InterlacingRefinementReport::from_json_value(input.request)
                    .map_err(|e| invalid_params(e.to_string()))?;
            polytool::recurrence::verify_interlacing_refinements(&report)
                .map_err(invalid_params)?;
            json!({"verified":true,"status":report.status,"lean_replay":report.lean_replay})
        } else {
            let request: polytool::recurrence::InterlacingRefinementRequest =
                polytool::recurrence::InterlacingRefinementRequest::from_json_value(input.request)
                    .map_err(|e| invalid_params(e.to_string()))?;
            polytool::recurrence::discover_interlacing_refinements(&request)
                .map_err(invalid_params)?
                .to_json_value()
                .map_err(|e| invalid_params(e.to_string()))?
        };
        let serde_json::Value::Object(fields) = value else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Certify stationary affine interlacing-matrix orbits, or replay a saved certificate. request: {recurrence: recurrence.v1 with seeds, state_system?: {matrix: square ascending rational-string polynomials, start_vector: ascending rational-string polynomials, projection: constant rational strings}}. Automatic recognition searches companion forms of orders 1..4 and threshold/separated-characteristic shapes of orders 1..3. Supplied dimensions 1..5; <=4096 ordering/positive triangular basis candidates. Checks a matrix annihilating identity, every scalar seed, nonnegative transformed seed and projection, ordered seed interlacing, every quantified Branden Theorem 8.5 pencil by exact affine copositivity, and all-index nonvanishing by finite support cycles. Returns polytool.matrix-orbit.v1 with proved or not_proved; only nonzero real-rootedness of projected rows is concluded, without consecutive interlacing. verify=true takes a saved report in request; Rust replay is not Lean replay."
    )]
    pub fn matrix_orbit(
        &self,
        Parameters(input): Parameters<crate::requests::MatrixOrbitToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "matrix-orbit request")
            .map_err(invalid_params)?;
        let value = if input.verify {
            let report: polytool::recurrence::MatrixOrbitReport =
                polytool::recurrence::MatrixOrbitReport::from_json_value(input.request)
                    .map_err(|e| invalid_params(e.to_string()))?;
            polytool::recurrence::verify_matrix_orbit(&report).map_err(invalid_params)?;
            json!({"verified":true,"status":report.status,"lean_replay":report.lean_replay})
        } else {
            let request: polytool::recurrence::MatrixOrbitRequest =
                polytool::recurrence::MatrixOrbitRequest::from_json_value(input.request)
                    .map_err(|e| invalid_params(e.to_string()))?;
            polytool::recurrence::check_matrix_orbit(&request)
                .map_err(invalid_params)?
                .to_json_value()
                .map_err(|e| invalid_params(e.to_string()))?
        };
        let serde_json::Value::Object(fields) = value else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Map a sequence with a defining rule by a diagonal coefficient map or a derivative antecedent and transport the rule into an implicit differential relation (derivatives on any row). request: {transformation: {kind: diagonal, weight: {kind: factorial_power {power} (lambda = 1/(k!)^m) | binomial {m} (lambda = binom(k+m,m), Q = W_m P) | inverse_binomial {m} (P = W_m Q) | product {scale, factorial_exponent, factors: [{coeffs: {coeffs}, exponent}]}} | {kind: derivative_antecedent, g: [..]} (P_n = D^m(g Q_n)/m!, m = deg g)}, source_recurrence (polytool.recurrence.v1 with seeds) or oeis_id, row_count, optional source_relations / target_relations [{relation: {terms: [{shift, deriv_order, coeff: {coeffs}}]}, first_base}], boundary_conditions [{condition: {terms: [{shift, coefficient_index, coeff}]}, first_base}], search ({} fits a successor rule and tries a reconstruction certificate). Returns polytool.recurrence-implicit.v1: map conditions (certified_all_indices or checked_supplied_rows), transported relations with clearing certificates (one common multiplier H, certified exceptional indices and their coefficient conditions; uncertified sets stay visible), reconstruction certificates L o T = sum H_nu S^nu M, a generating description with an assessment (equivalent_description, certified_consequence, finite_evidence, inconsistent_seeds) whose uniqueness argument is separate from annihilation, additional row relations, and the search (finite_fit or certified_by_reconstruction). Optional root_domain (as in transform_recurrence) adds root_domain: multiplier-sequence (diagonal; Laguerre f(k) with real roots <= 0, 1/k!, products) or Rolle (derivative antecedent, Q => P only) adapters with direction and exact hypotheses, Rolle inductions on the defining rule and on a certified fit, transfers only in the certified direction, assumptions, a jensen_fixed_cap test (fixed_cap evidence only) and exact root enclosures."
    )]
    pub fn transform_recurrence_implicit(
        &self,
        Parameters(input): Parameters<RecurrenceImplicitToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "recurrence-implicit request")
            .map_err(invalid_params)?;
        let (request, root_domain) =
            polytool::recurrence::parse_implicit_transform_input(input.request)
                .map_err(invalid_params)?;
        request
            .limits
            .check_ceiling(&Default::default())
            .map_err(invalid_params)?;
        let report = polytool::recurrence::implicit_transform_recurrence_with_root_domain(
            &request,
            root_domain.as_ref(),
        )
        .map_err(invalid_params)?;
        let serde_json::Value::Object(fields) = report
            .to_json_value()
            .expect("serialize implicit transport")
        else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Replay a polytool.recurrence-implicit.v1 report from transform_recurrence_implicit exactly from its embedded request, re-check every reconstruction certificate symbolically and by deriving its identities on the transformed rows, and re-assess the description."
    )]
    pub fn verify_recurrence_implicit(
        &self,
        Parameters(input): Parameters<VerifyRecurrenceImplicitToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.report.to_string(), "recurrence-implicit report")
            .map_err(invalid_params)?;
        let report: polytool::recurrence::ImplicitTransformReport =
            polytool::recurrence::ImplicitTransformReport::from_json_value(input.report)
                .map_err(|e| invalid_params(e.to_string()))?;
        report
            .request
            .limits
            .check_ceiling(&Default::default())
            .map_err(invalid_params)?;
        polytool::recurrence::verify_recurrence_implicit(&report).map_err(invalid_params)?;
        Ok(Json(BTreeMap::from([
            ("verified".into(), json!(true)),
            ("assessment".into(), json!(report.assessment.status)),
            (
                "independent_search".into(),
                json!(report.independent_search.map(|s| s.evidence)),
            ),
        ])))
    }

    #[tool(
        description = "Assess a generating description {first_index, seeds, relations: [{relation, first_base, role, evidence, text}], exceptional_index_conditions, boundary_conditions} (for example one from transform_recurrence_implicit with a condition removed): seed consistency, annihilation evidence and a uniqueness argument, reported separately."
    )]
    pub fn assess_generating_description(
        &self,
        Parameters(input): Parameters<AssessGeneratingDescriptionToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.description.to_string(), "generating description")
            .map_err(invalid_params)?;
        let description: polytool::recurrence::GeneratingDescription =
            polytool::recurrence::GeneratingDescription::from_json_value(input.description)
                .map_err(|e| invalid_params(e.to_string()))?;
        if description.seeds.len() > crate::limits::MCP_MAX_RECURRENCE_INPUT_ROWS {
            return Err(invalid_params("too many seed rows".to_string()));
        }
        let assessment = polytool::recurrence::assess_generating_description(&description)
            .map_err(invalid_params)?;
        let serde_json::Value::Object(fields) =
            assessment.to_json_value().expect("serialize assessment")
        else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Generate or extend coefficient rows from recurrence JSON returned by find_recurrence or one recurrence_json object from find_recurrence_representations."
    )]
    pub fn generate_recurrence_rows(
        &self,
        Parameters(input): Parameters<GenerateRecurrenceRowsRequest>,
    ) -> Result<Json<GenerateRecurrenceRowsResponse>, McpError> {
        if input.count.is_some() == input.additional_count.is_some() {
            return Err(invalid_params(
                "provide exactly one of count or additional_count",
            ));
        }
        validate_mcp_text(&input.recurrence_json, "recurrence JSON").map_err(invalid_params)?;
        let recurrence_json: RecurrenceJson = RecurrenceJson::from_json_str(&input.recurrence_json)
            .map_err(|error| invalid_params(format!("failed to parse recurrence JSON: {error}")))?;
        let (recurrence, first_index, initial_polys) = recurrence_json
            .to_recurrence_parts()
            .map_err(|error| invalid_params(format!("invalid recurrence JSON: {error}")))?;
        let row_count = match (input.count, input.additional_count) {
            (Some(count), None) => count,
            (None, Some(additional_count)) => initial_polys
                .len()
                .checked_add(additional_count)
                .ok_or_else(|| invalid_params("recurrence row count overflow"))?,
            _ => unreachable!("validated exactly one row-count option"),
        };
        if row_count > MCP_MAX_RECURRENCE_ROWS {
            return Err(invalid_params(format!(
                "requested {row_count} recurrence rows; the MCP limit is {MCP_MAX_RECURRENCE_ROWS}"
            )));
        }
        first_index
            .checked_add(row_count)
            .ok_or_else(|| invalid_params("recurrence index range overflow"))?;
        validate_recurrence_for_generation(&recurrence, &initial_polys)?;
        let generated = recurrence
            .generate_rows_rational(&initial_polys, first_index, row_count)
            .map_err(|error| invalid_params(format!("failed to generate rows: {error}")))?;
        let polynomials = generated
            .iter()
            .map(|row| row.iter().map(format_rational_coeff).collect())
            .collect::<Vec<Vec<_>>>();
        Ok(Json(GenerateRecurrenceRowsResponse {
            first_index,
            row_count: generated.len(),
            polynomials,
        }))
    }

    #[tool(
        description = "Check a supplied recurrence JSON record (polytool.recurrence.v1, e.g. recurrence_json from find_recurrence) against the supported interlacing theorems: weighted_renewal_window (P_n = sum_j r_j t^j P_(n-1-ell*j), real-rooted nonnegative seed, window d*s <= d*ell+1) and fixed_delay_predecessor_window (P_n = P_(n-1) + w(n) t P_(n-L), polynomial weight certified nonnegative on all integers n >= 1, window B - A <= L). Returns polytool.recurrence-theorems.v1 with finite_evidence, theorem_matches (exact hypotheses, conclusion, window, boundary check of the record's initial rows, remaining obligations, proof_status paper_proof_not_lean_checked) and rejected_theorems with reasons. Matches are conditional: the caller must still establish the recurrence for the intended sequence for all n."
    )]
    pub fn recurrence_theorems(
        &self,
        Parameters(input): Parameters<crate::requests::RecurrenceTheoremsRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        crate::theorems::supplied_theorem_report(&input.recurrence_json).map(Json)
    }

    #[tool(
        description = "Certify stationary recurrences exactly with sparse BKW, quadratic products, Toeplitz circles and finite row refutations. The circle criterion for Hessenberg Toeplitz symbols is due to Per Alexandersson and sqrt-of-2, building on Shapiro–Štampach (arXiv:1702.00741); it proves simple real roots and strict consecutive interlacing. A real limit spectrum alone is inconclusive. Returns replayable polytool.bkw-certification.v1; no Lean replay."
    )]
    pub fn bkw_certify(
        &self,
        Parameters(input): Parameters<crate::requests::BkwCertificationToolRequest>,
    ) -> Result<Json<serde_json::Value>, McpError> {
        let record: RecurrenceJson = match input.recurrence_json {
            serde_json::Value::String(text) => {
                validate_mcp_text(&text, "recurrence JSON").map_err(invalid_params)?;
                RecurrenceJson::from_json_str(&text)
            }
            object => RecurrenceJson::from_json_value(object),
        }
        .map_err(|e| invalid_params(format!("failed to parse recurrence JSON: {e}")))?;
        let (rule, _, seeds) = record
            .to_recurrence_parts()
            .map_err(|e| invalid_params(e.to_string()))?;
        validate_recurrence_for_generation(&rule, &seeds)?;
        let maximum_row_index = input.maximum_row_index.unwrap_or(200);
        if maximum_row_index > 200 {
            return Err(invalid_params("max_row_index exceeds 200"));
        }
        let options = polytool::bkw::certified::CertificationOptions {
            maximum_row_index,
            circle_radius: input.circle_radius,
            ..Default::default()
        };
        let report = polytool::bkw::certified::certify_recurrence(&record, &options)
            .map_err(|e| invalid_params(e.to_string()))?;
        report
            .to_json_value()
            .map(Json)
            .map_err(|e| invalid_params(e.to_string()))
    }

    #[tool(
        description = "Exact nonreal dominance query (BKW spectral half): does some nonreal x give P(x,t) two or more dominant roots? Returns an exact decision or an existential real formula (size, optional SMT-LIB); runs no solver."
    )]
    pub fn bkw_dominance(
        &self,
        Parameters(input): Parameters<crate::requests::BkwDominanceToolRequest>,
    ) -> Result<Json<serde_json::Value>, McpError> {
        use polytool::stability::dominance::{
            analyze_dominance, CharacteristicPolynomial, DominanceCompiler, DominanceOptions,
        };
        use polytool::stability::dominance_wire::{
            analysis_json, characteristic_from_symbol, parse_rows,
        };
        const MAXIMUM_TEXT_BYTES: usize = 64 * 1024;
        const MAXIMUM_TERMS: usize = 200_000;
        let rows = match (&input.characteristic, &input.symbol) {
            (Some(text), None) | (None, Some(text)) if text.len() > MAXIMUM_TEXT_BYTES => {
                return Err(invalid_params("input exceeds 64 KiB"));
            }
            (Some(characteristic), None) => parse_rows(characteristic),
            (None, Some(symbol)) => parse_rows(symbol).and_then(characteristic_from_symbol),
            _ => {
                return Err(invalid_params(
                    "give exactly one of characteristic and symbol",
                ))
            }
        }
        .map_err(invalid_params)?;
        let polynomial =
            CharacteristicPolynomial::new(rows).map_err(|e| invalid_params(e.to_string()))?;
        let compiler = match input.compiler.as_deref().unwrap_or("automatic") {
            "automatic" => DominanceCompiler::Automatic,
            "radial" => DominanceCompiler::Radial,
            "first-order" => DominanceCompiler::FirstOrder,
            other => {
                return Err(invalid_params(format!(
                    "unknown compiler {other}; expected automatic, radial or first-order"
                )))
            }
        };
        let maximum_terms = input.max_terms.unwrap_or(MAXIMUM_TERMS);
        if maximum_terms == 0 || maximum_terms > MAXIMUM_TERMS {
            return Err(invalid_params("max_terms must be between 1 and 200000"));
        }
        let mut options = DominanceOptions {
            compiler,
            ..Default::default()
        };
        options.limits.maximum_terms = maximum_terms;
        let start = std::time::Instant::now();
        let expired = || {
            start.elapsed() >= std::time::Duration::from_secs(50)
                || polytool::parallel::interruption_requested()
        };
        Ok(Json(
            match analyze_dominance(&polynomial, &options, &expired) {
                Ok(analysis) => analysis_json(
                    &polynomial.to_string(),
                    &analysis,
                    input.include_smtlib.unwrap_or(false),
                ),
                Err(error) => json!({
                    "schema": polytool::stability::dominance_wire::DOMINANCE_SCHEMA,
                    "status": "resource_limit",
                    "reason": error.to_string(),
                }),
            },
        ))
    }

    #[tool(
        description = "Prove real-rootedness from exactly one of recurrence_json or oeis_id. Defaults to a compact library summary and stored report handle; detail:full restores complete evidence. select accepts JSON pointers into the report. Replay with verify_recurrence_proofs using report_id; inspect with read_report. Tries general theorems, tails, certified alternatives, catalog lifts, affine coordinates and closures. Attestations stay conditional. BKW refutation is opt-in (refute:true). Finite fits need an all-index identity; Lean replay is not attempted."
    )]
    pub fn discover_recurrence_proofs(
        &self,
        Parameters(input): Parameters<crate::requests::DiscoverRecurrenceProofsRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        crate::parallel_setting::run(input.parallel, || {
            crate::theorems::discover_proofs(&input, &self.report_store).map(Json)
        })
    }

    #[tool(
        description = "Replay a polytool.recurrence-proof-discovery.v1 report by its recorded routes: recompute every recorded theorem attempt and independently replay its exact sign certificates, re-derive the tail record, replay every equality certificate of an alternative representation, the catalog-lift certificates and every affine coordinate (its transformed record recomputed, its attempts replayed). The recorded attempts must be of exactly the criteria the current search records (recompute reports saved before a criterion was added). Rejects altered conclusions, missing attempts or substituted evidence. A valid not_proved report is not a real-rootedness proof; Rust replay is not Lean replay."
    )]
    pub fn verify_recurrence_proofs(
        &self,
        Parameters(input): Parameters<crate::requests::VerifyRecurrenceProofsRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        match (input.report_json, input.report_id) {
            (Some(text), None) => crate::theorems::verify_proofs(&text).map(Json),
            (None, Some(id)) => {
                if let Some(crate::report_cache::CacheHit {
                    report: crate::report_cache::CachedReport::RecurrenceProofDiscovery(report),
                    ..
                }) = self.report_store.cached(&id)
                {
                    return crate::theorems::verify_proof_report(&report).map(Json);
                }
                let bytes = self
                    .report_store
                    .read(&id)
                    .map_err(|e| invalid_params(e.to_string()))?;
                let text = std::str::from_utf8(&bytes)
                    .map_err(|_| invalid_params("stored report is not UTF-8"))?;
                crate::theorems::verify_stored_proofs(text).map(Json)
            }
            _ => Err(invalid_params(
                "expected exactly one of report_json or report_id",
            )),
        }
    }

    #[tool(
        description = "Read a stored report by id. Without select, returns a bounded outline (2 KiB). Select RFC 6901 pointers into full evidence; one * segment expands elements. max_bytes defaults to 8192, at most 65536. Missing handles can be restored by rerunning the deterministic computation."
    )]
    pub fn read_report(
        &self,
        Parameters(input): Parameters<crate::requests::ReadReportRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        let limit =
            crate::report_store::validate_selection(input.select.as_deref(), input.max_bytes)
                .map_err(invalid_params)?;
        let (value, length) = self
            .report_store
            .json_value(&input.report_id)
            .map_err(invalid_params)?;
        let mut response = json!({"report_id":input.report_id,"schema":value.get("schema"),"bytes":length,"truncated":false});
        let (view, truncated) = if let Some(pointers) = input.select {
            let envelope_bytes = serde_json::to_vec(&response).unwrap().len() + 16;
            if limit < envelope_bytes + 2 {
                return Err(invalid_params(
                    "max_bytes is too small to include report metadata",
                ));
            }
            let (view, truncated) = crate::report_store::selected(
                &value,
                &pointers,
                limit.saturating_sub(envelope_bytes),
            );
            response["selected"] = view;
            (None, truncated)
        } else {
            let (view, truncated) = crate::report_store::outline(&value);
            (Some(view), truncated)
        };
        if let Some(view) = view {
            response["outline"] = view;
        }
        response["truncated"] = json!(truncated);
        Ok(Json(
            response.as_object().unwrap().clone().into_iter().collect(),
        ))
    }

    #[tool(
        description = "Search for Veronese-section lifts of a sequence Q_n(y) given as a polytool.recurrence.v1 record: parents P_n(x) with a constant-coefficient recurrence and polynomial seeds such that Q_n = V_(r,j)(P_n) for all n >= n0, where V_(r,j)(P)(y) = sum_k [x^(r k + j)] P(x) y^k. A real-rooted parent with coefficients of one sign has zero or real-rooted sections (Polya frequency sequences), so a lift transfers real-rootedness. Supported input: derivative-free terms with coefficients independent of n, no (-1)^n factors, a constant or no denominator, no inhomogeneous term, order at most 12. For each modulus r = 2..max_modulus, chi(L, x^r) is factored over Q and each monic divisor G with r deg_L G <= d is kept when its norm prod_(w^r=1) G(L, w x) divides chi; seeds are solved exactly and the first d rows compared, which proves the identity for all n. Returns polytool.recurrence-veronese-lifts.v1: input_characteristic_polynomial ([i][j] = coefficient of L^i y^j, exact strings, with _text), lifts (modulus, residue, status proved_product_parent | proved_parent_route | parent_real_rootedness_open | parent_row_zero | parent_row_mixed_signs | parent_row_not_real_rooted, failing_row_index, statement, parent/section characteristic polynomials and cofactor with _text forms, parent_recurrence as a polytool.recurrence.v1 record with seeds for generate_recurrence_rows, parent_row_check), rejected_candidates (reason norm_does_not_divide | seeds_not_determined | seeds_not_polynomial | row_mismatch), skipped_moduli, exhausted_budget and tail_first_index (present when supplied rows before that index do not follow the recurrence and were dropped). proved_product_parent and proved_parent_route (an open parent proved by the shared parent provers) are proofs; the search is bounded and finding nothing proves nothing."
    )]
    pub fn find_veronese_section_lifts(
        &self,
        Parameters(input): Parameters<crate::requests::VeroneseSectionLiftsRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        use crate::limits::{
            MCP_DEFAULT_VERONESE_CANDIDATES, MCP_DEFAULT_VERONESE_PARENT_ROWS,
            MCP_MAX_VERONESE_CANDIDATES, MCP_MAX_VERONESE_PARENT_ROWS,
            MCP_MAX_VERONESE_RECURRENCE_ORDER,
        };
        use polytool::recurrence::{
            find_veronese_section_lifts, VeroneseSectionLiftOptions, MAX_VERONESE_SECTION_MODULUS,
        };
        validate_mcp_text(&input.recurrence_json, "recurrence JSON").map_err(invalid_params)?;
        let record: RecurrenceJson = RecurrenceJson::from_json_str(&input.recurrence_json)
            .map_err(|error| invalid_params(format!("failed to parse recurrence JSON: {error}")))?;
        let (recurrence, first_index, initial_rows) = record
            .to_recurrence_parts()
            .map_err(|error| invalid_params(format!("invalid recurrence JSON: {error}")))?;
        validate_recurrence_for_generation(&recurrence, &initial_rows)?;
        if recurrence.max_offset() > MCP_MAX_VERONESE_RECURRENCE_ORDER {
            return Err(invalid_params(format!(
                "recurrence order {} exceeds the MCP limit {MCP_MAX_VERONESE_RECURRENCE_ORDER} \
                 for find_veronese_section_lifts",
                recurrence.max_offset()
            )));
        }
        let bounded = |value: Option<usize>, default: usize, max: usize, name: &str| {
            let value = value.unwrap_or(default);
            if value > max {
                Err(invalid_params(format!(
                    "{name} = {value} exceeds the MCP limit {max}"
                )))
            } else {
                Ok(value)
            }
        };
        let options = VeroneseSectionLiftOptions {
            max_modulus: bounded(
                input.max_modulus,
                VeroneseSectionLiftOptions::default().max_modulus,
                MAX_VERONESE_SECTION_MODULUS,
                "max_modulus",
            )?,
            parent_rows_to_check: bounded(
                input.parent_rows,
                MCP_DEFAULT_VERONESE_PARENT_ROWS,
                MCP_MAX_VERONESE_PARENT_ROWS,
                "parent_rows",
            )?,
            max_parent_candidates: bounded(
                input.max_candidates,
                MCP_DEFAULT_VERONESE_CANDIDATES,
                MCP_MAX_VERONESE_CANDIDATES,
                "max_candidates",
            )?,
            ..Default::default()
        };
        let report = find_veronese_section_lifts(&recurrence, &initial_rows, first_index, &options)
            .map_err(invalid_params)?;
        let serde_json::Value::Object(fields) = report
            .to_json_value()
            .expect("serialize Veronese lift report")
        else {
            unreachable!("the Veronese lift report is an object")
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Certify one candidate Veronese-section lift Q_n = lambda(n) V_(r,j)(P_(n+s)) of a sequence Q_n(y) given as a polytool.recurrence.v1 record (index-dependent coefficients, derivatives on earlier rows and a denominator f(n,y) allowed; order at most 12), where V_(r,j)(P)(y) = sum_k [x^(r k + j)] P(x) y^k. The candidate gives modulus r (2..4), residue j, the parent P as a polytool.recurrence.v1 record whose denominator is free of x, an index shift s (|s| <= 4) and a gauge lambda (none, ratio lambda(n)/lambda(n-1) = a(n)/b(n) with lambda(n0), or closed a(n)/b(n)). Rows are compared exactly (a difference refutes the candidate); then e_j^T M (M the input rule) is pseudo-divided by the transported parent system phi(L~) (x -> X, D -> section derivative matrix): remainder zero gives a forward certificate w(n) e_j^T M = sum H_nu S^nu phi(L~), which with the exceptional bases (roots of w) and the identifying rows checked exactly proves the identity for all n >= n0; a nonzero remainder leaves supported_by_rows (evidence only). The parent is then proved by a periodic product P_(n+k) = c(x) P_n, a paper theorem (match_recurrence_theorems, canonical boundary), or a root-domain claim of transform_recurrence (identity, f_polynomial, reversal, inverse f-map; source real-rooted in (-inf, 0], unconditional, all indices), or matched to a caller attestation (conditional verdict). Returns polytool.recurrence-veronese-certificate.v1: candidate, identity (status certified with the replayable forward_division certificate | supported_by_rows | refuted with index), parent_proof (status proved | conditional_on_attestation | not_proved | refuted, route, attempts), verdict (proved | conditional_on_attestation | identity_certified_parent_open | identity_certified_parent_refuted | identity_supported_by_rows | identity_refuted), statement, lean_replay not_attempted, notes. Only verdict proved is a proof that every Q_n is zero or real-rooted with nonpositive roots."
    )]
    pub fn certify_veronese_section_lift(
        &self,
        Parameters(input): Parameters<crate::requests::CertifyVeroneseSectionLiftRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        use crate::limits::{
            MCP_DEFAULT_VERONESE_CHECKED_ROWS, MCP_MAX_VERONESE_ATTESTATIONS,
            MCP_MAX_VERONESE_CERTIFY_ORDER, MCP_MAX_VERONESE_CHECKED_ROWS,
        };
        use polytool::recurrence::{
            certify_veronese_section_lift, VeroneseParentAttestation, VeroneseSectionCandidate,
            VeroneseSectionCertifyOptions,
        };
        validate_mcp_text(&input.recurrence_json, "recurrence JSON").map_err(invalid_params)?;
        let record: RecurrenceJson = RecurrenceJson::from_json_str(&input.recurrence_json)
            .map_err(|error| invalid_params(format!("failed to parse recurrence JSON: {error}")))?;
        let (recurrence, first_index, initial_rows) = record
            .to_recurrence_parts()
            .map_err(|error| invalid_params(format!("invalid recurrence JSON: {error}")))?;
        validate_recurrence_for_generation(&recurrence, &initial_rows)?;
        let candidate: VeroneseSectionCandidate =
            VeroneseSectionCandidate::from_json_value(input.candidate)
                .map_err(|error| invalid_params(format!("invalid candidate: {error}")))?;
        let (parent, _, parent_rows) = candidate
            .parent
            .to_recurrence_parts()
            .map_err(|error| invalid_params(format!("invalid parent record: {error}")))?;
        validate_recurrence_for_generation(&parent, &parent_rows)?;
        for (name, order) in [
            ("input", recurrence.max_offset()),
            ("parent", parent.max_offset()),
        ] {
            if order > MCP_MAX_VERONESE_CERTIFY_ORDER {
                return Err(invalid_params(format!(
                    "{name} recurrence order {order} exceeds the MCP limit \
                     {MCP_MAX_VERONESE_CERTIFY_ORDER} for certify_veronese_section_lift"
                )));
            }
        }
        let attestations = input.attestations.unwrap_or_default();
        if attestations.len() > MCP_MAX_VERONESE_ATTESTATIONS {
            return Err(invalid_params(format!(
                "{} attestations exceed the MCP limit {MCP_MAX_VERONESE_ATTESTATIONS}",
                attestations.len()
            )));
        }
        let attestations = attestations
            .into_iter()
            .map(|value| {
                let attestation: VeroneseParentAttestation =
                    VeroneseParentAttestation::from_json_value(value)
                        .map_err(|error| invalid_params(format!("invalid attestation: {error}")))?;
                let (rule, _, rows) =
                    attestation
                        .recurrence
                        .to_recurrence_parts()
                        .map_err(|error| {
                            invalid_params(format!("invalid attestation record: {error}"))
                        })?;
                validate_recurrence_for_generation(&rule, &rows)?;
                Ok(attestation)
            })
            .collect::<Result<Vec<_>, McpError>>()?;
        let checked_rows = input
            .checked_rows
            .unwrap_or(MCP_DEFAULT_VERONESE_CHECKED_ROWS);
        if checked_rows > MCP_MAX_VERONESE_CHECKED_ROWS {
            return Err(invalid_params(format!(
                "checked_rows = {checked_rows} exceeds the MCP limit {MCP_MAX_VERONESE_CHECKED_ROWS}"
            )));
        }
        let options = VeroneseSectionCertifyOptions {
            checked_rows,
            attestations,
            try_root_domain: input.try_root_domain.unwrap_or(true),
            ..Default::default()
        };
        let certification = certify_veronese_section_lift(
            &recurrence,
            &initial_rows,
            first_index,
            &candidate,
            &options,
        )
        .map_err(invalid_params)?;
        let serde_json::Value::Object(fields) = certification
            .to_json_value()
            .expect("serialize Veronese certification")
        else {
            unreachable!("the Veronese certification is an object")
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(description = "Compute the exact resultant of two polynomials.")]
    pub fn resultant(
        &self,
        Parameters(input): Parameters<BigIntPolynomialPairRequest>,
    ) -> Result<Json<ResultantResponse>, McpError> {
        let p = normalize_bigint_polynomial(parse_required_bigint_polynomial(&input.p, "p")?);
        let q = normalize_bigint_polynomial(parse_required_bigint_polynomial(&input.q, "q")?);
        let resultant =
            polytool::resultant_bigint_coeffs(&p.coefficients, &q.coefficients).to_string();
        Ok(Json(ResultantResponse {
            p: p.display,
            q: q.display,
            resultant,
        }))
    }

    #[tool(description = "Compute exact discriminants for one or more polynomials.")]
    pub fn discriminant(
        &self,
        Parameters(input): Parameters<BigIntPolynomialBatchInput>,
    ) -> Result<Json<DiscriminantResponse>, McpError> {
        let batch = parse_bigint_batch(&input)?;
        let items = batch
            .into_iter()
            .enumerate()
            .map(|(index, item)| match item {
                Ok(polynomial) => DiscriminantItem {
                    index,
                    ok: true,
                    error: None,
                    discriminant: Some(
                        polytool::discriminant_bigint_coeffs(&polynomial.coefficients).to_string(),
                    ),
                    polynomial: Some(polynomial.display),
                },
                Err(error) => DiscriminantItem {
                    index,
                    ok: false,
                    error: Some(error),
                    polynomial: None,
                    discriminant: None,
                },
            })
            .collect();
        Ok(Json(DiscriminantResponse { items }))
    }

    #[tool(
        description = "Convert h*-vectors to Ehrhart polynomials or Ehrhart polynomials to h*-vectors."
    )]
    pub fn ehrhart_hstar(
        &self,
        Parameters(input): Parameters<EhrhartHstarRequest>,
    ) -> Result<Json<EhrhartHstarResponse>, McpError> {
        match input.mode {
            EhrhartHstarMode::HstarToEhrhart => {
                let hstar_input = input
                    .hstar
                    .ok_or_else(|| invalid_params("`hstar` is required for hstar_to_ehrhart"))?;
                let hstar = parse_bigint_coefficients(&hstar_input)?;
                let ehrhart = hstar_to_ehrhart_bigint_coeffs(&hstar)
                    .into_iter()
                    .map(format_rational)
                    .collect();
                Ok(Json(EhrhartHstarResponse {
                    mode: EhrhartHstarMode::HstarToEhrhart,
                    hstar: Some(bigint_strings(&hstar)),
                    ehrhart_coefficients: Some(ehrhart),
                }))
            }
            EhrhartHstarMode::EhrhartToHstar => {
                let hstar = match (
                    input.ehrhart_coefficients,
                    input.numerator_coefficients,
                    input.denominator,
                ) {
                    (Some(coefficients), None, None) => {
                        if coefficients.len() > MCP_MAX_COEFFICIENTS_PER_POLYNOMIAL {
                            return Err(invalid_params(format!(
                                "Ehrhart polynomial has {} coefficients; the MCP limit is {MCP_MAX_COEFFICIENTS_PER_POLYNOMIAL}",
                                coefficients.len()
                            )));
                        }
                        for coefficient in &coefficients {
                            if coefficient.len() > MCP_MAX_COEFFICIENT_TEXT_BYTES {
                                return Err(invalid_params(format!(
                                    "Ehrhart coefficient is {} bytes; the MCP limit is {MCP_MAX_COEFFICIENT_TEXT_BYTES}",
                                    coefficient.len()
                                )));
                            }
                        }
                        let coefficients: Result<Vec<_>, _> =
                            coefficients.iter().map(|c| parse_rational(c)).collect();
                        ehrhart_to_hstar_bigint(&coefficients.map_err(invalid_params)?)
                            .map_err(|error| invalid_params(error.to_string()))?
                    }
                    (None, Some(numerator_coefficients), Some(denominator)) => {
                        let numerator_coefficients =
                            parse_bigint_coefficients(&numerator_coefficients)?;
                        let denominator =
                            parse_bigint_coefficient(&denominator).map_err(invalid_params)?;
                        if denominator == BigInt::from(0) {
                            return Err(invalid_params("`denominator` must be nonzero"));
                        }
                        let coefficients = numerator_coefficients
                            .into_iter()
                            .map(|numerator| BigRational::new(numerator, denominator.clone()))
                            .collect::<Vec<_>>();
                        ehrhart_to_hstar_bigint(&coefficients)
                            .map_err(|error| invalid_params(error.to_string()))?
                    }
                    _ => {
                        return Err(invalid_params(
                            "for ehrhart_to_hstar, provide either `ehrhart_coefficients` or both `numerator_coefficients` and `denominator`",
                        ));
                    }
                };
                Ok(Json(EhrhartHstarResponse {
                    mode: EhrhartHstarMode::EhrhartToHstar,
                    hstar: Some(bigint_strings(&hstar)),
                    ehrhart_coefficients: None,
                }))
            }
        }
    }

    #[tool(
        description = "Profile or check a cyclic sieving polynomial for one cyclic group order using exact cyclotomic arithmetic."
    )]
    pub fn cyclic_sieving(
        &self,
        Parameters(input): Parameters<CyclicSievingRequest>,
    ) -> Result<Json<CyclicSievingResponse>, McpError> {
        if input.order == 0 {
            return Err(invalid_params("`order` must be positive"));
        }
        if input.order > MCP_MAX_CYCLIC_ORDER {
            return Err(invalid_params(format!(
                "`order` {} exceeds the MCP limit {MCP_MAX_CYCLIC_ORDER}",
                input.order
            )));
        }
        if input.fixed_counts.is_some() && input.orbit_sizes.is_some() {
            return Err(invalid_params(
                "`fixed_counts` and `orbit_sizes` are alternatives; give only one",
            ));
        }
        if input
            .orbit_sizes
            .as_ref()
            .is_some_and(|sizes| sizes.len() > MCP_MAX_TOTAL_COEFFICIENTS)
        {
            return Err(invalid_params(format!(
                "`orbit_sizes` may have at most {MCP_MAX_TOTAL_COEFFICIENTS} entries"
            )));
        }
        let polynomial = normalize_bigint_polynomial(parse_required_bigint_polynomial(
            &input.polynomial,
            "polynomial",
        )?);
        let orbit_sizes_check = input
            .orbit_sizes
            .as_ref()
            .map(|sizes| {
                check_cyclic_sieving_orbit_sizes(&polynomial.coefficients, input.order, sizes)
            })
            .transpose()
            .map_err(|error| invalid_params(error.to_string()))?;
        let fixed_counts = match &orbit_sizes_check {
            Some(check) => Some(check.actual_fixed_points.clone()),
            None => input
                .fixed_counts
                .as_ref()
                .map(|counts| parse_bigint_coefficients(counts))
                .transpose()?,
        };
        let report = cyclic_sieving_report_bigint(
            &polynomial.coefficients,
            input.order,
            fixed_counts.as_deref(),
        )
        .map_err(|error| invalid_params(error.to_string()))?;
        let decomposition =
            cyclic_sieving_orbit_decomposition_bigint(&polynomial.coefficients, input.order)
                .map_err(|error| invalid_params(error.to_string()))?;
        Ok(Json(CyclicSievingResponse {
            report: cyclic_sieving_report_item(&report),
            orbit_decomposition: orbit_decomposition_item(&decomposition),
            orbit_sizes_check: orbit_sizes_check.as_ref().map(orbit_sizes_check_item),
        }))
    }

    #[tool(
        description = "Check bicyclic sieving for G = C_n1 x C_n2 and f(q,t) given as a coefficient matrix (matrix[i][j] = coeff of q^i t^j). Reduces modulo (q^n1-1, t^n2-1), evaluates exactly at all (zeta_n1^d1, zeta_n2^d2), reports integrality, and, when c_(j1,j2)=c_(gcd(j1,n1),gcd(j2,n2)), the coordinates in the product basis h_r1(q)h_r2(t) (not orbit counts; may be negative: 1+qt gives 1,-1,-1,2). With fixed_table (n1 x n2 table of fix(g1^d1 g2^d2)) it checks the CSP equalities."
    )]
    pub fn bicyclic_sieving(
        &self,
        Parameters(input): Parameters<BicyclicSievingRequest>,
    ) -> Result<Json<BicyclicSievingResponse>, McpError> {
        if input.order1 == 0 || input.order2 == 0 {
            return Err(invalid_params("`order1` and `order2` must be positive"));
        }
        let matrix = parse_bigint_matrix(&input.matrix, "matrix")?;
        let table = input
            .fixed_table
            .as_ref()
            .map(|table| parse_bigint_matrix(table, "fixed_table"))
            .transpose()?;
        let report =
            bicyclic_sieving_report_bigint(&matrix, input.order1, input.order2, table.as_deref())
                .map_err(|error| invalid_params(error.to_string()))?;
        Ok(Json(BicyclicSievingResponse {
            order1: report.order1,
            order2: report.order2,
            reduced_matrix: bigint_matrix_strings(&report.reduced_matrix),
            evaluations: report
                .evaluations
                .iter()
                .map(|row| {
                    row.iter()
                        .map(|cell| cell.as_ref().map(ToString::to_string))
                        .collect()
                })
                .collect(),
            integral: report.integral,
            natural_coefficients: report.natural_coefficients,
            divisors1: report.divisors1.clone(),
            divisors2: report.divisors2.clone(),
            product_basis_form: report.product_basis_form,
            product_coordinates: report
                .product_coordinates
                .as_deref()
                .map(bigint_matrix_strings),
            product_formula_evaluations: report
                .product_formula_evaluations
                .as_deref()
                .map(bigint_matrix_strings),
            fixed_table: report.fixed_table.as_deref().map(bigint_matrix_strings),
            mismatches: report.mismatches.iter().map(|&(a, b)| [a, b]).collect(),
            holds: report.holds,
        }))
    }

    #[tool(
        description = "For a polynomial sequence P_n(q), profile candidate cyclic sieving group orders n-2,n-1,n,n+1,n+2,n+3 by default."
    )]
    pub fn cyclic_sieving_sequence(
        &self,
        Parameters(input): Parameters<CyclicSievingSequenceRequest>,
    ) -> Result<Json<CyclicSievingSequenceResponse>, McpError> {
        let first_index = input.first_index.unwrap_or(0);
        let offsets = input.offsets.unwrap_or_else(|| vec![-2, -1, 0, 1, 2, 3]);
        if offsets.is_empty() {
            return Err(invalid_params("`offsets` may not be empty"));
        }
        let batch = parse_bigint_batch(&BigIntPolynomialBatchInput {
            polynomials: input.polynomials,
            text: input.text,
        })?;
        let mut polynomials = Vec::new();
        for (index, item) in batch.into_iter().enumerate() {
            match item {
                Ok(polynomial) => polynomials.push(polynomial.coefficients),
                Err(error) => {
                    return Err(invalid_params(format!("polynomial {index}: {error}")));
                }
            }
        }
        let mut fixed_counts = BTreeMap::new();
        for item in input.fixed_counts.unwrap_or_default() {
            if item.order == 0 {
                return Err(invalid_params("fixed-count order must be positive"));
            }
            let counts = parse_bigint_coefficients(&item.counts)?;
            if counts.len() != item.order {
                return Err(invalid_params(format!(
                    "fixed counts for index {} order {}: expected {} counts, got {}",
                    item.index,
                    item.order,
                    item.order,
                    counts.len()
                )));
            }
            fixed_counts.insert((item.index, item.order), counts);
        }
        // Bound every candidate order `first_index + row + offset` like the
        // single-order tool, before any index arithmetic can overflow.
        for row in 0..polynomials.len() as i128 {
            let index = first_index as i128 + row;
            if index > isize::MAX as i128 {
                return Err(invalid_params(
                    "`first_index` plus the polynomial position overflows",
                ));
            }
            for &offset in &offsets {
                let order = index + offset as i128;
                if order > MCP_MAX_CYCLIC_ORDER as i128 {
                    return Err(invalid_params(format!(
                        "candidate order {order} (index {index} plus offset {offset}) exceeds \
                         the MCP limit {MCP_MAX_CYCLIC_ORDER}"
                    )));
                }
            }
        }
        let reports = cyclic_sieving_sequence_reports_bigint(
            &polynomials,
            first_index,
            &offsets,
            &fixed_counts,
        )
        .map_err(|error| invalid_params(error.to_string()))?;
        Ok(Json(CyclicSievingSequenceResponse {
            first_index,
            offsets,
            items: reports.iter().map(cyclic_sequence_item_response).collect(),
        }))
    }

    #[tool(
        description = "Analyze symmetric decomposition, R-transform, interlacing checks, and magic-basis coordinates."
    )]
    pub fn analyze_decomposition(
        &self,
        Parameters(input): Parameters<BigIntPolynomialBatchInput>,
    ) -> Result<Json<DecompositionResponse>, McpError> {
        let batch = parse_bigint_batch(&input)?;
        let items = batch
            .into_iter()
            .enumerate()
            .map(|(index, item)| match item {
                Ok(polynomial) => {
                    match analyze_symmetric_decomposition_bigint(&polynomial.coefficients) {
                        Ok(analysis) => {
                            let partial_sum_checks = analysis
                                .magic
                                .left_partial_sums
                                .iter()
                                .zip(analysis.magic.right_partial_sums.iter())
                                .map(|(left, right)| left <= right)
                                .collect();
                            DecompositionItem {
                                index,
                                ok: true,
                                report: Some(DecompositionReport {
                                    polynomial: polynomial.display,
                                    reciprocal: displayed(&analysis.reciprocal),
                                    a: displayed(&analysis.a),
                                    b: displayed(&analysis.b),
                                    a_real_rooted: analysis.a_real_rooted,
                                    b_real_rooted: analysis.b_real_rooted,
                                    b_interlaces_a: analysis.b_interlaces_a,
                                    reciprocal_interlaces_input: analysis
                                        .reciprocal_interlaces_input,
                                    alternatingly_increasing: analysis.alternatingly_increasing,
                                    f_polynomial: displayed(&analysis.f_polynomial),
                                    r_transform_of_f: displayed(&analysis.r_transform_of_f),
                                    r_a: displayed(&analysis.r_a),
                                    r_b: displayed(&analysis.r_b),
                                    r_interlaces_f: analysis.r_interlaces_f,
                                    magic: MagicBasisReport {
                                        coordinates: analysis
                                            .magic
                                            .coordinates
                                            .iter()
                                            .map(ToString::to_string)
                                            .collect(),
                                        left_partial_sums: analysis
                                            .magic
                                            .left_partial_sums
                                            .iter()
                                            .map(ToString::to_string)
                                            .collect(),
                                        right_partial_sums: analysis
                                            .magic
                                            .right_partial_sums
                                            .iter()
                                            .map(ToString::to_string)
                                            .collect(),
                                        partial_sum_checks,
                                        all_nonnegative: analysis.magic.all_nonnegative,
                                        left_leq_right: analysis.magic.left_leq_right,
                                    },
                                }),
                                error: None,
                            }
                        }
                        Err(error) => DecompositionItem {
                            index,
                            ok: false,
                            report: None,
                            error: Some(error.to_string()),
                        },
                    }
                }
                Err(error) => DecompositionItem {
                    index,
                    ok: false,
                    report: None,
                    error: Some(error),
                },
            })
            .collect();
        Ok(Json(DecompositionResponse { items }))
    }

    #[tool(
        description = "List bundled OEIS families, filtered by query (id/name substring), status or layout. Pages default to 50 (limit at most 1000); use next_offset for the next page. Default fields: id, name, status; fields:[\"*\"] restores all metadata."
    )]
    pub fn list_oeis_sequences(
        &self,
        Parameters(input): Parameters<ListOeisSequencesRequest>,
    ) -> Result<Json<ListOeisSequencesResponse>, McpError> {
        let include_experimental = input.include_experimental.unwrap_or(false);
        let limit = input.limit.unwrap_or(50);
        if limit == 0 || limit > 1000 {
            return Err(invalid_params("limit must be between 1 and 1000"));
        }
        let offset = input.offset.unwrap_or(0);
        let fields = input
            .fields
            .unwrap_or_else(|| vec!["id".into(), "name".into(), "status".into()]);
        const FIELDS: &[&str] = &[
            "id",
            "name",
            "status",
            "layout",
            "first_row",
            "first_index",
            "flattened_offset",
            "bfile_available",
            "source_rows",
            "verification_rows",
        ];
        if fields.is_empty()
            || fields
                .iter()
                .any(|s| s != "*" && !FIELDS.contains(&s.as_str()))
        {
            return Err(invalid_params(
                "fields must contain catalog metadata names or *",
            ));
        }
        let query = input.query.as_deref().unwrap_or("").to_lowercase();
        validate_mcp_text(&query, "catalog query").map_err(invalid_params)?;
        if input
            .status
            .as_ref()
            .is_some_and(|s| !["verified", "validated", "experimental"].contains(&s.as_str()))
        {
            return Err(invalid_params("unknown catalog status"));
        }
        if input
            .layout
            .as_ref()
            .is_some_and(|s| !["regular_triangle", "table"].contains(&s.as_str()))
        {
            return Err(invalid_params("unknown catalog layout"));
        }
        let sequences = polytool::oeis::catalog()
            .iter()
            .filter(|entry| {
                include_experimental
                    || entry.status != polytool::oeis::OeisSequenceStatus::Experimental
            })
            .filter(|entry| {
                query.is_empty()
                    || entry.id.to_lowercase().contains(&query)
                    || entry.name.to_lowercase().contains(&query)
            })
            .map(oeis_sequence_summary)
            .filter(|entry| {
                input.status.as_ref().is_none_or(|s| &entry.status == s)
                    && input.layout.as_ref().is_none_or(|s| &entry.layout == s)
            })
            .collect::<Vec<_>>();
        let total = sequences.len();
        let sequences = sequences
            .into_iter()
            .skip(offset)
            .take(limit)
            .map(|entry| {
                let value = serde_json::to_value(entry).unwrap();
                value
                    .as_object()
                    .unwrap()
                    .iter()
                    .filter(|(key, _)| fields.iter().any(|s| s == "*" || s == *key))
                    .map(|(k, v)| (k.clone(), v.clone()))
                    .collect()
            })
            .collect::<Vec<_>>();
        let end = offset.saturating_add(sequences.len());
        Ok(Json(ListOeisSequencesResponse {
            count: sequences.len(),
            sequences,
            total,
            next_offset: (end < total).then_some(end),
        }))
    }

    #[tool(
        description = "Get metadata and the complete recurrence_json record for one bundled OEIS family. Generated Mathematica, Python and Sage code is omitted by default; include_code:true restores it. For a proof alone, pass oeis_id directly to discover_recurrence_proofs."
    )]
    pub fn get_oeis_sequence(
        &self,
        Parameters(input): Parameters<GetOeisSequenceRequest>,
    ) -> Result<Json<GetOeisSequenceResponse>, McpError> {
        let entry = polytool::oeis::by_id(&input.id).ok_or_else(|| {
            invalid_params(format!("unknown bundled OEIS sequence: {}", input.id))
        })?;
        let (recurrence, initial_rows, first_index) = entry
            .recurrence_export_parts()
            .map_err(|error| invalid_params(error.to_string()))?;
        let include_code = input.include_code.unwrap_or(false);
        let record = crate::theorems::catalog_record(&input.id)?;
        Ok(Json(GetOeisSequenceResponse {
            sequence: oeis_sequence_summary(entry),
            recurrence: recurrence.to_string(),
            latex: recurrence.to_latex(),
            mathematica: include_code.then(|| {
                recurrence.to_mathematica_definition_rational_indexed(&initial_rows, first_index)
            }),
            sage: include_code.then(|| {
                recurrence.to_sage_definition_rational_indexed(&initial_rows, first_index)
            }),
            python: include_code.then(|| {
                recurrence.to_python_definition_rational_indexed(&initial_rows, first_index)
            }),
            recurrence_json: record.to_json_string().unwrap(),
        }))
    }

    #[tool(
        description = "Generate exact polynomial coefficient rows for one bundled recurrence-backed OEIS family."
    )]
    pub fn generate_oeis_rows(
        &self,
        Parameters(input): Parameters<GenerateOeisRowsRequest>,
    ) -> Result<Json<GenerateOeisRowsResponse>, McpError> {
        if input.count > MCP_MAX_RECURRENCE_ROWS {
            return Err(invalid_params(format!(
                "count must be at most {MCP_MAX_RECURRENCE_ROWS} for MCP generation"
            )));
        }
        let entry = polytool::oeis::by_id(&input.id).ok_or_else(|| {
            invalid_params(format!("unknown bundled OEIS sequence: {}", input.id))
        })?;
        if entry.status == polytool::oeis::OeisSequenceStatus::Experimental
            && !input.include_experimental.unwrap_or(false)
        {
            return Err(invalid_params(format!(
                "{} is experimental; set include_experimental to true",
                entry.id
            )));
        }
        let first_row = input.from_index.unwrap_or(entry.first_row);
        // Rows before `from_index` are generated too, so the MCP row limit
        // bounds the skipped rows plus the returned ones.
        let skipped_rows = i128::from(first_row) - i128::from(entry.first_row);
        if skipped_rows < 0 {
            return Err(invalid_params(format!(
                "from_index {first_row} is before the first index {} of {}",
                entry.first_row, entry.id
            )));
        }
        if skipped_rows + input.count as i128 > MCP_MAX_RECURRENCE_ROWS as i128 {
            return Err(invalid_params(format!(
                "from_index {first_row} with count {} needs {} generated rows of {}; \
                 MCP generation covers the first {MCP_MAX_RECURRENCE_ROWS} rows \
                 (from_index + count <= {})",
                input.count,
                skipped_rows + input.count as i128,
                entry.id,
                i128::from(entry.first_row) + MCP_MAX_RECURRENCE_ROWS as i128,
            )));
        }
        let generated = entry
            .generate_rows_from(first_row, input.count)
            .map_err(|error| invalid_params(error.to_string()))?;
        let rows = generated
            .into_iter()
            .enumerate()
            .map(|(offset, coefficients)| {
                let offset = i64::try_from(offset)
                    .map_err(|_| invalid_params("OEIS row offset does not fit in i64"))?;
                let n = first_row
                    .checked_add(offset)
                    .ok_or_else(|| invalid_params("OEIS row index overflow"))?;
                Ok(OeisPolynomialRow {
                    n,
                    polynomial: format_poly_bigint_coeffs(&coefficients),
                    coefficients: coefficients.iter().map(ToString::to_string).collect(),
                })
            })
            .collect::<Result<Vec<_>, McpError>>()?;
        Ok(Json(GenerateOeisRowsResponse {
            id: entry.id.to_string(),
            first_row,
            first_index: first_row,
            row_count: rows.len(),
            rows,
        }))
    }

    #[tool(description = "Generate standard polynomial sequences.")]
    pub fn generate_sequence(
        &self,
        Parameters(input): Parameters<GenerateSequenceRequest>,
    ) -> Result<Json<GenerateSequenceResponse>, McpError> {
        if input.max_n > MCP_MAX_SEQUENCE_N {
            return Err(invalid_params(format!(
                "max_n must be at most {MCP_MAX_SEQUENCE_N} for MCP sequence generation"
            )));
        }
        let polynomials = generated_sequence_polynomials_bigint(&input.sequence, input.max_n)
            .into_iter()
            .map(|coefficients| normalize_bigint_polynomial(coefficients).display)
            .collect();

        Ok(Json(GenerateSequenceResponse {
            sequence: input.sequence,
            max_n: input.max_n,
            polynomials,
        }))
    }

    #[tool(
        description = "Decide exactly whether the coefficient triangle r_{n,k} = [t^k] P_n of monic rows P_0 (or P_1), P_1, ... with deg P_n = n (or given `matrix` rows, square lower-triangular or triangular) is lower-unitriangular and totally nonnegative (TNN). On success returns the canonical planar network weights lambda[n][k] (vertical edge (n+1,k) -> (n,k)) and whether the network's path matrix re-evaluates to the input; on failure the reason (shape, negative entry, or an explicit negative minor with zero-based rows/cols and exact value). With chain=true also returns the chain polynomials p_0 = 1, p_n = t sum_{k<n} r_{n,k} p_k with checks of real-rootedness in [-1,0] and consecutive interlacing (Branden--Saud Maia Leite, arXiv:2412.06595, Thm 3.7: these hold when the matrix is TNN). Guardrail: TNN of the matrix does NOT make the row polynomials real-rooted ([[1,0,0],[1,1,0],[1,1,1]] is TNN with row 1+t+t^2)."
    )]
    pub fn check_tnn_network(
        &self,
        Parameters(input): Parameters<TotallyNonnegativeNetworkRequest>,
    ) -> Result<Json<TotallyNonnegativeNetworkResponse>, McpError> {
        Ok(Json(tnn_network_response(&input)?))
    }

    #[tool(
        description = "Search exactly for a planar strip digraph (edges from column x to x+1 depending only on the height, monotone targets) whose path counts from (0,0) to (n,k) are the coefficients [t^k] P_n of the input rows (P_1, P_2, ... with P_0 = 1 implicit, or first_index=0; the old name first_row_index is accepted). Bounds: max_target_span, weights (rational|integer), max_search_nodes, max_integer_search_nodes. Verdict: certified (digraph re-verified against every row), impossible_within_bounds (exact), or inconclusive (budget exhausted). Guardrail: a certificate proves that the coefficient matrix of P_0..P_N is TNN (Lindstrom--Gessel--Viennot), NOT that the rows are real-rooted or PF ([1+t, 1+t+t^2] is certified); it covers only the supplied prefix."
    )]
    pub fn recognize_brenti_strip_digraph(
        &self,
        Parameters(input): Parameters<BrentiRecognitionRequest>,
    ) -> Result<Json<BrentiRecognitionResponse>, McpError> {
        Ok(Json(brenti_recognition_response(&input)?))
    }

    #[tool(
        description = "Search exactly for a planar network on {0..N} x Z that is invariant under height shifts (steps (length, rise, weight) into each column n stand for the edges (n-length, y) -> (n, y+rise) at every height y, so P_n = sum weight * t^rise * P_(n-length), P_0 = 1) whose rows are the input polynomials (P_1, P_2, ... or first_index=0; the old name first_row_index is accepted). Valid networks have primitive steps and no crossing edges; then the Toeplitz matrix of every row is a path matrix of fully compatible sources and sinks, hence TNN (Lindstrom--Gessel--Viennot, Brenti 1995), so every supplied row is a Polya frequency sequence: real-rooted with nonpositive zeros. Bounds: max_step_length, max_rise, weights (rational|integer), max_search_nodes, max_integer_search_nodes. Verdict: certified (re-verified: planarity, rows, rebuilt Toeplitz windows), impossible_within_bounds (exact; a non-real-rooted row rules out every network), or inconclusive. Guardrail: certifies PF rows, NOT TNN of the coefficient matrix (that is check_tnn_network / recognize_brenti_strip_digraph); covers only the supplied rows."
    )]
    pub fn recognize_pf_network(
        &self,
        Parameters(input): Parameters<crate::requests::PfNetworkRequest>,
    ) -> Result<Json<crate::responses::PfNetworkResponse>, McpError> {
        Ok(Json(pf_network_response(&input)?))
    }

    #[tool(
        description = "Chen--Fu--Ruan (arXiv:2512.08369) certificate for a triangle: rows P_0 (or P_1), P_1, ... with deg P_n = n form a lower-triangular A with nonzero diagonal; compute exactly the leading block Q_N of its left production matrix Q = A (1 + A^{-1}) (a_{n,0} = q_{n,0}, a_{n,k} = sum_{i=k..n} q_{n,i} a_{i-1,k-1}) and decide whether Q_N is TNN. If so (certificate re-verified: regeneration, TNN, unified-network Toeplitz windows), rows P_0..P_N are Polya frequency sequences (real-rooted, nonpositive zeros) and A_N and its reversal are TNN; an explicit planar network Q_N = L D is returned. Otherwise returns the failure and a negative minor when found. Guardrail: sufficient, not necessary (Eulerian rows are real-rooted, yet q_{4,2} = -5); covers only the supplied rows."
    )]
    pub fn check_left_production_matrix(
        &self,
        Parameters(input): Parameters<crate::requests::LeftProductionRequest>,
    ) -> Result<Json<crate::responses::LeftProductionResponse>, McpError> {
        Ok(Json(left_production_response(&input)?))
    }

    #[tool(
        description = "Bounded queue search over equivalent representations of one polynomial sequence. request: {source_recurrence (polytool.recurrence.v1 with seeds and first_index) | oeis_id | rows (exploratory fits only), row_origin, row_count (default 12), transformations: [registry maps as in transform_recurrence / transform_recurrence_implicit: multiply_power, divide_power, reversal, affine, mobius, f_polynomial, gamma, symmetric_decomposition, diagonal, derivative_antecedent, and the lossy derivative {order} whose lost coefficients are recorded as lost_data], search (fit bounds, default max_rec_len 2, max_var_deg 2, max_idx_deg 1, max_diff_deg 1, try_denominator true, max_candidates 2000), fits (default true), certified_spaces (default true: complete spaces after factorial diagonal maps), space_shapes, root_domain (optional, attached to coordinate-change steps), limits {max_depth 2, max_representations 16, max_steps 160, max_sources_per_edge 2, max_space_shapes 16, ...}}. Each representation applies every allowed map, deduplicates maps by certified equality of normal forms (never by matching rows), reconstructs the source exactly, transports its certified relations (replayable polytool.recurrence-transform.v1 / polytool.recurrence-implicit.v1 steps), certifies complete spaces, fits the new coordinates, and feeds certified relations to later steps (implicit-only relations through diagonal, derivative_antecedent and derivative maps as implicit_relation steps; for the lossy map the parent's description is assessed with and without the lost data). Returns polytool.recurrence-representation-search.v1: representations with ranked descriptions labelled finite_fit, certified_annihilating_relation or equivalent_generating_description (with seeds, conditions and a uniqueness assessment), edges (new_representation, duplicate_map, rejected, skipped_budget), a global ranking (shift length, derivative order, coefficient degree, index degree, components, reconstruction cost), budget events and status complete | budget_exhausted. Vector representations (after symmetric_decomposition) are expanded as well: scalar bijective maps act componentwise (a degree schedule acts on b at d_n - 1), certified vector systems are transported exactly through Möbius-class maps (steps[k].vector_transport), states are fitted by first-order vector systems (kind vector_fit), and vector descriptions carry vector_assessment (uniqueness). certified_spaces also covers Möbius-class maps, polynomial diagonal weights and derivative maps (implicit_spaces, polytool.recurrence-implicit-search.v1). A rank-two gamma transport is a transported_gamma_system description (even part and odd companion), certified only where the symmetry of the rows is certified."
    )]
    pub fn search_recurrence_representations(
        &self,
        Parameters(input): Parameters<RecurrenceRepresentationSearchToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "representation-search request")
            .map_err(invalid_params)?;
        let request: polytool::recurrence::RepresentationSearchRequest =
            polytool::recurrence::RepresentationSearchRequest::from_json_value(input.request)
                .map_err(|e| invalid_params(e.to_string()))?;
        request
            .limits
            .check_ceiling(&polytool::recurrence::RepresentationSearchLimits::service_ceiling())
            .map_err(invalid_params)?;
        let report =
            polytool::recurrence::search_representations(&request).map_err(invalid_params)?;
        let serde_json::Value::Object(fields) = report
            .to_json_value()
            .expect("serialize representation search")
        else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Replay a polytool.recurrence-representation-search.v1 report from search_recurrence_representations: rerun the search from its embedded request and require equality, replay every embedded transform/implicit step and complete-space certificate with its own verifier, check that each step's defining rule is a certified description of its parent, re-derive every representation from the original source rows (map and exact inverse), and re-check every description on its rows."
    )]
    pub fn verify_recurrence_representation_search(
        &self,
        Parameters(input): Parameters<VerifyRecurrenceRepresentationSearchToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.report.to_string(), "representation-search report")
            .map_err(invalid_params)?;
        let report: polytool::recurrence::RepresentationSearchReport =
            polytool::recurrence::RepresentationSearchReport::from_json_value(input.report)
                .map_err(|e| invalid_params(e.to_string()))?;
        report
            .request
            .limits
            .check_ceiling(&polytool::recurrence::RepresentationSearchLimits::service_ceiling())
            .map_err(invalid_params)?;
        polytool::recurrence::verify_representation_search(&report).map_err(invalid_params)?;
        Ok(Json(BTreeMap::from([
            ("verified".into(), json!(true)),
            ("status".into(), json!(report.status)),
            (
                "representations".into(),
                json!(report.representations.len()),
            ),
        ])))
    }

    #[tool(
        description = "List EVERY real-rooted integer polynomial p(x) = a_0 x^n + a_1 x^(n-1) + ... + a_n of degree n whose first t leading coefficients are prescribed (3 <= t <= n + 1, a_0 != 0 of either sign); reducible polynomials and repeated roots are included. Exact Greaves--Syatriadi derivative-tower search (arXiv:2504.09241) with certified endpoints; no floating point. Arguments: degree (2..=32), leading_coefficients_descending (a_0, a_1, ..., a_(t-1) in DESCENDING order; integers or exact decimal strings of at most 256 bits; alias leading_desc), and optional budgets max_results (default 500, maximum 2000), max_nodes (default 5000, maximum 25000), max_coefficient_bits (default 1024, maximum 2048); a larger value is rejected. Returns the fields of `polytool enumerate-real-rooted --json`: polynomials as ASCENDING exact integer strings c_0..c_n (c_k = a_(n-k)) sorted lexicographically by (a_t, ..., a_n), count, status complete (the full set, possibly empty) or resource_limit (an initial segment of the full sorted set; limit_reached names max_nodes, max_results or max_coefficient_bits), the applied limits, and deterministic search stats. A complete enumeration is a certified finite computation for that one prefix, not a statement about a family; with only two prescribed coefficients the set can be infinite, which is why t >= 3 is required."
    )]
    pub fn enumerate_real_rooted(
        &self,
        Parameters(input): Parameters<crate::requests::EnumerateRealRootedRequest>,
    ) -> Result<Json<crate::responses::EnumerateRealRootedResponse>, McpError> {
        Ok(Json(crate::enumeration::enumerate_real_rooted_response(
            &input,
        )?))
    }

    #[tool(
        description = "Search implicit differential relations sum c(n,x) D^j Q[n+i] = 0 (derivatives on any row, the newest included) directly from exact rows. request: {source_recurrence (polytool.recurrence.v1 with seeds) | oeis_id | rows + row_origin (finite fits only), row_count (default 12), transformation (optional scalar registry map Q = T(P), e.g. diagonal factorial_power, derivative_antecedent, or the lossy {kind: derivative, order: m}), domain_start, supports: [{role: successor | implicit_successor | row_equation, max_shift, derivative_order, index_degree, variable_degree}] (default implicit_successor (1,1,1,1) and row_equation (0,2,1,1)), conditions (default true), condition_index_degree (default 1), limits (complete-space limits)}. Each support is one exact kernel with a rank certificate. With a constant-index monic pure-lag source and the identity, factorial_power or derivative map a finite theorem makes the kernel the complete space of all-index relations (certified_complete_space); otherwise representatives are finite_fit, or certified_by_division when M o T = sum H_nu S^nu L for the defining rule L. Empty leader projections are absent_in_support (rows_only_obstruction). Exceptional indices of a leader trigger a coefficient-condition search (complete under the same source by a truncation theorem). Returns polytool.recurrence-implicit-search.v1 with representatives (role, evidence, generating description and assessment: equivalent_description, certified_consequence, finite_evidence). Further finite theorems: Möbius-class maps (multiply_power, divide_power, affine; reversal, mobius, f_polynomial with an unbounded schedule) need k(max(u+s)+1) residuals (the transported source is monic and index free over Q(x)); diagonal weights c (k!)^(-m) prod f_j(n,k)^(e_j) with all e_j > 0 (binomial, product) need k(max(u+s)+w+1) for m = 0 or k(U+m(A+J)+w+1), w the total (n,k) degree; source.completeness_basis names the theorem."
    )]
    pub fn search_implicit_relations(
        &self,
        Parameters(input): Parameters<ImplicitRelationSearchToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "implicit-search request")
            .map_err(invalid_params)?;
        let request: polytool::recurrence::ImplicitRelationSearchRequest =
            polytool::recurrence::ImplicitRelationSearchRequest::from_json_value(input.request)
                .map_err(|e| invalid_params(e.to_string()))?;
        request
            .limits
            .check_ceiling(&Default::default())
            .map_err(invalid_params)?;
        let report =
            polytool::recurrence::search_implicit_relations(&request).map_err(invalid_params)?;
        let serde_json::Value::Object(fields) =
            report.to_json_value().expect("serialize implicit search")
        else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Replay a polytool.recurrence-implicit-search.v1 report from search_implicit_relations: rerun the search from its embedded request and require equality, re-check every kernel and condition certificate against matrices rebuilt from the reported rows, every relation and condition on the rows, every division certificate and every assessment."
    )]
    pub fn verify_implicit_relation_search(
        &self,
        Parameters(input): Parameters<VerifyImplicitRelationSearchToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.report.to_string(), "implicit-search report")
            .map_err(invalid_params)?;
        let report: polytool::recurrence::ImplicitRelationSearchReport =
            polytool::recurrence::ImplicitRelationSearchReport::from_json_value(input.report)
                .map_err(|e| invalid_params(e.to_string()))?;
        report
            .request
            .limits
            .check_ceiling(&Default::default())
            .map_err(invalid_params)?;
        polytool::recurrence::verify_implicit_relation_search(&report).map_err(invalid_params)?;
        Ok(Json(BTreeMap::from([
            ("verified".into(), json!(true)),
            (
                "results".into(),
                json!(report
                    .results
                    .iter()
                    .map(|r| json!({"status": r.status, "evidence": r.evidence}))
                    .collect::<Vec<_>>()),
            ),
        ])))
    }
}

#[tool_handler(router = self.tool_router)]
impl ServerHandler for PolynomialToolsServer {
    /// Every tool but `tool_help` runs on the blocking pool, bounded and cancellable
    /// (`crate::tool_execution`).
    async fn call_tool(
        &self,
        request: rmcp::model::CallToolRequestParams,
        context: rmcp::service::RequestContext<rmcp::RoleServer>,
    ) -> Result<rmcp::model::CallToolResponse, McpError> {
        crate::tool_execution::call_tool(self, request, context).await
    }

    fn get_info(&self) -> ServerConfig {
        ServerConfig::new(ServerCapabilities::builder().enable_tools().build())
            .with_server_info(
                Implementation::new("polytool", crate::build_version())
                    .with_title("polytool")
                    .with_description("Exact univariate polytool for combinatorial research."),
            )
            .with_instructions(CAPABILITY_MAP)
    }
}

impl Default for PolynomialToolsServer {
    fn default() -> Self {
        Self::new()
    }
}

// Indented lines contain only tool names, checked against tools/list by the
// stdio integration test. Keep the task map and operational notes <= 40 lines.
const CAPABILITY_MAP: &str = r#"Exact univariate polytool for combinatorial research.
Real roots & polynomial properties:
  parse_polynomials, polynomial_properties, coefficient_tests, check_polynomial_family,
  real_roots, exact_root_enclosures, enumerate_real_rooted, resultant, discriminant, analyze_decomposition
Interlacing (pairs, sequences, profiles, refinement discovery):
  check_interlacing_pair, check_interlacing_sequence, check_interlacing_profile, discover_interlacing_refinements
Recurrences (find, representations, spaces, transforms, implicit relations):
  find_recurrence, find_recurrence_representations, find_recurrence_spaces, verify_recurrence_spaces,
  transform_recurrence, verify_recurrence_transform, transform_recurrence_implicit, verify_recurrence_implicit,
  search_recurrence_representations, verify_recurrence_representation_search, assess_generating_description,
  search_implicit_relations, verify_implicit_relation_search, generate_recurrence_rows
Proof discovery & verification (theorems, BKW/effective BKW, Veronese lifts, matrix orbits):
  discover_recurrence_proofs, verify_recurrence_proofs, recurrence_theorems, bkw_certify, bkw_dominance,
  find_veronese_section_lifts, certify_veronese_section_lift, matrix_orbit
PF networks, total nonnegativity (TNN) & production matrices:
  recognize_pf_network, check_tnn_network, recognize_brenti_strip_digraph, check_left_production_matrix
Stability (exact circular-region root counts):
  stability_univariate
Ehrhart/h*:
  ehrhart_hstar, hstar_inequalities
Sieving:
  cyclic_sieving, bicyclic_sieving, cyclic_sieving_sequence
OEIS catalog & standard sequences:
  list_oeis_sequences, get_oeis_sequence, generate_oeis_rows, generate_sequence, generate_exponential_rows
  list_families, get_family, generate_family_rows, export_family_oeis
Reports & help:
  read_report, tool_help

Use tool_help {"tool": "NAME"} for syntax and limits; mcp/README.md documents all tools.
The server may use several threads (--threads); results never depend on that, and `parallel:false` on a heavy tool lowers one request to one thread (tool_help {"tool":"parallelism"}).
Proof discovery defaults to compact summaries: pass oeis_id directly, then verify_recurrence_proofs with report_id.
Effective BKW is a discover_recurrence_proofs route; bkw_certify provides the exact BKW layer.
With report storage configured, use report_id handles and read_report with select JSON pointers for evidence.
Set detail:"full" for complete reports (stored handles when configured); catalog pages use next_offset.
Generated code is opt-in: include_code:true. Rust replay is not Lean replay.
"#;

#[cfg(test)]
impl PolynomialToolsServer {
    /// Every tool with its input schema, for tests outside this module.
    pub(crate) fn tools_for_tests() -> Vec<rmcp::model::Tool> {
        Self::tool_router().list_all()
    }
}

#[cfg(test)]
mod description_tests {
    use super::*;

    #[test]
    fn stability_description_uses_the_enforced_limits() {
        let tools = PolynomialToolsServer::tool_router().list_all();
        let tool = tools
            .iter()
            .find(|tool| tool.name == "stability_univariate")
            .unwrap();
        let expected = format!(
            "Degree <={}, coefficient bits <={}, batch <={}",
            crate::limits::MCP_MAX_STABILITY_DEGREE,
            crate::limits::MCP_MAX_STABILITY_COEFFICIENT_BITS,
            crate::limits::MCP_MAX_BATCH_POLYNOMIALS
        );
        assert!(tool.description.as_deref().unwrap().contains(&expected));
    }
}
