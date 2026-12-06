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
    interlacing_pair_item, interlacing_result, oeis_sequence_summary, orbit_decomposition_item,
    orbit_sizes_check_item, parse_bigint_items, parse_items, polynomial_properties_item_bigint,
};
use crate::requests::ImplicitRelationSearchToolRequest;
use crate::requests::RecurrenceRepresentationSearchToolRequest;
use crate::requests::{AssessGeneratingDescriptionToolRequest, RecurrenceImplicitToolRequest};
use crate::requests::{
    BicyclicSievingRequest, BigIntPolynomialBatchInput, BigIntPolynomialPairRequest,
    BrentiRecognitionRequest, CheckPolynomialFamilyRequest, CyclicSievingRequest,
    CyclicSievingSequenceRequest, EhrhartHstarMode, EhrhartHstarRequest, FindRecurrenceRequest,
    GenerateOeisRowsRequest, GenerateRecurrenceRowsRequest, GenerateSequenceRequest,
    GetOeisSequenceRequest, HStarInequalitiesRequest, ListOeisSequencesRequest,
    RecurrenceSpacesToolRequest, TotallyNonnegativeNetworkRequest,
};
use crate::requests::{RecurrenceTransformToolRequest, RootEnclosuresToolRequest};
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

    #[tool(description = "Read a tool's request grammar, limits and input schema.")]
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
            "verify_report" => Ok(Json(json!({
                "tool": input.tool,
                "help": crate::tool_help::verify_report_page(),
            }))),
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
                    "help": crate::tool_help::page(name)
                        .map(std::borrow::Cow::Borrowed)
                        .or_else(|| tool.description.clone()),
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
                Err(error) => PolynomialPropertiesItem::from_result(index, Err(error)),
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
        let mut pair_index = 0;
        // A polynomial that does not parse ends the backward walk of every
        // later polynomial (it is reported as an error item).
        let items = batch
            .iter()
            .enumerate()
            .map(
                |(index, item)| -> Result<polytool::wire::InterlacingProfile, String> {
                    let polynomial = item.as_ref().map_err(Clone::clone)?;
                    let mut previous = Vec::new();
                    for left_index in (0..index).rev() {
                        let Ok(left) = &batch[left_index] else {
                            break;
                        };
                        let verdict = InterlacingPairResult::check_bigint_coeffs(
                            &left.coefficients,
                            &polynomial.coefficients,
                        );
                        let interlaces = verdict.interlaces();
                        previous.push(polytool::wire::InterlacingPair {
                            pair_index,
                            left_index,
                            right_index: index,
                            verdict,
                        });
                        pair_index += 1;
                        if !interlaces {
                            break;
                        }
                    }
                    Ok(polytool::wire::InterlacingProfile::from_pairs(
                        index,
                        &polynomial.coefficients,
                        previous,
                    ))
                },
            )
            .enumerate()
            .map(|(index, result)| InterlacingProfileItem::from_result(index, result))
            .collect();
        Ok(Json(InterlacingProfileResponse { items }))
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
        description = "Search adaptively for a polynomial recurrence. Provide exactly one of `polynomials`, `coefficients`, `expressions` or `text`; search controls (`max_recurrence_length`, degree bounds, `try_denominator`, `max_candidates`, ...) are top-level fields. A found recurrence comes with `recurrence_json` (polytool.recurrence.v1); `include_code: true` adds Mathematica, Python and Sage code. `representations: true` returns polytool.recurrence-representations.v1 instead: one exact fit per lag/derivative-order bound pair. Finite fits never prove a recurrence for all n. tool_help has the details."
    )]
    pub fn find_recurrence(
        &self,
        Parameters(input): Parameters<FindRecurrenceRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        if input.representations == Some(true) {
            return self.find_recurrence_representations_report(input);
        }
        let Json(response) = self.find_recurrence_response(input)?;
        let serde_json::Value::Object(fields) =
            serde_json::to_value(response).expect("serialize recurrence search")
        else {
            unreachable!("the recurrence search response is an object")
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Compute complete bounded recurrence spaces with exact kernel/rank certificates. request: {shapes, source | source_recurrence | rows + row_origin | indexed_source, domain_start?, include_leader_coverage?, coefficient_rescaling?, limits?}. Positive identities are conditional_on_source (rows only: exact_fit); dual negatives prove absent_in_shape. Returns polytool.recurrence-spaces.v1; replay with verify_report. No spectral or unrestricted-order claim. tool_help has the shape and source grammar."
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
        description = "Apply an exact change of polynomial coordinates (multiply_power, divide_power, reversal, affine, mobius, f_polynomial, gamma, symmetric_decomposition) and transport a defining recurrence. request: {transformation, source_recurrence | oeis_id | rows + row_origin, row_count?, search?, root_domain?}. Returns polytool.recurrence-transform.v1: exact row map and inverse, condition statuses, the transported rule (transported_identity) and an independent fit (finite_fit), kept separately; replay with verify_report. tool_help has the full grammar."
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
        description = "Exact real-root enclosures with multiplicities. request: {polynomials: [[ascending rational strings]], max_width?, interval?, first_index?}. Returns polytool.root-enclosures.v1 items with real_root_count, enclosures {lower, upper, multiplicity} (lower == upper is an exact rational root, otherwise exactly one root lies strictly inside) and exact interval verdicts. Each verdict is exact for the given polynomial only; replay with verify_report. tool_help has the interval grammar."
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
        description = "Discover and check interlacing refinements. request has exactly one of recurrence (recurrence.v1), source (vector Weyl system), or finite states; optional candidates and limits. Checks exact Ore intertwining, target recovery, ordered PF seed, and all quantified affine pencils separately. Index-dependent proofs use sufficient symbolic copositivity; the Euler-lag Weyl template is separate. Row fits remain finite evidence. Returns polytool.interlacing-refinement.v1. Replay a report with verify_report. Rust replay is not Lean replay."
    )]
    pub fn discover_interlacing_refinements(
        &self,
        Parameters(input): Parameters<crate::requests::InterlacingRefinementToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "interlacing refinement request")
            .map_err(invalid_params)?;
        let request: polytool::recurrence::InterlacingRefinementRequest =
            polytool::recurrence::InterlacingRefinementRequest::from_json_value(input.request)
                .map_err(|e| invalid_params(e.to_string()))?;
        let serde_json::Value::Object(fields) =
            polytool::recurrence::discover_interlacing_refinements(&request)
                .map_err(invalid_params)?
                .to_json_value()
                .map_err(|e| invalid_params(e.to_string()))?
        else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Certify stationary affine interlacing-matrix orbits. request: {recurrence: recurrence.v1 with seeds, state_system?: {matrix, start_vector, projection}}. Checks an annihilating identity, the seeds, ordered seed interlacing, every quantified pencil by exact copositivity and nonvanishing. Returns polytool.matrix-orbit.v1 with proved or not_proved; only real-rootedness of the nonzero projected rows is concluded. Replay with verify_report; Rust replay is not Lean replay. tool_help has the search shapes and limits."
    )]
    pub fn matrix_orbit(
        &self,
        Parameters(input): Parameters<crate::requests::MatrixOrbitToolRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        validate_mcp_text(&input.request.to_string(), "matrix-orbit request")
            .map_err(invalid_params)?;
        let request: polytool::recurrence::MatrixOrbitRequest =
            polytool::recurrence::MatrixOrbitRequest::from_json_value(input.request)
                .map_err(|e| invalid_params(e.to_string()))?;
        let serde_json::Value::Object(fields) = polytool::recurrence::check_matrix_orbit(&request)
            .map_err(invalid_params)?
            .to_json_value()
            .map_err(|e| invalid_params(e.to_string()))?
        else {
            unreachable!()
        };
        Ok(Json(fields.into_iter().collect()))
    }

    #[tool(
        description = "Map a sequence with a defining rule by a diagonal coefficient map (factorial_power, binomial, inverse_binomial, product) or a derivative antecedent and transport the rule into an implicit differential relation. request: {transformation, source_recurrence | oeis_id, row_count, source_relations?, target_relations?, boundary_conditions?, search?, root_domain?}. Returns polytool.recurrence-implicit.v1: map conditions, transported relations with clearing and reconstruction certificates and an assessed generating description; replay with verify_report. tool_help has the full grammar."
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
        description = "Generate or extend coefficient rows from a recurrence_json record (object or JSON text) returned by find_recurrence, get_oeis_sequence or a representation menu."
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
        let recurrence_json: RecurrenceJson = input.recurrence_json.record()?;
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
        description = "Check a polytool.recurrence.v1 record (e.g. recurrence_json from find_recurrence) against the supported interlacing theorems weighted_renewal_window and fixed_delay_predecessor_window. Returns polytool.recurrence-theorems.v1 with finite_evidence, theorem_matches (hypotheses, conclusion, window, boundary check, remaining obligations) and rejected_theorems. Matches are conditional: the recurrence must still be established for the intended sequence for all n. tool_help states the theorems."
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
        let record: RecurrenceJson = input.recurrence_json.record()?;
        let (rule, _, seeds) = record
            .to_recurrence_parts()
            .map_err(|e| invalid_params(e.to_string()))?;
        validate_recurrence_for_generation(&rule, &seeds)?;
        let maximum_row_index = input.maximum_row_index.unwrap_or(200);
        if maximum_row_index > 200 {
            return Err(invalid_params("max_index exceeds 200"));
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
        description = "Prove real-rootedness from exactly one of recurrence_json or oeis_id. Defaults to a compact library summary and stored report handle; detail:full restores complete evidence. select accepts JSON pointers into the report. Replay with verify_report using report_id; inspect with read_report. Tries general theorems, tails, certified alternatives, catalog lifts, affine coordinates and closures. Attestations stay conditional. BKW refutation is opt-in (refute:true). Finite fits need an all-index identity; Lean replay is not attempted."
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
        description = "Replay any replayable report exactly, dispatching on its `schema`: recurrence spaces, transforms, implicit transports and searches, representation searches, root enclosures, supplied-recurrence theorem reports, proof discovery, interlacing refinements and matrix orbits. Give exactly one of report (object or JSON text) or report_id; expected_request binds a recurrence-spaces report to an independently supplied request. Returns {schema, verified, ...} with the report's status fields; altered reports and limits above the service ceilings are rejected. Rust replay is not Lean replay."
    )]
    pub fn verify_report(
        &self,
        Parameters(input): Parameters<crate::requests::VerifyReportRequest>,
    ) -> Result<Json<BTreeMap<String, serde_json::Value>>, McpError> {
        use polytool_json::replay::{verify_proof_discovery, verify_report, ReplayOptions};
        let options = ReplayOptions {
            expected_request: input.expected_request,
            ..ReplayOptions::service()
        };
        if let Some(request) = &options.expected_request {
            validate_mcp_text(&request.to_string(), "expected request").map_err(invalid_params)?;
        }
        let report = match (input.report, input.report_id) {
            (Some(serde_json::Value::String(text)), None) => {
                validate_mcp_text(&text, "report JSON").map_err(invalid_params)?;
                serde_json::from_str(&text).map_err(|e| invalid_params(e.to_string()))?
            }
            (Some(value), None) => {
                validate_mcp_text(&value.to_string(), "report").map_err(invalid_params)?;
                value
            }
            (None, Some(id)) => {
                // A cached proof-discovery report replays without parsing it again.
                if let Some(crate::report_cache::CacheHit {
                    report: crate::report_cache::CachedReport::RecurrenceProofDiscovery(report),
                    ..
                }) = self.report_store.cached(&id)
                {
                    crate::theorems::check_proof_report_limits(&report)?;
                    let summary = verify_proof_discovery(&report).map_err(invalid_params)?;
                    return Ok(Json(summary.fields.into_iter().collect()));
                }
                // Stored reports have their own bounded read limit, not the inline one.
                let (value, _) = self.report_store.json_value(&id).map_err(invalid_params)?;
                serde_json::Value::clone(&value)
            }
            _ => {
                return Err(invalid_params(
                    "expected exactly one of report and report_id",
                ))
            }
        };
        let is_proof_report = report.get("schema").and_then(serde_json::Value::as_str)
            == Some(polytool::recurrence::RECURRENCE_PROOF_DISCOVERY_SCHEMA);
        if is_proof_report {
            // The server's recurrence bounds apply before the library replay.
            let parsed =
                polytool::recurrence::RecurrenceProofDiscoveryReport::from_json_value(report)
                    .map_err(|e| invalid_params(e.to_string()))?;
            crate::theorems::check_proof_report_limits(&parsed)?;
            let summary = verify_proof_discovery(&parsed).map_err(invalid_params)?;
            return Ok(Json(summary.fields.into_iter().collect()));
        }
        let summary = verify_report(report, &options).map_err(invalid_params)?;
        Ok(Json(summary.fields.into_iter().collect()))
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
        description = "Search for Veronese-section lifts of a sequence Q_n(y) given as a polytool.recurrence.v1 record: parents P_n(x) with a constant-coefficient recurrence and Q_n = V_(r,j)(P_n) for all n >= n0, where V_(r,j)(P)(y) = sum_k [x^(r k + j)] P(x) y^k. Input: a derivative-free, n-independent rule of order <= 12. Returns polytool.recurrence-veronese-lifts.v1; statuses proved_product_parent and proved_parent_route are proofs. The search is bounded; finding nothing proves nothing. tool_help has the algorithm and fields."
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
        let record: RecurrenceJson = input.recurrence_json.record()?;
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
        description = "Certify one candidate Veronese-section lift Q_n = lambda(n) V_(r,j)(P_(n+s)) of a polytool.recurrence.v1 record (order <= 12): exact row comparison, a forward-division certificate for all n >= n0, then a proof of the parent (periodic product, paper theorem, root-domain claim, or a caller attestation). Returns polytool.recurrence-veronese-certificate.v1 with identity, parent_proof and verdict; only verdict proved shows that every Q_n is zero or real-rooted with nonpositive roots. tool_help has the candidate grammar."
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
        let record: RecurrenceJson = input.recurrence_json.record()?;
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
        if input.q_group_order == 0 || input.t_group_order == 0 {
            return Err(invalid_params(
                "`q_group_order` and `t_group_order` must be positive",
            ));
        }
        let matrix = parse_bigint_matrix(&input.matrix, "matrix")?;
        let table = input
            .fixed_table
            .as_ref()
            .map(|table| parse_bigint_matrix(table, "fixed_table"))
            .transpose()?;
        let report = bicyclic_sieving_report_bigint(
            &matrix,
            input.q_group_order,
            input.t_group_order,
            table.as_deref(),
        )
        .map_err(|error| invalid_params(error.to_string()))?;
        Ok(Json(BicyclicSievingResponse {
            q_group_order: report.order1,
            t_group_order: report.order2,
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
            recurrence_json: record.to_json_value().unwrap(),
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
        description = "Decide exactly whether the coefficient triangle r_{n,k} = [t^k] P_n of monic rows with deg P_n = n (or given `matrix` rows) is lower-unitriangular and totally nonnegative (TNN). Success returns the canonical planar network weights; failure gives the reason or an explicit negative minor. chain=true adds the chain polynomials with real-rootedness and interlacing checks (Branden--Saud Maia Leite, arXiv:2412.06595, Thm 3.7). Guardrail: TNN of the matrix does NOT make the rows real-rooted. tool_help has the conventions."
    )]
    pub fn check_tnn_network(
        &self,
        Parameters(input): Parameters<TotallyNonnegativeNetworkRequest>,
    ) -> Result<Json<TotallyNonnegativeNetworkResponse>, McpError> {
        Ok(Json(tnn_network_response(&input)?))
    }

    #[tool(
        description = "Search exactly for a planar strip digraph whose path counts from (0,0) to (n,k) are the coefficients [t^k] P_n of the input rows (P_0 = 1 implicit, or first_index=0). Bounds: max_target_span, weights, max_search_nodes, max_integer_search_nodes. Verdict: certified, impossible_within_bounds or inconclusive. Guardrail: a certificate proves the coefficient matrix TNN, NOT that the rows are real-rooted or PF; it covers only the supplied prefix. tool_help has the digraph conventions."
    )]
    pub fn recognize_brenti_strip_digraph(
        &self,
        Parameters(input): Parameters<BrentiRecognitionRequest>,
    ) -> Result<Json<BrentiRecognitionResponse>, McpError> {
        Ok(Json(brenti_recognition_response(&input)?))
    }

    #[tool(
        description = "Search exactly for a height-shift-invariant planar network whose rows are the input polynomials (P_n = sum weight * t^rise * P_(n-length), P_0 = 1); a valid network makes every supplied row a Polya frequency sequence (real-rooted, nonpositive zeros). Bounds: max_step_length, max_rise, weights, max_search_nodes, max_integer_search_nodes. Verdict: certified, impossible_within_bounds or inconclusive. Guardrail: certifies PF rows, NOT TNN of the coefficient matrix; covers only the supplied rows. tool_help has the network conventions."
    )]
    pub fn recognize_pf_network(
        &self,
        Parameters(input): Parameters<crate::requests::PfNetworkRequest>,
    ) -> Result<Json<crate::responses::PfNetworkResponse>, McpError> {
        Ok(Json(pf_network_response(&input)?))
    }

    #[tool(
        description = "Chen--Fu--Ruan (arXiv:2512.08369) certificate for a triangle with deg P_n = n: compute exactly the leading block Q_N of the left production matrix and decide whether it is TNN. If so (re-verified), rows P_0..P_N are Polya frequency sequences and A_N and its reversal are TNN; a planar network Q_N = L D is returned. Otherwise the failure and a negative minor when found. Guardrail: sufficient, not necessary (Eulerian rows are real-rooted, yet q_{4,2} = -5); covers only the supplied rows. tool_help has the recurrence."
    )]
    pub fn check_left_production_matrix(
        &self,
        Parameters(input): Parameters<crate::requests::LeftProductionRequest>,
    ) -> Result<Json<crate::responses::LeftProductionResponse>, McpError> {
        Ok(Json(left_production_response(&input)?))
    }

    #[tool(
        description = "Bounded queue search over equivalent representations of one polynomial sequence. request: {source_recurrence | oeis_id | rows, row_origin?, row_count?, transformations, search?, fits?, certified_spaces?, space_shapes?, root_domain?, limits?}. Maps are deduplicated by certified equality of normal forms, each step is a replayable transform or implicit report, and descriptions are labelled finite_fit, certified_annihilating_relation or equivalent_generating_description. Returns polytool.recurrence-representation-search.v1; replay with verify_report. tool_help has the grammar and defaults."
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
        description = "List every real-rooted integer polynomial of degree n (2..=32) whose first t >= 3 leading coefficients are prescribed (leading_coefficients_descending, a_0 first); exact Greaves--Syatriadi derivative-tower search (arXiv:2504.09241). Budgets: max_results, max_search_nodes, max_coefficient_bits. Returns ASCENDING integer coefficient strings, count and status complete or resource_limit (a sorted initial segment). A complete enumeration is a certified finite computation for that one prefix, not a statement about a family. tool_help has the limits."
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
        description = "Search implicit differential relations sum c(n,x) D^j Q[n+i] = 0 directly from exact rows. request: {source_recurrence | oeis_id | rows + row_origin, row_count?, transformation?, domain_start?, supports?, conditions?, condition_index_degree?, limits?}. Each support is one exact kernel with a rank certificate; representatives are certified_complete_space, certified_by_division or finite_fit, and empty leader projections are absent_in_support. Returns polytool.recurrence-implicit-search.v1; replay with verify_report. tool_help has the grammar and completeness theorems."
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
}

/// The two answers of `find_recurrence`, typed, for the tool and for tests.
impl PolynomialToolsServer {
    /// `find_recurrence` without `representations`: the typed single-recurrence result.
    pub fn find_recurrence_response(
        &self,
        input: FindRecurrenceRequest,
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
                        recurrence_json: Some(
                            record.to_json_value().expect("serialize recurrence JSON"),
                        ),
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

    /// `find_recurrence` with `representations: true`: the
    /// `polytool.recurrence-representations.v1` menu.
    pub fn find_recurrence_representations_report(
        &self,
        input: FindRecurrenceRequest,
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
  find_recurrence, find_recurrence_spaces, transform_recurrence, transform_recurrence_implicit,
  search_recurrence_representations, assess_generating_description,
  search_implicit_relations, generate_recurrence_rows
Proof discovery (theorems, BKW/effective BKW, Veronese lifts, matrix orbits):
  discover_recurrence_proofs, recurrence_theorems, bkw_certify, bkw_dominance,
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
Reports, replay & help:
  verify_report, read_report, tool_help

Use tool_help {"tool": "NAME"} for syntax and limits; mcp/README.md documents all tools.
The server may use several threads (--threads); results never depend on that, and `parallel:false` on a heavy tool lowers one request to one thread (tool_help {"tool":"parallelism"}).
Proof discovery defaults to compact summaries: pass oeis_id directly, then verify_report with report_id.
verify_report replays any replayable report (schema key); tool_help lists the schemas.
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
