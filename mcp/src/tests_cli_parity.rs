//! Naming parity between the MCP tools and the CLI (issue #41).
//!
//! The CLI specification is read from the help index snapshot
//! (`tests/snapshots/cli/help/help-json.json`), which the CLI's own snapshot test
//! keeps equal to `polytool help --json`. For every MCP tool with a CLI twin:
//!
//! * the twin command exists;
//! * no input property uses a deprecated spelling of a flag of the twin;
//! * every input property is a flag of the twin (`max_recurrence_length` is
//!   `--max-recurrence-length`), a request-body field (`polynomials`, `request`,
//!   ...), or listed in [`MCP_ONLY`] with the reason it has no flag.
//!
//! A new MCP field therefore either uses the CLI's word or is recorded here.
//!
//! The outputs are compared too: for every command whose JSON document comes
//! from the shared wire structs (`polytool::wire`), the CLI's snapshot
//! `tests/snapshots/cli/twins/<command>.json` records its input rows and
//! output, and the twin tool must return the same document once its per-item
//! `ok` envelopes are removed ([`mcp_outputs_match_the_cli_twin_snapshots`]).

use crate::PolynomialToolsServer;
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};

/// MCP tool -> CLI command path.
const TWINS: &[(&str, &str)] = &[
    ("polynomial_properties", "properties"),
    ("coefficient_tests", "coefficient-tests"),
    ("check_polynomial_family", "family-check"),
    ("real_roots", "real-rooted"),
    ("exact_root_enclosures", "root-enclosures"),
    ("enumerate_real_rooted", "enumerate-real-rooted"),
    ("resultant", "resultant"),
    ("discriminant", "discriminant"),
    ("check_interlacing_pair", "interlacing"),
    ("check_interlacing_sequence", "interlacing"),
    ("check_interlacing_profile", "interlacing-profile"),
    ("discover_interlacing_refinements", "interlacing-refine"),
    ("find_recurrence", "recurrence find"),
    ("find_recurrence_spaces", "recurrence spaces"),
    ("generate_recurrence_rows", "recurrence generate"),
    ("discover_recurrence_proofs", "recurrence prove"),
    ("recurrence_theorems", "recurrence theorems"),
    ("transform_recurrence", "recurrence transform"),
    ("transform_recurrence_implicit", "recurrence implicit"),
    (
        "search_recurrence_representations",
        "recurrence search-representations",
    ),
    ("find_veronese_section_lifts", "recurrence veronese-lifts"),
    ("certify_veronese_section_lift", "recurrence veronese-lifts"),
    ("bkw_certify", "bkw certify"),
    ("bkw_dominance", "bkw dominance"),
    ("matrix_orbit", "matrix-orbit"),
    ("recognize_pf_network", "pf-network"),
    ("check_tnn_network", "tnn-network"),
    ("recognize_brenti_strip_digraph", "brenti-recognize"),
    ("check_left_production_matrix", "left-production"),
    ("stability_univariate", "stability"),
    ("hstar_inequalities", "hstar-inequalities"),
    ("cyclic_sieving", "cyclic-sieving"),
    ("bicyclic_sieving", "bicyclic-sieving"),
    ("cyclic_sieving_sequence", "cyclic-sieving-sequence"),
    ("list_oeis_sequences", "oeis list"),
    ("get_oeis_sequence", "oeis info"),
    ("generate_oeis_rows", "oeis generate"),
    ("generate_sequence", "sequence"),
    ("list_families", "families list"),
    ("get_family", "families show"),
    ("generate_family_rows", "families generate"),
    ("export_family_oeis", "families export-oeis"),
    ("generate_exponential_rows", "exp-rows"),
    ("verify_report", "verify"),
];

/// Nested option objects that carry the flags of another command:
/// `(tool, property, CLI command path)`.
const NESTED: &[(&str, &str, &str)] = &[(
    "check_polynomial_family",
    "recurrence_options",
    "recurrence find",
)];

/// Request-body fields: what the CLI reads from standard input, a file or a
/// positional argument rather than from a flag.
const BODY_FIELDS: &[&str] = &[
    "coefficients",
    "expression",
    "expressions",
    "polynomials",
    "polynomial",
    "text",
    "p",
    "q",
    "request",
    "report",
    "recurrence_json",
    "id",
    "sequence",
    "max_n",
    "matrix",
    "chain",
];

/// MCP fields without a flag on the twin, with the reason.
const MCP_ONLY: &[(&str, &str, &str)] = &[
    (
        "*",
        "include_code",
        "MCP opts into generated code; the CLI has --format python/lean",
    ),
    (
        "*",
        "parallel",
        "per-call thread count; the CLI uses the global --threads",
    ),
    ("*", "detail", "compact or full MCP report"),
    ("*", "select", "JSON pointers into a stored MCP report"),
    ("*", "options", "nested option object of a request"),
    (
        "*",
        "try_laurent",
        "positive switch; the CLI spells the default-on search as --no-laurent",
    ),
    ("*", "limit", "MCP pagination"),
    (
        "bkw_dominance",
        "include_smtlib",
        "MCP returns the SMT-LIB text inline; the CLI writes it with --smt2 FILE",
    ),
    ("*", "offset", "MCP pagination"),
    (
        "check_polynomial_family",
        "recurrence_options",
        "the recurrence search options of `recurrence find`",
    ),
    (
        "check_polynomial_family",
        "lace",
        "lace TNN check (`tnn-network` takes the matrix itself)",
    ),
    (
        "check_polynomial_family",
        "block_rows",
        "lace option without a CLI flag",
    ),
    (
        "check_polynomial_family",
        "block_columns",
        "lace option without a CLI flag",
    ),
    (
        "check_polynomial_family",
        "max_minor_size",
        "lace option without a CLI flag",
    ),
    (
        "check_polynomial_family",
        "include_matrix",
        "lace option without a CLI flag",
    ),
    (
        "check_polynomial_family",
        "require_simple_roots",
        "MCP-only requirement",
    ),
    (
        "check_polynomial_family",
        "check_consecutive_interlacing",
        "MCP report section switch",
    ),
    (
        "discover_recurrence_proofs",
        "oeis_id",
        "resolve a bundled OEIS entry instead of supplying recurrence JSON",
    ),
    (
        "discover_recurrence_proofs",
        "refute",
        "MCP report section switch",
    ),
    (
        "certify_veronese_section_lift",
        "attestations",
        "replay inputs of a stored certificate",
    ),
    (
        "certify_veronese_section_lift",
        "checked_rows",
        "replay inputs of a stored certificate",
    ),
    (
        "certify_veronese_section_lift",
        "try_root_domain",
        "replay inputs of a stored certificate",
    ),
    (
        "stability_univariate",
        "real",
        "coordinate of the disk centre object",
    ),
    (
        "stability_univariate",
        "imaginary",
        "coordinate of the disk centre object",
    ),
    (
        "cyclic_sieving_sequence",
        "counts",
        "fixed-count rows given inline; the CLI reads --fixed-counts-file",
    ),
    (
        "cyclic_sieving_sequence",
        "fixed_counts",
        "fixed-count rows given inline; the CLI reads --fixed-counts-file",
    ),
    (
        "cyclic_sieving_sequence",
        "index",
        "row index inside an inline fixed-count object",
    ),
    (
        "cyclic_sieving_sequence",
        "order",
        "group order inside an inline fixed-count object",
    ),
    (
        "get_oeis_sequence",
        "include_code",
        "MCP opts into generated code",
    ),
    (
        "list_oeis_sequences",
        "fields",
        "MCP projection of catalog fields",
    ),
    ("list_oeis_sequences", "layout", "MCP catalog filter"),
    ("list_oeis_sequences", "query", "MCP catalog search"),
    ("list_oeis_sequences", "status", "MCP catalog filter"),
    (
        "verify_report",
        "report_id",
        "stored MCP report handle; the CLI reads the report file",
    ),
];

/// Property names of an input schema, following `$ref`, combinators and items,
/// each with the CLI command it is checked against (`None`: the tool's twin).
fn properties(
    tool: &str,
    schema: &Value,
    root: &Value,
    scope: Option<&'static str>,
    out: &mut BTreeSet<(String, Option<&'static str>)>,
) {
    if let Some(reference) = schema.get("$ref").and_then(Value::as_str) {
        let name = reference.rsplit('/').next().unwrap_or_default();
        if let Some(definition) = root.get("$defs").and_then(|defs| defs.get(name)) {
            properties(tool, definition, root, scope, out);
        }
        return;
    }
    for key in ["allOf", "anyOf", "oneOf"] {
        for alternative in schema
            .get(key)
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
        {
            properties(tool, alternative, root, scope, out);
        }
    }
    if let Some(fields) = schema.get("properties").and_then(Value::as_object) {
        for (name, field) in fields {
            out.insert((name.clone(), scope));
            let nested = NESTED
                .iter()
                .find(|&&(t, property, _)| t == tool && property == name)
                .map(|&(_, _, path)| path);
            properties(tool, field, root, nested.or(scope), out);
        }
    }
    if let Some(items) = schema.get("items") {
        properties(tool, items, root, scope, out);
    }
}

/// `(flags, deprecated spellings)` of a CLI command, snake case.
fn cli_flags(index: &Value, path: &str) -> Option<(BTreeSet<String>, BTreeSet<String>)> {
    let mut commands = index["commands"].as_array()?;
    let mut command = None;
    for word in path.split(' ') {
        let found = commands
            .iter()
            .find(|candidate| candidate["name"] == word)?;
        commands = found["subcommands"].as_array()?;
        command = Some(found);
    }
    let snake = |name: &str| name.trim_start_matches('-').replace('-', "_");
    let mut flags = BTreeSet::new();
    let mut deprecated = BTreeSet::new();
    for flag in command?["flags"].as_array()? {
        flags.insert(snake(flag["name"].as_str()?));
        for old in flag["deprecated_aliases"].as_array().into_iter().flatten() {
            deprecated.insert(snake(old.as_str()?));
        }
    }
    Some((flags, deprecated))
}

#[test]
fn mcp_input_names_match_the_cli() {
    let index_path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../tests/snapshots/cli/help/help-json.json"
    );
    let index: Value =
        serde_json::from_str(&std::fs::read_to_string(index_path).expect("help index")).unwrap();
    let schemas: BTreeMap<String, Value> = PolynomialToolsServer::tools_for_tests()
        .into_iter()
        .map(|tool| {
            (
                tool.name.to_string(),
                Value::Object((*tool.input_schema).clone()),
            )
        })
        .collect();
    let mut failures = Vec::new();
    for &(tool, path) in TWINS {
        let Some(schema) = schemas.get(tool) else {
            failures.push(format!("{tool}: no such MCP tool"));
            continue;
        };
        if cli_flags(&index, path).is_none() {
            failures.push(format!("{tool}: no CLI command `{path}`"));
            continue;
        }
        let mut names = BTreeSet::new();
        properties(tool, schema, schema, None, &mut names);
        for (name, scope) in &names {
            let command = scope.unwrap_or(path);
            let Some((flags, deprecated)) = cli_flags(&index, command) else {
                failures.push(format!("{tool}.{name}: no CLI command `{command}`"));
                continue;
            };
            if deprecated.contains(name) && !flags.contains(name) {
                failures.push(format!(
                    "{tool}.{name}: deprecated spelling on `polytool {command}`"
                ));
                continue;
            }
            let allowed = flags.contains(name)
                || BODY_FIELDS.contains(&name.as_str())
                || MCP_ONLY
                    .iter()
                    .any(|&(t, field, _)| (t == "*" || t == tool) && field == name);
            if !allowed {
                failures.push(format!(
                    "{tool}.{name}: no flag --{} on `polytool {command}`; use the CLI's \
                     word or record the field in MCP_ONLY",
                    name.replace('_', "-")
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn every_recorded_exception_is_still_used() {
    let schemas: BTreeMap<String, BTreeSet<String>> = PolynomialToolsServer::tools_for_tests()
        .into_iter()
        .map(|tool| {
            let schema = Value::Object((*tool.input_schema).clone());
            let mut names = BTreeSet::new();
            properties(&tool.name, &schema, &schema, None, &mut names);
            let names: BTreeSet<String> = names.into_iter().map(|(name, _)| name).collect();
            (tool.name.to_string(), names)
        })
        .collect();
    for &(tool, field, _) in MCP_ONLY {
        let used = if tool == "*" {
            schemas.values().any(|names| names.contains(field))
        } else {
            schemas.get(tool).is_some_and(|names| names.contains(field))
        };
        assert!(used, "MCP_ONLY entry {tool}.{field} is no longer needed");
    }
}

#[test]
fn renamed_fields_accept_their_old_names() {
    use crate::requests::{BkwCertificationToolRequest, FamilyCheckOptions, LaceCheckRequest};
    let new: BkwCertificationToolRequest = serde_json::from_value(serde_json::json!({
        "recurrence_json": {}, "max_index": 50, "radius": "3/2"
    }))
    .unwrap();
    let old: BkwCertificationToolRequest = serde_json::from_value(serde_json::json!({
        "recurrence_json": {}, "maximum_row_index": 50, "circle_radius": "3/2"
    }))
    .unwrap();
    assert_eq!(new.maximum_row_index, old.maximum_row_index);
    let previous: BkwCertificationToolRequest = serde_json::from_value(serde_json::json!({
        "recurrence_json": {}, "max_row_index": 50
    }))
    .unwrap();
    assert_eq!(previous.maximum_row_index, Some(50));
    assert_eq!(new.circle_radius, old.circle_radius);
    for key in ["block_columns", "block_cols"] {
        let lace: LaceCheckRequest = serde_json::from_value(serde_json::json!({ key: 7 })).unwrap();
        assert_eq!(lace.block_cols, Some(7));
    }
    for key in [
        "require_weak_interlacing",
        "require_consecutive_weak_interlacing",
    ] {
        let options: FamilyCheckOptions =
            serde_json::from_value(serde_json::json!({ key: true })).unwrap();
        assert_eq!(options.require_consecutive_weak_interlacing, Some(true));
    }
}

/// CLI twin snapshot -> MCP tool that must return the same document.
const OUTPUT_TWINS: &[(&str, &str)] = &[
    ("properties", "polynomial_properties"),
    ("coefficient-tests", "coefficient_tests"),
    ("interlacing", "check_interlacing_sequence"),
    ("interlacing-profile", "check_interlacing_profile"),
    ("hstar-inequalities", "hstar_inequalities"),
    ("cyclic-sieving", "cyclic_sieving"),
];

/// `value` without the `ok: true` keys of the MCP item envelopes; an `ok:
/// false` item (an `error`) is a test failure, since the CLI never emits one.
fn without_envelopes(value: Value) -> Value {
    match value {
        Value::Object(map) => {
            assert!(
                map.get("ok") != Some(&Value::Bool(false)),
                "an MCP error item: {map:?}"
            );
            Value::Object(
                map.into_iter()
                    .filter(|(key, value)| !(key == "ok" && value == &Value::Bool(true)))
                    .map(|(key, value)| (key, without_envelopes(value)))
                    .collect(),
            )
        }
        Value::Array(items) => Value::Array(items.into_iter().map(without_envelopes).collect()),
        other => other,
    }
}

#[test]
fn mcp_outputs_match_the_cli_twin_snapshots() {
    use crate::requests::{
        BigIntCoefficientInput, BigIntPolynomialBatchInput, BigIntPolynomialInput,
    };
    use rmcp::{handler::server::wrapper::Parameters, Json};

    let server = PolynomialToolsServer::new();
    let directory = concat!(env!("CARGO_MANIFEST_DIR"), "/../tests/snapshots/cli/twins");
    for &(name, tool) in OUTPUT_TWINS {
        let path = format!("{directory}/{name}.json");
        let snapshot: Value =
            serde_json::from_str(&std::fs::read_to_string(&path).expect("twin snapshot")).unwrap();
        let rows: Vec<Vec<i64>> = serde_json::from_value(snapshot["input"].clone()).unwrap();
        let batch = || BigIntPolynomialBatchInput {
            polynomials: Some(
                rows.iter()
                    .map(|row| BigIntPolynomialInput {
                        coefficients: Some(
                            row.iter()
                                .copied()
                                .map(BigIntCoefficientInput::from)
                                .collect(),
                        ),
                        expression: None,
                    })
                    .collect(),
            ),
            text: None,
        };
        let output = match tool {
            "polynomial_properties" => {
                let Json(response) = server.polynomial_properties(Parameters(batch())).unwrap();
                serde_json::to_value(response)
            }
            "coefficient_tests" => {
                let Json(response) = server.coefficient_tests(Parameters(batch())).unwrap();
                serde_json::to_value(response)
            }
            "check_interlacing_sequence" => {
                let Json(response) = server
                    .check_interlacing_sequence(Parameters(batch()))
                    .unwrap();
                serde_json::to_value(response)
            }
            "check_interlacing_profile" => {
                let Json(response) = server
                    .check_interlacing_profile(Parameters(batch()))
                    .unwrap();
                serde_json::to_value(response)
            }
            "hstar_inequalities" => {
                let batch = batch();
                let Json(response) = server
                    .hstar_inequalities(Parameters(crate::requests::HStarInequalitiesRequest {
                        polynomials: batch.polynomials,
                        text: batch.text,
                        dimension: None,
                    }))
                    .unwrap();
                serde_json::to_value(response)
            }
            // One call per row with the snapshot's `--order`; the CLI's items carry `index`.
            "cyclic_sieving" => {
                let order: usize = snapshot["command"][2].as_str().unwrap().parse().unwrap();
                let items = batch()
                    .polynomials
                    .unwrap()
                    .into_iter()
                    .enumerate()
                    .map(|(index, polynomial)| {
                        let Json(response) = server
                            .cyclic_sieving(Parameters(crate::requests::CyclicSievingRequest {
                                polynomial,
                                order,
                                fixed_counts: None,
                                orbit_sizes: None,
                            }))
                            .unwrap();
                        let mut item = serde_json::to_value(response).unwrap();
                        item["index"] = serde_json::json!(index);
                        item
                    })
                    .collect::<Vec<_>>();
                Ok(serde_json::json!({ "items": items }))
            }
            other => panic!("no call for {other}"),
        }
        .unwrap();
        assert_eq!(
            without_envelopes(output),
            snapshot["output"],
            "{tool} differs from `polytool {name} --json` ({path})"
        );
        assert!(
            TWINS
                .iter()
                .any(|&(twin, command)| twin == tool && command == name),
            "{tool} is not recorded as the twin of `{name}`"
        );
    }
}
