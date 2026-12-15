//! Tool-level tests: call the MCP tool methods directly and check the
//! structured responses and error reporting.

use super::*;
use crate::{
    family::check_family_lace,
    limits::{
        MCP_MAX_BATCH_POLYNOMIALS, MCP_MAX_COEFFICIENTS_PER_POLYNOMIAL, MCP_MAX_LACE_MATRIX_CELLS,
        MCP_MAX_RECURRENCE_DEGREE, MCP_MAX_RECURRENCE_INPUT_ROWS, MCP_MAX_RECURRENCE_LENGTH,
        MCP_MAX_RECURRENCE_ROWS, MCP_MAX_SEQUENCE_N,
    },
    parsing::{
        normalize_bigint_polynomial, parse_bigint_batch, parse_recurrence_batch_rational,
        parse_required_bigint_polynomial,
    },
    recurrence_options::apply_recurrence_options,
    report_items::parse_items,
};
use num_bigint::BigInt;
use rmcp::{handler::server::wrapper::Parameters, Json};
use serde_json::json;

#[test]
fn matrix_orbit_tool_checks_and_replays() {
    let entry = polytool::oeis::by_id("A245963").unwrap();
    let (rule, seeds) = entry.recurrence_parts().unwrap();
    let recurrence = polytool::recurrence::RecurrenceJson::from_recurrence_rational(
        &rule,
        entry.recurrence_first_index,
        &seeds,
        None,
    );
    let server = PolynomialToolsServer::new();
    let Json(report) = server
        .matrix_orbit(Parameters(crate::requests::MatrixOrbitToolRequest {
            request: json!({"recurrence":recurrence}),
        }))
        .unwrap();
    assert_eq!(report["status"], "proved");
    let Json(replayed) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(replayed["verified"], true);
    assert_eq!(replayed["status"], "proved");
    let mut changed = json!(report);
    changed["certificate"]["nonzero_supports"] = json!([]);
    assert!(server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(changed),
            ..Default::default()
        }))
        .is_err());
    assert!(server
        .matrix_orbit(Parameters(crate::requests::MatrixOrbitToolRequest {
            request: json!({"recurrence":{},"unknown":1}),
        }))
        .is_err());
}

#[test]
fn bkw_certificate_tool_uses_exact_library_and_limits() {
    let recurrence = json!({"schema":"polytool.recurrence.v1","first_index":0,"initial_polynomials":[["1"],["0","1"]],"recurrence":{"terms":[
        {"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["0","1"]]}},
        {"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["1"]]}}
    ]}});
    let server = PolynomialToolsServer::new();
    let request = crate::requests::BkwCertificationToolRequest {
        recurrence_json: recurrence.into(),
        maximum_row_index: Some(10),
        circle_radius: None,
    };
    let Json(report) = server.bkw_certify(Parameters(request.clone())).unwrap();
    assert_eq!(report["result"], "refuted");
    // Every consumer accepts the record as an object or as JSON text.
    let Json(from_text) = server
        .bkw_certify(Parameters(crate::requests::BkwCertificationToolRequest {
            recurrence_json: request.recurrence_json.0.to_string().into(),
            ..request.clone()
        }))
        .unwrap();
    assert_eq!(from_text, report);
    let invalid = server
        .bkw_certify(Parameters(crate::requests::BkwCertificationToolRequest {
            recurrence_json: "not json".into(),
            ..request.clone()
        }))
        .err()
        .expect("invalid recurrence text");
    assert!(invalid.message.contains("failed to parse recurrence JSON"));
    assert_eq!(report["first_failing_row"]["index"], 2);
    let certificate: polytool::bkw::certified::CertificationReport =
        serde_json::from_value(report).unwrap();
    certificate.verify().unwrap();
    assert!(server
        .bkw_certify(Parameters(crate::requests::BkwCertificationToolRequest {
            maximum_row_index: Some(201),
            ..request
        }))
        .is_err());
    let Json(report) = server
        .bkw_certify(Parameters(crate::requests::BkwCertificationToolRequest {
            recurrence_json: json!({"schema":"polytool.recurrence.v1","first_index":0,
            "initial_polynomials":[["1"],["-3","1"],["6","-6","1"]],
            "recurrence":{"terms":[
                {"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-3","1"]]}},
                {"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-3"]]}},
                {"offset":3,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-1"]]}}
            ]}})
            .into(),
            maximum_row_index: Some(48),
            circle_radius: Some("1".into()),
        }))
        .unwrap();
    assert_eq!(report["result"], "proved");
    assert_eq!(report["conditional_on"], json!([]));
    assert_eq!(
        report["circle"]["provenance"],
        "circle criterion for Hessenberg Toeplitz symbols due to Per Alexandersson and sqrt-of-2, building on Shapiro–Štampach (arXiv:1702.00741)"
    );
    let certificate: polytool::bkw::certified::CertificationReport =
        serde_json::from_value(report).unwrap();
    certificate.verify().unwrap();
}

/// The full test tier: `cargo test -- --ignored full_tests` runs these.
mod full_tests {
    use super::*;

    #[test]
    #[ignore = "full test tier: expensive BKW regression"]
    fn bkw_certificate_tool_real_limit_spectrum_alone_is_inconclusive() {
        let recurrence = json!({"schema":"polytool.recurrence.v1","first_index":0,
        "initial_polynomials":[["1"],["0","1"],["-1","0","1"],["0","-2","0","1"]],
        "recurrence":{"terms":[
            {"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["0","1"]]}},
            {"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-1"]]}},
            {"offset":4,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["1/12"]]}}
        ]}});
        let server = PolynomialToolsServer::new();
        let Json(report) = server
            .bkw_certify(Parameters(crate::requests::BkwCertificationToolRequest {
                recurrence_json: recurrence.into(),
                maximum_row_index: Some(8),
                circle_radius: None,
            }))
            .unwrap();
        assert_eq!(report["result"], "inconclusive");
        assert_eq!(report["limit_set_status"], "real_limit_set");
        assert_eq!(report["toeplitz_region"]["limit_real"], true);
        assert_eq!(report["conditional_on"], json!([]));
        assert!(report["proof_route"].is_null());
        let certificate: polytool::bkw::certified::CertificationReport =
            serde_json::from_value(report).unwrap();
        certificate.verify().unwrap();
    }
}

#[test]
fn bkw_certificate_tool_small_real_limit_replays_and_rejects_stale_claims() {
    let recurrence = json!({
        "schema": "polytool.recurrence.v1", "first_index": 0,
        "initial_polynomials": [["1"], ["0", "1"], ["0", "0", "1"]],
        "recurrence": {"terms": [
            {"offset": 1, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["0", "1"]]}},
            {"offset": 3, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["0", "0", "-1"]]}}
        ]}
    });
    let Json(report) = PolynomialToolsServer::new()
        .bkw_certify(Parameters(crate::requests::BkwCertificationToolRequest {
            recurrence_json: recurrence.into(),
            maximum_row_index: Some(3),
            circle_radius: None,
        }))
        .unwrap();
    assert_eq!(report["result"], "inconclusive");
    assert_eq!(report["limit_set_status"], "real_limit_set");
    assert_eq!(report["conditional_on"], json!([]));
    assert!(report["proof_route"].is_null());
    let certificate: polytool::bkw::certified::CertificationReport =
        serde_json::from_value(report).unwrap();
    certificate.verify().unwrap();
    let mut stale = certificate.clone();
    stale.result = "conditional".into();
    assert!(stale.verify().is_err());
    let mut stale = certificate;
    stale
        .conditional_on
        .push("obsolete all-row assumption".into());
    assert!(stale.verify().is_err());
}

fn coeffs(values: &[i64]) -> BigIntPolynomialInput {
    BigIntPolynomialInput {
        coefficients: Some(
            values
                .iter()
                .copied()
                .map(BigIntCoefficientInput::from)
                .collect(),
        ),
        expression: None,
    }
}

fn strings(values: &[i64]) -> Vec<String> {
    values.iter().map(ToString::to_string).collect()
}

fn expr(value: &str) -> BigIntPolynomialInput {
    BigIntPolynomialInput {
        coefficients: None,
        expression: Some(value.to_string()),
    }
}

fn bigint_coeffs(values: &[&str]) -> BigIntPolynomialInput {
    BigIntPolynomialInput {
        coefficients: Some(
            values
                .iter()
                .map(|value| BigIntCoefficientInput::Text((*value).to_string()))
                .collect(),
        ),
        expression: None,
    }
}

#[test]
fn parses_coefficients_and_expression() {
    let parse = |input: &BigIntPolynomialInput| {
        normalize_bigint_polynomial(parse_required_bigint_polynomial(input, "p").unwrap()).display
    };
    assert_eq!(
        parse(&coeffs(&[1, 2, 3, 0])),
        BigIntNormalizedPolynomial {
            polynomial: "1 + 2t + 3t^2".to_string(),
            coefficients: vec!["1".to_string(), "2".to_string(), "3".to_string()],
            degree: Some(2),
        }
    );
    assert_eq!(parse(&expr("3t^2 + 2t + 1")).coefficients, ["1", "2", "3"]);
}

#[test]
fn preserves_batch_parse_errors() {
    let batch = parse_bigint_batch(&BigIntPolynomialBatchInput {
        polynomials: None,
        text: Some("1,2,1\nbad + x\n".to_string()),
    })
    .unwrap();
    let items = parse_items(&batch);
    assert_eq!(items.len(), 2);
    assert!(items[0].ok);
    assert!(!items[1].ok);
}

#[test]
fn checks_eulerian_properties() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .polynomial_properties(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![bigint_coeffs(&["1", "11", "11", "1"])]),
            text: None,
        }))
        .unwrap();
    let item = response.items[0].value.as_ref().unwrap();
    assert!(item.real_rooted);
    assert!(item.gamma_positive);
    assert_eq!(
        item.gamma_coefficients,
        Some(vec!["1".to_string(), "8".to_string()])
    );
    assert!(item.unimodal);
}

#[test]
fn polynomial_properties_accepts_bigint_coefficients() {
    let server = PolynomialToolsServer::new();
    let large = "1000000000000000000000000000000000000000000";
    let Json(response) = server
        .polynomial_properties(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![bigint_coeffs(&[large, "2", "1"])]),
            text: None,
        }))
        .unwrap();
    let item = &response.items[0];
    assert!(item.ok);
    assert_eq!(
        item.value
            .as_ref()
            .and_then(|properties| properties.polynomial.coefficients.first()),
        Some(&large.to_string())
    );
    let value = serde_json::to_value(response).unwrap();
    assert_eq!(value["items"][0]["coefficients"][0], large);
}

#[test]
fn coefficient_tests_report_kurtz() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .coefficient_tests(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![bigint_coeffs(&["1000", "1110", "111", "1"])]),
            text: None,
        }))
        .unwrap();
    let item = &response.items[0];
    assert!(item.ok);
    let tests = item.value.as_ref().unwrap();
    assert!(tests.kurtz.holds);
    assert!(tests.kurtz.implies_real_rooted);
}

#[test]
fn hstar_inequalities_report_named_failures() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .hstar_inequalities(Parameters(HStarInequalitiesRequest {
            polynomials: Some(vec![bigint_coeffs(&["1", "20", "1", "0"])]),
            text: None,
            dimension: Some(3),
        }))
        .unwrap();
    let item = &response.items[0];
    assert!(item.ok);
    let item = item.value.as_ref().unwrap();
    assert!(!item.all_applicable_hold);
    assert!(item.checks.iter().any(|check| {
        check.family == "Balletti-Higashitani" && check.applicable && !check.holds
    }));
}

#[test]
fn cyclic_sieving_checks_order_two() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .cyclic_sieving(Parameters(CyclicSievingRequest {
            polynomial: bigint_coeffs(&["1", "1"]),
            order: 2,
            fixed_counts: Some(vec![1.into(), 0.into()]),
            orbit_sizes: None,
        }))
        .unwrap();
    assert_eq!(response.report.holds, Some(false));

    let Json(response) = server
        .cyclic_sieving(Parameters(CyclicSievingRequest {
            polynomial: bigint_coeffs(&["1", "1"]),
            order: 2,
            fixed_counts: Some(vec![2.into(), 0.into()]),
            orbit_sizes: None,
        }))
        .unwrap();
    assert_eq!(response.report.holds, Some(true));
}

fn cyclic_request(
    coefficients: &[&str],
    order: usize,
    orbit_sizes: Option<Vec<usize>>,
) -> CyclicSievingRequest {
    CyclicSievingRequest {
        polynomial: bigint_coeffs(coefficients),
        order,
        fixed_counts: None,
        orbit_sizes,
    }
}

#[test]
fn cyclic_sieving_reports_orbit_decomposition_and_cone_condition() {
    let server = PolynomialToolsServer::new();
    // Alexandersson-Amini counterexample: integral, natural, but S_3 = -3.
    let Json(response) = server
        .cyclic_sieving(Parameters(cyclic_request(
            &["10", "1", "0", "3", "0", "1"],
            6,
            None,
        )))
        .unwrap();
    let dec = &response.orbit_decomposition;
    assert!(dec.integral && dec.natural_coefficients);
    assert_eq!(dec.cone_condition, Some(false));
    assert!(!dec.realizable);
    assert_eq!(
        dec.fixed_points.as_ref().unwrap(),
        &["15", "8", "12", "5", "12", "8"]
    );
    let size3 = dec
        .orbits
        .as_ref()
        .unwrap()
        .iter()
        .find(|entry| entry.orbit_size == 3)
        .unwrap();
    assert_eq!(size3.orbit_count, "-1");
    assert_eq!(size3.element_count, "-3");
    assert!(response.orbit_sizes_check.is_none());

    // non-integral
    let Json(response) = server
        .cyclic_sieving(Parameters(cyclic_request(&["1", "1"], 3, None)))
        .unwrap();
    assert!(!response.orbit_decomposition.integral);
    assert_eq!(response.orbit_decomposition.violating_classes, vec![1]);
    assert!(response.orbit_decomposition.orbits.is_none());
    assert!(!response.orbit_decomposition.realizable);
}

#[test]
fn cyclic_sieving_orbit_sizes_alternative_to_fixed_counts() {
    let server = PolynomialToolsServer::new();
    let coefficients = ["1", "1", "2", "1", "1"];
    let Json(response) = server
        .cyclic_sieving(Parameters(cyclic_request(
            &coefficients,
            4,
            Some(vec![4, 2]),
        )))
        .unwrap();
    assert_eq!(response.report.holds, Some(true));
    assert!(response.orbit_sizes_check.as_ref().unwrap().holds);
    let Json(response) = server
        .cyclic_sieving(Parameters(cyclic_request(
            &coefficients,
            4,
            Some(vec![4, 1, 1]),
        )))
        .unwrap();
    assert_eq!(response.report.holds, Some(false));
    let check = response.orbit_sizes_check.unwrap();
    assert!(!check.holds);
    assert_eq!(check.mismatched_orbit_sizes, vec![1, 2]);

    let mut both = cyclic_request(&coefficients, 4, Some(vec![4, 2]));
    both.fixed_counts = Some(vec![6.into(), 0.into(), 2.into(), 0.into()]);
    assert!(server.cyclic_sieving(Parameters(both)).is_err());
    assert!(server
        .cyclic_sieving(Parameters(cyclic_request(&coefficients, 4, Some(vec![3]))))
        .is_err());
}

#[test]
fn bicyclic_sieving_one_plus_qt() {
    let server = PolynomialToolsServer::new();
    let matrix = |rows: &[&[i64]]| -> Vec<Vec<BigIntCoefficientInput>> {
        rows.iter()
            .map(|row| {
                row.iter()
                    .map(|&v| BigIntCoefficientInput::Integer(v))
                    .collect()
            })
            .collect()
    };
    let Json(response) = server
        .bicyclic_sieving(Parameters(BicyclicSievingRequest {
            matrix: matrix(&[&[1, 0], &[0, 1]]),
            q_group_order: 2,
            t_group_order: 2,
            fixed_table: Some(matrix(&[&[2, 0], &[0, 2]])),
        }))
        .unwrap();
    assert_eq!(response.holds, Some(true));
    assert!(response.integral && response.product_basis_form);
    assert_eq!(
        response.product_coordinates.unwrap(),
        vec![vec!["1", "-1"], vec!["-1", "2"]]
    );
    let Json(response) = server
        .bicyclic_sieving(Parameters(BicyclicSievingRequest {
            matrix: matrix(&[&[1, 0], &[0, 1]]),
            q_group_order: 2,
            t_group_order: 2,
            fixed_table: Some(matrix(&[&[2, 0], &[0, 0]])),
        }))
        .unwrap();
    assert_eq!(response.holds, Some(false));
    assert_eq!(response.mismatches, vec![[1, 1]]);
    assert!(server
        .bicyclic_sieving(Parameters(BicyclicSievingRequest {
            matrix: matrix(&[&[1]]),
            q_group_order: 0,
            t_group_order: 2,
            fixed_table: None,
        }))
        .is_err());
}

#[test]
fn cyclic_sieving_sequence_profiles_default_offsets() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .cyclic_sieving_sequence(Parameters(CyclicSievingSequenceRequest {
            polynomials: Some(vec![
                bigint_coeffs(&["1", "1"]),
                bigint_coeffs(&["1", "1", "1"]),
            ]),
            text: None,
            first_index: Some(2),
            offsets: None,
            fixed_counts: None,
        }))
        .unwrap();
    assert_eq!(response.items[0].index, 2);
    assert!(response.items[0]
        .candidate_orders
        .iter()
        .any(|report| report.order == 2));
    assert!(response.items[0]
        .candidate_orders
        .iter()
        .any(|report| report.order == 5));
}

#[test]
fn checks_strict_and_weak_interlacing() {
    let server = PolynomialToolsServer::new();
    let Json(strict) = server
        .check_interlacing_pair(Parameters(BigIntPolynomialPairRequest {
            p: bigint_coeffs(&["-2", "1"]),
            q: bigint_coeffs(&["3", "-4", "1"]),
        }))
        .unwrap();
    assert_eq!(strict.strict, Some(true));

    let Json(weak) = server
        .check_interlacing_pair(Parameters(BigIntPolynomialPairRequest {
            p: bigint_coeffs(&["-1", "1"]),
            q: bigint_coeffs(&["2", "-3", "1"]),
        }))
        .unwrap();
    assert_eq!(weak.weak, Some(true));
}

#[test]
fn interlacing_accepts_bigint_coefficients() {
    let server = PolynomialToolsServer::new();
    let center = "100000000000000000000";
    let Json(result) = server
        .check_interlacing_pair(Parameters(BigIntPolynomialPairRequest {
            p: bigint_coeffs(&["-100000000000000000000", "1"]),
            q: bigint_coeffs(&[
                "9999999999999999999999999999999999999999",
                "-200000000000000000000",
                "1",
            ]),
        }))
        .unwrap();

    assert_eq!(result.strict, Some(true));
    assert_eq!(result.p.coefficients[0], format!("-{center}"));
    assert_eq!(result.q.degree, Some(2));
}

#[test]
fn interlacing_profile_stops_at_first_failure() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .check_interlacing_profile(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![
                bigint_coeffs(&["1"]),
                bigint_coeffs(&["1", "1"]),
                bigint_coeffs(&["1", "2", "1"]),
                bigint_coeffs(&["1", "0", "1"]),
                bigint_coeffs(&["1", "3", "3", "1"]),
            ]),
            text: None,
        }))
        .unwrap();

    let row = |index: usize| response.items[index].value.as_ref().unwrap();
    assert_eq!(row(2).previous_count, 2);
    assert_eq!(row(2).checked_previous_count, 2);
    assert_eq!(row(2).interlacing_previous_count, 1);
    assert_eq!(row(2).previous_interlacing_indices, vec![1]);

    assert_eq!(row(3).previous_count, 3);
    assert_eq!(row(3).checked_previous_count, 1);
    assert_eq!(row(3).interlacing_previous_count, 0);
}

#[test]
fn generate_sequence_returns_bigint_coefficients() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .generate_sequence(Parameters(GenerateSequenceRequest {
            sequence: SequenceKind::ChebyshevT,
            max_n: 64,
        }))
        .unwrap();

    let last = response.polynomials.last().expect("T_64");
    assert_eq!(last.degree, Some(64));
    assert_eq!(
        last.coefficients.last().map(String::as_str),
        Some("9223372036854775808")
    );
}

#[test]
fn lists_and_generates_oeis_catalog_rows() {
    let server = PolynomialToolsServer::new();
    let Json(list) = server
        .list_families(Parameters(ListFamiliesRequest {
            fields: Some(vec!["*".into()]),
            limit: Some(1000),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(list.count, 932);
    assert!(list.items.iter().any(|entry| entry["id"] == "A008292"));
    assert!(list
        .items
        .iter()
        .any(|entry| entry["id"] == "A390883" && entry["generator_status"] == "validated"));

    let Json(response) = server
        .generate_family_rows(Parameters(GenerateFamilyRowsRequest {
            id: "a008292".to_string(),
            count: Some(3),
            from_index: None,
            include_experimental: None,
        }))
        .unwrap();
    assert_eq!(response.first_row, 1);
    assert_eq!(response.rows[2].n, 3);
    assert_eq!(response.rows[2].row.coefficients, vec!["1", "4", "1"]);

    let Json(export) = server
        .get_family(Parameters(GetFamilyRequest {
            id: "A166345".to_string(),
            include_code: Some(true),
        }))
        .unwrap();
    assert_eq!(
        export["recurrence"],
        "P(n) = (1 - t + nt) P(n-1) + (t - t^2) P'(n-1)"
    );
    assert!(export["python"]
        .as_str()
        .unwrap()
        .contains("    3: [1, 2, 1],"));
}

#[test]
fn computes_resultant_and_discriminant() {
    let server = PolynomialToolsServer::new();
    let Json(resultant) = server
        .resultant(Parameters(BigIntPolynomialPairRequest {
            p: bigint_coeffs(&["2", "-3", "1"]),
            q: bigint_coeffs(&["-3", "1"]),
        }))
        .unwrap();
    assert_eq!(resultant.resultant, "2");

    let Json(discriminant) = server
        .discriminant(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![bigint_coeffs(&["-1", "0", "1"])]),
            text: None,
        }))
        .unwrap();
    assert_eq!(discriminant.items[0].discriminant.as_deref(), Some("4"));

    let large = "1000000000000000000000000000000";
    let Json(large_discriminant) = server
        .discriminant(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![bigint_coeffs(&["1", "0", large])]),
            text: None,
        }))
        .unwrap();
    assert_eq!(
        large_discriminant.items[0].discriminant.as_deref(),
        Some("-4000000000000000000000000000000")
    );
}

#[test]
fn roundtrips_hstar_and_ehrhart() {
    let server = PolynomialToolsServer::new();
    let Json(to_ehrhart) = server
        .ehrhart_hstar(Parameters(EhrhartHstarRequest {
            mode: EhrhartHstarMode::HstarToEhrhart,
            hstar: Some(vec![1.into(), 1.into(), 0.into()]),
            ehrhart_coefficients: None,
            numerator_coefficients: None,
            denominator: None,
        }))
        .unwrap();
    assert_eq!(
        to_ehrhart.ehrhart_coefficients.as_ref().unwrap(),
        &vec!["1".to_string(), "2".to_string(), "1".to_string()]
    );

    let Json(to_hstar) = server
        .ehrhart_hstar(Parameters(EhrhartHstarRequest {
            mode: EhrhartHstarMode::EhrhartToHstar,
            hstar: None,
            ehrhart_coefficients: Some(vec!["1".to_string(), "2".to_string(), "1".to_string()]),
            numerator_coefficients: None,
            denominator: None,
        }))
        .unwrap();
    assert_eq!(
        to_hstar.hstar,
        Some(vec!["1".to_string(), "1".to_string(), "0".to_string()])
    );

    let Json(common_denominator) = server
        .ehrhart_hstar(Parameters(EhrhartHstarRequest {
            mode: EhrhartHstarMode::EhrhartToHstar,
            hstar: None,
            ehrhart_coefficients: None,
            numerator_coefficients: Some(vec![2.into(), 3.into(), 1.into()]),
            denominator: Some(2.into()),
        }))
        .unwrap();
    assert_eq!(
        common_denominator.hstar,
        Some(vec!["1".to_string(), "0".to_string(), "0".to_string()])
    );
}

#[test]
fn find_recurrence_schema_is_flat_and_documents_every_control() {
    let schema = serde_json::to_value(schemars::schema_for!(FindRecurrenceRequest)).unwrap();
    assert_eq!(schema["type"], "object");
    assert!(schema.get("oneOf").is_none());
    assert_eq!(schema["additionalProperties"], false);
    let properties = schema["properties"].as_object().expect("schema properties");
    for name in [
        "polynomials",
        "coefficients",
        "expressions",
        "text",
        "include_code",
        "representations",
        "skip_prefix",
        "min_recurrence_length",
        "max_recurrence_length",
        "min_variable_degree",
        "max_variable_degree",
        "min_index_degree",
        "max_index_degree",
        "min_derivative_order",
        "max_derivative_order",
        "try_inhomogeneous",
        "min_inhomogeneous_variable_degree",
        "max_inhomogeneous_variable_degree",
        "min_inhomogeneous_index_degree",
        "max_inhomogeneous_index_degree",
        "try_denominator",
        "try_alternating_sign",
        "try_laurent",
        "max_laurent_power",
        "max_denominator_variable_degree",
        "max_denominator_index_degree",
        "min_equation_margin",
        "no_held_out_rows",
        "fit_extra_rows",
        "modular_prefilter",
        "max_candidates",
    ] {
        let property = properties
            .get(name)
            .unwrap_or_else(|| panic!("missing {name}"));
        assert!(
            property["description"]
                .as_str()
                .is_some_and(|text| !text.is_empty()),
            "{name} lacks a description: {property}"
        );
    }
}

#[test]
fn flat_recurrence_controls_work_and_the_nested_options_object_is_gone() {
    let server = PolynomialToolsServer::new();
    let flat: FindRecurrenceRequest = serde_json::from_value(json!({
        "coefficients": [[1], [2], [4], [8], [16]],
        "min_recurrence_length": 1,
        "max_recurrence_length": 1,
        "max_variable_degree": 0,
        "max_index_degree": 0,
        "max_derivative_order": 0,
        "max_candidates": 1
    }))
    .unwrap();
    let Json(flat_result) = server.find_recurrence_response(flat).unwrap();
    assert_eq!(flat_result.status, RecurrenceSearchStatus::Found);
    assert_eq!(flat_result.candidates_considered, Some(1));
    assert_eq!(
        RecurrenceSearchOptionsInput::from(&FindRecurrenceRequest::default()),
        RecurrenceSearchOptionsInput::default()
    );

    // The legacy nested `options` object was removed; its fields are top-level.
    let legacy = serde_json::from_value::<FindRecurrenceRequest>(json!({
        "coefficients": [[1], [2], [4], [8], [16]],
        "options": { "max_rec_len": 1 }
    }))
    .unwrap_err();
    assert!(
        legacy.to_string().contains("unknown field `options`"),
        "{legacy}"
    );
}

#[test]
fn find_recurrence_dispatches_on_representations() {
    let server = PolynomialToolsServer::new();
    let request = FindRecurrenceRequest {
        coefficients: Some(
            [1, 2, 4, 8, 16]
                .iter()
                .map(|value| vec![RationalCoefficientInput::Integer(*value)])
                .collect(),
        ),
        max_rec_len: Some(1),
        max_var_deg: Some(0),
        max_idx_deg: Some(0),
        max_diff_deg: Some(0),
        ..Default::default()
    };
    let Json(single) = server.find_recurrence(Parameters(request.clone())).unwrap();
    let Json(typed) = server.find_recurrence_response(request.clone()).unwrap();
    assert_eq!(
        serde_json::to_value(&single).unwrap(),
        serde_json::to_value(&typed).unwrap()
    );
    assert_eq!(single["recurrence"], "P(n) = 2 P(n-1)");
    let menu_request = FindRecurrenceRequest {
        representations: Some(true),
        ..request
    };
    let Json(menu) = server
        .find_recurrence(Parameters(menu_request.clone()))
        .unwrap();
    let Json(report) = server
        .find_recurrence_representations_report(menu_request)
        .unwrap();
    assert_eq!(menu, report);
    assert_eq!(menu["schema"], "polytool.recurrence-representations.v1");
}

#[test]
fn compact_recurrence_is_default_and_explicit_code_restores_exports() {
    let server = PolynomialToolsServer::new();
    let request = || {
        json!({
            "coefficients": [[1], [2], [4], [8], [16]],
            "max_rec_len": 1,
            "max_var_deg": 0,
            "max_idx_deg": 0,
            "max_diff_deg": 0
        })
    };

    let mut full_request = request();
    full_request["include_code"] = json!(true);
    let full: FindRecurrenceRequest = serde_json::from_value(full_request).unwrap();
    let Json(full) = server.find_recurrence_response(full).unwrap();
    assert!(full.recurrence.is_some());
    assert!(full.latex.is_some());
    assert!(full.mathematica.is_some());
    assert!(full.python.is_some());
    assert!(full.sage.is_some());
    assert!(full.recurrence_json.is_some());

    let mut compact_request = request();
    compact_request
        .as_object_mut()
        .unwrap()
        .remove("include_code");
    let compact: FindRecurrenceRequest = serde_json::from_value(compact_request).unwrap();
    let Json(compact) = server.find_recurrence_response(compact).unwrap();
    assert!(compact.recurrence.is_some());
    assert!(compact.latex.is_some());
    assert!(compact.unknowns.is_some());
    assert!(compact.candidates_considered.is_some());
    assert!(compact.mathematica.is_none());
    assert!(compact.python.is_none());
    assert!(compact.sage.is_none());
    // The record is always returned, as an object; only code is opt-in.
    assert_eq!(compact.recurrence_json, full.recurrence_json);
    assert!(compact.recurrence_json.as_ref().unwrap().is_object());
    let serialized = serde_json::to_value(compact).unwrap();
    for absent in ["mathematica", "python", "sage"] {
        assert!(serialized.get(absent).is_none(), "unexpected {absent}");
    }
}

#[test]
fn recurrence_records_chain_into_every_consumer_as_object_or_text() {
    let server = PolynomialToolsServer::new();
    let find: FindRecurrenceRequest = serde_json::from_value(json!({
        "coefficients": [[1], [1, 1], [1, 4, 1], [1, 11, 11, 1], [1, 26, 66, 26, 1],
            [1, 57, 302, 302, 57, 1], [1, 120, 1191, 2416, 1191, 120, 1]]
    }))
    .unwrap();
    let Json(found) = server.find_recurrence_response(find).unwrap();
    let record = found
        .recurrence_json
        .expect("the record is returned by default");
    assert!(record.is_object());
    for form in [record.clone(), json!(record.to_string())] {
        // Each request is deserialized from JSON, as the protocol does; the
        // object form used to fail with "invalid type: map, expected a string".
        let rows: GenerateRecurrenceRowsRequest =
            serde_json::from_value(json!({"recurrence_json": form, "count": 6})).unwrap();
        let Json(rows) = server.generate_recurrence_rows(Parameters(rows)).unwrap();
        assert_eq!(rows.polynomials.len(), 6);
        let theorems: crate::requests::RecurrenceTheoremsRequest =
            serde_json::from_value(json!({"recurrence_json": form})).unwrap();
        server.recurrence_theorems(Parameters(theorems)).unwrap();
        let proofs: crate::requests::DiscoverRecurrenceProofsRequest =
            serde_json::from_value(json!({"recurrence_json": form})).unwrap();
        assert!(proofs.recurrence_json.unwrap().record().is_ok());
        let lifts: crate::requests::VeroneseSectionLiftsRequest =
            serde_json::from_value(json!({"recurrence_json": form})).unwrap();
        assert!(lifts.recurrence_json.record().is_ok());
        let certify: crate::requests::CertifyVeroneseSectionLiftRequest =
            serde_json::from_value(json!({"recurrence_json": form, "candidate": {}})).unwrap();
        assert!(certify.recurrence_json.record().is_ok());
        let bkw: crate::requests::BkwCertificationToolRequest =
            serde_json::from_value(json!({"recurrence_json": form, "max_index": 8})).unwrap();
        assert!(bkw.recurrence_json.record().is_ok());
    }
}

#[test]
fn recurrence_spaces_tool_certifies_and_replays() {
    let server = PolynomialToolsServer::new();
    let request = json!({"source":{"coefficients":[["2"]],"seeds":[["9007199254740993"]]},"shapes":[{"kind":"box","length":1}]});
    let Json(report) = server
        .find_recurrence_spaces(Parameters(RecurrenceSpacesToolRequest {
            request: request.clone(),
        }))
        .unwrap();
    assert_eq!(report["schema"], "polytool.recurrence-spaces.v1");
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            expected_request: Some(request.clone()),
            report_id: None,
        }))
        .unwrap();
    assert_eq!(checked["verified_completed_claims"], true);
    let mut wrong = request.clone();
    wrong["domain_start"] = json!(1);
    assert!(server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            expected_request: Some(wrong),
            report_id: None,
        }))
        .is_err());
    let mut excessive = request;
    excessive["limits"] = json!({"max_columns":1000000});
    assert!(server
        .find_recurrence_spaces(Parameters(RecurrenceSpacesToolRequest {
            request: excessive
        }))
        .is_err());
}

#[test]
fn recurrence_spaces_indexed_automatic_and_leader_coverage() {
    let server = PolynomialToolsServer::new();
    let request = json!({"indexed_source":{"coefficients":[[["0","1"],["0","1"]]],"seeds":[["1"]]},
        "include_leader_coverage":true,"shapes":[{"kind":"automatic_variable_degree","length":1,"index_degree":1}]});
    let Json(report) = server
        .find_recurrence_spaces(Parameters(RecurrenceSpacesToolRequest {
            request: request.clone(),
        }))
        .unwrap();
    assert!(report["results"][0]["propagation"].is_object());
    assert!(report["results"][0]["automatic_degree_bound"].is_object());
    assert!(report["results"][0]["leader_coverage"].is_object());
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            expected_request: Some(request),
            report_id: None,
        }))
        .unwrap();
    assert_eq!(checked["verified_completed_claims"], true);
}

#[test]
fn recurrence_spaces_factorial_rescaling_certifies_and_binds_power() {
    let server = PolynomialToolsServer::new();
    let request = json!({"source":{"coefficients":[["1","1"]],"seeds":[["1"]]},
        "coefficient_rescaling":{"kind":"factorial_power","power":1},
        "shapes":[{"kind":"box","length":2,"index_degree":1,"variable_degree":1,"leading_index_degree":1}]});
    let Json(report) = server
        .find_recurrence_spaces(Parameters(RecurrenceSpacesToolRequest {
            request: request.clone(),
        }))
        .unwrap();
    let result = &report["results"][0];
    assert_eq!(result["status"], "successor_exists");
    assert_eq!(result["rescaling_bound"]["annihilator_power"], 3);
    assert_eq!(
        result["representatives"][0]["formula"],
        "(2 + n) Q[n+2] = (-1 - n) Q[n+0] + (3 + 2n + X) Q[n+1]"
    );
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            expected_request: Some(request.clone()),
            report_id: None,
        }))
        .unwrap();
    assert_eq!(checked["verified_completed_claims"], true);
    let mut other = request;
    other["coefficient_rescaling"]["power"] = json!(2);
    assert!(server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            expected_request: Some(other),
            report_id: None,
        }))
        .is_err());
}

#[test]
fn recurrence_representations_tool_uses_shared_schema_and_global_budget() {
    let server = PolynomialToolsServer::new();
    for limit in [0, 1] {
        let input: FindRecurrenceRequest = serde_json::from_value(json!({
            "coefficients": [["9007199254740993"], ["18014398509481986"],
                ["36028797018963972"], ["72057594037927944"], ["144115188075855888"]],
            "max_rec_len": 1, "max_diff_deg": 0, "max_idx_deg": 0,
            "max_var_deg": 0, "max_candidates": limit
        }))
        .unwrap();
        let Json(report) = server
            .find_recurrence_representations_report(input)
            .unwrap();
        assert_eq!(report["schema"], "polytool.recurrence-representations.v1");
        assert_eq!(report["configurations_considered"], limit);
        if limit == 0 {
            assert_eq!(report["status"], "budget_exhausted");
            assert_eq!(report["coverage"][0]["status"], "incomplete");
        } else {
            assert_eq!(report["status"], "complete");
            assert_eq!(report["representations"][0]["evidence"], "exact_fit");
            assert_eq!(
                report["representations"][0]["recurrence_json"]["initial_polynomials"][0][0],
                "9007199254740993"
            );
        }
    }
}

#[test]
fn recurrence_input_exclusivity_remains_runtime_validated() {
    let empty = FindRecurrenceRequest::default();
    assert!(
        format!("{:?}", parse_recurrence_batch_rational(&empty).unwrap_err())
            .contains("expected exactly one")
    );

    let conflict: FindRecurrenceRequest = serde_json::from_value(json!({
        "coefficients": [[1], [2], [4]],
        "expressions": ["1", "2", "4"]
    }))
    .unwrap();
    assert!(format!(
        "{:?}",
        parse_recurrence_batch_rational(&conflict).unwrap_err()
    )
    .contains("expected exactly one"));
}

#[test]
fn recurrence_search_examples() {
    let server = PolynomialToolsServer::new();
    let Json(geometric) = server
        .find_recurrence_response(FindRecurrenceRequest {
            include_code: Some(true),
            polynomials: Some(vec![
                coeffs(&[1]),
                coeffs(&[2]),
                coeffs(&[4]),
                coeffs(&[8]),
                coeffs(&[16]),
            ]),
            coefficients: None,
            expressions: None,
            text: None,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(geometric.recurrence.as_deref(), Some("P(n) = 2 P(n-1)"));
    assert!(geometric
        .python
        .as_deref()
        .is_some_and(|python| python.contains("def P(n):")));
    let recurrence_json = geometric
        .recurrence_json
        .clone()
        .expect("recurrence JSON output");
    let Json(generated) = server
        .generate_recurrence_rows(Parameters(GenerateRecurrenceRowsRequest {
            recurrence_json: recurrence_json.into(),
            count: Some(6),
            additional_count: None,
        }))
        .unwrap();
    assert_eq!(
        generated.polynomials,
        vec![
            vec!["1".to_string()],
            vec!["2".to_string()],
            vec!["4".to_string()],
            vec!["8".to_string()],
            vec!["16".to_string()],
            vec!["32".to_string()],
        ]
    );

    let Json(fibonacci) = server
        .find_recurrence_response(FindRecurrenceRequest {
            include_code: Some(true),
            polynomials: None,
            coefficients: Some(vec![
                vec![1.into()],
                vec![1.into()],
                vec![2.into()],
                vec![3.into()],
                vec![5.into()],
                vec![8.into()],
            ]),
            expressions: None,
            text: None,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(
        fibonacci.recurrence.as_deref(),
        Some("P(n) = P(n-1) + P(n-2)")
    );

    let Json(expression_geometric) = server
        .find_recurrence_response(FindRecurrenceRequest {
            include_code: Some(true),
            polynomials: None,
            coefficients: None,
            expressions: Some(vec![
                "1".to_string(),
                "2".to_string(),
                "4".to_string(),
                "8".to_string(),
                "16".to_string(),
            ]),
            text: None,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(
        expression_geometric.recurrence.as_deref(),
        Some("P(n) = 2 P(n-1)")
    );

    let Json(rational_geometric) = server
        .find_recurrence_response(FindRecurrenceRequest {
            include_code: Some(true),
            polynomials: None,
            coefficients: Some(vec![
                vec![RationalCoefficientInput::Text("1/2".to_string())],
                vec![RationalCoefficientInput::Text("1/4".to_string())],
                vec![RationalCoefficientInput::Text("1/8".to_string())],
                vec![RationalCoefficientInput::Text("1/16".to_string())],
                vec![RationalCoefficientInput::Text("1/32".to_string())],
            ]),
            expressions: None,
            text: None,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(
        rational_geometric.recurrence.as_deref(),
        Some("P(n) = 1/2 P(n-1)")
    );

    let large = "1267650600228229401496703205376";
    let double_large = "2535301200456458802993406410752";
    let Json(large_geometric) = server
        .find_recurrence_response(FindRecurrenceRequest {
            include_code: Some(true),
            polynomials: None,
            coefficients: Some(vec![
                vec![RationalCoefficientInput::Text(large.to_string())],
                vec![RationalCoefficientInput::Text(double_large.to_string())],
                vec![RationalCoefficientInput::Text(
                    "5070602400912917605986812821504".to_string(),
                )],
                vec![RationalCoefficientInput::Text(
                    "10141204801825835211973625643008".to_string(),
                )],
                vec![RationalCoefficientInput::Text(
                    "20282409603651670423947251286016".to_string(),
                )],
            ]),
            expressions: None,
            text: None,
            ..Default::default()
        })
        .unwrap();
    assert_eq!(
        large_geometric.recurrence.as_deref(),
        Some("P(n) = 2 P(n-1)")
    );
    assert!(large_geometric
        .sage
        .as_deref()
        .is_some_and(|sage| sage.contains(large)));

    let Json(alternating) = server
        .find_recurrence_response(FindRecurrenceRequest {
            include_code: Some(true),
            polynomials: None,
            coefficients: Some(vec![
                vec![1.into()],
                vec![1.into()],
                vec![(-1).into()],
                vec![(-1).into()],
                vec![1.into()],
                vec![1.into()],
                vec![(-1).into()],
                vec![(-1).into()],
            ]),
            expressions: None,
            text: None,
            try_alternating_sign: Some(true),
            max_rec_len: Some(1),
            max_var_deg: Some(0),
            max_idx_deg: Some(0),
            max_diff_deg: Some(0),
            ..Default::default()
        })
        .unwrap();
    assert_eq!(
        alternating.recurrence.as_deref(),
        Some("P(n) = (-1)^n P(n-1)")
    );
    assert!(alternating
        .sage
        .as_deref()
        .is_some_and(|sage| sage.contains("(-1)**n*P(n - 1)")));

    let eulerian = vec![
        coeffs(&[1]),
        coeffs(&[1]),
        coeffs(&[1, 1]),
        coeffs(&[1, 4, 1]),
        coeffs(&[1, 11, 11, 1]),
        coeffs(&[1, 26, 66, 26, 1]),
    ];
    let Json(eulerian_result) = server
        .find_recurrence_response(FindRecurrenceRequest {
            include_code: Some(true),
            polynomials: Some(eulerian),
            coefficients: None,
            expressions: None,
            text: None,
            ..Default::default()
        })
        .unwrap();
    assert!(eulerian_result.found);

    let conflict = parse_recurrence_batch_rational(&FindRecurrenceRequest {
        include_code: Some(true),
        polynomials: Some(vec![coeffs(&[1]), coeffs(&[2]), coeffs(&[4])]),
        coefficients: Some(vec![vec![1.into()], vec![2.into()], vec![4.into()]]),
        expressions: None,
        text: None,
        ..Default::default()
    })
    .unwrap_err();
    assert!(format!("{conflict:?}").contains("expected exactly one"));
}

#[test]
fn recurrence_candidate_budget_has_distinct_mcp_outcomes() {
    let server = PolynomialToolsServer::new();
    let fibonacci = || FindRecurrenceRequest {
        polynomials: None,
        coefficients: Some(vec![
            vec![1.into()],
            vec![1.into()],
            vec![2.into()],
            vec![3.into()],
            vec![5.into()],
        ]),
        expressions: None,
        text: None,
        ..Default::default()
    };

    let mut zero_budget = fibonacci();
    zero_budget.max_candidates = Some(0);
    let Json(exhausted) = server.find_recurrence_response(zero_budget).unwrap();
    assert_eq!(exhausted.status, RecurrenceSearchStatus::BudgetExhausted);
    assert!(!exhausted.found);
    assert_eq!(exhausted.candidates_considered, Some(0));
    assert_eq!(exhausted.candidates_tried, Some(0));

    let mut exact_space = fibonacci();
    // A one-candidate space: no left-hand variants.
    exact_space.max_candidates = Some(1);
    exact_space.min_rec_len = Some(1);
    exact_space.max_rec_len = Some(1);
    exact_space.max_var_deg = Some(0);
    exact_space.max_idx_deg = Some(0);
    exact_space.max_diff_deg = Some(0);
    exact_space.try_laurent = Some(false);
    let Json(not_found) = server.find_recurrence_response(exact_space).unwrap();
    assert_eq!(not_found.status, RecurrenceSearchStatus::NotFound);
    assert_eq!(not_found.candidates_considered, Some(1));

    let Json(found) = server
        .find_recurrence_response(FindRecurrenceRequest {
            polynomials: None,
            coefficients: Some(vec![
                vec![1.into()],
                vec![2.into()],
                vec![4.into()],
                vec![8.into()],
                vec![16.into()],
            ]),
            expressions: None,
            text: None,
            max_candidates: Some(1),
            ..Default::default()
        })
        .unwrap();
    assert_eq!(found.status, RecurrenceSearchStatus::Found);
    assert_eq!(found.candidates_considered, Some(1));
}

#[test]
fn family_check_reports_properties_and_recurrence() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .check_polynomial_family(Parameters(CheckPolynomialFamilyRequest {
            polynomials: Some(vec![
                coeffs(&[1]),
                coeffs(&[2]),
                coeffs(&[4]),
                coeffs(&[8]),
                coeffs(&[16]),
            ]),
            text: None,
            sequence: None,
            max_n: None,
            options: Some(FamilyCheckOptions {
                require_real_rooted: Some(true),
                require_simple_roots: None,
                require_palindromic: None,
                require_gamma_positive: None,
                require_unimodal: None,
                require_log_concave: None,
                require_ultra_log_concave: None,
                check_consecutive_interlacing: Some(false),
                require_consecutive_weak_interlacing: None,
                find_recurrence: Some(true),
            }),
            recurrence_options: None,
            lace: None,
        }))
        .unwrap();

    assert!(response.all_required_checks_passed);
    assert_eq!(response.item_count, 5);
    assert_eq!(
        response
            .recurrence
            .as_ref()
            .and_then(|r| r.recurrence.as_deref()),
        Some("P(n) = 2 P(n-1)")
    );
    assert!(response.markdown.contains("Polynomial properties"));
}

#[test]
fn family_check_can_require_finite_lace_tnn() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .check_polynomial_family(Parameters(CheckPolynomialFamilyRequest {
            polynomials: Some(vec![
                coeffs(&[2, 1]),
                coeffs(&[8, 6, 1]),
                coeffs(&[3, 4, 1]),
            ]),
            text: None,
            sequence: None,
            max_n: None,
            options: None,
            recurrence_options: None,
            lace: Some(LaceCheckRequest {
                block_rows: Some(1),
                block_cols: Some(3),
                max_minor_size: Some(3),
                include_matrix: Some(true),
            }),
        }))
        .unwrap();

    assert!(!response.all_required_checks_passed);
    assert_eq!(
        response.first_failure.as_deref(),
        Some("finite Lace truncation is not TNN up to minors of size 3")
    );
    assert_eq!(
        response.lace.as_ref().map(|l| l.totally_nonnegative),
        Some(false)
    );
    assert!(response
        .lace
        .as_ref()
        .and_then(|l| l.error.as_deref())
        .is_some_and(|error| error.contains("det = -1")));
}

#[test]
fn serializes_bigint_and_bigrational_as_strings() {
    let server = PolynomialToolsServer::new();
    let Json(resultant) = server
        .resultant(Parameters(BigIntPolynomialPairRequest {
            p: bigint_coeffs(&["1", "0", "1"]),
            q: bigint_coeffs(&["-1", "1"]),
        }))
        .unwrap();
    let value = serde_json::to_value(resultant).unwrap();
    assert_eq!(value["resultant"], "2");
    assert_eq!(value["p"]["coefficients"][0], "1");

    let Json(ehrhart) = server
        .ehrhart_hstar(Parameters(EhrhartHstarRequest {
            mode: EhrhartHstarMode::HstarToEhrhart,
            hstar: Some(vec![1.into(), 0.into(), 0.into()]),
            ehrhart_coefficients: None,
            numerator_coefficients: None,
            denominator: None,
        }))
        .unwrap();
    let value = serde_json::to_value(ehrhart).unwrap();
    assert_eq!(value["ehrhart_coefficients"][1], "3/2");
}

#[test]
fn mcp_rejects_oversized_polynomial_and_recurrence_inputs() {
    let oversized_expression = BigIntPolynomialInput {
        coefficients: None,
        expression: Some(format!("x^{MCP_MAX_COEFFICIENTS_PER_POLYNOMIAL}")),
    };
    assert!(parse_required_bigint_polynomial(&oversized_expression, "p")
        .unwrap_err()
        .message
        .contains("MCP limit"));

    let oversized_batch = BigIntPolynomialBatchInput {
        polynomials: Some(vec![coeffs(&[1]); MCP_MAX_BATCH_POLYNOMIALS + 1]),
        text: None,
    };
    assert!(
        format!("{:?}", parse_bigint_batch(&oversized_batch).unwrap_err()).contains("MCP limit")
    );

    let oversized_recurrence_batch = FindRecurrenceRequest {
        polynomials: None,
        coefficients: Some(vec![
            vec![RationalCoefficientInput::from(1)];
            MCP_MAX_RECURRENCE_INPUT_ROWS + 1
        ]),
        expressions: None,
        text: None,
        ..Default::default()
    };
    assert!(format!(
        "{:?}",
        parse_recurrence_batch_rational(&oversized_recurrence_batch).unwrap_err()
    )
    .contains("MCP limit"));

    let excessive_length: RecurrenceSearchOptionsInput =
        serde_json::from_value(json!({ "max_rec_len": MCP_MAX_RECURRENCE_LENGTH + 1 })).unwrap();
    assert!(format!(
        "{:?}",
        apply_recurrence_options(Some(excessive_length)).unwrap_err()
    )
    .contains("maximum recurrence length"));

    let excessive_grid: RecurrenceSearchOptionsInput = serde_json::from_value(json!({
        "max_rec_len": MCP_MAX_RECURRENCE_LENGTH,
        "max_var_deg": MCP_MAX_RECURRENCE_DEGREE,
        "max_idx_deg": MCP_MAX_RECURRENCE_DEGREE,
        "max_diff_deg": MCP_MAX_RECURRENCE_DEGREE
    }))
    .unwrap();
    assert!(format!(
        "{:?}",
        apply_recurrence_options(Some(excessive_grid)).unwrap_err()
    )
    .contains("candidates"));
}

#[test]
fn mcp_bounds_generation_and_reports_exact_conversion_errors() {
    let server = PolynomialToolsServer::new();
    assert!(server
        .generate_sequence(Parameters(GenerateSequenceRequest {
            sequence: SequenceKind::Eulerian,
            max_n: MCP_MAX_SEQUENCE_N + 1,
        }))
        .is_err());

    let nonintegral = server.ehrhart_hstar(Parameters(EhrhartHstarRequest {
        mode: EhrhartHstarMode::EhrhartToHstar,
        hstar: None,
        ehrhart_coefficients: Some(vec!["1/2".to_string()]),
        numerator_coefficients: None,
        denominator: None,
    }));
    assert!(
        format!("{:?}", nonintegral.err().expect("nonintegral error")).contains("not an integer")
    );

    let Json(found) = server
        .find_recurrence_response(FindRecurrenceRequest {
            include_code: Some(true),
            polynomials: Some(vec![coeffs(&[1]), coeffs(&[2]), coeffs(&[4]), coeffs(&[8])]),
            coefficients: None,
            expressions: None,
            text: None,
            ..Default::default()
        })
        .unwrap();
    let recurrence_json = found.recurrence_json.expect("small recurrence found");
    let too_many_rows =
        server.generate_recurrence_rows(Parameters(GenerateRecurrenceRowsRequest {
            recurrence_json: recurrence_json.into(),
            count: Some(MCP_MAX_RECURRENCE_ROWS + 1),
            additional_count: None,
        }));
    assert!(format!("{:?}", too_many_rows.err().expect("row limit error")).contains("MCP limit"));

    let oversized_lace = check_family_lace(
        &vec![normalize_bigint_polynomial(vec![BigInt::from(1)]); 4],
        &LaceCheckRequest {
            block_rows: Some(MCP_MAX_LACE_MATRIX_CELLS),
            block_cols: Some(2),
            max_minor_size: Some(1),
            include_matrix: Some(false),
        },
    );
    assert!(!oversized_lace.totally_nonnegative);
    assert!(oversized_lace
        .error
        .is_some_and(|error| error.contains("exceeds MCP limits")));
}

fn tnn_request(text: &str, chain: bool) -> TotallyNonnegativeNetworkRequest {
    TotallyNonnegativeNetworkRequest {
        polynomials: None,
        text: Some(text.to_string()),
        matrix: None,
        chain: Some(chain),
    }
}

fn int_matrix(rows: &[&[i64]]) -> Vec<Vec<BigIntCoefficientInput>> {
    rows.iter()
        .map(|row| {
            row.iter()
                .map(|&v| BigIntCoefficientInput::from(v))
                .collect()
        })
        .collect()
}

fn brenti_request(text: &str) -> BrentiRecognitionRequest {
    BrentiRecognitionRequest {
        polynomials: None,
        text: Some(text.to_string()),
        first_row_index: None,
        max_target_span: None,
        weights: None,
        max_search_nodes: None,
        max_integer_search_nodes: None,
    }
}

#[test]
fn tnn_network_certifies_pascal_with_chain_polynomials() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .check_tnn_network(Parameters(tnn_request(
            "1,1\n1,2,1\n1,3,3,1\n1,4,6,4,1",
            true,
        )))
        .unwrap();
    assert_eq!(response.input_mode, "polynomials");
    assert!(response.prepended_p0);
    assert!(response.totally_nonnegative);
    assert_eq!(response.failure, None);
    assert_eq!(response.certificate_verified, Some(true));
    let lambda = response.lambda.as_ref().unwrap();
    assert_eq!(lambda.len(), 4);
    for (n, row) in lambda.iter().enumerate() {
        assert_eq!(row, &vec!["1".to_string(); n + 1]);
    }
    let chain = response.chain.as_ref().unwrap();
    assert_eq!(chain.error, None);
    assert_eq!(chain.conclusion_holds, Some(true));
    assert_eq!(chain.contradicts_theorem, Some(false));
    assert_eq!(chain.polynomials[3].polynomial, "t + 6t^2 + 6t^3");
    assert!(chain.polynomials.iter().all(|p| p.roots_in_minus_one_zero));
    assert_eq!(chain.interlacing.len(), 4);
    assert!(chain.interlacing.iter().all(|pair| pair.interlaces));

    let value = serde_json::to_value(&response).unwrap();
    assert_eq!(value["coefficient_matrix"][2], json!(["1", "2", "1"]));
    assert_eq!(value["lambda"][0], json!(["1"]));
}

#[test]
fn tnn_network_guardrail_example_makes_no_row_claim() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .check_tnn_network(Parameters(TotallyNonnegativeNetworkRequest {
            polynomials: None,
            text: None,
            matrix: Some(int_matrix(&[&[1, 0, 0], &[1, 1, 0], &[1, 1, 1]])),
            chain: None,
        }))
        .unwrap();
    assert_eq!(response.input_mode, "matrix");
    assert!(response.totally_nonnegative);
    assert_eq!(response.certificate_verified, Some(true));
    assert_eq!(
        response.lambda,
        Some(vec![
            vec!["1".to_string()],
            vec!["1".to_string(), "0".to_string()]
        ])
    );
    assert_eq!(response.chain, None);
    assert!(response
        .note
        .contains("does not imply that the row polynomials are real-rooted"));
    let value = serde_json::to_value(&response).unwrap();
    assert!(value
        .as_object()
        .unwrap()
        .keys()
        .all(|key| !key.contains("real_rooted")));
}

#[test]
fn tnn_network_reports_negative_minor_and_shape_failures() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .check_tnn_network(Parameters(TotallyNonnegativeNetworkRequest {
            polynomials: None,
            text: None,
            matrix: Some(int_matrix(&[&[1], &[1, 1], &[2, 0, 1]])),
            chain: Some(true),
        }))
        .unwrap();
    assert!(!response.totally_nonnegative);
    assert_eq!(response.lambda, None);
    let failure = response.failure.as_ref().unwrap();
    assert_eq!(failure.kind, "not_tnn");
    assert_eq!(
        failure.witness,
        Some(NegativeMinorItem {
            rows: vec![1, 2],
            cols: vec![0, 1],
            value: "-2".to_string(),
        })
    );
    // The chain polynomials are still reported; the theorem does not apply.
    assert_eq!(
        response.chain.as_ref().unwrap().contradicts_theorem,
        Some(false)
    );

    let Json(non_monic) = server
        .check_tnn_network(Parameters(tnn_request("1,2\n1,2,1", false)))
        .unwrap();
    let failure = non_monic.failure.unwrap();
    assert_eq!(failure.kind, "non_monic_polynomial");
    assert_eq!(
        (failure.row, failure.value.as_deref()),
        (Some(1), Some("2"))
    );
    assert_eq!(non_monic.coefficient_matrix, None);

    let Json(above) = server
        .check_tnn_network(Parameters(TotallyNonnegativeNetworkRequest {
            polynomials: None,
            text: None,
            matrix: Some(int_matrix(&[&[1, 2], &[1, 1]])),
            chain: Some(true),
        }))
        .unwrap();
    assert_eq!(above.failure.unwrap().kind, "nonzero_above_diagonal");
    assert!(above.chain.unwrap().error.is_some());
}

#[test]
fn tnn_network_validates_input_shape_and_limits() {
    let server = PolynomialToolsServer::new();
    let both = server.check_tnn_network(Parameters(TotallyNonnegativeNetworkRequest {
        polynomials: None,
        text: Some("1".to_string()),
        matrix: Some(int_matrix(&[&[1]])),
        chain: None,
    }));
    assert!(format!("{:?}", both.err().unwrap()).contains("exactly one"));
    let bad = server.check_tnn_network(Parameters(tnn_request("1\n1,x", false)));
    assert!(format!("{:?}", bad.err().unwrap()).contains("polynomial 1"));
    let rows = crate::limits::MCP_MAX_TNN_NETWORK_ROWS + 1;
    let too_many = server.check_tnn_network(Parameters(TotallyNonnegativeNetworkRequest {
        polynomials: None,
        text: None,
        matrix: Some(vec![vec![BigIntCoefficientInput::from(1)]; rows]),
        chain: None,
    }));
    assert!(format!("{:?}", too_many.err().unwrap()).contains("MCP limit"));
}

#[test]
fn brenti_recognition_certifies_stirling_and_rejects_eulerian() {
    let server = PolynomialToolsServer::new();
    let mut request = brenti_request("0,1\n0,1,1\n0,1,3,1\n0,1,7,6,1\n0,1,15,25,10,1");
    request.weights = Some(BrentiWeightsInput::Integer);
    let Json(stirling) = server
        .recognize_brenti_strip_digraph(Parameters(request))
        .unwrap();
    assert_eq!(stirling.verdict, "certified");
    assert!(stirling.certified);
    assert_eq!(stirling.certificate_verified, Some(true));
    assert_eq!(stirling.row_indices, Some(vec![1, 2, 3, 4, 5]));
    assert_eq!(stirling.options.weights, "integer");
    let digraph = stirling.digraph.unwrap();
    let edge = |to: usize, weight: usize| StripDigraphEdgeItem {
        to,
        weight: weight.to_string(),
    };
    assert_eq!(digraph.outgoing[0], vec![edge(1, 1)]);
    for (y, outgoing) in digraph.outgoing.iter().enumerate().take(5).skip(1) {
        assert_eq!(*outgoing, vec![edge(y, y), edge(y + 1, 1)]);
    }

    let Json(eulerian) = server
        .recognize_brenti_strip_digraph(Parameters(brenti_request(
            "1,1\n1,4,1\n1,11,11,1\n1,26,66,26,1",
        )))
        .unwrap();
    assert_eq!(eulerian.verdict, "impossible_within_bounds");
    assert!(!eulerian.certified);
    assert_eq!(eulerian.digraph, None);
    assert_eq!(eulerian.supports_checked, Some(0));
    assert!(eulerian.obstruction.is_some());
}

#[test]
fn brenti_recognition_guardrail_budgets_and_limits() {
    let server = PolynomialToolsServer::new();
    let Json(guardrail) = server
        .recognize_brenti_strip_digraph(Parameters(brenti_request("1,1\n1,1,1")))
        .unwrap();
    assert_eq!(guardrail.verdict, "certified");
    assert!(guardrail
        .note
        .contains("does not show that the rows are real-rooted"));

    let mut tiny = brenti_request("1,1,1\n1,2,3,2,1");
    tiny.max_search_nodes = Some(1);
    let Json(inconclusive) = server
        .recognize_brenti_strip_digraph(Parameters(tiny))
        .unwrap();
    assert_eq!(inconclusive.verdict, "inconclusive");
    assert!(inconclusive.reason.is_some());

    let mut huge = brenti_request("1,1");
    huge.max_search_nodes = Some(crate::limits::MCP_MAX_BRENTI_SEARCH_NODES + 1);
    assert!(server
        .recognize_brenti_strip_digraph(Parameters(huge))
        .is_err());
    let mut bad_offset = brenti_request("1,1");
    bad_offset.first_row_index = Some(2);
    assert!(format!(
        "{:?}",
        server
            .recognize_brenti_strip_digraph(Parameters(bad_offset))
            .err()
            .unwrap()
    )
    .contains("first row index"));
    let degree = crate::limits::MCP_MAX_BRENTI_DEGREE + 1;
    let high = brenti_request(&format!("t^{degree}"));
    assert!(format!(
        "{:?}",
        server
            .recognize_brenti_strip_digraph(Parameters(high))
            .err()
            .unwrap()
    )
    .contains("degree"));
}

fn pf_network_request(text: &str) -> PfNetworkRequest {
    PfNetworkRequest {
        polynomials: None,
        text: Some(text.to_string()),
        first_row_index: None,
        max_step_length: None,
        max_rise: None,
        weights: None,
        max_search_nodes: None,
        max_integer_search_nodes: None,
    }
}

#[test]
fn pf_network_certifies_pascal_and_never_one_plus_t_plus_t_squared() {
    let server = PolynomialToolsServer::new();
    let Json(pascal) = server
        .recognize_pf_network(Parameters(pf_network_request("1,1\n1,2,1\n1,3,3,1")))
        .unwrap();
    assert_eq!(pascal.verdict, "certified");
    assert_eq!(pascal.certificate_verified, Some(true));
    assert_eq!(pascal.row_indices, Some(vec![1, 2, 3]));
    let network = pascal.network.unwrap();
    assert_eq!(network.last_column, 3);
    let step = |length: usize, rise: usize| PfNetworkStepItem {
        length,
        rise,
        weight: "1".to_string(),
    };
    assert_eq!(network.steps[0], vec![step(1, 0), step(1, 1)]);
    assert!(pascal.note.contains("Pólya frequency"));
    assert!(pascal
        .note
        .contains("does not certify that the coefficient matrix"));

    let Json(bad) = server
        .recognize_pf_network(Parameters(pf_network_request("1,1\n1,1,1")))
        .unwrap();
    assert_eq!(bad.verdict, "impossible_within_bounds");
    assert!(!bad.certified);
    assert!(bad.obstruction.unwrap().contains("not real-rooted"));

    let Json(eulerian) = server
        .recognize_pf_network(Parameters(pf_network_request(
            "1,1\n1,4,1\n1,11,11,1\n1,26,66,26,1",
        )))
        .unwrap();
    assert_eq!(eulerian.verdict, "impossible_within_bounds");

    let mut tiny = pf_network_request("1,1\n1,2,1\n1,3,3,1");
    tiny.max_search_nodes = Some(1);
    let Json(inconclusive) = server.recognize_pf_network(Parameters(tiny)).unwrap();
    assert_eq!(inconclusive.verdict, "inconclusive");

    let mut long = pf_network_request("1,1");
    long.max_step_length = Some(crate::limits::MCP_MAX_PF_NETWORK_STEP + 1);
    assert!(format!(
        "{:?}",
        server.recognize_pf_network(Parameters(long)).err().unwrap()
    )
    .contains("MCP limit"));
}

fn left_production_request(text: &str, first_row_index: Option<usize>) -> LeftProductionRequest {
    LeftProductionRequest {
        polynomials: None,
        text: Some(text.to_string()),
        first_row_index,
    }
}

#[test]
fn left_production_certifies_stirling_and_rejects_eulerian() {
    let server = PolynomialToolsServer::new();
    let Json(stirling) = server
        .check_left_production_matrix(Parameters(left_production_request(
            "0,1\n0,1,1\n0,1,3,1\n0,1,7,6,1",
            None,
        )))
        .unwrap();
    assert!(stirling.totally_nonnegative);
    assert!(stirling.rows_certified_pf);
    assert_eq!(stirling.certificate_verified, Some(true));
    assert_eq!(stirling.production_matrix[4], vec!["0", "1", "3", "3", "1"]);
    assert!(stirling.production_network.is_some());

    let Json(eulerian) = server
        .check_left_production_matrix(Parameters(left_production_request(
            "1,1\n1,4,1\n1,11,11,1\n1,26,66,26,1",
            None,
        )))
        .unwrap();
    assert!(!eulerian.totally_nonnegative);
    assert!(!eulerian.rows_certified_pf);
    assert_eq!(eulerian.production_matrix[4][2], "-5");
    assert_eq!(eulerian.negative_minor.unwrap().value, "-5");
    assert!(eulerian.note.contains("nothing follows about the rows"));

    let Json(ones) = server
        .check_left_production_matrix(Parameters(left_production_request(
            "1\n1,1\n1,1,1",
            Some(0),
        )))
        .unwrap();
    assert!(!ones.rows_certified_pf);

    let bad =
        server.check_left_production_matrix(Parameters(left_production_request("1,1,1", None)));
    assert!(format!("{:?}", bad.err().unwrap()).contains("degree"));
}

#[test]
fn recurrence_transform_tool_attaches_root_domain_and_enclosures() {
    let server = PolynomialToolsServer::new();
    let request = json!({"oeis_id":"A008292","row_count":6,"root_domain":{},
        "transformation":{"kind":"f_polynomial",
            "schedule":{"first_index":1,"first_degree":0,"step":1}}});
    let Json(report) = server
        .transform_recurrence(Parameters(RecurrenceTransformToolRequest { request }))
        .unwrap();
    let root = &report["root_domain"];
    assert_eq!(root["recurrence_theorem"]["matched"], true);
    assert!(root["claims"]
        .as_array()
        .unwrap()
        .iter()
        .any(|c| c["evidence"] == "completed_recurrence_induction"));
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(checked["verified"], true);

    let Json(enclosures) = server
        .exact_root_enclosures(Parameters(RootEnclosuresToolRequest {
            request: json!({"polynomials": [["0", "-2", "0", "1"]], "max_width": "1/100",
                "interval": {"lower": {"value": "-2"}, "upper": {"value": "2"}}}),
        }))
        .unwrap();
    let item = &enclosures["items"][0];
    assert_eq!(item["real_root_count"], 3);
    assert_eq!(item["roots"][1]["lower"], "0");
    assert_eq!(item["real_rooted_in_interval"], true);
    assert!(server
        .exact_root_enclosures(Parameters(RootEnclosuresToolRequest {
            request: json!({"polynomials": [["1"]], "unknown": 1}),
        }))
        .is_err());
}

#[test]
fn recurrence_transform_tool_transports_and_replays() {
    let server = PolynomialToolsServer::new();
    let request = json!({"oeis_id":"A008292","row_count":6,"search":{},
        "transformation":{"kind":"f_polynomial",
            "schedule":{"first_index":1,"first_degree":0,"step":1}}});
    let Json(report) = server
        .transform_recurrence(Parameters(RecurrenceTransformToolRequest {
            request: request.clone(),
        }))
        .unwrap();
    assert_eq!(report["schema"], "polytool.recurrence-transform.v1");
    assert_eq!(report["transported"]["evidence"], "transported_identity");
    assert_eq!(report["independent_search"]["evidence"], "finite_fit");
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(checked["verified"], true);
    let mut tampered = json!(report);
    tampered["row_origin"] = json!(0);
    assert!(server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(tampered),
            ..Default::default()
        }))
        .is_err());
    let mut excessive = request;
    excessive["limits"] = json!({"max_rows": 1_000_000});
    assert!(server
        .transform_recurrence(Parameters(RecurrenceTransformToolRequest {
            request: excessive
        }))
        .is_err());
}

#[test]
fn recurrence_implicit_tools_transport_assess_and_replay() {
    let server = PolynomialToolsServer::new();
    let request = json!({"oeis_id":"A007318","row_count":6,
        "transformation":{"kind":"diagonal",
            "weight":{"kind":"factorial_power","power":1}}});
    let Json(report) = server
        .transform_recurrence_implicit(Parameters(RecurrenceImplicitToolRequest {
            request: request.clone(),
        }))
        .unwrap();
    assert_eq!(report["schema"], "polytool.recurrence-implicit.v1");
    assert_eq!(report["assessment"]["status"], "equivalent_description");
    assert_eq!(
        report["transports"][0]["relation"]["text"],
        "D Q[n+1] - D Q[n] - Q[n] = 0"
    );
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(checked["verified"], true);
    let mut description = report["description"].clone();
    description["exceptional_index_conditions"] = json!([]);
    let Json(assessment) = server
        .assess_generating_description(Parameters(AssessGeneratingDescriptionToolRequest {
            description,
        }))
        .unwrap();
    assert_eq!(assessment["status"], "certified_consequence");
    let mut tampered = json!(report);
    tampered["row_origin"] = json!(1);
    assert!(server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(tampered),
            ..Default::default()
        }))
        .is_err());
    let mut excessive = request;
    excessive["limits"] = json!({"max_rows": 1_000_000});
    assert!(server
        .transform_recurrence_implicit(Parameters(RecurrenceImplicitToolRequest {
            request: excessive
        }))
        .is_err());
}

#[test]
fn representation_search_tools_round_trip_and_replay() {
    let server = PolynomialToolsServer::new();
    let request = json!({"oeis_id": "A007318", "row_count": 8,
        "limits": {"max_depth": 1},
        "transformations": [{"kind": "diagonal",
            "weight": {"kind": "factorial_power", "power": 1}}]});
    let Json(report) = server
        .search_recurrence_representations(Parameters(RecurrenceRepresentationSearchToolRequest {
            request: request.clone(),
        }))
        .unwrap();
    assert_eq!(
        report["schema"],
        "polytool.recurrence-representation-search.v1"
    );
    assert_eq!(report["status"], "complete");
    let descriptions = report["representations"][1]["descriptions"]
        .as_array()
        .unwrap();
    assert!(descriptions.iter().any(
        |d| d["label"] == "equivalent_generating_description" && d["kind"] == "certified_space"
    ));
    // The MCP JSON is the crate report.
    let parsed: polytool::recurrence::RepresentationSearchReport =
        serde_json::from_value(json!(report)).unwrap();
    assert_eq!(json!(parsed), json!(report));
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(checked["verified"], true);
    let mut tampered = json!(report);
    tampered["representations"][1]["states"][2][0][1] = json!("3");
    assert!(server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(tampered),
            ..Default::default()
        }))
        .is_err());
    let mut excessive = request;
    excessive["limits"] = json!({"max_depth": 100});
    assert!(server
        .search_recurrence_representations(Parameters(RecurrenceRepresentationSearchToolRequest {
            request: excessive
        }))
        .is_err());
}

fn enumerate_request(value: serde_json::Value) -> EnumerateRealRootedRequest {
    serde_json::from_value(value).expect("valid enumerate_real_rooted request")
}

#[test]
fn enumerate_real_rooted_lists_the_cubic_family_in_ascending_order() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .enumerate_real_rooted(Parameters(enumerate_request(json!({
            "degree": 3, "leading_coefficients_descending": [1, 0, -3]
        }))))
        .unwrap();
    assert_eq!(response.command, "enumerate-real-rooted");
    assert_eq!(response.status, "complete");
    assert_eq!(response.limit_reached, None);
    assert_eq!(response.output_coefficient_order, "ascending");
    assert_eq!(response.leading_coefficients_descending, ["1", "0", "-3"]);
    // x^3 - 3x + c is real-rooted exactly for c = -2, ..., 2.
    let expected: Vec<Vec<String>> = (-2..=2)
        .map(|c: i32| vec![c.to_string(), "-3".into(), "0".into(), "1".into()])
        .collect();
    assert_eq!(response.polynomials, expected);
    assert_eq!(response.count, 5);
    assert_eq!(response.stats.results_emitted, 5);
    assert_eq!(response.limits.max_nodes, 5_000);
    assert_eq!(response.limits.max_results, 500);
    assert_eq!(response.limits.max_coefficient_bits, 1_024);
    // The JSON field names are those of the CLI.
    let value = json!(response);
    for field in [
        "command",
        "degree",
        "leading_coefficients_descending",
        "output_coefficient_order",
        "status",
        "limit_reached",
        "limits",
        "count",
        "polynomials",
        "stats",
    ] {
        assert!(value.get(field).is_some(), "missing field {field}");
    }
    assert!(value["limit_reached"].is_null());
    for field in [
        "derivative_levels",
        "nodes_examined",
        "polynomials_by_level",
    ] {
        assert!(value["stats"].get(field).is_some(), "missing stat {field}");
    }
}

#[test]
fn enumerate_real_rooted_accepts_string_coefficients_and_the_cli_alias() {
    let server = PolynomialToolsServer::new();
    let Json(response) = server
        .enumerate_real_rooted(Parameters(enumerate_request(json!({
            "degree": 4, "leading_desc": ["1", "0", "-4"]
        }))))
        .unwrap();
    assert_eq!(response.status, "complete");
    // (x^2 - 2)^2 and x^2 (x^2 - 4) are real-rooted members.
    for expected in [["4", "0", "-4", "0", "1"], ["0", "0", "-4", "0", "1"]] {
        assert!(response
            .polynomials
            .iter()
            .any(|p| p.iter().map(String::as_str).eq(expected)));
    }
    // A negative leading coefficient is allowed.
    let Json(negative) = server
        .enumerate_real_rooted(Parameters(enumerate_request(json!({
            "degree": 3, "leading_coefficients_descending": ["-1", "0", "3"]
        }))))
        .unwrap();
    assert_eq!(negative.count, 5);
}

#[test]
fn enumerate_real_rooted_reports_each_budget_as_a_resource_limit() {
    let server = PolynomialToolsServer::new();
    let Json(by_results) = server
        .enumerate_real_rooted(Parameters(enumerate_request(json!({
            "degree": 3, "leading_coefficients_descending": [1, 0, -3], "max_results": 2
        }))))
        .unwrap();
    assert_eq!(by_results.status, "resource_limit");
    assert_eq!(by_results.limit_reached.as_deref(), Some("max_results"));
    assert_eq!(by_results.count, 2);
    // An initial segment of the complete sorted list.
    assert_eq!(by_results.polynomials[0][0], "-2");
    assert_eq!(by_results.polynomials[1][0], "-1");

    let Json(by_nodes) = server
        .enumerate_real_rooted(Parameters(enumerate_request(json!({
            "degree": 10, "leading_coefficients_descending": [1, 0, -15], "max_nodes": 3
        }))))
        .unwrap();
    assert_eq!(by_nodes.status, "resource_limit");
    assert_eq!(by_nodes.limit_reached.as_deref(), Some("max_nodes"));
    assert!(by_nodes.stats.nodes_examined <= 3);

    let Json(by_bits) = server
        .enumerate_real_rooted(Parameters(enumerate_request(json!({
            "degree": 8, "leading_coefficients_descending": [1, 0, -15],
            "max_coefficient_bits": 4
        }))))
        .unwrap();
    assert_eq!(by_bits.status, "resource_limit");
    assert_eq!(
        by_bits.limit_reached.as_deref(),
        Some("max_coefficient_bits")
    );
}

#[test]
fn enumerate_real_rooted_rejects_invalid_and_excessive_requests() {
    let server = PolynomialToolsServer::new();
    let call = |value: serde_json::Value| {
        server.enumerate_real_rooted(Parameters(enumerate_request(value)))
    };
    let message = |value: serde_json::Value| {
        call(value)
            .err()
            .expect("request is rejected")
            .message
            .to_string()
    };
    assert!(
        message(json!({"degree": 1, "leading_coefficients_descending": [1, 0, 1]}))
            .contains("degree must be at least 2")
    );
    assert!(
        message(json!({"degree": 3, "leading_coefficients_descending": [1, 0]}))
            .contains("leading coefficients")
    );
    assert!(
        message(json!({"degree": 3, "leading_coefficients_descending": [0, 0, 1]}))
            .contains("nonzero")
    );
    assert!(
        message(json!({"degree": 3, "leading_coefficients_descending": [1, 0, "x"]}))
            .contains("invalid integer")
    );
    // Ceilings on the degree, the budgets and the prefix size.
    assert!(
        message(json!({"degree": 33, "leading_coefficients_descending": [1, 0, -3]}))
            .contains("degree = 33 exceeds the MCP limit 32")
    );
    for (name, value) in [
        ("max_search_nodes", 25_001u64),
        ("max_results", 2_001),
        ("max_coefficient_bits", 2_049),
    ] {
        let text = message(json!({"degree": 3,
            "leading_coefficients_descending": [1, 0, -3], name: value}));
        assert!(
            text.contains(name) && text.contains("exceeds the MCP limit"),
            "{text}"
        );
    }
    let huge = format!("1{}", "0".repeat(100));
    assert!(
        message(json!({"degree": 3, "leading_coefficients_descending": [1, 0, huge]}))
            .contains("bits")
    );
    assert!(
        message(json!({"degree": 32, "leading_coefficients_descending": vec![1; 34]}))
            .contains("at most 33 leading coefficients")
    );
    // Unknown fields are refused by the schema.
    assert!(serde_json::from_value::<EnumerateRealRootedRequest>(
        json!({"degree": 3, "leading_coefficients_descending": [1, 0, -3], "unbounded": true})
    )
    .is_err());
}

#[test]
fn enumerate_real_rooted_schema_documents_the_cli_fields() {
    let schema = serde_json::to_value(schemars::schema_for!(EnumerateRealRootedRequest)).unwrap();
    assert_eq!(schema["additionalProperties"], false);
    let properties = schema["properties"].as_object().expect("schema properties");
    for name in [
        "degree",
        "leading_coefficients_descending",
        "max_results",
        "max_search_nodes",
        "max_coefficient_bits",
    ] {
        assert!(properties.contains_key(name), "missing {name}");
    }
    let required = schema["required"].as_array().expect("required fields");
    assert!(required.contains(&json!("degree")));
    assert!(required.contains(&json!("leading_coefficients_descending")));
    assert!(!required.contains(&json!("max_search_nodes")));
}

#[test]
fn implicit_search_tools_find_replay_and_reject_tampering() {
    let server = PolynomialToolsServer::new();
    let request = json!({"oeis_id": "A007318",
        "transformation": {"kind": "diagonal",
            "weight": {"kind": "factorial_power", "power": 1}},
        "supports": [{"role": "implicit_successor", "max_shift": 1, "derivative_order": 1}]});
    let Json(report) = server
        .search_implicit_relations(Parameters(
            crate::requests::ImplicitRelationSearchToolRequest {
                request: request.clone(),
            },
        ))
        .unwrap();
    assert_eq!(report["schema"], "polytool.recurrence-implicit-search.v1");
    let representative = &report["results"][0]["representatives"][0];
    assert_eq!(
        representative["relation"]["text"],
        "D Q[n+1] - D Q[n] - Q[n] = 0"
    );
    assert_eq!(
        representative["relation"]["evidence"],
        "certified_complete_space"
    );
    assert_eq!(
        representative["assessment"]["status"],
        "equivalent_description"
    );
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(checked["verified"], true);
    let mut tampered = json!(report);
    tampered["rows"][3][1] = json!("5");
    assert!(server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(tampered),
            ..Default::default()
        }))
        .is_err());
    let mut excessive = request;
    excessive["limits"] = json!({"max_rows": 100000});
    assert!(server
        .search_implicit_relations(Parameters(
            crate::requests::ImplicitRelationSearchToolRequest { request: excessive }
        ))
        .is_err());
}

#[test]
fn gamma_transport_and_implicit_root_domain_tools() {
    let server = PolynomialToolsServer::new();
    let request = json!({"oeis_id":"A008292","row_count":6,
        "transformation":{"kind":"gamma",
            "schedule":{"first_index":1,"first_degree":0,"step":1}}});
    let Json(report) = server
        .transform_recurrence(Parameters(RecurrenceTransformToolRequest { request }))
        .unwrap();
    assert_eq!(
        report["transported"]["text"],
        "P(n) = (1 - 4t + 2nt) P(n-1) + (t - 4t^2) P'(n-1)"
    );

    let request = json!({"oeis_id":"A007318","row_count":6,"root_domain":{},
        "transformation":{"kind":"diagonal","weight":{"kind":"factorial_power","power":1}}});
    let Json(report) = server
        .transform_recurrence_implicit(Parameters(RecurrenceImplicitToolRequest { request }))
        .unwrap();
    let root = &report["root_domain"];
    assert_eq!(
        root["implications"][0]["theorem"],
        "polya_schur_multiplier_sequence"
    );
    assert!(root["claims"]
        .as_array()
        .unwrap()
        .iter()
        .any(|c| c["evidence"] == "certified_family_invariant"));
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(checked["verified"], true);
}

#[test]
fn vector_representations_and_gamma_systems_through_the_mcp_tools() {
    let server = PolynomialToolsServer::new();
    let schedule = json!({"first_index": 1, "first_degree": 1, "step": 1});
    let request = json!({"oeis_id": "A008292", "row_count": 8,
        "limits": {"max_depth": 2, "max_representations": 8},
        "transformations": [
            {"kind": "symmetric_decomposition", "schedule": schedule},
            {"kind": "f_polynomial", "schedule": schedule}]});
    let Json(report) = server
        .search_recurrence_representations(Parameters(RecurrenceRepresentationSearchToolRequest {
            request,
        }))
        .unwrap();
    let parsed: polytool::recurrence::RepresentationSearchReport =
        serde_json::from_value(json!(report)).unwrap();
    let node = parsed
        .representations
        .iter()
        .find(|n| n.chain == [0, 1])
        .unwrap();
    assert!(node.steps[0].vector_transport.is_some());
    assert!(node
        .descriptions
        .iter()
        .any(|d| d.kind == "transported_vector_system"
            && d.label == "equivalent_generating_description"));
    let Json(checked) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(checked["verified"], true);
    let mut tampered = json!(report);
    tampered["representations"][node.id]["steps"][0]["vector_transport"]["checked_transitions"] =
        json!(0);
    assert!(server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(tampered),
            ..Default::default()
        }))
        .is_err());

    // A rank-two gamma transport: the two-relation system.
    let request = json!({"row_count": 6,
        "source_recurrence": {"schema": "polytool.recurrence.v1", "first_index": 0,
            "initial_polynomials": [["1"]],
            "recurrence": {"terms": [
                {"offset": 1, "deriv_order": 0, "sign": "none",
                 "coeff": {"coeffs": [["1", "2"], ["0", "-1"]]}},
                {"offset": 1, "deriv_order": 1, "sign": "none",
                 "coeff": {"coeffs": [["0", "1", "1"]]}}]}},
        "transformation": {"kind": "gamma",
            "schedule": {"first_index": 0, "first_degree": 0, "step": 1}}});
    let Json(report) = server
        .transform_recurrence(Parameters(RecurrenceTransformToolRequest { request }))
        .unwrap();
    let system = &report["transported"]["system"]["relations"];
    assert_eq!(system[0]["text"], "Q[n+1] - Q[n] = 0");
    assert_eq!(system[1]["text"], "-x D Q[n] = 0");
    assert!(report.get("transport_error").is_none_or(|e| e.is_null()));

    // Complete spaces after a reversal (transported-source theorem).
    let request = json!({"oeis_id": "A007318",
        "transformation": {"kind": "reversal",
            "schedule": {"first_index": 0, "first_degree": 0, "step": 1}},
        "supports": [{"role": "successor", "max_shift": 1, "variable_degree": 1}]});
    let Json(report) = server
        .search_implicit_relations(Parameters(
            crate::requests::ImplicitRelationSearchToolRequest { request },
        ))
        .unwrap();
    assert!(report["source"]["completeness_basis"]
        .as_str()
        .unwrap()
        .contains("transported-source"));
    assert_eq!(report["results"][0]["evidence"], "certified_complete_space");
}

fn i64_batch(polynomials: &[&[i64]]) -> BigIntPolynomialBatchInput {
    BigIntPolynomialBatchInput {
        polynomials: Some(polynomials.iter().map(|values| coeffs(values)).collect()),
        text: None,
    }
}

/// Coefficients (ascending) of the product of the linear factors `t - r`.
fn product_of_linear_factors(roots: &[i64]) -> Vec<i64> {
    roots.iter().fold(vec![1], |acc, &root| {
        let mut next = vec![0; acc.len() + 1];
        for (degree, &c) in acc.iter().enumerate() {
            next[degree + 1] += c;
            next[degree] -= root * c;
        }
        next
    })
}

fn parse_rational_text(text: &str) -> f64 {
    match text.split_once('/') {
        Some((numerator, denominator)) => {
            numerator.parse::<f64>().unwrap() / denominator.parse::<f64>().unwrap()
        }
        None => text.parse::<f64>().unwrap(),
    }
}

#[test]
fn parse_polynomials_normalizes_every_input_form_and_keeps_errors() {
    let server = PolynomialToolsServer::new();
    // Coefficient lists drop trailing zeros; expressions and text lines parse to the
    // same normalized polynomial, so the three forms must agree.
    let Json(coefficients) = server
        .parse_polynomials(Parameters(i64_batch(&[
            &[1, 2, 3, 0, 0],
            &[0],
            &[-4, 0, 1],
        ])))
        .unwrap();
    assert_eq!(coefficients.items.len(), 3);
    assert_eq!(
        coefficients.items[0].coefficients,
        Some(strings(&[1, 2, 3]))
    );
    assert_eq!(coefficients.items[0].degree, Some(2));
    assert_eq!(
        coefficients.items[0].polynomial.as_deref(),
        Some("1 + 2t + 3t^2")
    );
    assert_eq!(
        coefficients.items[2].coefficients,
        Some(strings(&[-4, 0, 1]))
    );

    let Json(expressions) = server
        .parse_polynomials(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![expr("3t^2 + 2t + 1"), expr("t^2 - 4")]),
            text: None,
        }))
        .unwrap();
    assert_eq!(expressions.items[0], coefficients.items[0].clone());
    assert_eq!(
        expressions.items[1].coefficients,
        Some(strings(&[-4, 0, 1]))
    );

    // Plain text: one polynomial per line, a bad line is reported without
    // discarding its neighbors, and indices follow the line order.
    let Json(text) = server
        .parse_polynomials(Parameters(BigIntPolynomialBatchInput {
            polynomials: None,
            text: Some("1,2,3\nnot a polynomial\n1,1".to_string()),
        }))
        .unwrap();
    assert_eq!(text.items.len(), 3);
    assert!(text.items[0].ok && text.items[2].ok);
    assert!(!text.items[1].ok);
    assert!(text.items[1].error.is_some());
    assert!(text.items[1].coefficients.is_none());
    assert_eq!(text.items[1].index, 1);
    assert_eq!(text.items[2].coefficients, Some(strings(&[1, 1])));

    // Exactly one of `polynomials` and `text` must be given.
    assert!(server
        .parse_polynomials(Parameters(BigIntPolynomialBatchInput {
            polynomials: None,
            text: None,
        }))
        .is_err());
}

#[test]
fn interlacing_sequence_reports_chebyshev_pairs_and_malformed_neighbors() {
    let server = PolynomialToolsServer::new();
    // Chebyshev polynomials of the first kind T_0..T_3 (OEIS A028297): the roots
    // cos((2k-1) pi / 2n) of consecutive T_n strictly interlace.
    let chebyshev = BigIntPolynomialBatchInput {
        polynomials: Some(vec![
            bigint_coeffs(&["1"]),
            bigint_coeffs(&["0", "1"]),
            bigint_coeffs(&["-1", "0", "2"]),
            bigint_coeffs(&["0", "-3", "0", "4"]),
        ]),
        text: None,
    };
    let Json(response) = server
        .check_interlacing_sequence(Parameters(chebyshev))
        .unwrap();
    assert_eq!(response.items.len(), 4);
    assert!(response.items.iter().all(|item| item.ok));
    assert_eq!(response.pairs.len(), 3);
    for (index, pair) in response.pairs.iter().enumerate() {
        assert!(pair.ok);
        assert_eq!(pair.pair_index, index);
        assert_eq!((pair.left_index, pair.right_index), (index, index + 1));
        let result = pair.verdict.as_ref().unwrap();
        assert_eq!(result.strict, Some(true), "T_{index}, T_{}", index + 1);
        assert_eq!(result.status, "strictly_interlace");
    }
    assert_eq!(
        response.pairs[2].verdict.as_ref().unwrap().q.degree,
        Some(3)
    );

    // A real-rooted pair that does not interlace: the root 5 lies outside the two roots
    // {0, 3} (equal degrees are not admissible for the directed test and give `None`).
    let Json(response) = server
        .check_interlacing_sequence(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![
                bigint_coeffs(&["-5", "1"]),
                bigint_coeffs(&["0", "-3", "1"]),
            ]),
            text: None,
        }))
        .unwrap();
    let result = response.pairs[0].verdict.as_ref().unwrap();
    assert_eq!(result.strict, Some(false));
    assert_eq!(result.status, "do_not_interlace");

    // A malformed entry makes both adjacent pairs report an error, naming it.
    let Json(response) = server
        .check_interlacing_sequence(Parameters(BigIntPolynomialBatchInput {
            polynomials: None,
            text: Some("1,1\nbad + x\n1,2,1".to_string()),
        }))
        .unwrap();
    assert_eq!(response.items.len(), 3);
    assert!(!response.items[1].ok);
    assert_eq!(response.pairs.len(), 2);
    for pair in &response.pairs {
        assert!(!pair.ok);
        assert!(pair.verdict.is_none());
        assert!(pair.error.as_deref().unwrap().contains("polynomial 1"));
    }

    // Fewer than two polynomials give no pairs.
    let Json(single) = server
        .check_interlacing_sequence(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![bigint_coeffs(&["1", "1"])]),
            text: None,
        }))
        .unwrap();
    assert_eq!(single.items.len(), 1);
    assert!(single.pairs.is_empty());
}

#[test]
fn real_roots_returns_distinct_roots_within_documented_accuracy() {
    let server = PolynomialToolsServer::new();
    // (t + 3) t (t - 1) (t - 2)^2: distinct roots -3, 0, 1, 2, reported increasing and
    // without multiplicity; roots of linear factors and 0 are exact.
    let repeated = product_of_linear_factors(&[-3, 0, 1, 2, 2]);
    // t^2 - 2 has roots +-sqrt(2), approximated by midpoints of isolating intervals
    // of width at most 1e-6.
    let Json(response) = server
        .real_roots(Parameters(i64_batch(&[
            &repeated,
            &[-2, 0, 1],
            &[1, 0, 1],
            &[5],
        ])))
        .unwrap();
    assert_eq!(response.items.len(), 4);

    let first = &response.items[0];
    assert_eq!(first.real_rooted, Some(true));
    let roots: Vec<f64> = first
        .roots
        .as_ref()
        .unwrap()
        .iter()
        .map(|root| parse_rational_text(root))
        .collect();
    assert_eq!(roots.len(), 4);
    for (found, expected) in roots.iter().zip([-3.0, 0.0, 1.0, 2.0]) {
        assert!((found - expected).abs() < 1e-6, "{found} vs {expected}");
    }

    let second = &response.items[1];
    let roots: Vec<f64> = second
        .roots
        .as_ref()
        .unwrap()
        .iter()
        .map(|root| parse_rational_text(root))
        .collect();
    assert_eq!(roots.len(), 2);
    assert!((roots[0] + 2.0_f64.sqrt()).abs() < 1e-6);
    assert!((roots[1] - 2.0_f64.sqrt()).abs() < 1e-6);

    // t^2 + 1 has no real roots; a nonzero constant is real-rooted with no roots.
    assert_eq!(response.items[2].real_rooted, Some(false));
    assert!(response.items[2].roots.is_none());
    assert_eq!(response.items[3].real_rooted, Some(true));
    assert_eq!(response.items[3].roots, Some(vec![]));

    // A malformed entry is reported in place.
    let Json(response) = server
        .real_roots(Parameters(BigIntPolynomialBatchInput {
            polynomials: None,
            text: Some("-1,1\nbad + x".to_string()),
        }))
        .unwrap();
    assert_eq!(response.items[0].roots, Some(vec!["1".to_string()]));
    assert!(!response.items[1].ok);
    assert!(response.items[1].error.is_some());
    assert!(response.items[1].real_rooted.is_none());
}

#[test]
fn analyze_decomposition_reports_symmetric_decomposition_of_a_small_example() {
    let server = PolynomialToolsServer::new();
    // h = 1 + 4t + 2t^2 = a + t b with a = 1 + 3t + t^2 (symmetric about d/2 = 1) and
    // b = 1 + t (symmetric about (d-1)/2): a + t b = 1 + 4t + 2t^2.  Then
    // f(h) = (1+t)^2 + 4t(1+t) + 2t^2 = 1 + 6t + 7t^2, and the magic coordinates
    // (1, 2, -1) satisfy h = (1+t)^2 + 2t(1+t) - t^2.
    let Json(response) = server
        .analyze_decomposition(Parameters(i64_batch(&[&[1, 4, 2]])))
        .unwrap();
    let item = &response.items[0];
    assert!(item.ok);
    let report = item.report.as_ref().unwrap();
    assert_eq!(report.polynomial.coefficients, strings(&[1, 4, 2]));
    assert_eq!(report.polynomial.degree, Some(2));
    assert_eq!(report.reciprocal.coefficients, strings(&[2, 4, 1]));
    assert_eq!(report.a.coefficients, strings(&[1, 3, 1]));
    assert_eq!(report.b.coefficients, strings(&[1, 1]));
    // Recomposition p = a + t b.
    let parse = |values: &[String]| -> Vec<BigInt> {
        values.iter().map(|value| value.parse().unwrap()).collect()
    };
    let mut recomposed = parse(&report.a.coefficients);
    for (degree, c) in parse(&report.b.coefficients).into_iter().enumerate() {
        recomposed[degree + 1] += c;
    }
    assert_eq!(recomposed, parse(&report.polynomial.coefficients));
    assert!(report.a_real_rooted && report.b_real_rooted);
    assert_eq!(report.b_interlaces_a, Some(true));
    assert_eq!(report.reciprocal_interlaces_input, Some(true));
    assert!(report.alternatingly_increasing);
    assert_eq!(report.f_polynomial.coefficients, strings(&[1, 6, 7]));
    assert_eq!(report.r_transform_of_f.coefficients, strings(&[2, 8, 7]));
    assert_eq!(report.r_a.coefficients, strings(&[1, 5, 5]));
    assert_eq!(report.r_b.coefficients, strings(&[1, 2]));
    assert_eq!(report.r_interlaces_f, Some(true));
    assert_eq!(report.magic.coordinates, vec!["1", "2", "-1"]);
    assert_eq!(report.magic.left_partial_sums, vec!["1", "3"]);
    assert_eq!(report.magic.right_partial_sums, vec!["-1", "1"]);
    assert_eq!(report.magic.partial_sum_checks, vec![false, false]);
    assert!(!report.magic.all_nonnegative);
    assert!(!report.magic.left_leq_right);

    // (1 + 2t)^3 = ((1 + t) + t)^3 has magic coordinates (1, 3, 3, 1) (binomial
    // coefficients), equal left and right partial sums (1, 4), so every check holds.
    let Json(response) = server
        .analyze_decomposition(Parameters(i64_batch(&[&[1, 6, 12, 8]])))
        .unwrap();
    let magic = &response.items[0].report.as_ref().unwrap().magic;
    assert_eq!(magic.coordinates, vec!["1", "3", "3", "1"]);
    assert_eq!(magic.left_partial_sums, vec!["1", "4"]);
    assert_eq!(magic.right_partial_sums, vec!["1", "4"]);
    assert_eq!(magic.partial_sum_checks, vec![true, true]);
    assert!(magic.all_nonnegative && magic.left_leq_right);

    // A malformed entry is reported in place; supplying both input forms is an error.
    let Json(response) = server
        .analyze_decomposition(Parameters(BigIntPolynomialBatchInput {
            polynomials: None,
            text: Some("1,4,2\nbad + x".to_string()),
        }))
        .unwrap();
    assert!(response.items[0].ok);
    assert!(!response.items[1].ok);
    assert!(response.items[1].report.is_none());
    assert!(response.items[1].error.is_some());
    assert!(server
        .analyze_decomposition(Parameters(BigIntPolynomialBatchInput {
            polynomials: Some(vec![coeffs(&[1, 4, 1])]),
            text: Some("1,1".to_string()),
        }))
        .is_err());
}

const VERONESE_WORKED_JSON: &str = r#"{"schema":"polytool.recurrence.v1","first_index":0,
"initial_polynomials":[["1"],["1"]],"recurrence":{"terms":[
{"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["2"]]}},
{"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-1","1"]]}}]}}"#;

fn veronese_request(json: &str) -> crate::requests::VeroneseSectionLiftsRequest {
    crate::requests::VeroneseSectionLiftsRequest {
        recurrence_json: json.to_string().into(),
        ..Default::default()
    }
}

#[test]
fn veronese_section_lifts_validates_input_and_limits() {
    let server = PolynomialToolsServer::new();
    // Over-limit options are rejected before any search.
    for request in [
        crate::requests::VeroneseSectionLiftsRequest {
            max_modulus: Some(7),
            ..veronese_request(VERONESE_WORKED_JSON)
        },
        crate::requests::VeroneseSectionLiftsRequest {
            parent_rows: Some(65),
            ..veronese_request(VERONESE_WORKED_JSON)
        },
        crate::requests::VeroneseSectionLiftsRequest {
            max_candidates: Some(4097),
            ..veronese_request(VERONESE_WORKED_JSON)
        },
    ] {
        assert!(server
            .find_veronese_section_lifts(Parameters(request))
            .is_err());
    }
    // Unsupported recurrences (alternating sign) and malformed JSON are errors.
    let alternating = VERONESE_WORKED_JSON.replacen("\"none\"", "\"alternating_n\"", 1);
    let Err(error) = server.find_veronese_section_lifts(Parameters(veronese_request(&alternating)))
    else {
        panic!("alternating recurrence accepted")
    };
    assert!(error.message.contains("alternating"));
    assert!(server
        .find_veronese_section_lifts(Parameters(veronese_request("{}")))
        .is_err());
    // The order cap.
    let terms: Vec<String> = (1..=13)
        .map(|offset| {
            format!(
                r#"{{"offset":{offset},"deriv_order":0,"sign":"none","coeff":{{"coeffs":[["1"]]}}}}"#
            )
        })
        .collect();
    let long = format!(
        r#"{{"schema":"polytool.recurrence.v1","first_index":0,"initial_polynomials":[{}],"recurrence":{{"terms":[{}]}}}}"#,
        vec![r#"["1"]"#; 13].join(","),
        terms.join(",")
    );
    let Err(error) = server.find_veronese_section_lifts(Parameters(veronese_request(&long))) else {
        panic!("order-13 recurrence accepted")
    };
    assert!(error.message.contains("order 13"));
}

#[test]
fn veronese_section_lifts_finds_the_worked_example() {
    let server = PolynomialToolsServer::new();
    let Json(report) = server
        .find_veronese_section_lifts(Parameters(veronese_request(VERONESE_WORKED_JSON)))
        .unwrap();
    assert_eq!(report["schema"], "polytool.recurrence-veronese-lifts.v1");
    assert_eq!(
        report["input_characteristic_polynomial_text"],
        "L^2 - 2L + 1 - y"
    );
    let best = &report["lifts"][0];
    assert_eq!(best["status"], "proved_product_parent");
    assert_eq!(best["modulus"], 2);
    assert_eq!(best["residue"], 0);
    assert_eq!(best["parent_characteristic_polynomial_text"], "L - 1 - x");
    // The parent record feeds generate_recurrence_rows: (1 + x)^n.
    let Json(rows) = server
        .generate_recurrence_rows(Parameters(GenerateRecurrenceRowsRequest {
            recurrence_json: best["parent_recurrence"].to_string().into(),
            count: Some(4),
            additional_count: None,
        }))
        .unwrap();
    assert_eq!(rows.polynomials[3], vec!["1", "3", "3", "1"]);
    assert_eq!(report["exhausted_budget"], false);
}

fn certify_request(
    candidate: serde_json::Value,
) -> crate::requests::CertifyVeroneseSectionLiftRequest {
    crate::requests::CertifyVeroneseSectionLiftRequest {
        recurrence_json: VERONESE_WORKED_JSON.into(),
        candidate,
        ..Default::default()
    }
}

fn binomial_parent_candidate(modulus: usize, residue: usize) -> serde_json::Value {
    json!({
        "modulus": modulus,
        "residue": residue,
        "parent": {
            "schema": "polytool.recurrence.v1",
            "first_index": 0,
            "initial_polynomials": [["1"]],
            "recurrence": {"terms": [
                {"offset": 1, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["1", "1"]]}}
            ]}
        }
    })
}

#[test]
fn certify_veronese_section_lift_proves_the_worked_example() {
    let server = PolynomialToolsServer::new();
    let Json(report) = server
        .certify_veronese_section_lift(Parameters(certify_request(binomial_parent_candidate(2, 0))))
        .unwrap();
    assert_eq!(
        report["schema"],
        "polytool.recurrence-veronese-certificate.v1"
    );
    assert_eq!(report["verdict"], "proved");
    assert_eq!(report["identity"]["status"], "certified");
    assert_eq!(report["identity"]["kind"], "forward_division");
    assert_eq!(report["parent_proof"]["route"], "periodic_product");
    assert_eq!(report["lean_replay"], "not_attempted");
    // The report deserializes and replays in the library.
    let value = serde_json::Value::Object(report.into_iter().collect());
    let certification: polytool::recurrence::VeroneseSectionCertification =
        serde_json::from_value(value).unwrap();
    certification.verify().unwrap();

    // The odd sections of (1 + x)^n differ: refuted with the index.
    let Json(report) = server
        .certify_veronese_section_lift(Parameters(certify_request(binomial_parent_candidate(2, 1))))
        .unwrap();
    assert_eq!(report["verdict"], "identity_refuted");
    assert_eq!(report["identity"]["index"], 0);
}

#[test]
fn certify_veronese_section_lift_validates_limits() {
    let server = PolynomialToolsServer::new();
    let over = [
        crate::requests::CertifyVeroneseSectionLiftRequest {
            checked_rows: Some(65),
            ..certify_request(binomial_parent_candidate(2, 0))
        },
        certify_request(binomial_parent_candidate(5, 0)),
        certify_request(json!({"modulus": 2})),
        crate::requests::CertifyVeroneseSectionLiftRequest {
            attestations: Some(vec![json!({}); 9]),
            ..certify_request(binomial_parent_candidate(2, 0))
        },
        crate::requests::CertifyVeroneseSectionLiftRequest {
            attestations: Some(vec![json!({"label": "x"})]),
            ..certify_request(binomial_parent_candidate(2, 0))
        },
    ];
    for request in over {
        assert!(server
            .certify_veronese_section_lift(Parameters(request))
            .is_err());
    }
}

#[test]
fn renamed_request_fields_accept_old_and_new_names() {
    let new: FindRecurrenceRequest = serde_json::from_value(json!({
        "coefficients": [[1], [2], [4], [8], [16]],
        "min_recurrence_length": 1,
        "max_recurrence_length": 1,
        "max_variable_degree": 0,
        "max_index_degree": 0,
        "max_derivative_order": 0,
        "max_inhomogeneous_variable_degree": 1,
        "max_denominator_index_degree": 1,
        "max_laurent_power": 1,
        "min_equation_margin": 1,
        "no_held_out_rows": false,
        "max_candidates": 1
    }))
    .unwrap();
    let old: FindRecurrenceRequest = serde_json::from_value(json!({
        "coefficients": [[1], [2], [4], [8], [16]],
        "min_rec_len": 1,
        "max_rec_len": 1,
        "max_var_deg": 0,
        "max_idx_deg": 0,
        "max_diff_deg": 0,
        "max_inhomo_var_deg": 1,
        "max_denom_idx_deg": 1,
        "max_laurent_x_power": 1,
        "min_margin": 1,
        "no_verify": false,
        "max_candidates": 1
    }))
    .unwrap();
    assert_eq!(
        serde_json::to_value(&new).unwrap(),
        serde_json::to_value(&old).unwrap()
    );
    let server = PolynomialToolsServer::new();
    let Json(new_result) = server.find_recurrence_response(new).unwrap();
    let Json(old_result) = server.find_recurrence_response(old).unwrap();
    assert_eq!(
        serde_json::to_value(&new_result).unwrap(),
        serde_json::to_value(&old_result).unwrap()
    );

    let schema = serde_json::to_value(schemars::schema_for!(FindRecurrenceRequest)).unwrap();
    let properties = schema["properties"].as_object().unwrap();
    assert!(properties.contains_key("max_recurrence_length"));
    assert!(!properties.contains_key("max_rec_len"));

    for (old, new) in [
        (
            json!({"id": "A008292", "rows": 3, "first_row": 2}),
            json!({"id": "A008292", "count": 3, "from_index": 2}),
        ),
        (
            json!({"id": "A008292", "rows": 3}),
            json!({"id": "A008292", "count": 3}),
        ),
    ] {
        let old: GenerateFamilyRowsRequest = serde_json::from_value(old).unwrap();
        let new: GenerateFamilyRowsRequest = serde_json::from_value(new).unwrap();
        let Json(old) = server.generate_family_rows(Parameters(old)).unwrap();
        let Json(new) = server.generate_family_rows(Parameters(new)).unwrap();
        assert_eq!(old, new);
        assert_eq!(new.rows[0].n, new.first_row);
    }
    let old: DiscoverRecurrenceProofsRequest =
        serde_json::from_value(json!({"recurrence_json": "{}", "maximum_start_delay": 2})).unwrap();
    let new: DiscoverRecurrenceProofsRequest =
        serde_json::from_value(json!({"recurrence_json": "{}", "max_start_delay": 2})).unwrap();
    assert_eq!(old.maximum_start_delay, new.maximum_start_delay);
    for request in [
        json!({"text": "1\n1,1\n1,4,1", "first_row_index": 1}),
        json!({"text": "1\n1,1\n1,4,1", "first_index": 1}),
    ] {
        let request: LeftProductionRequest = serde_json::from_value(request).unwrap();
        assert_eq!(request.first_row_index, Some(1));
    }
    let request: GenerateRecurrenceRowsRequest =
        serde_json::from_value(json!({"recurrence_json": "{}", "count": 3, "additional_count": 1}))
            .unwrap();
    assert_eq!(
        (request.count, request.additional_count),
        (Some(3), Some(1))
    );
    let request: CyclicSievingSequenceRequest =
        serde_json::from_value(json!({"text": "1", "order_offsets": [0]})).unwrap();
    assert_eq!(request.offsets, Some(vec![0]));
}

/// A successful response must contain every property its advertised output
/// schema requires (MCP clients validate structured content against it).
fn assert_required_properties_present<T: serde::Serialize + schemars::JsonSchema>(value: &T) {
    let schema = serde_json::to_value(schemars::schema_for!(T)).unwrap();
    let value = serde_json::to_value(value).unwrap();
    let required = schema["required"].as_array().cloned().unwrap_or_default();
    for property in required {
        let name = property.as_str().unwrap();
        assert!(
            value.get(name).is_some(),
            "required property {name:?} missing from {value}"
        );
    }
}

#[test]
fn successful_responses_contain_every_required_schema_property() {
    let server = PolynomialToolsServer::new();
    let request: FindRecurrenceRequest = serde_json::from_value(json!({
        "coefficients": [[1], [2], [4], [8], [16]],
        "max_recurrence_length": 1,
        "max_variable_degree": 0,
        "max_index_degree": 0,
        "max_derivative_order": 0
    }))
    .unwrap();
    let Json(found) = server.find_recurrence_response(request).unwrap();
    assert!(found.parse_errors.is_empty());
    assert_required_properties_present(&found);
    let schema = serde_json::to_value(schemars::schema_for!(
        crate::responses::FindRecurrenceResponse
    ))
    .unwrap();
    let required = schema["required"].as_array().cloned().unwrap_or_default();
    assert!(!required.contains(&json!("parse_errors")));
    for (schema, fields) in [(
        serde_json::to_value(schemars::schema_for!(
            crate::responses::CheckPolynomialFamilyResponse
        ))
        .unwrap(),
        &["parse_errors", "consecutive_pairs"][..],
    )] {
        let required = schema["required"].as_array().cloned().unwrap_or_default();
        for field in fields {
            assert!(
                !required.contains(&json!(field)),
                "{field} must not be required"
            );
        }
    }
}

/// A field omitted from the JSON when empty must also be optional in the
/// schema: `skip_serializing_if` on a non-`Option` field needs `default`.
#[test]
fn skipped_response_fields_are_optional_in_the_schema() {
    let source = include_str!("responses.rs");
    let lines: Vec<&str> = source.lines().collect();
    for (index, line) in lines.iter().enumerate() {
        if !line.contains("skip_serializing_if") || line.contains("default") {
            continue;
        }
        let field = lines[index + 1..]
            .iter()
            .find(|next| {
                !next.trim_start().starts_with("#[") && !next.trim_start().starts_with("///")
            })
            .unwrap();
        assert!(
            field.contains(": Option<"),
            "responses.rs:{}: `{}` is skipped when empty but required in the schema; add `default`",
            index + 1,
            field.trim()
        );
    }
}

#[test]
fn recurrence_presentations_share_seeds_normalization_and_checked_lean() {
    let server = PolynomialToolsServer::new();
    let request: FindRecurrenceRequest = serde_json::from_value(json!({
        "include_code":true, "coefficients":[[1],[2],[4],[8],[16],[32]],
        "max_recurrence_length":1, "max_variable_degree":0,
        "max_index_degree":0, "max_derivative_order":0, "lean_name":"Rows"
    }))
    .unwrap();
    let Json(response) = server.find_recurrence_response(request).unwrap();
    let nested: serde_json::Value = response.recurrence_json.clone().unwrap();
    assert_eq!(nested["presentation"]["start_index"], 2);
    assert_eq!(nested["initial_polynomials"].as_array().unwrap().len(), 1);
    assert!(nested["normalized_recurrence"].is_object());
    assert!(response.latex.unwrap().contains("(n \\geq 2)"));
    assert!(response
        .lean
        .as_ref()
        .unwrap()
        .contains("def Rows : ℕ → ℝ[X]"));
    assert_eq!(nested["lean"].as_str().unwrap(), response.lean.unwrap());
    assert!(response.lean_reason.is_none());
    let invalid: FindRecurrenceRequest = serde_json::from_value(json!({
        "include_code":true, "coefficients":[[1],[2],[4]], "lean_name":"Bad Name"
    }))
    .unwrap();
    assert!(server.find_recurrence_response(invalid).is_err());
    let unnamed: FindRecurrenceRequest = serde_json::from_value(json!({
        "coefficients": [[1],[2],[4]], "lean_theorems": true
    }))
    .unwrap();
    assert!(server.find_recurrence_response(unnamed.clone()).is_err());
    assert!(server
        .find_recurrence_representations_report(unnamed)
        .is_err());
}

#[test]
fn recurrence_lean_fields_are_opt_in_in_responses_records_and_menus() {
    let server = PolynomialToolsServer::new();
    for name in [None, Some("Rows")] {
        let mut source = json!({
            "include_code":true, "coefficients":[[1],[2],[4],[8],[16],[32],[64],[128]],
            "max_recurrence_length":1, "max_variable_degree":0,
            "max_index_degree":0, "max_derivative_order":0
        });
        if let Some(name) = name {
            source["lean_name"] = json!(name);
            source["lean_theorems"] = json!(true);
        }
        let request: FindRecurrenceRequest = serde_json::from_value(source.clone()).unwrap();
        let Json(response) = server.find_recurrence_response(request).unwrap();
        let record: serde_json::Value = response.recurrence_json.clone().unwrap();
        assert_eq!(
            record.get("real_rooted_from_index").cloned(),
            name.map(|_| json!(0))
        );
        assert!(record["presentation"].is_object());
        assert!(record["normalized_recurrence"].is_object());
        assert_eq!(record.get("lean").is_some(), name.is_some());
        assert!(record.get("lean_reason").is_none());
        let response = serde_json::to_value(response).unwrap();
        assert_eq!(response.get("lean").is_some(), name.is_some());
        assert!(response.get("lean_reason").is_none());

        let request: FindRecurrenceRequest = serde_json::from_value(source.clone()).unwrap();
        let Json(menu) = server
            .find_recurrence_representations_report(request)
            .unwrap();
        let entries = menu["representations"].as_array().unwrap();
        assert!(!entries.is_empty());
        for (index, entry) in entries.iter().enumerate() {
            let record = &entry["recurrence_json"];
            assert_eq!(record.get("lean").is_some(), name.is_some());
            assert!(record.get("lean_reason").is_none());
            if let Some(name) = name {
                assert!(record["lean"]
                    .as_str()
                    .unwrap()
                    .contains(&format!("theorem {name}_{index}_splits (n : ℕ) :")));
            }
        }
        source["include_code"] = json!(false);
        let request: FindRecurrenceRequest = serde_json::from_value(source).unwrap();
        let Json(compact) = server.find_recurrence_response(request).unwrap();
        let compact = serde_json::to_value(compact).unwrap();
        assert!(compact.get("lean").is_none());
        assert!(compact.get("lean_reason").is_none());
    }
}

#[test]
fn recurrence_lean_refusal_requires_an_explicit_name() {
    let record: polytool::recurrence::RecurrenceJson = serde_json::from_value(json!({
        "schema":"polytool.recurrence.v1", "first_index":0,
        "initial_polynomials":[["0","1"]],
        "recurrence":{"denominator":{"coeffs":[["-20"],["1"]]},
            "terms":[{"offset":1,"deriv_order":0,"sign":"none",
                "coeff":{"coeffs":[["1"],["1"]]}}]}
    }))
    .unwrap();
    let (rule, first, seeds) = record.to_recurrence_parts().unwrap();
    let rows: Vec<Vec<String>> = rule
        .generate_rows_rational(&seeds, first, 12)
        .unwrap()
        .iter()
        .map(|row| row.iter().map(ToString::to_string).collect())
        .collect();
    let server = PolynomialToolsServer::new();
    for name in [None, Some("Rows")] {
        let mut source = json!({
            "include_code":true, "coefficients":rows, "max_recurrence_length":1,
            "max_variable_degree":1, "max_index_degree":1, "max_derivative_order":0,
            "try_denominator":true, "max_denominator_variable_degree":1,
            "max_denominator_index_degree":1
        });
        if let Some(name) = name {
            source["lean_name"] = json!(name);
        }
        let request: FindRecurrenceRequest = serde_json::from_value(source).unwrap();
        let Json(response) = server.find_recurrence_response(request).unwrap();
        let record: serde_json::Value = response.recurrence_json.clone().unwrap();
        assert!(record.get("lean").is_none());
        assert_eq!(record.get("lean_reason").is_some(), name.is_some());
        assert!(response.lean.is_none());
        assert_eq!(response.lean_reason.is_some(), name.is_some());
        if name.is_some() {
            assert!(response
                .lean_reason
                .unwrap()
                .contains("need rows through index"));
        }
    }
}

#[test]
fn recurrence_code_exports_keep_extended_seeds_and_fitted_scaling() {
    let server = PolynomialToolsServer::new();
    let request: FindRecurrenceRequest = serde_json::from_value(json!({
        "include_code":true, "coefficients":[[1],[-1,1],[-1,0,1],[-1,-1,1,1],[-1,-2,0,2,1],
            [-1,-3,-2,2,3,1],[-1,-4,-5,0,5,4,1],[-1,-5,-9,-5,5,9,5,1]]
    }))
    .unwrap();
    let Json(response) = server.find_recurrence_response(request).unwrap();
    let record: serde_json::Value = response.recurrence_json.clone().unwrap();
    assert_eq!(record["initial_polynomials"].as_array().unwrap().len(), 2);
    let python = response.python.unwrap();
    assert!(python.contains("    1: [1],"), "{python}");
    assert!(python.contains("    2: [-1, 1],"), "{python}");
    assert!(!python.contains("    3: ["));
    let sage = response.sage.unwrap();
    assert!(sage.contains("    1: R([1]),"), "{sage}");
    assert!(sage.contains("    2: R([-1, 1]),"), "{sage}");
    assert!(!sage.contains("    3: R(["));
    let mathematica = response.mathematica.unwrap();
    assert!(mathematica.contains("P[1, t_] := 1;"), "{mathematica}");
    assert!(mathematica.contains("P[2, t_] := -1 + t;"), "{mathematica}");
    assert!(!mathematica.contains("P[3, t_] :="));
    assert!(mathematica.contains("n >= 3"));
    let request: FindRecurrenceRequest = serde_json::from_value(json!({
        "include_code":true, "coefficients":[["1"],["1/2"],["1/4"],["1/8"],["1/16"],["1/32"]]
    }))
    .unwrap();
    let Json(response) = server.find_recurrence_response(request).unwrap();
    assert_eq!(response.recurrence.as_deref(), Some("P(n) = 1/2 P(n-1)"));
    assert!(response.latex.unwrap().contains("$2 P_{n} = P_{n-1}"));
}

#[test]
fn coefficient_list_family_emits_empty_parse_errors_and_matches_schema() {
    let server = PolynomialToolsServer::new();
    let request = serde_json::from_value(json!({
        "polynomials": [{"coefficients": [1, 1, 1]}, {"coefficients": [1, 2, 1]}],
        "options": {"find_recurrence": false}
    }))
    .unwrap();
    let Json(response) = server.check_polynomial_family(Parameters(request)).unwrap();
    assert_required_properties_present(&response);
    let value = serde_json::to_value(&response).unwrap();
    assert_eq!(value["parse_errors"], json!([]));
    assert_eq!(value["item_count"], 2);
}

#[test]
fn interlacing_refinement_tool_checks_replays_and_rejects_tampering() {
    let entry = polytool::oeis::by_id("A124324").unwrap();
    let (rule, seeds) = entry.recurrence_parts().unwrap();
    let recurrence = polytool::recurrence::RecurrenceJson::from_recurrence_rational(
        &rule,
        entry.recurrence_first_index,
        &seeds,
        None,
    );
    let server = PolynomialToolsServer::new();
    let Json(help) = server
        .tool_help(Parameters(crate::requests::ToolHelpRequest {
            tool: "discover_interlacing_refinements".into(),
        }))
        .unwrap();
    assert!(
        help["help"].as_str().unwrap().contains("maximum_supports")
            || help["help"].as_str().unwrap().contains("active-support")
    );

    let Json(report) = server
        .discover_interlacing_refinements(Parameters(
            crate::requests::InterlacingRefinementToolRequest {
                request: json!({"recurrence":recurrence,"limits":{"maximum_candidates":1}}),
            },
        ))
        .unwrap();
    assert_eq!(report["status"], "proved");
    let Json(replay) = server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(json!(report)),
            ..Default::default()
        }))
        .unwrap();
    assert_eq!(replay["verified"], true);
    assert_eq!(replay["schema"], "polytool.interlacing-refinement.v1");
    let mut modified = json!(report);
    modified["candidates"][0]["initial_invariant"] = json!(false);
    assert!(server
        .verify_report(Parameters(VerifyReportRequest {
            report: Some(modified),
            ..Default::default()
        }))
        .is_err());
    // The former `verify` switch of the discovery tool is gone.
    assert!(
        serde_json::from_value::<crate::requests::InterlacingRefinementToolRequest>(
            json!({"request": {}, "verify": true})
        )
        .is_err()
    );
}

#[test]
fn bkw_dominance_decides_or_compiles() {
    let server = PolynomialToolsServer::new();
    let call = |request: serde_json::Value| {
        server
            .bkw_dominance(Parameters(serde_json::from_value(request).unwrap()))
            .map(|Json(value)| value)
    };
    let pencil = call(serde_json::json!({"symbol": "1; -x; 1", "include_smtlib": true})).unwrap();
    assert_eq!(pencil["status"], "formula");
    assert_eq!(pencil["formula"]["route"], "Pencil");
    assert!(pencil["formula"]["smtlib"]
        .as_str()
        .unwrap()
        .contains("QF_NRA"));
    // t^4 + t^2 + t - x^3: an even degree gap without rotational symmetry.
    let gap = call(serde_json::json!({"characteristic": "-x^3; 1; 1; 0; 1"})).unwrap();
    assert_eq!(gap["status"], "nonreal_dominance_failure");
    assert_eq!(gap["evidence"]["kind"], "even_degree_gap");
    let limited = call(
        serde_json::json!({"characteristic": "x; 1; x; 1", "compiler": "radial", "max_terms": 3}),
    )
    .unwrap();
    assert_eq!(limited["status"], "resource_limit");
    assert!(call(serde_json::json!({"characteristic": "1; x", "symbol": "1; x"})).is_err());
    assert!(call(serde_json::json!({"characteristic": "1; -x; 2*x"})).is_err());
}

#[test]
fn tool_help_answers_for_every_listed_tool() {
    let server = PolynomialToolsServer::new();
    let tools = PolynomialToolsServer::tools_for_tests();
    assert_eq!(tools.len(), 48);
    for tool in &tools {
        let Json(help) = server
            .tool_help(Parameters(crate::requests::ToolHelpRequest {
                tool: tool.name.to_string(),
            }))
            .unwrap_or_else(|error| panic!("tool_help {}: {error:?}", tool.name));
        assert_eq!(help["tool"], tool.name.as_ref());
        assert!(
            help["help"].as_str().is_some_and(|text| !text.is_empty()),
            "{}",
            tool.name
        );
    }
    let Json(plain) = server
        .tool_help(Parameters(crate::requests::ToolHelpRequest {
            tool: "find_recurrence".into(),
        }))
        .unwrap();
    assert_eq!(plain["input_schema"]["type"], "object");
    // Descriptions are capped; a request grammar lives in its tool_help page.
    for tool in &tools {
        let description = tool.description.as_deref().unwrap_or("");
        assert!(
            description.len() <= 600,
            "{}: {}",
            tool.name,
            description.len()
        );
        if let Some(page) = crate::tool_help::page(&tool.name) {
            assert!(page.len() > description.len(), "{}", tool.name);
            assert!(description.contains("tool_help"), "{}", tool.name);
            let Json(help) = server
                .tool_help(Parameters(crate::requests::ToolHelpRequest {
                    tool: tool.name.to_string(),
                }))
                .unwrap();
            assert_eq!(help["help"], page);
        }
    }
    for name in [
        "transform_recurrence",
        "search_implicit_relations",
        "matrix_orbit",
    ] {
        assert!(crate::tool_help::page(name).is_some(), "{name}");
    }
    let unknown = server
        .tool_help(Parameters(crate::requests::ToolHelpRequest {
            tool: "no_such_tool".into(),
        }))
        .err()
        .expect("unknown tool");
    assert!(unknown.message.contains("unknown tool `no_such_tool`"));
}
