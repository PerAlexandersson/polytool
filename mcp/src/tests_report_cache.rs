//! The in-memory report cache never changes a tool result: chained calls give
//! identical outputs with the cache disabled, enabled and evicted.

use crate::report_store::tests::TempDirectory;
use crate::*;
use rmcp::{handler::server::wrapper::Parameters, Json};
use serde_json::{json, Value};

fn server(temp: &TempDirectory, cache_max_bytes: u64) -> PolynomialToolsServer {
    PolynomialToolsServer::with_report_store(ReportStoreConfig {
        cache_max_bytes,
        ..temp.config()
    })
}

fn discover(server: &PolynomialToolsServer, request: Value) -> Value {
    let Json(value) = server
        .discover_recurrence_proofs(Parameters(serde_json::from_value(request).unwrap()))
        .unwrap();
    serde_json::to_value(value).unwrap()
}

fn verify(server: &PolynomialToolsServer, id: &Value) -> Result<Value, String> {
    server
        .verify_recurrence_proofs(Parameters(
            serde_json::from_value(json!({ "report_id": id })).unwrap(),
        ))
        .map(|Json(v)| serde_json::to_value(v).unwrap())
        .map_err(|e| e.message.to_string())
}

fn read(server: &PolynomialToolsServer, request: Value) -> Result<Value, String> {
    server
        .read_report(Parameters(serde_json::from_value(request).unwrap()))
        .map(|Json(v)| serde_json::to_value(v).unwrap())
        .map_err(|e| e.message.to_string())
}

/// Every chained call a client makes with a stored report id, in order.
fn chain(server: &PolynomialToolsServer, ids: &[&str]) -> Vec<Result<Value, String>> {
    let mut outputs = vec![];
    let mut handles = vec![];
    for id in ids {
        let summary = discover(server, json!({ "oeis_id": id }));
        handles.push(summary["report"]["id"].clone());
        outputs.push(Ok(summary));
    }
    let Json(stability) = server
        .stability_univariate(Parameters(
            serde_json::from_value(
                json!({"polynomials":["(t+1)^3","t-I"],"region":"left","detail":"full"}),
            )
            .unwrap(),
        ))
        .unwrap();
    handles.push(stability["report_id"].clone());
    outputs.push(Ok(stability));
    // Use the handles in reverse order so a small cache has evicted the
    // first ones before they are read.
    for handle in handles.iter().rev() {
        outputs.push(verify(server, handle));
        outputs.push(read(server, json!({ "report_id": handle })));
        outputs.push(read(server, json!({ "report_id": handle })));
        outputs.push(read(
            server,
            json!({"report_id":handle,"select":["/attempts/*/status","/schema","/items/*/verdict"]}),
        ));
        outputs.push(read(
            server,
            json!({"report_id":handle,"select":["/attempts/*"],"max_bytes":512}),
        ));
        outputs.push(verify(server, handle));
    }
    outputs
}

const IDS: [&str; 4] = ["A001263", "A008292", "A003982", "A008288"];

#[test]
fn chained_outputs_agree_with_cache_disabled_enabled_and_evicted() {
    let temp = TempDirectory::new();
    let disabled = chain(&server(&temp, 0), &IDS);
    // Whole chain cached.
    assert_eq!(chain(&server(&temp, 64 << 20), &IDS), disabled);
    // A budget for about one report: later reports evict earlier ones, and
    // memoized JSON views do not always fit.
    assert_eq!(chain(&server(&temp, 40_000), &IDS), disabled);
    // Budget below every report: nothing is cached.
    assert_eq!(chain(&server(&temp, 100), &IDS), disabled);
    assert!(disabled.iter().filter(|o| o.is_ok()).count() > 20);
    // A missing file is reported identically whether or not the value is cached.
    for budget in [0, 64 << 20] {
        let temp = TempDirectory::new();
        let server = server(&temp, budget);
        let summary = discover(&server, json!({"oeis_id":"A001263"}));
        std::fs::remove_file(summary["report"]["path"].as_str().unwrap()).unwrap();
        let error = verify(&server, &summary["report"]["id"]).unwrap_err();
        assert!(error.contains("evicted or unknown"), "{error}");
        let error = read(&server, json!({"report_id":summary["report"]["id"]})).unwrap_err();
        assert!(error.contains("evicted or unknown"), "{error}");
    }
}

#[test]
fn hits_skip_the_file_and_changed_files_fall_back_to_the_hash_check() {
    let temp = TempDirectory::new();
    let cached = server(&temp, 64 << 20);
    let summary = discover(&cached, json!({"oeis_id":"A001263"}));
    let path = summary["report"]["path"].as_str().unwrap().to_owned();
    let id = summary["report"]["id"].clone();
    let expected = verify(&cached, &id).unwrap();
    let stored = std::fs::read(&path).unwrap();
    // Same length, different content: the cached value (whose hash is the
    // id) is still served; an uncached server detects the corruption.
    let mut corrupt = stored.clone();
    corrupt[stored.len() - 2] ^= 1;
    std::fs::write(&path, &corrupt).unwrap();
    assert_eq!(verify(&cached, &id).unwrap(), expected);
    let uncached = server(&temp, 0);
    assert!(verify(&uncached, &id)
        .unwrap_err()
        .contains("hash mismatch"));
    // A changed length drops the entry and falls back to the checked read.
    std::fs::write(&path, b"{}").unwrap();
    assert!(verify(&cached, &id).unwrap_err().contains("hash mismatch"));
    std::fs::write(&path, &stored).unwrap();
    assert_eq!(verify(&cached, &id).unwrap(), expected);
}

/// The cache relies on `to_value(report)` and `from_slice::<Report>(bytes)`
/// agreeing with parsing the bytes `to_vec(report)` produced.
#[test]
fn cached_values_equal_the_parsed_stored_bytes() {
    use polytool::recurrence::{discover_recurrence_proofs, RecurrenceProofDiscoveryReport};
    for id in IDS.iter().chain(&["A007318", "A008276", "A003506"]) {
        let record = crate::theorems::catalog_record(id).unwrap();
        let report = discover_recurrence_proofs(&record, &Default::default()).unwrap();
        let bytes = serde_json::to_vec(&report).unwrap();
        let parsed: RecurrenceProofDiscoveryReport = serde_json::from_slice(&bytes).unwrap();
        assert_eq!(parsed, report, "{id}");
        let value: Value = serde_json::from_slice(&bytes).unwrap();
        let cached = crate::report_cache::CachedReport::RecurrenceProofDiscovery(report.into());
        assert_eq!(*cached.json_value(), value, "{id}");
    }
}

/// Parse share of a chained call on a large stored report, with the cache
/// disabled and enabled.  Run with
/// `cargo test --release -p polytool-mcp report_cache_timings -- --ignored --nocapture`
/// (`POLYTOOL_CACHE_TIMING_ID` selects the catalog entry; default A184366).
#[test]
#[ignore = "timing measurement"]
fn report_cache_timings() {
    use polytool::recurrence::RecurrenceProofDiscoveryReport;
    use std::time::Instant;
    let id = std::env::var("POLYTOOL_CACHE_TIMING_ID").unwrap_or_else(|_| "A184366".into());
    let temp = TempDirectory::new();
    let enabled = server(&temp, 64 << 20);
    let start = Instant::now();
    let summary = discover(&enabled, json!({ "oeis_id": id }));
    let discovery = start.elapsed();
    let handle = summary["report"]["id"].clone();
    let path = summary["report"]["path"].as_str().unwrap().to_owned();
    let bytes = std::fs::read(&path).unwrap();
    let time = |f: &mut dyn FnMut()| {
        let rounds = 5;
        let start = Instant::now();
        for _ in 0..rounds {
            f();
        }
        start.elapsed().as_secs_f64() * 1e3 / rounds as f64
    };
    let store = crate::report_store::ReportStore::new(ReportStoreConfig {
        cache_max_bytes: 0,
        ..temp.config()
    });
    let read_hash = time(&mut || {
        store.read(handle.as_str().unwrap()).unwrap();
    });
    let parse_typed = time(&mut || {
        let _: RecurrenceProofDiscoveryReport = serde_json::from_slice(&bytes).unwrap();
    });
    let parse_value = time(&mut || {
        let _: Value = serde_json::from_slice(&bytes).unwrap();
    });
    let report: RecurrenceProofDiscoveryReport = serde_json::from_slice(&bytes).unwrap();
    let to_value = time(&mut || {
        serde_json::to_value(&report).unwrap();
    });
    let replay = time(&mut || {
        crate::theorems::verify_proof_report(&report).unwrap();
    });
    let disabled = server(&temp, 0);
    let verify_disabled = time(&mut || {
        verify(&disabled, &handle).unwrap();
    });
    let verify_enabled = time(&mut || {
        verify(&enabled, &handle).unwrap();
    });
    let outline = json!({ "report_id": handle });
    let read_disabled = time(&mut || {
        read(&disabled, outline.clone()).unwrap();
    });
    let read_enabled = time(&mut || {
        read(&enabled, outline.clone()).unwrap();
    });
    eprintln!(
        "{id}: report {} bytes, discovery {:.1} ms\n\
         read+hash {read_hash:.2} ms, parse typed {parse_typed:.2} ms, parse Value \
         {parse_value:.2} ms, typed->Value {to_value:.2} ms, replay {replay:.2} ms\n\
         verify_recurrence_proofs: cache off {verify_disabled:.2} ms, on {verify_enabled:.2} ms\n\
         read_report outline: cache off {read_disabled:.2} ms, on {read_enabled:.2} ms",
        bytes.len(),
        discovery.as_secs_f64() * 1e3
    );
}
