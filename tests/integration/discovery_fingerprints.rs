//! Output fingerprints of the proof discovery and of the parent provers on
//! every bundled OEIS catalog family.
//!
//! For each catalog entry with a runnable recurrence this records a stable
//! hash of the complete JSON of [`discover_recurrence_proofs`] (default
//! options) and of [`prove_parent_real_rootedness`] (first index, no
//! attestations, root-domain route enabled), or of the error text.  The
//! fixture also retains discovery status, stage, route and scope plus parent
//! status/route as JSON columns. These expose verdict changes in a review.
//! `tests/fixtures/discovery-report-fingerprints.tsv` is the evidence
//! gate for refactorings of the theorem routes: a behaviour-preserving
//! change must leave every fingerprint unchanged.
//!
//! In the full test tier (`-- --ignored full_tests`), the sample test compares a fixed sample
//! of 48 cheaper entries; the ignored full test compares all of them, with a limit per entry.  Re-bless only for
//! an intentional change of results:
//!
//! ```text
//! POLYTOOL_BLESS_DISCOVERY_FINGERPRINTS=1 cargo test --release \
//!     --test integration discovery_fingerprints::every_ -- --ignored
//! ```
//!
//! (`POLYTOOL_DISCOVERY_ENTRY_SECONDS` overrides the per-entry limit of 120 s.)
//!
//! Entries are independent and run through the deterministic facade
//! (`polytool::parallel::ordered_map`): with `POLYTOOL_THREADS=N` up to `N` entries run
//! concurrently, results are compared in catalog order, and a failure names the first
//! failing entry in that order. Each entry then runs sequentially inside its own thread
//! (so the outer pool is never starved), and the per-entry limit is wall-clock time under
//! that load. With one thread (the default) the sweep is the plain loop.

use polytool::oeis::{by_id, catalog, OeisSequenceDefinition};
use polytool::recurrence::{
    discover_recurrence_proofs, prove_parent_real_rootedness, ParentRecurrenceRecord,
    RealRootednessTheoremOptions, RecurrenceJson,
};
use std::collections::BTreeMap;
use std::io::Write;
use std::sync::mpsc;
use std::time::{Duration, Instant};

const FINGERPRINTS: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/discovery-report-fingerprints.tsv"
);

/// The quick sample: 48 entries spread over the catalog, chosen among the
/// cheaper ones (well under a second in release mode; the full sweep takes about 50 s at one thread).
const SAMPLE: [&str; 48] = [
    "A001263", "A003982", "A013609", "A013613", "A023531", "A027467", "A029600", "A034870",
    "A038221", "A038255", "A038279", "A038301", "A038319", "A038323", "A038327", "A038331",
    "A038336", "A039991", "A052553", "A056241", "A084534", "A085880", "A093562", "A093644",
    "A096940", "A102537", "A103633", "A111595", "A120909", "A124848", "A127647", "A129184",
    "A130595", "A132200", "A133081", "A134309", "A136158", "A136394", "A147644", "A152828",
    "A159854", "A163936", "A172185", "A180047", "A193726", "A201972", "A249247", "A298668",
];

/// 64-bit FNV-1a of the text (stable across platforms and toolchains).
fn fingerprint(text: &str) -> String {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for byte in text.bytes() {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x0100_0000_01b3);
    }
    format!("{hash:016x}:{}", text.len())
}

/// Hashes and reviewable verdicts of one discovery/parent pair.
struct EntryFingerprints {
    discovery_hash: String,
    parent_hash: String,
    discovery_summary: serde_json::Value,
    parent_summary: serde_json::Value,
}
impl EntryFingerprints {
    fn tsv(&self) -> String {
        format!(
            "{}\t{}\t{}\t{}",
            self.discovery_hash, self.parent_hash, self.discovery_summary, self.parent_summary
        )
    }
}

/// The two fingerprints (discovery report, parent proof) of one entry.
fn entry_fingerprints(entry: &OeisSequenceDefinition) -> Option<EntryFingerprints> {
    let (rule, seeds) = entry.recurrence_parts().ok()?;
    let first_index = entry.recurrence_first_index;
    let record = RecurrenceJson::from_recurrence_rational(&rule, first_index, &seeds, None);
    let (discovery, status, summary_bytes, verdict_summary) = match discover_recurrence_proofs(
        &record,
        &RealRootednessTheoremOptions::default(),
    ) {
        Ok(report) => {
            let summary = report.summary();
            assert_eq!(summary.status, report.status, "{}", entry.id);
            assert_eq!(
                summary.real_rooted_from_index, report.real_rooted_from_index,
                "{}",
                entry.id
            );
            assert_eq!(
                summary.real_rooted_outside_zero_residue_classes,
                report.real_rooted_outside_zero_residue_classes,
                "{}",
                entry.id
            );
            let bytes = serde_json::to_vec(&summary).unwrap().len();
            assert!(bytes <= 2048, "{} summary: {bytes} bytes", entry.id);
            (
                serde_json::to_string(&report).unwrap(),
                report.status,
                Some(bytes),
                serde_json::json!({"status": summary.status, "stage": summary.stage, "route": summary.route,
                        "from_index": summary.real_rooted_from_index, "simple_roots": summary.simple_roots,
                        "interlacing": summary.interlacing, "zero_classes": summary.real_rooted_outside_zero_residue_classes}),
            )
        }
        Err(error) => (
            format!("error: {error}"),
            "error".into(),
            None,
            serde_json::json!({"status":"error"}),
        ),
    };
    let parent_record = ParentRecurrenceRecord {
        rule: &rule,
        seeds: &seeds,
        first_index,
    };
    let parent = match prove_parent_real_rootedness(&parent_record, first_index, &[], true) {
        Ok(proof) => serde_json::to_string(&proof).unwrap(),
        Err(error) => format!("error: {error}"),
    };
    let parent_summary = serde_json::from_str::<serde_json::Value>(&parent)
        .ok()
        .map(|p| serde_json::json!({"status":p["status"], "route":p["route"]}))
        .unwrap_or(serde_json::json!({"status":"error"}));
    let fingerprints = EntryFingerprints {
        discovery_hash: fingerprint(&discovery),
        parent_hash: fingerprint(&parent),
        discovery_summary: verdict_summary,
        parent_summary,
    };
    // Optional complete reports make intentional fingerprint changes reviewable.
    if let Some(directory) = std::env::var_os("POLYTOOL_DISCOVERY_REPORT_DIR") {
        let directory = std::path::PathBuf::from(directory);
        std::fs::create_dir_all(&directory).unwrap();
        std::fs::write(
            directory.join(format!("{}-discovery.json", entry.id)),
            &discovery,
        )
        .unwrap();
        std::fs::write(directory.join(format!("{}-parent.json", entry.id)), &parent).unwrap();
    }
    // Optional audit output keeps intentional proof additions reviewable by ID.
    if let Some(path) = std::env::var_os("POLYTOOL_DISCOVERY_AUDIT_PATH") {
        let mut file = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)
            .unwrap();
        writeln!(file,"{}",serde_json::json!({"id":entry.id,"status":status,"discovery":fingerprints.discovery_hash,"parent":fingerprints.parent_hash,"summary_bytes":summary_bytes})).unwrap();
    }
    Some(fingerprints)
}

/// `entry_fingerprints` on a worker thread, failing after the per-entry limit.
fn limited_fingerprints(
    entry: &'static OeisSequenceDefinition,
    limit: Duration,
) -> Option<EntryFingerprints> {
    let (sender, receiver) = mpsc::channel();
    let concurrent_sweep = polytool::parallel::thread_count() > 1;
    std::thread::Builder::new()
        .stack_size(256 << 20)
        .spawn(move || {
            let fingerprints = if concurrent_sweep {
                polytool::parallel::sequential(|| entry_fingerprints(entry))
            } else {
                entry_fingerprints(entry)
            };
            let _ = sender.send(fingerprints);
        })
        .unwrap();
    receiver
        .recv_timeout(limit)
        .unwrap_or_else(|_| panic!("{}: exceeded the per-entry limit {limit:?}", entry.id))
}

fn entry_limit() -> Duration {
    let seconds = std::env::var("POLYTOOL_DISCOVERY_ENTRY_SECONDS")
        .ok()
        .and_then(|text| text.parse().ok())
        .unwrap_or(120);
    Duration::from_secs(seconds)
}

fn recorded() -> BTreeMap<String, String> {
    std::fs::read_to_string(FINGERPRINTS)
        .unwrap_or_else(|error| panic!("failed to read {FINGERPRINTS}: {error}"))
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(|line| {
            let (id, rest) = line.split_once('\t').unwrap();
            (id.to_string(), rest.to_string())
        })
        .collect()
}

/// The fingerprints of every entry, computed through the facade and returned in entry order.
fn all_fingerprints(
    entries: &[&'static OeisSequenceDefinition],
    limit: Duration,
) -> Vec<Option<EntryFingerprints>> {
    let print_times = std::env::var_os("POLYTOOL_DISCOVERY_TIMES").is_some();
    polytool::parallel::ordered_map(
        entries,
        polytool::parallel::WorkEstimate::heavy(),
        |entry| {
            let started = Instant::now();
            let fingerprints = limited_fingerprints(entry, limit);
            if print_times {
                eprintln!("time {} {:.3}", entry.id, started.elapsed().as_secs_f64());
            }
            fingerprints
        },
    )
}

fn check_entries(entries: Vec<&'static OeisSequenceDefinition>) {
    let expected = recorded();
    let limit = entry_limit();
    let mut checked = 0;
    let all = all_fingerprints(&entries, limit);
    for (entry, fingerprints) in entries.into_iter().zip(all) {
        let Some(fingerprints) = fingerprints else {
            continue;
        };
        let line = expected
            .get(entry.id)
            .unwrap_or_else(|| panic!("{} has no recorded fingerprint", entry.id));
        assert_eq!(&fingerprints.tsv(), line, "{}", entry.id);
        checked += 1;
    }
    assert!(checked > 0);
}

/// The full test tier: `cargo test -- --ignored full_tests` runs these.
mod full_tests {
    use super::*;

    #[test]
    #[ignore = "full test tier"]
    fn sample_of_catalog_entries_matches_recorded_fingerprints() {
        check_entries(
            SAMPLE
                .iter()
                .map(|id| by_id(id).unwrap_or_else(|| panic!("{id} left the catalog")))
                .collect(),
        );
    }
}

#[test]
fn padded_catalog_entries_match_recorded_fingerprints() {
    check_entries(vec![polytool::oeis::A266178(), polytool::oeis::A266298()]);
}

/// All catalog entries (about 50 seconds at one thread in release mode).
#[test]
#[ignore = "full catalog sweep; run with --release -- --ignored every_"]
fn every_catalog_entry_matches_recorded_fingerprints() {
    if std::env::var_os("POLYTOOL_BLESS_DISCOVERY_FINGERPRINTS").is_some() {
        let limit = entry_limit();
        let started = Instant::now();
        let mut text = String::new();
        let entries: Vec<&'static OeisSequenceDefinition> = catalog().iter().collect();
        for (entry, fingerprints) in entries.iter().zip(all_fingerprints(&entries, limit)) {
            if let Some(fingerprints) = fingerprints {
                text.push_str(&format!("{}\t{}\n", entry.id, fingerprints.tsv()));
            }
        }
        std::fs::write(FINGERPRINTS, text).unwrap();
        eprintln!("blessed in {:?}", started.elapsed());
        return;
    }
    let expected = recorded();
    check_entries(catalog().iter().collect());
    assert!(expected.len() >= 860);
}

#[test]
fn stretch_catalog_entries_match_recorded_fingerprints() {
    check_entries(
        [
            "A056940", "A140982", "A142470", "A155497", "A155516", "A155537", "A202750", "A278880",
            "A370232",
        ]
        .iter()
        .map(|id| by_id(id).unwrap())
        .collect(),
    );
}
