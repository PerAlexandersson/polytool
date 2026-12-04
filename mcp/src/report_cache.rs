//! Bounded in-memory cache from stored report ids to the typed values that
//! produced their bytes.
//!
//! A computation that stores a report keeps the value it serialized, so a
//! chained call (`verify_recurrence_proofs` or `read_report` with the returned
//! `report_id`) reuses it instead of re-reading, re-hashing and re-parsing the
//! stored JSON.  Only values serialized by this process are inserted: each
//! entry satisfies `serde_json::to_vec(value) == stored bytes`, and the report
//! id is the hash of those bytes, so a hit gives exactly the value a miss would
//! parse.  A miss never inserts (reports written by another process or an older
//! version are always parsed from disk with the hash check).
//!
//! The bound is on the canonical JSON bytes of the cached reports: an entry is
//! charged its stored length once per held representation (the typed value, and
//! the `serde_json::Value` view memoized for `read_report`).  Least recently
//! used entries are evicted first; a report larger than the whole budget is not
//! cached.  A budget of zero disables the cache.

use polytool::recurrence::RecurrenceProofDiscoveryReport;
use polytool_json::ToJson;
use serde_json::Value;
use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

/// Typed value whose canonical serialization is a stored report.
#[derive(Debug, Clone)]
pub(crate) enum CachedReport {
    /// A report built directly as JSON (for example `polytool.stability.v1`).
    Json(Arc<Value>),
    /// A `polytool.recurrence-proof-discovery.v1` report.
    RecurrenceProofDiscovery(Arc<RecurrenceProofDiscoveryReport>),
}

impl CachedReport {
    /// The JSON value of the stored bytes.  For a value produced by this
    /// process, `serde_json::to_value` agrees with parsing its `to_vec` output
    /// (no floats, no `arbitrary_precision`; checked by the tests).
    pub(crate) fn json_value(&self) -> Arc<Value> {
        match self {
            Self::Json(value) => Arc::clone(value),
            Self::RecurrenceProofDiscovery(report) => {
                Arc::new(report.to_json_value().expect("serialize proof report"))
            }
        }
    }
}

#[derive(Debug)]
struct Entry {
    report: CachedReport,
    /// Memoized `read_report` view (always set for [`CachedReport::Json`]).
    json: Option<Arc<Value>>,
    /// Length of the stored canonical JSON.
    length: u64,
    /// Bytes charged against the budget.
    charged: u64,
    /// Logical time of the last use; key in [`ReportCache::order`].
    last_use: u64,
}

/// A cache hit: the typed value, its memoized JSON view if any, and the
/// stored length.
#[derive(Debug, Clone)]
pub(crate) struct CacheHit {
    pub(crate) report: CachedReport,
    pub(crate) json: Option<Arc<Value>>,
    pub(crate) length: u64,
}

#[derive(Debug)]
pub(crate) struct ReportCache {
    max_bytes: u64,
    used: u64,
    clock: u64,
    entries: HashMap<String, Entry>,
    order: BTreeMap<u64, String>,
}

impl ReportCache {
    pub(crate) fn new(max_bytes: u64) -> Self {
        Self {
            max_bytes,
            used: 0,
            clock: 0,
            entries: HashMap::new(),
            order: BTreeMap::new(),
        }
    }

    fn tick(&mut self) -> u64 {
        self.clock += 1;
        self.clock
    }

    /// Insert (or replace) the value that produced the stored report `id` of
    /// `length` bytes.
    pub(crate) fn insert(&mut self, id: &str, length: u64, report: CachedReport) {
        self.remove(id);
        if length == 0 || length > self.max_bytes {
            return;
        }
        let json = match &report {
            CachedReport::Json(value) => Some(Arc::clone(value)),
            CachedReport::RecurrenceProofDiscovery(_) => None,
        };
        self.make_room(length);
        let last_use = self.tick();
        self.order.insert(last_use, id.to_owned());
        self.used += length;
        self.entries.insert(
            id.to_owned(),
            Entry {
                report,
                json,
                length,
                charged: length,
                last_use,
            },
        );
    }

    /// Look up `id`, marking it most recently used.
    pub(crate) fn get(&mut self, id: &str) -> Option<CacheHit> {
        let now = self.tick();
        let entry = self.entries.get_mut(id)?;
        self.order.remove(&entry.last_use);
        entry.last_use = now;
        self.order.insert(now, id.to_owned());
        Some(CacheHit {
            report: entry.report.clone(),
            json: entry.json.clone(),
            length: entry.length,
        })
    }

    /// Memoize the JSON view of a cached typed report, charging its length
    /// again; skipped when that does not fit the budget.
    pub(crate) fn attach_json(&mut self, id: &str, value: Arc<Value>) {
        let Some(entry) = self.entries.get(id) else {
            return;
        };
        if entry.json.is_some() || entry.charged + entry.length > self.max_bytes {
            return;
        }
        let extra = entry.length;
        let protected = entry.last_use;
        self.make_room_except(extra, Some(protected));
        if self.used + extra > self.max_bytes {
            return;
        }
        let entry = self.entries.get_mut(id).expect("protected entry");
        entry.json = Some(value);
        entry.charged += extra;
        self.used += extra;
    }

    pub(crate) fn remove(&mut self, id: &str) {
        if let Some(entry) = self.entries.remove(id) {
            self.order.remove(&entry.last_use);
            self.used -= entry.charged;
        }
    }

    fn make_room(&mut self, extra: u64) {
        self.make_room_except(extra, None);
    }

    /// Evict least recently used entries (never the one used at `protected`)
    /// until `extra` more bytes fit.
    fn make_room_except(&mut self, extra: u64, protected: Option<u64>) {
        while self.used + extra > self.max_bytes {
            let Some((&time, _)) = self
                .order
                .iter()
                .find(|(time, _)| Some(**time) != protected)
            else {
                return;
            };
            let id = self.order[&time].clone();
            self.remove(&id);
        }
    }

    #[cfg(test)]
    pub(crate) fn used_bytes(&self) -> u64 {
        self.used
    }

    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.entries.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn value(n: u64) -> CachedReport {
        CachedReport::Json(Arc::new(json!({ "n": n })))
    }

    #[test]
    fn least_recently_used_entries_are_evicted_within_the_byte_budget() {
        let mut cache = ReportCache::new(30);
        cache.insert("a", 10, value(1));
        cache.insert("b", 10, value(2));
        cache.insert("c", 10, value(3));
        assert!(cache.get("a").is_some());
        cache.insert("d", 10, value(4));
        assert!(cache.get("b").is_none(), "b was least recently used");
        assert!(cache.get("a").is_some() && cache.get("c").is_some());
        assert_eq!(cache.used_bytes(), 30);
        cache.insert("huge", 31, value(5));
        assert!(cache.get("huge").is_none());
        assert_eq!(cache.len(), 3);
        cache.remove("a");
        assert_eq!(cache.used_bytes(), 20);
        let mut disabled = ReportCache::new(0);
        disabled.insert("a", 1, value(1));
        assert_eq!(disabled.len(), 0);
    }

    #[test]
    fn memoized_views_are_charged_and_never_evict_their_own_entry() {
        let record = crate::theorems::catalog_record("A007318").unwrap();
        let report =
            polytool::recurrence::discover_recurrence_proofs(&record, &Default::default()).unwrap();
        let typed = CachedReport::RecurrenceProofDiscovery(Arc::new(report));
        let mut cache = ReportCache::new(25);
        cache.insert("x", 5, value(1));
        cache.insert("t", 10, typed.clone());
        cache.attach_json("t", typed.json_value());
        assert_eq!(cache.used_bytes(), 25);
        cache.attach_json("t", typed.json_value());
        assert_eq!(cache.used_bytes(), 25);
        let mut small = ReportCache::new(15);
        small.insert("t", 10, typed.clone());
        small.attach_json("t", typed.json_value());
        let hit = small.get("t").unwrap();
        assert!(hit.json.is_none());
        assert_eq!(small.used_bytes(), 10);
    }
}
