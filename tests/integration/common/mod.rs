//! Shared recurrence fixtures and workload fingerprint helpers for the library integration tests.

use num_bigint::BigInt;
use polytool::recurrence::{
    BivarPoly, IteratedPreserverCertificate, LiftHypothesis, RealRootednessTheoremReport,
    Recurrence, RecurrenceTerm, RouteCertificate,
};
use polytool::BigRational;
use std::collections::BTreeMap;
use std::time::Instant;

pub use polytool::recurrence::algebra::q;

/// A rational string parsed with the recurrence input convention.
pub fn q_from_str(value: &str) -> BigRational {
    polytool::recurrence::parse_rational_coeff(value).unwrap()
}

pub use polytool::recurrence::{i64_poly_to_rational as row, rational_rows_from_integers as rows};

pub fn bivar(rows: &[&[i64]]) -> BivarPoly {
    BivarPoly::from_integer_rows(rows)
}

pub fn tampered(
    report: &RealRootednessTheoremReport,
    edit: impl Fn(&mut serde_json::Value),
) -> bool {
    let mut value = serde_json::to_value(report).unwrap();
    edit(&mut value);
    let report: RealRootednessTheoremReport = serde_json::from_value(value).unwrap();
    report.verify().is_err()
}

pub fn hypothesis<'a>(report: &'a RealRootednessTheoremReport, name: &str) -> &'a LiftHypothesis {
    report
        .hypotheses
        .iter()
        .find(|h| h.name == name)
        .unwrap_or_else(|| panic!("no hypothesis {name}"))
}

pub fn catalog_rows_and_index(id: &str) -> (Recurrence, Vec<Vec<BigRational>>, usize) {
    let entry = polytool::oeis::by_id(id).unwrap();
    let (rule, rows) = entry.recurrence_parts().unwrap();
    (rule, rows, entry.recurrence_first_index)
}

pub fn rational_rows(rows: &[Vec<BigInt>]) -> Vec<Vec<BigRational>> {
    rows.iter()
        .map(|row| row.iter().cloned().map(BigRational::from_integer).collect())
        .collect()
}

pub fn region_text(report: &RealRootednessTheoremReport) -> Option<String> {
    report
        .conclusion
        .as_ref()
        .and_then(|c| c.root_region.as_ref())
        .map(ToString::to_string)
}

pub fn catalog(id: &str) -> (Recurrence, usize, Vec<Vec<BigRational>>) {
    let entry = polytool::oeis::by_id(id).expect("catalog entry");
    let (rule, seeds) = entry.recurrence_parts().expect("catalog recurrence");
    (rule, entry.recurrence_first_index, seeds)
}

pub fn first_order(terms: &[(usize, &[&[i64]])]) -> Recurrence {
    Recurrence {
        terms: terms
            .iter()
            .map(|(order, coeffs)| RecurrenceTerm::new(1, *order, bivar(coeffs)))
            .collect(),
        denominator: None,
        inhomogeneous: None,
    }
}

pub fn iterated_preserver_mut(
    report: &mut RealRootednessTheoremReport,
) -> &mut IteratedPreserverCertificate {
    match report.certificate.as_mut() {
        Some(RouteCertificate::IteratedPreserver(certificate)) => certificate,
        _ => panic!("the report has no iterated-preserver certificate"),
    }
}

pub fn rule(terms: &[(usize, usize, &[&[i64]])], denominator: Option<&[&[i64]]>) -> Recurrence {
    Recurrence {
        terms: terms
            .iter()
            .map(|(offset, order, coeffs)| RecurrenceTerm::new(*offset, *order, bivar(coeffs)))
            .collect(),
        denominator: denominator.map(bivar),
        inhomogeneous: None,
    }
}

pub fn catalog_identifying_rows(id: &str) -> (Recurrence, Vec<Vec<BigRational>>, usize) {
    let (rule, rows, first_index) = catalog_rows_and_index(id);
    let count = rule.generation_initial_count(first_index, rows.len());
    (rule, rows[..count].to_vec(), first_index)
}

pub type Workload = (String, Box<dyn Fn() -> String>);

pub fn time_workloads(workloads: Vec<Workload>, repeat_env: &str, only_env: &str) {
    let repeat: usize = std::env::var(repeat_env)
        .ok()
        .and_then(|value| value.parse().ok())
        .unwrap_or(3)
        .max(1);
    let only = std::env::var(only_env).unwrap_or_default();
    let mut total = 0.0;
    println!("workload\tmedian_ms\tmin_ms\tfingerprint");
    for (name, run) in workloads {
        if !name.contains(&only) {
            continue;
        }
        let mut times = Vec::with_capacity(repeat);
        let mut print = String::new();
        for _ in 0..repeat {
            let start = Instant::now();
            print = fingerprint(&run());
            times.push(start.elapsed().as_secs_f64() * 1000.0);
        }
        times.sort_by(f64::total_cmp);
        let median = times[times.len() / 2];
        total += median;
        println!("{name}\t{median:.1}\t{:.1}\t{print}", times[0]);
    }
    println!("total\t{total:.1}");
}

pub fn compare_workloads(
    workloads: Vec<Workload>,
    path: &str,
    bless: &str,
    header: &str,
    include_slow: bool,
    is_slow: fn(&str) -> bool,
) {
    let computed: BTreeMap<String, String> = workloads
        .into_iter()
        .filter(|(name, _)| include_slow || !is_slow(name))
        .map(|(name, run)| (name, fingerprint(&run())))
        .collect();
    if include_slow && std::env::var_os(bless).is_some() {
        let mut text = header.to_owned();
        for (name, value) in &computed {
            text.push_str(&format!("{name}\t{value}\n"));
        }
        std::fs::write(path, text).unwrap();
        return;
    }
    let expected: BTreeMap<String, String> = recorded(path)
        .into_iter()
        .filter(|(name, _)| include_slow || !is_slow(name))
        .collect();
    assert_eq!(computed, expected);
}

fn recorded(path: &str) -> BTreeMap<String, String> {
    std::fs::read_to_string(path)
        .unwrap_or_default()
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .filter_map(|line| {
            let (name, value) = line.split_once('\t')?;
            Some((name.to_string(), value.to_string()))
        })
        .collect()
}

/// Stable 64-bit FNV-1a digest and byte length.
pub fn fingerprint(text: &str) -> String {
    let mut hash: u64 = 0xcbf2_9ce4_8422_2325;
    for byte in text.bytes() {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x0100_0000_01b3);
    }
    format!("{hash:016x}:{}", text.len())
}
