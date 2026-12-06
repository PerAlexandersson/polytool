//! Read the combined catalog, preserving complete table rows and displayed indices.
use super::*;
use crate::recurrence::RecurrenceJson;
use num_bigint::BigInt;
use num_rational::BigRational;
use serde_json::{json, Value};
use std::sync::OnceLock;

fn records() -> Result<&'static [FamilyRecord], FamilyCatalogError> {
    static RECORDS: OnceLock<Result<Vec<FamilyRecord>, FamilyCatalogError>> = OnceLock::new();
    RECORDS
        .get_or_init(catalog)
        .as_deref()
        .map_err(Clone::clone)
}

/// Find a family by its case-insensitive A-number or PT-F identifier.
pub fn by_id(id: &str) -> Result<&'static FamilyRecord, FamilyCatalogError> {
    let records = records()?;
    let id = id.to_ascii_uppercase();
    records
        .binary_search_by(|r| r.id.cmp(&id))
        .map(|i| &records[i])
        .map_err(|_| failure(format!("unknown bundled family: {id}")))
}

/// Select family summaries. Offset and limit apply after all filters.
#[derive(Default)]
pub struct FamilyListOptions<'a> {
    /// Case-insensitive substring in the ID or title.
    pub query: &'a str,
    /// Generator validation (verified, validated or experimental).
    pub generator_status: Option<&'a str>,
    /// Real-rootedness proof status, independently of generator validation.
    pub proof_status: Option<&'a str>,
    /// Table keyword (tabl or tabf).
    pub layout: Option<&'a str>,
    /// Projection of summary fields; * returns every field.
    pub fields: Option<&'a [String]>,
    /// Skip this many matches.
    pub offset: usize,
    /// Return at most this many matches.
    pub limit: Option<usize>,
}

/// A page of projected catalog summaries.
#[derive(serde::Serialize)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct FamilyPage {
    /// Wire format identifier.
    pub schema: &'static str,
    /// Matching summaries in catalog order.
    pub items: Vec<std::collections::BTreeMap<String, Value>>,
    /// Number of items returned.
    pub count: usize,
    /// Total matches across all pages.
    pub total: usize,
    /// Offset to request next, or None at the end.
    pub next_offset: Option<usize>,
}

/// List the matching catalog entries in ID order with a continuation offset.
pub fn list_families(options: FamilyListOptions<'_>) -> Result<FamilyPage, FamilyCatalogError> {
    if options.limit == Some(0) {
        return Err(failure("page limit must be positive"));
    }
    let proof: Option<FamilyProofStatus> = options
        .proof_status
        .map(|s| serde_json::from_value(json!(s)))
        .transpose()
        .map_err(|_| failure("unknown proof status"))?;
    if options
        .generator_status
        .is_some_and(|s| !["validated", "verified", "experimental"].contains(&s))
    {
        return Err(failure("unknown generator status"));
    }
    if options
        .layout
        .is_some_and(|s| !["tabl", "tabf"].contains(&s))
    {
        return Err(failure("unknown layout"));
    }
    let query = options.query.to_lowercase();
    let entries: Vec<_> = records()?
        .iter()
        .filter(|r| {
            options
                .generator_status
                .is_none_or(|s| r.generator_status.as_deref() == Some(s))
                && proof.is_none_or(|s| r.real_rootedness.status == s)
                && options.layout.is_none_or(|s| r.layout == s)
                && (r.id.to_lowercase().contains(&query) || r.title.to_lowercase().contains(&query))
        })
        .collect();
    let total = entries.len();
    const FIELDS: &[&str] = &[
        "id",
        "title",
        "generator_status",
        "proof_status",
        "layout",
        "first_row",
        "flattened_offset",
        "degree_pattern",
        "lean",
        "interlacing",
        "models",
        "bfile_available",
        "source_rows",
        "verification_rows",
    ];
    if options.fields.is_some_and(|f| {
        f.is_empty() || f.iter().any(|k| k != "*" && !FIELDS.contains(&k.as_str()))
    }) {
        return Err(failure("unknown or empty family field selection"));
    }
    let include_field = |key: &str| match options.fields {
        None => matches!(key, "id" | "title"),
        Some(fields) => fields.iter().any(|field| field == "*" || field == key),
    };
    let items: Vec<_> = entries
        .into_iter()
        .skip(options.offset)
        .take(options.limit.unwrap_or(usize::MAX))
        .map(|record| {
            let generator = record.oeis_generator();
            let summary = json!({
                "id": record.id,
                "title": record.title,
                "generator_status": record.generator_status,
                "proof_status": record.real_rootedness.status,
                "layout": record.layout,
                "first_row": record.first_row,
                "flattened_offset": record.flattened_offset,
                "degree_pattern": record.degree_pattern,
                "lean": record.real_rootedness.lean,
                "interlacing": record.interlacing.status,
                "models": record.models,
                "bfile_available": generator.is_some_and(|entry| entry.bfile_prefix_verified),
                "source_rows": generator.map(|entry| entry.source_rows),
                "verification_rows": generator.map(|entry| entry.verification_rows)
            });
            let Value::Object(fields) = summary else {
                unreachable!()
            };
            fields
                .into_iter()
                .filter(|(key, _)| include_field(key))
                .collect()
        })
        .collect();
    let end = options.offset.saturating_add(items.len());
    Ok(FamilyPage {
        schema: "polytool.families.v2",
        count: items.len(),
        items,
        total,
        next_offset: (end < total).then_some(end),
    })
}

/// Iterator of complete, exact integer rows, retaining trailing table zeros.
pub type FamilyRows = Box<dyn Iterator<Item = Result<Vec<BigInt>, FamilyCatalogError>>>;

fn integral(row: Vec<BigRational>) -> Result<Vec<BigInt>, FamilyCatalogError> {
    row.into_iter()
        .map(|q| {
            if q.is_integer() {
                Ok(q.to_integer())
            } else {
                Err(failure("family coefficient is not integral"))
            }
        })
        .collect()
}

impl FamilyRecord {
    /// Underlying OEIS generator, with its source metadata, when applicable.
    pub fn oeis_generator(&self) -> Option<&'static oeis::OeisSequenceDefinition> {
        match &self.generator {
            FamilyGenerator::Oeis { id } => oeis::by_id(id),
            _ => None,
        }
    }

    /// Stream complete rows starting at a displayed index.
    pub fn rows_from(&self, first: i64, count: usize) -> Result<FamilyRows, FamilyCatalogError> {
        let skip =
            usize::try_from(i128::from(first) - i128::from(self.first_row)).map_err(|_| {
                failure(format!(
                    "from_index {first} is before the first index {} of {}",
                    self.first_row, self.id
                ))
            })?;
        if count == 0 {
            return Ok(Box::new(std::iter::empty()));
        }
        let last = i64::try_from(i128::from(first) + (count - 1) as i128)
            .map_err(|_| failure("family row index overflow"))?;
        match &self.generator {
            FamilyGenerator::Oeis { id } => {
                let entry = oeis::by_id(id)
                    .ok_or_else(|| failure(format!("unknown OEIS generator {id}")))?;
                Ok(Box::new(
                    entry
                        .generate_rows_from_iter(first)
                        .map_err(failure)?
                        .take(count)
                        .map(|row| row.map_err(failure)),
                ))
            }
            FamilyGenerator::ExpRows { family } => {
                let last = usize::try_from(last)
                    .ok()
                    .filter(|n| *n <= 1000)
                    .ok_or_else(|| failure("exp-rows rank exceeds 1000"))?;
                Ok(Box::new(
                    family
                        .rows_iter(last)
                        .map_err(failure)?
                        .skip(usize::try_from(first).map_err(failure)?)
                        .take(count)
                        .map(integral),
                ))
            }
            FamilyGenerator::Recurrence { record } => {
                let (rule, index, seeds) = record.to_recurrence_parts().map_err(failure)?;
                let mut rows = rule.generate_rows_rational_iter(&seeds, index);
                for row in rows.by_ref().take(skip) {
                    integral(row.map_err(failure)?)?;
                }
                Ok(Box::new(
                    rows.take(count).map(|row| integral(row.map_err(failure)?)),
                ))
            }
        }
    }

    /// Defining rule, first displayed index and authoritative seed rows.
    pub fn displayed_recurrence_parts(
        &self,
    ) -> Result<(crate::recurrence::Recurrence, usize, Vec<Vec<BigRational>>), FamilyCatalogError>
    {
        match &self.generator {
            FamilyGenerator::Recurrence { record } => {
                let (rule, index, seeds) = record.to_recurrence_parts().map_err(failure)?;
                let first = usize::try_from(self.first_row).map_err(failure)?;
                let shift = i64::try_from(
                    i128::try_from(index).map_err(failure)? - i128::from(self.first_row),
                )
                .map_err(failure)?;
                Ok((rule.shift_index(shift), first, seeds))
            }
            FamilyGenerator::Oeis { id } => {
                let entry = oeis::by_id(id)
                    .ok_or_else(|| failure(format!("unknown OEIS generator {id}")))?;
                let (rule, seeds, first) = entry.recurrence_export_parts().map_err(failure)?;
                Ok((rule, usize::try_from(first).map_err(failure)?, seeds))
            }
            FamilyGenerator::ExpRows { family } => {
                let rule = family.finite_insertion_recurrence().map_err(failure)?;
                let first = usize::try_from(self.first_row).map_err(failure)?;
                let order = rule.max_offset().max(1);
                let last = first
                    .checked_add(order - 1)
                    .ok_or_else(|| failure("seed index overflow"))?;
                let seeds = family
                    .rows_iter(last)
                    .map_err(failure)?
                    .skip(first)
                    .collect::<Vec<_>>();
                Ok((rule, first, seeds))
            }
        }
    }

    /// Canonical proof input (OEIS recurrence coordinates can differ from displayed indices).
    pub fn proof_recurrence(&self) -> Result<RecurrenceJson, FamilyCatalogError> {
        match self.oeis_generator() {
            Some(entry) => entry.recurrence_json().map_err(failure),
            None => {
                let (rule, first, seeds) = self.displayed_recurrence_parts()?;
                Ok(RecurrenceJson::from_recurrence_rational(
                    &rule, first, &seeds, None,
                ))
            }
        }
    }

    /// Complete family metadata, displayed recurrence, canonical proof input and optional code.
    pub fn detail(&self, include_code: bool) -> Result<Value, FamilyCatalogError> {
        let (rule, first, seeds) = self.displayed_recurrence_parts()?;
        let displayed = RecurrenceJson::from_recurrence_rational(&rule, first, &seeds, None);
        let mut value = json!({
            "schema": "polytool.family.v2",
            "family": self,
            "recurrence": rule.to_string(),
            "latex": rule.to_latex(),
            "recurrence_data": displayed,
            "recurrence_json": self.proof_recurrence()?
        });
        if let Some(entry) = self.oeis_generator() {
            value["oeis_metadata"] = json!({
                "source_rows": entry.source_rows,
                "verification_rows": entry.verification_rows,
                "rows_sha256": entry.rows_sha256,
                "row_lengths": entry.row_lengths,
                "bfile_available": entry.bfile_prefix_verified,
                "evidence": entry.evidence().map(|evidence| json!({
                    "strongest": evidence.strongest.as_str(),
                    "first_failure": evidence.first_failure,
                    "as_of": evidence.as_of,
                    "rows_checked": evidence.rows_checked
                }))
            });
        }
        if include_code {
            let first = i64::try_from(first).map_err(failure)?;
            value["python"] = json!(rule.to_python_definition_rational_indexed(&seeds, first));
            value["sage"] = json!(rule.to_sage_definition_rational_indexed(&seeds, first));
            value["mathematica"] =
                json!(rule.to_mathematica_definition_rational_indexed(&seeds, first));
        }
        Ok(value)
    }
}

/// One indexed, full-width coefficient row for both catalog front ends.
#[derive(serde::Serialize, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct FamilyRow {
    /// Displayed row index.
    pub n: i64,
    /// Polynomial and all coefficients, including layout padding.
    #[serde(flatten)]
    pub row: crate::wire::DisplayedPolynomial,
}
impl FamilyRow {
    /// Render a complete generated row at its displayed index.
    pub fn new(
        n: i64,
        coefficients: &[BigInt],
        encoding: crate::exact_encoding::IntegerEncoding,
    ) -> Self {
        Self {
            n,
            row: crate::wire::DisplayedPolynomial::from_complete_row(coefficients, encoding),
        }
    }
}

/// Schema of structured family rows (the bulk interchange format has its own schema).
pub const FAMILY_ROWS_SCHEMA: &str = "polytool.family-rows.v2";

/// Exact indexed rows of a bundled family.
#[derive(serde::Serialize, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "schemars", derive(schemars::JsonSchema))]
pub struct GeneratedFamilyRows {
    /// Wire format identifier.
    pub schema: &'static str,
    /// Catalog ID.
    pub id: String,
    /// Displayed index of the first row.
    pub first_row: i64,
    /// Number of returned rows.
    pub row_count: usize,
    /// Indexed rows in increasing order.
    pub rows: Vec<FamilyRow>,
}
