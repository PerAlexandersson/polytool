//! Bounded adapters over the merged family catalog.
use crate::parsing::invalid_params;
use polytool::families::*;
use polytool_json::ToJson;
use rmcp::ErrorData;
use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::Value;

#[derive(Clone, Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ListFamiliesRequest {
    /// Case-insensitive ID/title substring.
    pub query: Option<String>,
    /// Generator validation: verified, validated or experimental.
    pub generator_status: Option<String>,
    /// Real-rootedness attestation or finite evidence.
    pub proof_status: Option<String>,
    /// Table keyword: tabl or tabf.
    pub layout: Option<String>,
    /// Summary fields, or ["*"] for all.
    pub fields: Option<Vec<String>>,
    pub offset: Option<usize>,
    /// Page size 1..1000, default 50.
    pub limit: Option<usize>,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GetFamilyRequest {
    pub id: String,
    /// Include generated Python, Sage and Mathematica code.
    pub include_code: Option<bool>,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GenerateFamilyRowsRequest {
    pub id: String,
    #[serde(alias = "rows")]
    pub count: Option<usize>,
    #[serde(alias = "first_row")]
    pub from_index: Option<i64>,
    pub include_experimental: Option<bool>,
}
#[derive(Clone, Debug, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportFamilyOeisRequest {
    pub id: String,
    pub count: Option<usize>,
}

fn invalid(error: FamilyCatalogError) -> ErrorData {
    invalid_params(error.to_string())
}
fn bounded<T: serde::Serialize>(value: T) -> Result<T, ErrorData> {
    if serde_json::to_vec(&value).unwrap().len() > 1024 * 1024 {
        Err(invalid_params(
            "family response exceeds 1 MiB; request fewer rows",
        ))
    } else {
        Ok(value)
    }
}

pub(crate) fn list(input: ListFamiliesRequest) -> Result<FamilyPage, ErrorData> {
    let limit = input.limit.unwrap_or(50);
    if !(1..=1000).contains(&limit) {
        return Err(invalid_params("limit must be 1..1000"));
    }
    let query = input.query.as_deref().unwrap_or("");
    if query.len() > 256 {
        return Err(invalid_params("query exceeds 256 bytes"));
    }
    list_families(FamilyListOptions {
        query,
        generator_status: input.generator_status.as_deref(),
        proof_status: input.proof_status.as_deref(),
        fields: input.fields.as_deref(),
        layout: input.layout.as_deref(),
        offset: input.offset.unwrap_or(0),
        limit: Some(limit),
    })
    .map_err(invalid)
}
pub(crate) fn show(input: GetFamilyRequest) -> Result<Value, ErrorData> {
    bounded(
        by_id(&input.id)
            .and_then(|r| r.detail(input.include_code.unwrap_or(false)))
            .map_err(invalid)?,
    )
}
pub(crate) fn generate(input: GenerateFamilyRowsRequest) -> Result<GeneratedFamilyRows, ErrorData> {
    use crate::limits::MCP_MAX_RECURRENCE_ROWS;
    let family = by_id(&input.id).map_err(invalid)?;
    let count = input.count.unwrap_or(8);
    let first = input.from_index.unwrap_or(family.first_row);
    if count > MCP_MAX_RECURRENCE_ROWS {
        return Err(invalid_params(format!(
            "count must be at most {MCP_MAX_RECURRENCE_ROWS}"
        )));
    }
    if i128::from(first) - i128::from(family.first_row) + count as i128
        > MCP_MAX_RECURRENCE_ROWS as i128
    {
        return Err(invalid_params(format!(
            "MCP generation covers the first {MCP_MAX_RECURRENCE_ROWS} rows"
        )));
    }
    if family.generator_status.as_deref() == Some("experimental")
        && !input.include_experimental.unwrap_or(false)
    {
        return Err(invalid_params(
            "family is experimental; set include_experimental to true",
        ));
    }
    let rows = family
        .rows_from(first, count)
        .map_err(invalid)?
        .enumerate()
        .map(|(i, row)| {
            Ok(FamilyRow::new(
                first + i as i64,
                &row?,
                polytool::exact_encoding::IntegerEncoding::Decimal,
            ))
        })
        .collect::<Result<Vec<_>, FamilyCatalogError>>()
        .map_err(invalid)?;
    let result = GeneratedFamilyRows {
        schema: FAMILY_ROWS_SCHEMA,
        id: family.id.clone(),
        first_row: first,
        row_count: rows.len(),
        rows,
    };
    bounded(result)
}
pub(crate) fn export(input: ExportFamilyOeisRequest) -> Result<Value, ErrorData> {
    let count = input.count.unwrap_or(12);
    if !(1..=64).contains(&count) {
        return Err(invalid_params("count must be 1..64"));
    }
    bounded(
        export_oeis(by_id(&input.id).map_err(invalid)?, count)
            .map_err(invalid)?
            .to_json_value()
            .unwrap(),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn catalog_limits_and_draft_export() {
        let request = |value| serde_json::from_value(value).unwrap();
        assert!(list(request(serde_json::json!({"proof_status":"proved"}))).is_err());
        assert!(list(request(serde_json::json!({"query":"x".repeat(257)}))).is_err());
        let draft = export(ExportFamilyOeisRequest {
            id: "PT-F0002".into(),
            count: Some(6),
        })
        .unwrap();
        assert!(draft["blocks"].as_str().unwrap().contains("%S A000000"));
        assert!(export(ExportFamilyOeisRequest {
            id: "PT-F0002".into(),
            count: Some(65)
        })
        .is_err());
    }
}
