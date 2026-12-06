//! In-process producers of the rows documents `polytool families generate --format rows-json` and
//! `polytool recurrence generate` print: `polytool.oeis-rows.v1` and
//! `polytool.recurrence-rows.v1`, as pretty or compact JSON or as an exact
//! binary container ([`crate::exact_binary`]).
//!
//! The writers stream: each row is generated, encoded and written before the
//! next one is computed, so memory does not grow with the row count.  The
//! bytes are exactly those of the CLI for the same arguments (JSON) and of
//! `polytool convert --format cbor` of that JSON (container), so a tool can
//! produce the documents without spawning the CLI.  The container path never
//! converts an integer to decimal; read it back with
//! [`crate::exact_binary::ExactRowReader`].
//!
//! ```
//! use num_bigint::BigInt;
//! use polytool::exact_binary::{ExactBinaryLimits, ExactRowReader, RowStreamFormat, OEIS_ROWS_SCHEMA};
//! use polytool::rows_document::{write_oeis_rows_document, RowsDocumentFormat};
//!
//! let entry = polytool::oeis::by_id("A008292").unwrap(); // Eulerian numbers
//! let (bytes, rows_written) =
//!     write_oeis_rows_document(Vec::new(), entry, 1, 5, RowsDocumentFormat::ExactBinary)?;
//! assert_eq!(rows_written, 5);
//!
//! let reader = ExactRowReader::<BigInt, _>::new(
//!     bytes.as_slice(),
//!     RowStreamFormat::Cbor,
//!     ExactBinaryLimits::default(),
//! )?;
//! assert_eq!(reader.header().unwrap().schema, OEIS_ROWS_SCHEMA);
//! let rows: Vec<Vec<BigInt>> = reader.collect::<Result<_, _>>()?;
//! assert_eq!(rows, entry.generate_rows_from(1, 5)?);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! Related: [`crate::oeis::OeisSequenceDefinition::generate_rows_from_iter`]
//! and [`crate::recurrence::Recurrence::generate_rows_rational_iter`] (the row
//! sources), [`crate::row_checks`] (checks on the rows).

use crate::exact_binary::{
    exact_binary_rows_header, write_json_rows_document, write_json_rows_document_encoded,
    write_rows, ExactValue, JsonLayout, RowStreamError, RowStreamFormat, OEIS_ROWS_SCHEMA,
    RECURRENCE_ROWS_SCHEMA,
};
use crate::exact_encoding::IntegerEncoding;
use crate::oeis::{OeisSequenceDefinition, OeisSequenceError};
use crate::recurrence::{BigRational, Recurrence, RecurrenceEvaluationError};
use std::collections::BTreeMap;
use std::io::Write;

/// Output form of a rows document.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum RowsDocumentFormat {
    /// The JSON document with decimal strings, in the given layout (the CLI
    /// prints [`JsonLayout::Pretty`]).
    Json(JsonLayout),
    /// The JSON document with integers in the given encoding; with
    /// [`IntegerEncoding::Hex`] a `schema` field gains the suffix `+hex`
    /// (the CLI's `--integer-encoding hex`).
    JsonEncoded(JsonLayout, IntegerEncoding),
    /// An exact binary rows container mirroring the JSON document.
    ExactBinary,
}

/// The fields of a `polytool.oeis-rows.v1` document other than `rows`.
///
/// `row_count` is the requested count, recorded as given.
pub fn oeis_rows_document_fields(
    id: &str,
    first_row: i64,
    row_count: usize,
) -> BTreeMap<String, ExactValue> {
    BTreeMap::from([
        ("first_index".to_string(), ExactValue::from(first_row)),
        ("first_row".to_string(), ExactValue::from(first_row)),
        ("id".to_string(), ExactValue::from(id)),
        ("row_count".to_string(), ExactValue::from(row_count)),
        ("schema".to_string(), ExactValue::from(OEIS_ROWS_SCHEMA)),
    ])
}

/// The fields of a `polytool.recurrence-rows.v1` document other than
/// `polynomials`.
pub fn recurrence_rows_document_fields(first_index: usize) -> BTreeMap<String, ExactValue> {
    BTreeMap::from([("first_index".to_string(), ExactValue::from(first_index))])
}

fn write_document<W, T, Row, E, I>(
    writer: W,
    format: RowsDocumentFormat,
    schema: &str,
    fields: &BTreeMap<String, ExactValue>,
    rows_field: &str,
    rows: I,
) -> Result<(W, u64), RowStreamError<E>>
where
    W: Write,
    T: crate::exact_binary::ExactRowElement,
    Row: AsRef<[T]>,
    I: IntoIterator<Item = Result<Row, E>>,
{
    match format {
        RowsDocumentFormat::Json(layout) => {
            write_json_rows_document(writer, layout, fields, rows_field, rows)
        }
        RowsDocumentFormat::JsonEncoded(layout, encoding) => {
            let mut fields = fields.clone();
            if encoding == IntegerEncoding::Hex {
                if let Some(ExactValue::Text(schema)) = fields.get("schema").cloned() {
                    fields.insert(
                        "schema".to_string(),
                        ExactValue::from(format!("{schema}+hex").as_str()),
                    );
                }
            }
            write_json_rows_document_encoded(writer, layout, &fields, rows_field, rows, encoding)
        }
        RowsDocumentFormat::ExactBinary => {
            let header = exact_binary_rows_header(schema, fields)?;
            write_rows(writer, RowStreamFormat::Cbor, &header, rows)
        }
    }
}

/// Write the `polytool.oeis-rows.v1` document of `row_count` rows of `entry`
/// from displayed row index `first_row` on, as `polytool families generate ID
/// --from-index FIRST_ROW --count ROW_COUNT --format rows-json|cbor` does.  Returns
/// the writer and the number of rows written.
///
/// Experimental entries are not refused here (the CLI asks for
/// `--include-experimental`); check [`OeisSequenceDefinition::status`] if
/// that matters.
///
/// # Errors
///
/// [`RowStreamError::Source`] with [`OeisSequenceError::RowBeforeStart`] for
/// `first_row < entry.first_row`, or the first generation error (the rows
/// before it are written; the document is then incomplete), and
/// [`RowStreamError::Binary`] for output failures.
pub fn write_oeis_rows_document<W: Write>(
    writer: W,
    entry: &OeisSequenceDefinition,
    first_row: i64,
    row_count: usize,
    format: RowsDocumentFormat,
) -> Result<(W, u64), RowStreamError<OeisSequenceError>> {
    let rows = entry
        .generate_rows_from_iter(first_row)
        .map_err(RowStreamError::Source)?
        .take(row_count);
    let fields = oeis_rows_document_fields(entry.id, first_row, row_count);
    write_document(writer, format, OEIS_ROWS_SCHEMA, &fields, "rows", rows)
}

/// Stream complete catalog-family coefficient arrays in the exact interchange format.
pub fn write_family_rows_document<W: Write>(
    writer: W,
    family: &crate::families::FamilyRecord,
    first: i64,
    count: usize,
    format: RowsDocumentFormat,
) -> Result<(W, u64), RowStreamError<crate::families::FamilyCatalogError>> {
    let rows = family
        .rows_from(first, count)
        .map_err(RowStreamError::Source)?;
    let fields = oeis_rows_document_fields(&family.id, first, count);
    write_document(writer, format, OEIS_ROWS_SCHEMA, &fields, "rows", rows)
}

/// Write the `polytool.recurrence-rows.v1` document of the first `row_count`
/// rows of `recurrence` with seeds `initial_rows` starting at index
/// `first_index`, as `polytool recurrence generate --count ROW_COUNT --format
/// json|cbor` does.  Returns the writer and the number of rows written.
///
/// For a `polytool.recurrence.v1` record, pass the parts of
/// [`crate::recurrence::RecurrenceJson::to_recurrence_parts`].
///
/// # Errors
///
/// [`RowStreamError::Source`] for the first evaluation error (the rows before
/// it are written; the document is then incomplete) and
/// [`RowStreamError::Binary`] for output failures.
pub fn write_recurrence_rows_document<W: Write>(
    writer: W,
    recurrence: &Recurrence,
    initial_rows: &[Vec<BigRational>],
    first_index: usize,
    row_count: usize,
    format: RowsDocumentFormat,
) -> Result<(W, u64), RowStreamError<RecurrenceEvaluationError>> {
    let rows = recurrence
        .generate_rows_rational_iter(initial_rows, first_index)
        .take(row_count);
    let fields = recurrence_rows_document_fields(first_index);
    write_document(
        writer,
        format,
        RECURRENCE_ROWS_SCHEMA,
        &fields,
        "polynomials",
        rows,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact_binary::{json_document_to_exact_binary, ExactBinaryLimits, ExactRowReader};
    use num_bigint::BigInt;

    #[test]
    fn containers_mirror_the_json_documents_byte_for_byte() {
        let entry = crate::oeis::by_id("A001263").unwrap();
        let (json, count) = write_oeis_rows_document(
            Vec::new(),
            entry,
            entry.first_row + 2,
            7,
            RowsDocumentFormat::Json(JsonLayout::Pretty),
        )
        .unwrap();
        assert_eq!(count, 7);
        let (binary, _) = write_oeis_rows_document(
            Vec::new(),
            entry,
            entry.first_row + 2,
            7,
            RowsDocumentFormat::ExactBinary,
        )
        .unwrap();
        let document: serde_json::Value = serde_json::from_slice(&json).unwrap();
        assert_eq!(document["rows"].as_array().unwrap().len(), 7);
        let (converted, _) =
            json_document_to_exact_binary(&document, Vec::new(), ExactBinaryLimits::default())
                .unwrap();
        assert_eq!(converted, binary);
        let rows: Vec<Vec<BigInt>> = ExactRowReader::new(
            binary.as_slice(),
            RowStreamFormat::Cbor,
            ExactBinaryLimits::default(),
        )
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
        assert_eq!(
            rows,
            entry.generate_rows_from(entry.first_row + 2, 7).unwrap()
        );

        let record = entry.recurrence_json().unwrap();
        let (rule, first_index, seeds) = record.to_recurrence_parts().unwrap();
        let (json, _) = write_recurrence_rows_document(
            Vec::new(),
            &rule,
            &seeds,
            first_index,
            6,
            RowsDocumentFormat::Json(JsonLayout::Compact),
        )
        .unwrap();
        let (binary, _) = write_recurrence_rows_document(
            Vec::new(),
            &rule,
            &seeds,
            first_index,
            6,
            RowsDocumentFormat::ExactBinary,
        )
        .unwrap();
        let document: serde_json::Value = serde_json::from_slice(&json).unwrap();
        let (converted, _) =
            json_document_to_exact_binary(&document, Vec::new(), ExactBinaryLimits::default())
                .unwrap();
        assert_eq!(converted, binary);
        let rows: Vec<Vec<BigRational>> = ExactRowReader::new(
            binary.as_slice(),
            RowStreamFormat::Cbor,
            ExactBinaryLimits::default(),
        )
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
        assert_eq!(
            rows,
            rule.generate_rows_rational(&seeds, first_index, 6).unwrap()
        );
    }

    #[test]
    fn a_row_before_the_start_is_a_source_error() {
        let entry = crate::oeis::by_id("A001263").unwrap();
        let error = write_oeis_rows_document(
            Vec::new(),
            entry,
            entry.first_row - 1,
            1,
            RowsDocumentFormat::ExactBinary,
        )
        .unwrap_err();
        assert!(matches!(
            error,
            RowStreamError::Source(OeisSequenceError::RowBeforeStart { .. })
        ));
    }
}
