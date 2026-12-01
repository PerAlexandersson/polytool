//! JSON mirrors: rows documents and generic reports to containers and back.
//!
//! A *rows mirror* maps a registered rows document (`{..., "rows": [[...],
//! ...]}` with exact numbers as decimal strings) to a `rows` container: the
//! document's other fields become the header metadata (without the `schema`
//! field, which is the header's schema) and each row becomes one record with
//! native CBOR integers or `[numerator, denominator]` rationals.  Any other
//! float-free JSON document becomes a `report` container with the document as
//! its single record (numbers as integers, strings as text).
//!
//! Converting back writes the JSON that `serde_json` writes for the document
//! (keys sorted, `to_string_pretty` or `to_string` layout, plus a newline), so
//! JSON → CBOR → JSON reproduces every document with sorted keys byte for
//! byte, including the CLI's rows documents.

use super::rows::Encoded;
use super::{
    ExactBinaryError, ExactBinaryHeader, ExactBinaryLimits, ExactBinaryReader, ExactBinaryTrailer,
    ExactBinaryWriter, ExactRowElement, ExactValue, ExactValueKind, RowStreamError,
};
use crate::exact_encoding::IntegerEncoding;
use num_bigint::BigInt;
use num_rational::BigRational;
use serde::ser::{Error as _, SerializeMap, SerializeSeq};
use serde::{Serialize, Serializer};
use serde_json::Value;
use std::cell::{Cell, RefCell};
use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::marker::PhantomData;

/// Schema of `polytool oeis generate --format json`: `{"first_index",
/// "first_row", "id", "row_count", "rows": [[integer strings]], "schema"}`.
pub const OEIS_ROWS_SCHEMA: &str = "polytool.oeis-rows.v1";

/// Schema identifier of `polytool recurrence generate --format json`:
/// `{"first_index", "polynomials": [[rational strings]]}`.  The JSON itself
/// carries no `schema` field; this identifier names it in containers.
pub const RECURRENCE_ROWS_SCHEMA: &str = "polytool.recurrence-rows.v1";

/// Header schema of a generic report whose JSON has no `schema` string.
pub const UNSPECIFIED_SCHEMA: &str = "unspecified";

/// JSON layout of converted documents.
#[derive(Clone, Copy, Debug, Default, Eq, Hash, PartialEq)]
pub enum JsonLayout {
    /// `serde_json::to_string_pretty` (two-space indentation), as the CLI's
    /// rows documents.
    #[default]
    Pretty,
    /// `serde_json::to_string` (one line).
    Compact,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum ElementKind {
    Integer,
    Rational,
}

/// A registered rows document.
struct RowsMirror {
    schema: &'static str,
    rows_field: &'static str,
    element: ElementKind,
    /// The JSON document has a `schema` field equal to `schema`.
    schema_field: bool,
}

const ROWS_MIRRORS: [RowsMirror; 2] = [
    RowsMirror {
        schema: OEIS_ROWS_SCHEMA,
        rows_field: "rows",
        element: ElementKind::Integer,
        schema_field: true,
    },
    RowsMirror {
        schema: RECURRENCE_ROWS_SCHEMA,
        rows_field: "polynomials",
        element: ElementKind::Rational,
        schema_field: false,
    },
];

fn rows_mirror(schema: &str) -> Option<&'static RowsMirror> {
    ROWS_MIRRORS.iter().find(|mirror| mirror.schema == schema)
}

fn unsupported(path: &str, reason: impl Into<String>) -> ExactBinaryError {
    ExactBinaryError::UnsupportedJson {
        path: if path.is_empty() {
            "/".to_string()
        } else {
            path.to_string()
        },
        reason: reason.into(),
    }
}

/// The header of a rows container mirroring a registered rows schema
/// ([`OEIS_ROWS_SCHEMA`] or [`RECURRENCE_ROWS_SCHEMA`]).
///
/// `document_fields` are the fields of the JSON document except the rows
/// array, exactly as [`write_json_rows_document`] takes them (a `schema`
/// field, if the schema has one, must equal `schema` and is dropped from the
/// metadata).
///
/// # Errors
///
/// [`ExactBinaryError::UnsupportedJson`] for an unregistered schema, a rows
/// field among `document_fields`, or a wrong or missing `schema` field.
pub fn exact_binary_rows_header(
    schema: &str,
    document_fields: &BTreeMap<String, ExactValue>,
) -> Result<ExactBinaryHeader, ExactBinaryError> {
    let mirror = rows_mirror(schema)
        .ok_or_else(|| unsupported("", format!("no rows mirror is registered for {schema:?}")))?;
    if document_fields.contains_key(mirror.rows_field) {
        return Err(unsupported(
            mirror.rows_field,
            "the rows field is not metadata",
        ));
    }
    let mut metadata = document_fields.clone();
    let schema_value = metadata.remove("schema");
    let schema_matches = schema_value.as_ref().and_then(ExactValue::as_text) == Some(schema);
    if mirror.schema_field != schema_matches || (!mirror.schema_field && schema_value.is_some()) {
        return Err(unsupported(
            "/schema",
            if mirror.schema_field {
                format!("expected the schema field {schema:?}")
            } else {
                format!("documents of {schema:?} have no schema field")
            },
        ));
    }
    let mut header = ExactBinaryHeader::new(mirror.schema, ExactValueKind::Rows);
    header.metadata = metadata;
    Ok(header)
}

/// Convert a JSON document to a container written to `writer`.
///
/// A document whose `schema` field is [`OEIS_ROWS_SCHEMA`], or whose only
/// fields are `first_index` and `polynomials` ([`RECURRENCE_ROWS_SCHEMA`]),
/// becomes a rows container; the row entries must be canonical decimal
/// strings with at most `limits.max_integer_bits` bits per integer.  Any
/// other document becomes a report container with schema = its `schema`
/// string, or [`UNSPECIFIED_SCHEMA`].
///
/// # Errors
///
/// [`ExactBinaryError::UnsupportedJson`] for floating-point numbers and
/// malformed rows, [`ExactBinaryError::InvalidExactText`] for non-canonical
/// row entries, and I/O errors.
pub fn json_document_to_exact_binary<W: Write>(
    document: &Value,
    writer: W,
    limits: ExactBinaryLimits,
) -> Result<(W, ExactBinaryTrailer), ExactBinaryError> {
    let object = document.as_object();
    let declared_schema = object
        .and_then(|object| object.get("schema"))
        .and_then(Value::as_str);
    let mirror = match (object, declared_schema) {
        (Some(_), Some(schema)) => rows_mirror(schema).filter(|mirror| mirror.schema_field),
        (Some(object), None)
            if object.len() == 2
                && object.contains_key("first_index")
                && object.contains_key("polynomials") =>
        {
            rows_mirror(RECURRENCE_ROWS_SCHEMA)
        }
        _ => None,
    };
    let Some(mirror) = mirror else {
        let item = json_to_exact_value(document, "", limits.max_depth)?;
        let header = ExactBinaryHeader::new(
            declared_schema.unwrap_or(UNSPECIFIED_SCHEMA),
            ExactValueKind::Report,
        );
        let mut writer = ExactBinaryWriter::new(writer, &header)?;
        writer.write_value(&item)?;
        return writer.finish();
    };
    let object = object.expect("a rows mirror needs an object");
    let mut fields = BTreeMap::new();
    for (key, value) in object {
        if key != mirror.rows_field {
            let path = format!("/{key}");
            fields.insert(
                key.clone(),
                json_to_exact_value(value, &path, limits.max_depth)?,
            );
        }
    }
    let header = exact_binary_rows_header(mirror.schema, &fields)?;
    let rows_path = format!("/{}", mirror.rows_field);
    let rows = object
        .get(mirror.rows_field)
        .and_then(Value::as_array)
        .ok_or_else(|| unsupported(&rows_path, "expected an array of rows"))?;
    let mut writer = ExactBinaryWriter::new(writer, &header)?;
    for (index, row) in rows.iter().enumerate() {
        let path = format!("{rows_path}/{index}");
        match mirror.element {
            ElementKind::Integer => {
                writer.write_integer_row(&json_row::<BigInt>(row, &path, limits)?)?
            }
            ElementKind::Rational => {
                writer.write_rational_row(&json_row::<BigRational>(row, &path, limits)?)?
            }
        }
    }
    writer.finish()
}

fn json_row<T: ExactRowElement>(
    row: &Value,
    path: &str,
    limits: ExactBinaryLimits,
) -> Result<Vec<T>, ExactBinaryError> {
    let entries = row
        .as_array()
        .ok_or_else(|| unsupported(path, "expected an array of decimal strings"))?;
    entries
        .iter()
        .enumerate()
        .map(|(index, entry)| {
            let path = format!("{path}/{index}");
            let text = entry
                .as_str()
                .ok_or_else(|| unsupported(&path, "expected a decimal string"))?;
            T::parse_decimal(text, limits.max_integer_bits)
                .map_err(|error| ExactBinaryError::InvalidExactText { path, error })
        })
        .collect()
}

/// The generic JSON mapping: numbers to integers (floats rejected), strings
/// to text.
fn json_to_exact_value(
    value: &Value,
    path: &str,
    depth_left: usize,
) -> Result<ExactValue, ExactBinaryError> {
    let nested_depth = |path: &str| {
        depth_left
            .checked_sub(1)
            .ok_or_else(|| unsupported(path, "nesting deeper than the depth limit"))
    };
    Ok(match value {
        Value::Null => ExactValue::Null,
        Value::Bool(value) => ExactValue::Boolean(*value),
        Value::Number(number) => {
            if let Some(value) = number.as_u64() {
                ExactValue::from(value)
            } else if let Some(value) = number.as_i64() {
                ExactValue::from(value)
            } else {
                return Err(unsupported(
                    path,
                    "floating-point numbers have no exact binary form",
                ));
            }
        }
        Value::String(text) => ExactValue::Text(text.clone()),
        Value::Array(values) => {
            let depth = nested_depth(path)?;
            ExactValue::Array(
                values
                    .iter()
                    .enumerate()
                    .map(|(index, value)| {
                        json_to_exact_value(value, &format!("{path}/{index}"), depth)
                    })
                    .collect::<Result<_, _>>()?,
            )
        }
        Value::Object(entries) => {
            let depth = nested_depth(path)?;
            ExactValue::Map(
                entries
                    .iter()
                    .map(|(key, value)| {
                        json_to_exact_value(value, &format!("{path}/{key}"), depth)
                            .map(|value| (key.clone(), value))
                    })
                    .collect::<Result<_, _>>()?,
            )
        }
    })
}

/// Write the JSON document of a container read from `reader` to `writer`,
/// followed by a newline, and return the writer.
///
/// Rows containers of a registered schema stream: each row is written as it
/// is read, so memory does not grow with the row count; the trailer is
/// verified after the last row (on failure the partial JSON is invalid).  A
/// report is read and verified completely before anything is written.
///
/// # Errors
///
/// Reader errors, [`ExactBinaryError::UnsupportedJson`] for record
/// containers, unregistered rows schemas and integers outside the JSON
/// number range in generic positions, and I/O errors.
pub fn write_exact_binary_as_json<R: Read, W: Write>(
    mut reader: ExactBinaryReader<R>,
    writer: W,
    layout: JsonLayout,
) -> Result<W, ExactBinaryError> {
    let header = reader.header().clone();
    match header.value_kind {
        ExactValueKind::Report => {
            let item = reader
                .read_value()?
                .ok_or(ExactBinaryError::ReportItemCount { items: 0 })?;
            // The reader refuses a second item, so this reads the trailer.
            while reader.read_value()?.is_some() {}
            write_json_value(writer, layout, &item)
        }
        ExactValueKind::Rows => {
            let mirror = rows_mirror(&header.schema).ok_or_else(|| {
                unsupported(
                    "",
                    format!(
                        "no JSON mirror is registered for rows of {:?}",
                        header.schema
                    ),
                )
            })?;
            let mut fields = header.metadata.clone();
            if mirror.schema_field {
                fields.insert("schema".to_string(), ExactValue::from(mirror.schema));
            }
            let result = match mirror.element {
                ElementKind::Integer => write_json_rows_document::<_, BigInt, _, _, _>(
                    writer,
                    layout,
                    &fields,
                    mirror.rows_field,
                    std::iter::from_fn(|| reader.read_integer_row().transpose()),
                ),
                ElementKind::Rational => write_json_rows_document::<_, BigRational, _, _, _>(
                    writer,
                    layout,
                    &fields,
                    mirror.rows_field,
                    std::iter::from_fn(|| reader.read_rational_row().transpose()),
                ),
            };
            match result {
                Ok((writer, _)) => Ok(writer),
                Err(RowStreamError::Source(error) | RowStreamError::Binary(error)) => Err(error),
            }
        }
        ExactValueKind::Records => Err(unsupported(
            "",
            "record containers have no JSON document form",
        )),
    }
}

fn map_json_error<E>(error: serde_json::Error, source_error: Option<E>) -> RowStreamError<E> {
    if let Some(error) = source_error {
        RowStreamError::Source(error)
    } else if error.is_io() {
        RowStreamError::Binary(ExactBinaryError::Io(error.into()))
    } else {
        RowStreamError::Binary(unsupported("", error.to_string()))
    }
}

fn write_json_value<W: Write>(
    mut writer: W,
    layout: JsonLayout,
    value: &ExactValue,
) -> Result<W, ExactBinaryError> {
    let result = match layout {
        JsonLayout::Pretty => serde_json::to_writer_pretty(&mut writer, value),
        JsonLayout::Compact => serde_json::to_writer(&mut writer, value),
    };
    result.map_err(
        |error| match map_json_error::<ExactBinaryError>(error, None) {
            RowStreamError::Source(error) | RowStreamError::Binary(error) => error,
        },
    )?;
    writer.write_all(b"\n")?;
    writer.flush()?;
    Ok(writer)
}

/// Stream a rows JSON document: the fields of `document_fields` and, at its
/// sorted position, `rows_field` with the rows of `rows` as arrays of decimal
/// strings, followed by a newline.  Returns the writer and the row count.
///
/// The bytes equal `serde_json` output for the same document as a
/// `serde_json::Value` (pretty or compact), but no row is retained after it
/// is written.  Metadata integers must fit in 64 bits.
///
/// # Errors
///
/// [`RowStreamError::Source`] for the first error of `rows` (the JSON
/// written so far is incomplete), [`RowStreamError::Binary`] with
/// [`ExactBinaryError::UnsupportedJson`] for a metadata integer outside the
/// JSON number range, and I/O errors.
pub fn write_json_rows_document<W, T, Row, E, I>(
    writer: W,
    layout: JsonLayout,
    document_fields: &BTreeMap<String, ExactValue>,
    rows_field: &str,
    rows: I,
) -> Result<(W, u64), RowStreamError<E>>
where
    W: Write,
    T: ExactRowElement,
    Row: AsRef<[T]>,
    I: IntoIterator<Item = Result<Row, E>>,
{
    write_json_rows_document_encoded(
        writer,
        layout,
        document_fields,
        rows_field,
        rows,
        IntegerEncoding::Decimal,
    )
}

/// [`write_json_rows_document`] with the row integers written in `encoding`
/// (canonical hexadecimal strings such as `-0x1f`, rationals as
/// `0x1/0x2`).  The caller is responsible for naming the encoding in the
/// document's own fields (for instance a `+hex` schema suffix).
///
/// # Errors
///
/// As [`write_json_rows_document`].
pub fn write_json_rows_document_encoded<W, T, Row, E, I>(
    mut writer: W,
    layout: JsonLayout,
    document_fields: &BTreeMap<String, ExactValue>,
    rows_field: &str,
    rows: I,
    encoding: IntegerEncoding,
) -> Result<(W, u64), RowStreamError<E>>
where
    W: Write,
    T: ExactRowElement,
    Row: AsRef<[T]>,
    I: IntoIterator<Item = Result<Row, E>>,
{
    let document = RowsDocument {
        fields: document_fields,
        rows_field,
        rows: RefCell::new(Some(rows.into_iter())),
        error: RefCell::new(None),
        count: Cell::new(0),
        encoding,
        element: PhantomData::<fn() -> (T, Row)>,
    };
    let result = match layout {
        JsonLayout::Pretty => serde_json::to_writer_pretty(&mut writer, &document),
        JsonLayout::Compact => serde_json::to_writer(&mut writer, &document),
    };
    if let Err(error) = result {
        return Err(map_json_error(error, document.error.into_inner()));
    }
    writer.write_all(b"\n")?;
    writer.flush()?;
    Ok((writer, document.count.get()))
}

struct RowsDocument<'a, T, Row, E, I> {
    fields: &'a BTreeMap<String, ExactValue>,
    rows_field: &'a str,
    rows: RefCell<Option<I>>,
    error: RefCell<Option<E>>,
    count: Cell<u64>,
    encoding: IntegerEncoding,
    element: PhantomData<fn() -> (T, Row)>,
}

struct RowsArray<'d, 'a, T, Row, E, I>(&'d RowsDocument<'a, T, Row, E, I>);

struct RowArray<'r, T>(&'r [T], IntegerEncoding);

struct EncodedString<'r, T>(&'r T, IntegerEncoding);

impl<T, Row, E, I> Serialize for RowsDocument<'_, T, Row, E, I>
where
    T: ExactRowElement,
    Row: AsRef<[T]>,
    I: Iterator<Item = Result<Row, E>>,
{
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut map = serializer.serialize_map(Some(self.fields.len() + 1))?;
        let mut rows_written = false;
        // String order is bytewise, the order of `serde_json::Map`.
        for (key, value) in self.fields {
            if !rows_written && key.as_str() > self.rows_field {
                map.serialize_entry(self.rows_field, &RowsArray(self))?;
                rows_written = true;
            }
            map.serialize_entry(key, value)?;
        }
        if !rows_written {
            map.serialize_entry(self.rows_field, &RowsArray(self))?;
        }
        map.end()
    }
}

impl<T, Row, E, I> Serialize for RowsArray<'_, '_, T, Row, E, I>
where
    T: ExactRowElement,
    Row: AsRef<[T]>,
    I: Iterator<Item = Result<Row, E>>,
{
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let rows = self
            .0
            .rows
            .borrow_mut()
            .take()
            .ok_or_else(|| S::Error::custom("rows serialized twice"))?;
        let mut sequence = serializer.serialize_seq(None)?;
        for row in rows {
            match row {
                Ok(row) => {
                    sequence.serialize_element(&RowArray(row.as_ref(), self.0.encoding))?;
                    self.0.count.set(self.0.count.get() + 1);
                }
                Err(error) => {
                    *self.0.error.borrow_mut() = Some(error);
                    return Err(S::Error::custom("the row source failed"));
                }
            }
        }
        sequence.end()
    }
}

impl<T: ExactRowElement> Serialize for RowArray<'_, T> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut sequence = serializer.serialize_seq(Some(self.0.len()))?;
        for value in self.0 {
            sequence.serialize_element(&EncodedString(value, self.1))?;
        }
        sequence.end()
    }
}

impl<T: ExactRowElement> Serialize for EncodedString<'_, T> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.collect_str(&Encoded(self.0, self.1))
    }
}
