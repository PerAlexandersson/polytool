//! The container: header, records and digest trailer as one CBOR sequence,
//! with a streaming writer and a streaming, verifying reader.

use super::cbor::{
    encode_integer_row_into, encode_rational_row_into, encode_value_into, ArrayFilter, Decoder,
    Source,
};
use super::{
    ExactBinaryError, ExactBinaryLimits, ExactValue, EXACT_BINARY_FORMAT,
    EXACT_BINARY_FORMAT_VERSION,
};
use crate::digest::Sha256;
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::ToPrimitive;
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, Read, Write};

/// What the records of a container are.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum ExactValueKind {
    /// One record per row (typically an array of integers or rationals); the
    /// header metadata holds the fields shared by all rows.
    Rows,
    /// Exactly one record: a whole report tree.
    Report,
    /// Any number of free-form records (for example key/value maps).
    Records,
}

impl ExactValueKind {
    /// The header spelling: `rows`, `report` or `records`.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Rows => "rows",
            Self::Report => "report",
            Self::Records => "records",
        }
    }

    /// Parse the header spelling.
    pub fn parse(text: &str) -> Option<Self> {
        match text {
            "rows" => Some(Self::Rows),
            "report" => Some(Self::Report),
            "records" => Some(Self::Records),
            _ => None,
        }
    }
}

/// The first item of a container.
///
/// Encoded as the map `{"format": "polytool.exact-binary", "format_version":
/// 1, "metadata": {...}, "producer": ..., "schema": ..., "value_kind": ...}`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ExactBinaryHeader {
    /// Identifier of the record schema; for a JSON mirror, the schema of the
    /// mirrored JSON document (for example `polytool.oeis-rows.v1`).
    pub schema: String,
    /// What the records are.
    pub value_kind: ExactValueKind,
    /// Name and version of the writing program (`polytool 0.10.0` by default).
    pub producer: String,
    /// Fields shared by all records (for a rows mirror: every field of the
    /// JSON document except the rows array).
    pub metadata: BTreeMap<String, ExactValue>,
}

impl ExactBinaryHeader {
    /// A header with empty metadata and this polytool version as producer.
    pub fn new(schema: impl Into<String>, value_kind: ExactValueKind) -> Self {
        Self {
            schema: schema.into(),
            value_kind,
            producer: concat!("polytool ", env!("CARGO_PKG_VERSION")).to_string(),
            metadata: BTreeMap::new(),
        }
    }

    /// Add (or replace) one metadata field.
    pub fn with_metadata(mut self, key: impl Into<String>, value: impl Into<ExactValue>) -> Self {
        self.metadata.insert(key.into(), value.into());
        self
    }

    /// The header as a value (the map described on the type).
    pub fn to_value(&self) -> ExactValue {
        ExactValue::map([
            ("format", ExactValue::from(EXACT_BINARY_FORMAT)),
            (
                "format_version",
                ExactValue::from(EXACT_BINARY_FORMAT_VERSION),
            ),
            ("metadata", ExactValue::Map(self.metadata.clone())),
            ("producer", ExactValue::from(self.producer.as_str())),
            ("schema", ExactValue::from(self.schema.as_str())),
            ("value_kind", ExactValue::from(self.value_kind.as_str())),
        ])
    }

    /// Validate and read a header value.
    ///
    /// # Errors
    ///
    /// [`ExactBinaryError::InvalidHeader`] for a missing, extra or mistyped
    /// field or a foreign format name, and
    /// [`ExactBinaryError::UnsupportedFormatVersion`] for another version.
    pub fn from_value(value: &ExactValue) -> Result<Self, ExactBinaryError> {
        let invalid = |reason| ExactBinaryError::InvalidHeader { reason };
        let entries = value
            .as_map()
            .ok_or(invalid("the first item is not a header map"))?;
        if entries.get("format").and_then(ExactValue::as_text) != Some(EXACT_BINARY_FORMAT) {
            return Err(invalid("not a polytool.exact-binary container"));
        }
        let version = entries
            .get("format_version")
            .and_then(ExactValue::as_integer)
            .ok_or(invalid("format_version is not an integer"))?;
        let version = version
            .to_u64()
            .ok_or(invalid("format_version out of range"))?;
        if version != EXACT_BINARY_FORMAT_VERSION {
            return Err(ExactBinaryError::UnsupportedFormatVersion { version });
        }
        if entries.len() != 6 {
            return Err(invalid(
                "expected exactly format, format_version, metadata, producer, schema and value_kind",
            ));
        }
        let text = |key: &str, reason: &'static str| {
            entries
                .get(key)
                .and_then(ExactValue::as_text)
                .ok_or(invalid(reason))
        };
        let schema = text("schema", "schema is not text")?;
        if schema.is_empty() {
            return Err(invalid("schema is empty"));
        }
        let producer = text("producer", "producer is not text")?;
        let value_kind = ExactValueKind::parse(text("value_kind", "value_kind is not text")?)
            .ok_or(invalid("value_kind is not rows, report or records"))?;
        let metadata = entries
            .get("metadata")
            .and_then(ExactValue::as_map)
            .ok_or(invalid("metadata is not a map"))?;
        Ok(Self {
            schema: schema.to_string(),
            value_kind,
            producer: producer.to_string(),
            metadata: metadata.clone(),
        })
    }
}

/// The last item of a container: `{"end": "polytool.exact-binary",
/// "item_count": n, "sha256": "..."}`.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub struct ExactBinaryTrailer {
    /// Number of records between header and trailer.
    pub item_count: u64,
    /// Lowercase hexadecimal SHA-256 of every byte before the trailer (header
    /// and records).
    pub sha256: String,
}

impl ExactBinaryTrailer {
    /// The trailer as a value.
    pub fn to_value(&self) -> ExactValue {
        ExactValue::map([
            ("end", ExactValue::from(EXACT_BINARY_FORMAT)),
            ("item_count", ExactValue::from(self.item_count)),
            ("sha256", ExactValue::from(self.sha256.as_str())),
        ])
    }

    /// Validate and read a trailer value.
    ///
    /// # Errors
    ///
    /// [`ExactBinaryError::InvalidTrailer`] for a missing, extra or mistyped
    /// field.
    pub fn from_value(value: &ExactValue) -> Result<Self, ExactBinaryError> {
        let invalid = |reason| ExactBinaryError::InvalidTrailer { reason };
        let entries = value.as_map().ok_or(invalid("not a map"))?;
        if entries.len() != 3 || !value.resembles_trailer() {
            return Err(invalid("expected exactly end, item_count and sha256"));
        }
        let item_count = entries
            .get("item_count")
            .and_then(ExactValue::as_integer)
            .and_then(ToPrimitive::to_u64)
            .ok_or(invalid("item_count is not a non-negative 64-bit integer"))?;
        let sha256 = entries
            .get("sha256")
            .and_then(ExactValue::as_text)
            .filter(|text| {
                text.len() == 64
                    && text
                        .bytes()
                        .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
            })
            .ok_or(invalid("sha256 is not 64 lowercase hexadecimal digits"))?;
        Ok(Self {
            item_count,
            sha256: sha256.to_string(),
        })
    }
}

/// Streaming container writer.
///
/// Writes the header on construction, one item per `write_*` call (each
/// written with one `write_all`; wrap unbuffered sinks in a
/// [`std::io::BufWriter`]), and the trailer in [`Self::finish`].  Dropping
/// the writer without `finish` leaves a container without trailer, which
/// readers report as truncated.
#[derive(Debug)]
pub struct ExactBinaryWriter<W: Write> {
    writer: W,
    hasher: Sha256,
    buffer: Vec<u8>,
    item_count: u64,
    value_kind: ExactValueKind,
}

impl<W: Write> ExactBinaryWriter<W> {
    /// Start a container on `writer` by writing `header`.
    ///
    /// # Errors
    ///
    /// [`ExactBinaryError::Io`] if writing fails.
    pub fn new(writer: W, header: &ExactBinaryHeader) -> Result<Self, ExactBinaryError> {
        let mut this = Self {
            writer,
            hasher: Sha256::new(),
            buffer: Vec::new(),
            item_count: 0,
            value_kind: header.value_kind,
        };
        encode_value_into(&header.to_value(), &mut this.buffer);
        this.emit()?;
        Ok(this)
    }

    fn emit(&mut self) -> Result<(), ExactBinaryError> {
        self.hasher.update(&self.buffer);
        let result = self.writer.write_all(&self.buffer);
        self.buffer.clear();
        result.map_err(ExactBinaryError::Io)
    }

    fn begin_item(&mut self) -> Result<(), ExactBinaryError> {
        if self.value_kind == ExactValueKind::Report && self.item_count >= 1 {
            return Err(ExactBinaryError::ReportItemCount {
                items: self.item_count + 1,
            });
        }
        self.buffer.clear();
        Ok(())
    }

    fn end_item(&mut self) -> Result<(), ExactBinaryError> {
        self.emit()?;
        self.item_count += 1;
        Ok(())
    }

    /// Write one record.
    ///
    /// # Errors
    ///
    /// [`ExactBinaryError::RecordResemblesTrailer`] for a map whose `end`
    /// field is the format name, [`ExactBinaryError::ReportItemCount`] for a
    /// second item of a report, and I/O errors.
    pub fn write_value(&mut self, value: &ExactValue) -> Result<(), ExactBinaryError> {
        if value.resembles_trailer() {
            return Err(ExactBinaryError::RecordResemblesTrailer);
        }
        self.begin_item()?;
        encode_value_into(value, &mut self.buffer);
        self.end_item()
    }

    /// Write one integer row (the array of `coefficients`) without building
    /// an [`ExactValue`].
    ///
    /// # Errors
    ///
    /// As [`Self::write_value`].
    pub fn write_integer_row(&mut self, coefficients: &[BigInt]) -> Result<(), ExactBinaryError> {
        self.begin_item()?;
        encode_integer_row_into(coefficients, &mut self.buffer);
        self.end_item()
    }

    /// Write one rational row (the array of `[numerator, denominator]` pairs).
    ///
    /// # Errors
    ///
    /// As [`Self::write_value`].
    pub fn write_rational_row(
        &mut self,
        coefficients: &[BigRational],
    ) -> Result<(), ExactBinaryError> {
        self.begin_item()?;
        encode_rational_row_into(coefficients, &mut self.buffer);
        self.end_item()
    }

    /// Records written so far.
    pub fn item_count(&self) -> u64 {
        self.item_count
    }

    /// The underlying writer.
    pub fn get_ref(&self) -> &W {
        &self.writer
    }

    /// Write the trailer, flush, and return the writer and the trailer.
    ///
    /// # Errors
    ///
    /// [`ExactBinaryError::ReportItemCount`] for a report without its item
    /// (nothing is written then), and I/O errors.
    pub fn finish(mut self) -> Result<(W, ExactBinaryTrailer), ExactBinaryError> {
        if self.value_kind == ExactValueKind::Report && self.item_count != 1 {
            return Err(ExactBinaryError::ReportItemCount {
                items: self.item_count,
            });
        }
        let trailer = ExactBinaryTrailer {
            item_count: self.item_count,
            sha256: self.hasher.clone().finalize_hex(),
        };
        self.buffer.clear();
        encode_value_into(&trailer.to_value(), &mut self.buffer);
        self.writer.write_all(&self.buffer)?;
        self.writer.flush()?;
        Ok((self.writer, trailer))
    }
}

/// A buffered stream that digests every byte it delivers.
#[derive(Debug)]
struct StreamSource<R: Read> {
    reader: BufReader<R>,
    offset: u64,
    hasher: Sha256,
}

impl<R: Read> Source for StreamSource<R> {
    fn next_byte(&mut self) -> Result<Option<u8>, ExactBinaryError> {
        let byte = loop {
            match self.reader.fill_buf() {
                Ok(buffer) => break buffer.first().copied(),
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(error) => return Err(ExactBinaryError::Io(error)),
            }
        };
        if let Some(byte) = byte {
            self.reader.consume(1);
            self.hasher.update(&[byte]);
            self.offset += 1;
        }
        Ok(byte)
    }

    fn read_chunks(
        &mut self,
        mut length: usize,
        mut visit: impl FnMut(&[u8]),
    ) -> Result<(), ExactBinaryError> {
        while length != 0 {
            let buffer = match self.reader.fill_buf() {
                Ok([]) => {
                    return Err(ExactBinaryError::Truncated {
                        offset: self.offset,
                    })
                }
                Ok(buffer) => buffer,
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(error) => return Err(ExactBinaryError::Io(error)),
            };
            let count = length.min(buffer.len());
            visit(&buffer[..count]);
            self.hasher.update(&buffer[..count]);
            self.reader.consume(count);
            self.offset += count as u64;
            length -= count;
        }
        Ok(())
    }

    fn offset(&self) -> u64 {
        self.offset
    }

    fn remaining(&self) -> Option<u64> {
        None
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum ReaderState {
    Reading,
    Finished,
    Failed,
}

/// Streaming container reader.
///
/// Reads and validates the header on construction; each `read_*` call
/// returns the next record, or `None` once the trailer has been read and
/// verified (item count, SHA-256, end of input).  Input that ends before the
/// trailer is [`ExactBinaryError::MissingTrailer`].  After any error every
/// later call returns [`ExactBinaryError::ReaderFailed`].
///
/// Records are yielded before the trailer is verified: a consumer that must
/// not act on a corrupt container should buffer or stage its work until the
/// final `None`.
#[derive(Debug)]
pub struct ExactBinaryReader<R: Read> {
    source: StreamSource<R>,
    limits: ExactBinaryLimits,
    header: ExactBinaryHeader,
    items_read: u64,
    trailer: Option<ExactBinaryTrailer>,
    state: ReaderState,
}

impl<R: Read> ExactBinaryReader<R> {
    /// Open a container on `reader` (buffered internally) and read its header.
    ///
    /// # Errors
    ///
    /// Decoding errors of the first item, [`ExactBinaryError::InvalidHeader`]
    /// and [`ExactBinaryError::UnsupportedFormatVersion`].
    pub fn new(reader: R, limits: ExactBinaryLimits) -> Result<Self, ExactBinaryError> {
        let mut source = StreamSource {
            reader: BufReader::new(reader),
            offset: 0,
            hasher: Sha256::new(),
        };
        let value = Decoder::new(&mut source, limits).decode_top()?.ok_or(
            ExactBinaryError::InvalidHeader {
                reason: "empty input",
            },
        )?;
        let header = ExactBinaryHeader::from_value(&value)?;
        Ok(Self {
            source,
            limits,
            header,
            items_read: 0,
            trailer: None,
            state: ReaderState::Reading,
        })
    }

    /// The container header.
    pub fn header(&self) -> &ExactBinaryHeader {
        &self.header
    }

    /// Records read so far.
    pub fn items_read(&self) -> u64 {
        self.items_read
    }

    /// The verified trailer, once the last record has been read.
    pub fn trailer(&self) -> Option<&ExactBinaryTrailer> {
        self.trailer.as_ref()
    }

    /// The next record, or `None` after the verified trailer.
    ///
    /// # Errors
    ///
    /// Decoding errors, [`ExactBinaryError::MissingTrailer`],
    /// [`ExactBinaryError::ItemCountMismatch`],
    /// [`ExactBinaryError::DigestMismatch`],
    /// [`ExactBinaryError::ReportItemCount`] and
    /// [`ExactBinaryError::TrailingData`].
    pub fn read_value(&mut self) -> Result<Option<ExactValue>, ExactBinaryError> {
        self.read_record(None)
    }

    /// Read one record, selectively retaining the elements of top-level map arrays.
    ///
    /// For each array-valued field, in canonical wire order, `retain` receives
    /// the preceding projected fields, this field's name, and its original length.
    /// Returning false yields an empty array in its place. All elements are still
    /// read, validated and included in the container digest. Other fields and
    /// non-map records are returned in full. As with [`Self::read_value`], a
    /// final `None` verifies the trailer. Earlier results are provisional.
    ///
    /// # Errors
    ///
    /// The same decoding, limit and container errors as [`Self::read_value`].
    pub fn read_value_with_array_filter(
        &mut self,
        mut retain: impl FnMut(&BTreeMap<String, ExactValue>, &str, usize) -> bool,
    ) -> Result<Option<ExactValue>, ExactBinaryError> {
        self.read_record(Some(&mut retain))
    }

    fn read_record(
        &mut self,
        filter: Option<&mut ArrayFilter<'_>>,
    ) -> Result<Option<ExactValue>, ExactBinaryError> {
        match self.state {
            ReaderState::Finished => return Ok(None),
            ReaderState::Failed => return Err(ExactBinaryError::ReaderFailed),
            ReaderState::Reading => {}
        }
        let result = self.read_next(filter);
        match &result {
            Ok(None) => self.state = ReaderState::Finished,
            Err(_) => self.state = ReaderState::Failed,
            Ok(Some(_)) => {}
        }
        result
    }

    fn read_next(
        &mut self,
        filter: Option<&mut ArrayFilter<'_>>,
    ) -> Result<Option<ExactValue>, ExactBinaryError> {
        let digest_before = self.source.hasher.clone();
        let Some(value) =
            Decoder::new(&mut self.source, self.limits).decode_top_with_array_filter(filter)?
        else {
            return Err(ExactBinaryError::MissingTrailer {
                items_read: self.items_read,
            });
        };
        if !value.resembles_trailer() {
            self.items_read += 1;
            if self.header.value_kind == ExactValueKind::Report && self.items_read > 1 {
                return Err(ExactBinaryError::ReportItemCount {
                    items: self.items_read,
                });
            }
            return Ok(Some(value));
        }
        let trailer = ExactBinaryTrailer::from_value(&value)?;
        if trailer.item_count != self.items_read {
            return Err(ExactBinaryError::ItemCountMismatch {
                declared: trailer.item_count,
                actual: self.items_read,
            });
        }
        let actual = digest_before.finalize_hex();
        if trailer.sha256 != actual {
            return Err(ExactBinaryError::DigestMismatch {
                declared: trailer.sha256,
                actual,
            });
        }
        if self.header.value_kind == ExactValueKind::Report && self.items_read != 1 {
            return Err(ExactBinaryError::ReportItemCount {
                items: self.items_read,
            });
        }
        let end = self.source.offset();
        if self.source.next_byte()?.is_some() {
            return Err(ExactBinaryError::TrailingData { offset: end });
        }
        self.trailer = Some(trailer);
        Ok(None)
    }

    /// The next record as an integer row, or `None` after the trailer.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::read_value`], and
    /// [`ExactBinaryError::UnexpectedValue`] unless the record is an array of
    /// integers.
    pub fn read_integer_row(&mut self) -> Result<Option<Vec<BigInt>>, ExactBinaryError> {
        let index = self.items_read;
        self.read_value()?
            .map(|value| into_integer_row(value, &format!("/{index}")))
            .transpose()
    }

    /// The next record as a rational row, or `None` after the trailer.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::read_value`], and
    /// [`ExactBinaryError::UnexpectedValue`] unless the record is an array of
    /// canonical `[numerator, denominator]` pairs.
    pub fn read_rational_row(&mut self) -> Result<Option<Vec<BigRational>>, ExactBinaryError> {
        let index = self.items_read;
        self.read_value()?
            .map(|value| value.to_rational_polynomial_at(&format!("/{index}")))
            .transpose()
    }
}

/// Move the integers out of an integer-array record.
pub(super) fn into_integer_row(
    value: ExactValue,
    path: &str,
) -> Result<Vec<BigInt>, ExactBinaryError> {
    let ExactValue::Array(values) = value else {
        return Err(ExactBinaryError::UnexpectedValue {
            path: path.to_string(),
            expected: "an array of integers",
        });
    };
    values
        .into_iter()
        .enumerate()
        .map(|(index, value)| match value {
            ExactValue::Integer(integer) => Ok(integer),
            _ => Err(ExactBinaryError::UnexpectedValue {
                path: format!("{path}/{index}"),
                expected: "an integer",
            }),
        })
        .collect()
}

impl<R: Read> Iterator for ExactBinaryReader<R> {
    type Item = Result<ExactValue, ExactBinaryError>;

    /// The next record; `None` after the verified trailer or after an error
    /// has been yielded once.
    fn next(&mut self) -> Option<Self::Item> {
        match self.read_value() {
            Ok(Some(value)) => Some(Ok(value)),
            Ok(None) | Err(ExactBinaryError::ReaderFailed) => None,
            Err(error) => Some(Err(error)),
        }
    }
}
