//! Exact binary exchange: a strict, deterministic CBOR subset for exact values,
//! and a CBOR-sequence container of typed records with a digest trailer.
//!
//! The format is specified in `doc/binary-format.md` (with a worked hex dump);
//! this module is its reference implementation.  In short:
//!
//! - **Values** ([`ExactValue`]) are integers of any size, text, booleans,
//!   null, arrays and maps with text keys.  Integers use the shortest CBOR
//!   head; outside the 64-bit range they are bignums (tags 2 and 3) without
//!   leading zero bytes.  Map keys are sorted by their encoded bytes (shorter
//!   keys first, RFC 8949 §4.2.1) and unique.  Floats, byte strings,
//!   indefinite lengths and every other tag or simple value are rejected.  A
//!   rational is the array `[numerator, denominator]` with a positive
//!   denominator coprime to the numerator (also for integers: `[n, 1]`); a
//!   polynomial is the array of its coefficients in ascending degree.
//!   [`encode_value`] and [`decode_value`] convert one value; decoding is
//!   strict, so every accepted input re-encodes to the same bytes.
//! - **Containers** are CBOR sequences (RFC 8742): a header map
//!   ([`ExactBinaryHeader`]: format name and version, the schema identifier of
//!   the records or of the mirrored JSON document, producer, value kind and a
//!   metadata map), one item per record, and a trailer map
//!   ([`ExactBinaryTrailer`]) with the item count and the SHA-256 of every
//!   preceding byte.  [`ExactBinaryWriter`] streams records out;
//!   [`ExactBinaryReader`] streams them in and reports a truncated container
//!   as [`ExactBinaryError::MissingTrailer`].
//! - **Rows** ([`write_rows`], [`ExactRowReader`]) stream integer or rational
//!   rows as a container or as JSON lines of decimal strings, without
//!   materializing the whole sequence.
//! - **JSON mirrors** ([`json_document_to_exact_binary`],
//!   [`write_exact_binary_as_json`]) convert the rows documents of the CLI
//!   (`polytool.oeis-rows.v1`, `polytool.recurrence-rows.v1`) and generic
//!   float-free JSON reports to containers and back, byte for byte.
//!
//! Every decoder enforces [`ExactBinaryLimits`] (nesting depth, integer bits,
//! item size) and checks each length against the remaining input or item
//! budget before allocating.  Digests and report identifiers elsewhere in
//! polytool stay computed from canonical decimal JSON; a container's trailer
//! digest covers only its own bytes.
//!
//! The text codecs for single integers and rationals (decimal, hexadecimal,
//! sign-magnitude bytes) are in [`crate::exact_encoding`].
//!
//! ```
//! use num_bigint::BigInt;
//! use polytool::exact_binary::{
//!     ExactBinaryHeader, ExactBinaryLimits, ExactBinaryReader, ExactBinaryWriter, ExactValueKind,
//! };
//!
//! let header = ExactBinaryHeader::new("example.rows.v1", ExactValueKind::Rows);
//! let mut writer = ExactBinaryWriter::new(Vec::new(), &header)?;
//! writer.write_integer_row(&[BigInt::from(1), BigInt::from(1) << 100u32])?;
//! writer.write_integer_row(&[])?;
//! let (bytes, trailer) = writer.finish()?;
//! assert_eq!(trailer.item_count, 2);
//!
//! let mut reader = ExactBinaryReader::new(bytes.as_slice(), ExactBinaryLimits::default())?;
//! assert_eq!(reader.header().schema, "example.rows.v1");
//! assert_eq!(reader.read_integer_row()?.unwrap()[1], BigInt::from(1) << 100u32);
//! assert_eq!(reader.read_integer_row()?, Some(vec![]));
//! assert_eq!(reader.read_integer_row()?, None); // trailer verified
//! # Ok::<(), polytool::exact_binary::ExactBinaryError>(())
//! ```

mod cbor;
mod container;
mod json_mirror;
mod rows;
mod value;

pub use cbor::{
    decode_integer_polynomial, decode_rational_polynomial, decode_value, encode_integer_into,
    encode_integer_polynomial, encode_rational_into, encode_rational_polynomial, encode_value,
    encode_value_into, skip_value,
};
pub use container::{
    ExactBinaryHeader, ExactBinaryReader, ExactBinaryTrailer, ExactBinaryWriter, ExactValueKind,
};
pub use json_mirror::{
    exact_binary_rows_header, json_document_to_exact_binary, write_exact_binary_as_json,
    write_json_rows_document, write_json_rows_document_encoded, JsonLayout, OEIS_ROWS_SCHEMA,
    RECURRENCE_ROWS_SCHEMA, UNSPECIFIED_SCHEMA,
};
pub use rows::{write_rows, ExactRowElement, ExactRowReader, RowStreamError, RowStreamFormat};
pub use value::ExactValue;

use crate::exact_encoding::ExactEncodingError;
use std::fmt;

/// The `format` field of every container header and the `end` field of every
/// trailer.
pub const EXACT_BINARY_FORMAT: &str = "polytool.exact-binary";

/// The container format version this module writes and reads.
pub const EXACT_BINARY_FORMAT_VERSION: u64 = 1;

/// Decoder limits, checked before any allocation they bound.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ExactBinaryLimits {
    /// Maximum nesting depth of arrays and maps (a scalar has depth 0).
    pub max_depth: usize,
    /// Maximum bit length of the absolute value of every integer.
    pub max_integer_bits: u64,
    /// Maximum encoded size of one value or container item, in bytes.
    pub max_item_bytes: u64,
}

impl Default for ExactBinaryLimits {
    /// Depth 128, integers of up to 2^26 bits (8 MiB), items of up to 1 GiB.
    fn default() -> Self {
        Self {
            max_depth: 128,
            max_integer_bits: 1 << 26,
            max_item_bytes: 1 << 30,
        }
    }
}

/// What makes accepted-looking CBOR non-canonical.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum NonCanonicalReason {
    /// An integer, length or count not in its shortest head.
    NonShortestHead,
    /// A bignum whose value fits in a plain CBOR integer.
    BignumInIntegerRange,
    /// A bignum magnitude with a leading zero byte.
    BignumLeadingZero,
    /// Map keys out of order (sorted by encoded bytes: length, then bytes).
    UnsortedMapKeys,
    /// The same map key twice.
    DuplicateMapKey,
}

impl NonCanonicalReason {
    fn message(self) -> &'static str {
        match self {
            Self::NonShortestHead => "head not in shortest form",
            Self::BignumInIntegerRange => "bignum for a value in the 64-bit integer range",
            Self::BignumLeadingZero => "bignum with a leading zero byte",
            Self::UnsortedMapKeys => "map keys not in canonical order",
            Self::DuplicateMapKey => "duplicate map key",
        }
    }
}

/// CBOR items outside the exact subset.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum UnsupportedItem {
    /// An indefinite-length string, array or map, or a stray break byte.
    IndefiniteLength,
    /// A reserved additional-information value (28 to 30).
    ReservedHead,
    /// A byte string outside a bignum tag.
    ByteString,
    /// A tag other than 2 or 3 (positive and negative bignums).
    Tag,
    /// A half, single or double precision float.
    Float,
    /// `undefined` or another simple value than false, true and null.
    SimpleValue,
    /// A map key that is not a text string.
    NonTextMapKey,
}

impl UnsupportedItem {
    fn message(self) -> &'static str {
        match self {
            Self::IndefiniteLength => "indefinite-length item",
            Self::ReservedHead => "reserved additional information",
            Self::ByteString => "byte string outside a bignum",
            Self::Tag => "tag other than the bignum tags 2 and 3",
            Self::Float => "floating-point number",
            Self::SimpleValue => "simple value other than false, true and null",
            Self::NonTextMapKey => "map key that is not text",
        }
    }
}

/// Errors of the exact binary codecs, containers and JSON mirrors.
#[derive(Debug)]
pub enum ExactBinaryError {
    /// Reading or writing the underlying stream failed.
    Io(std::io::Error),
    /// The input ended inside an item.
    Truncated {
        /// Byte offset where more input was needed.
        offset: u64,
    },
    /// The input ended at an item boundary before the trailer: the container
    /// was cut short.
    MissingTrailer {
        /// Records read before the end of the input.
        items_read: u64,
    },
    /// Bytes after a complete value or after the trailer.
    TrailingData {
        /// Byte offset of the first extra byte.
        offset: u64,
    },
    /// Valid CBOR outside the canonical form.
    NonCanonical {
        /// Byte offset of the offending head.
        offset: u64,
        /// What is not canonical.
        reason: NonCanonicalReason,
    },
    /// A CBOR item outside the exact subset.
    Unsupported {
        /// Byte offset of the offending head.
        offset: u64,
        /// What kind of item.
        item: UnsupportedItem,
    },
    /// A text string that is not valid UTF-8.
    InvalidUtf8 {
        /// Byte offset of the string head.
        offset: u64,
    },
    /// Arrays and maps nested deeper than [`ExactBinaryLimits::max_depth`].
    DepthLimit {
        /// Byte offset of the head that exceeded the limit.
        offset: u64,
        /// The limit.
        max_depth: usize,
    },
    /// An integer with more than [`ExactBinaryLimits::max_integer_bits`] bits.
    IntegerTooLarge {
        /// Byte offset of the integer head.
        offset: u64,
        /// The limit.
        max_bits: u64,
    },
    /// An item larger than [`ExactBinaryLimits::max_item_bytes`].
    ItemTooLarge {
        /// Byte offset of the head whose length exceeded the budget.
        offset: u64,
        /// The limit.
        max_item_bytes: u64,
    },
    /// A malformed container header.
    InvalidHeader {
        /// What is wrong.
        reason: &'static str,
    },
    /// A container of a format version this reader does not know.
    UnsupportedFormatVersion {
        /// The version in the header.
        version: u64,
    },
    /// A malformed trailer.
    InvalidTrailer {
        /// What is wrong.
        reason: &'static str,
    },
    /// The trailer's item count differs from the number of records read.
    ItemCountMismatch {
        /// Count in the trailer.
        declared: u64,
        /// Records actually read.
        actual: u64,
    },
    /// The trailer's SHA-256 differs from the digest of the preceding bytes.
    DigestMismatch {
        /// Digest in the trailer.
        declared: String,
        /// Digest of the bytes read.
        actual: String,
    },
    /// A value of the wrong shape for a typed accessor or JSON mirror.
    UnexpectedValue {
        /// Where, as a JSON-pointer-like path (`/rows/3/1`) or a description.
        path: String,
        /// What was expected.
        expected: &'static str,
    },
    /// An exact number in text (JSON lines or a JSON mirror) that is not
    /// canonical decimal.
    InvalidExactText {
        /// Where, as a JSON-pointer-like path or `line N`.
        path: String,
        /// The codec error.
        error: ExactEncodingError,
    },
    /// A record map that a reader would take for the trailer (a top-level map
    /// whose `end` field is [`EXACT_BINARY_FORMAT`]).
    RecordResemblesTrailer,
    /// A `report` container with other than exactly one item.
    ReportItemCount {
        /// Items written or read.
        items: u64,
    },
    /// A JSON document that the mirror cannot represent (floating-point
    /// numbers, non-canonical exact strings, ...).
    UnsupportedJson {
        /// JSON-pointer-like path of the value.
        path: String,
        /// What is unsupported.
        reason: String,
    },
    /// A previous call failed; the reader does not resynchronize.
    ReaderFailed,
}

impl fmt::Display for ExactBinaryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => write!(f, "exact binary I/O error: {error}"),
            Self::Truncated { offset } => write!(f, "input truncated at byte {offset}"),
            Self::MissingTrailer { items_read } => write!(
                f,
                "container truncated: no trailer after {items_read} record(s)"
            ),
            Self::TrailingData { offset } => write!(f, "unexpected data at byte {offset}"),
            Self::NonCanonical { offset, reason } => {
                write!(
                    f,
                    "non-canonical CBOR at byte {offset}: {}",
                    reason.message()
                )
            }
            Self::Unsupported { offset, item } => {
                write!(f, "unsupported CBOR at byte {offset}: {}", item.message())
            }
            Self::InvalidUtf8 { offset } => write!(f, "invalid UTF-8 text at byte {offset}"),
            Self::DepthLimit { offset, max_depth } => {
                write!(f, "nesting deeper than {max_depth} at byte {offset}")
            }
            Self::IntegerTooLarge { offset, max_bits } => {
                write!(f, "integer at byte {offset} has more than {max_bits} bits")
            }
            Self::ItemTooLarge {
                offset,
                max_item_bytes,
            } => write!(
                f,
                "item larger than {max_item_bytes} bytes (length at byte {offset})"
            ),
            Self::InvalidHeader { reason } => write!(f, "invalid container header: {reason}"),
            Self::UnsupportedFormatVersion { version } => write!(
                f,
                "unsupported container format version {version} (this reader knows version \
                 {EXACT_BINARY_FORMAT_VERSION})"
            ),
            Self::InvalidTrailer { reason } => write!(f, "invalid container trailer: {reason}"),
            Self::ItemCountMismatch { declared, actual } => write!(
                f,
                "trailer declares {declared} record(s) but {actual} were read"
            ),
            Self::DigestMismatch { declared, actual } => write!(
                f,
                "trailer SHA-256 {declared} does not match the content digest {actual}"
            ),
            Self::UnexpectedValue { path, expected } => {
                write!(f, "expected {expected} at {path}")
            }
            Self::InvalidExactText { path, error } => write!(f, "at {path}: {error}"),
            Self::RecordResemblesTrailer => write!(
                f,
                "a record map may not have an `end` field equal to {EXACT_BINARY_FORMAT:?}"
            ),
            Self::ReportItemCount { items } => {
                write!(f, "a report container holds exactly one item, not {items}")
            }
            Self::UnsupportedJson { path, reason } => {
                write!(f, "cannot convert JSON at {path}: {reason}")
            }
            Self::ReaderFailed => write!(f, "the reader stopped after an earlier error"),
        }
    }
}

impl std::error::Error for ExactBinaryError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            Self::InvalidExactText { error, .. } => Some(error),
            _ => None,
        }
    }
}

impl From<std::io::Error> for ExactBinaryError {
    fn from(error: std::io::Error) -> Self {
        Self::Io(error)
    }
}

impl ExactBinaryError {
    /// True for an I/O error of kind [`std::io::ErrorKind::BrokenPipe`]
    /// (the consumer closed the output early).
    pub fn is_broken_pipe(&self) -> bool {
        matches!(self, Self::Io(error) if error.kind() == std::io::ErrorKind::BrokenPipe)
    }
}

#[cfg(test)]
mod tests;
