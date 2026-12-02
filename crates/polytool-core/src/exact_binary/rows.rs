//! Streaming row output and input: integer or rational rows as a container
//! or as JSON lines of decimal strings, one row at a time.

use super::{
    ExactBinaryError, ExactBinaryHeader, ExactBinaryLimits, ExactBinaryReader, ExactBinaryWriter,
};
use crate::exact_encoding::{
    format_integer, format_rational, parse_integer, parse_rational, ExactEncodingError,
    IntegerEncoding,
};
use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::One;
use std::fmt;
use std::io::{BufRead, BufReader, Read, Write};
use std::marker::PhantomData;

mod sealed {
    pub trait Sealed {}
    impl Sealed for num_bigint::BigInt {}
    impl Sealed for num_rational::BigRational {}
}

/// A row coefficient type: [`BigInt`] or [`BigRational`].
///
/// Integers are CBOR integers and decimal strings (`-12`); rationals are
/// `[numerator, denominator]` arrays and `numerator/denominator` strings
/// (`-1/2`, or `3` for an integer).
pub trait ExactRowElement: sealed::Sealed + Sized {
    /// Write the canonical decimal text.
    fn fmt_decimal(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result;
    /// Write the canonical text in `encoding` (every integer part in the
    /// same encoding; a rational is `numerator/denominator`).
    fn fmt_encoded(
        &self,
        formatter: &mut fmt::Formatter<'_>,
        encoding: IntegerEncoding,
    ) -> fmt::Result;
    /// Parse the canonical decimal text, each integer with at most `max_bits` bits.
    ///
    /// # Errors
    ///
    /// The errors of [`crate::exact_encoding::parse_integer`] or
    /// [`crate::exact_encoding::parse_rational`].
    fn parse_decimal(text: &str, max_bits: u64) -> Result<Self, ExactEncodingError>;
    /// Write `row` as one container record.
    ///
    /// # Errors
    ///
    /// The errors of [`ExactBinaryWriter::write_value`].
    fn write_row<W: Write>(
        writer: &mut ExactBinaryWriter<W>,
        row: &[Self],
    ) -> Result<(), ExactBinaryError>;
    /// Read the next container record as a row.
    ///
    /// # Errors
    ///
    /// The errors of [`ExactBinaryReader::read_value`] and a record of
    /// another shape.
    fn read_row<R: Read>(
        reader: &mut ExactBinaryReader<R>,
    ) -> Result<Option<Vec<Self>>, ExactBinaryError>;
}

impl ExactRowElement for BigInt {
    fn fmt_encoded(
        &self,
        formatter: &mut fmt::Formatter<'_>,
        encoding: IntegerEncoding,
    ) -> fmt::Result {
        match encoding {
            IntegerEncoding::Decimal => fmt::Display::fmt(self, formatter),
            IntegerEncoding::Hex => formatter.write_str(&format_integer(self, encoding)),
        }
    }

    fn fmt_decimal(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(self, formatter)
    }

    fn parse_decimal(text: &str, max_bits: u64) -> Result<Self, ExactEncodingError> {
        parse_integer(text, IntegerEncoding::Decimal, max_bits)
    }

    fn write_row<W: Write>(
        writer: &mut ExactBinaryWriter<W>,
        row: &[Self],
    ) -> Result<(), ExactBinaryError> {
        writer.write_integer_row(row)
    }

    fn read_row<R: Read>(
        reader: &mut ExactBinaryReader<R>,
    ) -> Result<Option<Vec<Self>>, ExactBinaryError> {
        reader.read_integer_row()
    }
}

impl ExactRowElement for BigRational {
    fn fmt_encoded(
        &self,
        formatter: &mut fmt::Formatter<'_>,
        encoding: IntegerEncoding,
    ) -> fmt::Result {
        match encoding {
            IntegerEncoding::Decimal => self.fmt_decimal(formatter),
            IntegerEncoding::Hex => formatter.write_str(&format_rational(self, encoding)),
        }
    }

    fn fmt_decimal(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.denom().is_one() {
            write!(formatter, "{}", self.numer())
        } else {
            write!(formatter, "{}/{}", self.numer(), self.denom())
        }
    }

    fn parse_decimal(text: &str, max_bits: u64) -> Result<Self, ExactEncodingError> {
        parse_rational(text, IntegerEncoding::Decimal, max_bits)
    }

    fn write_row<W: Write>(
        writer: &mut ExactBinaryWriter<W>,
        row: &[Self],
    ) -> Result<(), ExactBinaryError> {
        writer.write_rational_row(row)
    }

    fn read_row<R: Read>(
        reader: &mut ExactBinaryReader<R>,
    ) -> Result<Option<Vec<Self>>, ExactBinaryError> {
        reader.read_rational_row()
    }
}

/// `Display` through [`ExactRowElement::fmt_encoded`].
pub(super) struct Encoded<'a, T>(pub(super) &'a T, pub(super) IntegerEncoding);

impl<T: ExactRowElement> fmt::Display for Encoded<'_, T> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt_encoded(formatter, self.1)
    }
}

/// `Display` through [`ExactRowElement::fmt_decimal`].
pub(super) struct Decimal<'a, T>(pub(super) &'a T);

impl<T: ExactRowElement> fmt::Display for Decimal<'_, T> {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.0.fmt_decimal(formatter)
    }
}

/// Wire format of a row stream.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum RowStreamFormat {
    /// One JSON array of decimal strings per line: `["1","-2/3"]`.
    JsonLines,
    /// An exact binary container whose records are the rows.
    Cbor,
}

/// Failure of a row stream: the row source or the output.
#[derive(Debug)]
pub enum RowStreamError<E> {
    /// The row iterator yielded this error; earlier rows were written.
    Source(E),
    /// Encoding or writing failed.
    Binary(ExactBinaryError),
}

impl<E: fmt::Display> fmt::Display for RowStreamError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Source(error) => error.fmt(f),
            Self::Binary(error) => error.fmt(f),
        }
    }
}

impl<E: fmt::Debug + fmt::Display> std::error::Error for RowStreamError<E> {}

impl<E> From<ExactBinaryError> for RowStreamError<E> {
    fn from(error: ExactBinaryError) -> Self {
        Self::Binary(error)
    }
}

impl<E> From<std::io::Error> for RowStreamError<E> {
    fn from(error: std::io::Error) -> Self {
        Self::Binary(ExactBinaryError::Io(error))
    }
}

/// Write `rows` to `writer` as they are produced and return the writer and
/// the number of rows written.
///
/// `header` is the container header for [`RowStreamFormat::Cbor`] (ignored
/// for JSON lines).  Each row is encoded and written before the next one is
/// requested, so memory does not grow with the row count; wrap unbuffered
/// sinks in a [`std::io::BufWriter`].  The writer is flushed at the end.
///
/// # Errors
///
/// [`RowStreamError::Source`] for the first error of `rows` (the rows before
/// it stay written; a container then has no trailer, so readers report it as
/// truncated) and [`RowStreamError::Binary`] for output failures.
///
/// ```
/// use num_bigint::BigInt;
/// use polytool::exact_binary::{
///     write_rows, ExactBinaryHeader, ExactBinaryLimits, ExactRowReader, ExactValueKind,
///     RowStreamFormat,
/// };
///
/// let rows = (1..=3).map(|n| Ok::<_, std::convert::Infallible>(vec![BigInt::from(n); n]));
/// let header = ExactBinaryHeader::new("example.rows.v1", ExactValueKind::Rows);
/// let (bytes, count) = write_rows(Vec::new(), RowStreamFormat::JsonLines, &header, rows)?;
/// assert_eq!(count, 3);
/// assert_eq!(String::from_utf8(bytes.clone()).unwrap(), "[\"1\"]\n[\"2\",\"2\"]\n[\"3\",\"3\",\"3\"]\n");
///
/// let reader = ExactRowReader::<BigInt, _>::new(
///     bytes.as_slice(),
///     RowStreamFormat::JsonLines,
///     ExactBinaryLimits::default(),
/// )?;
/// let rows: Vec<Vec<BigInt>> = reader.collect::<Result<_, _>>()?;
/// assert_eq!(rows[2], vec![BigInt::from(3); 3]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn write_rows<W, T, Row, E, I>(
    writer: W,
    format: RowStreamFormat,
    header: &ExactBinaryHeader,
    rows: I,
) -> Result<(W, u64), RowStreamError<E>>
where
    W: Write,
    T: ExactRowElement,
    Row: AsRef<[T]>,
    I: IntoIterator<Item = Result<Row, E>>,
{
    match format {
        RowStreamFormat::Cbor => {
            let mut writer = ExactBinaryWriter::new(writer, header)?;
            for row in rows {
                let row = row.map_err(RowStreamError::Source)?;
                T::write_row(&mut writer, row.as_ref())?;
            }
            let (writer, trailer) = writer.finish()?;
            Ok((writer, trailer.item_count))
        }
        RowStreamFormat::JsonLines => {
            let mut writer = writer;
            let mut count = 0u64;
            let mut line = String::new();
            for row in rows {
                let row = row.map_err(RowStreamError::Source)?;
                line.clear();
                push_json_decimal_array(&mut line, row.as_ref());
                line.push('\n');
                writer.write_all(line.as_bytes())?;
                count += 1;
            }
            writer.flush()?;
            Ok((writer, count))
        }
    }
}

/// Append `["...","..."]` (decimal strings never need JSON escaping).
fn push_json_decimal_array<T: ExactRowElement>(out: &mut String, row: &[T]) {
    use fmt::Write as _;
    out.push('[');
    for (index, value) in row.iter().enumerate() {
        if index > 0 {
            out.push(',');
        }
        write!(out, "\"{}\"", Decimal(value)).expect("writing to a String cannot fail");
    }
    out.push(']');
}

enum RowSource<R: Read> {
    JsonLines {
        reader: BufReader<R>,
        line_number: u64,
        line: String,
    },
    Cbor(Box<ExactBinaryReader<R>>),
}

/// Streaming reader of the rows written by [`write_rows`].
///
/// Yields one row per item; for a container the stream ends only after the
/// trailer is verified (see [`ExactBinaryReader`]).  Integers are limited by
/// [`ExactBinaryLimits::max_integer_bits`] and JSON lines by
/// [`ExactBinaryLimits::max_item_bytes`].
pub struct ExactRowReader<T, R: Read> {
    source: RowSource<R>,
    limits: ExactBinaryLimits,
    failed: bool,
    element: PhantomData<fn() -> T>,
}

impl<T: ExactRowElement, R: Read> ExactRowReader<T, R> {
    /// Open a row stream; for a container the header is read here.
    ///
    /// # Errors
    ///
    /// The header errors of [`ExactBinaryReader::new`].
    pub fn new(
        reader: R,
        format: RowStreamFormat,
        limits: ExactBinaryLimits,
    ) -> Result<Self, ExactBinaryError> {
        let source = match format {
            RowStreamFormat::JsonLines => RowSource::JsonLines {
                reader: BufReader::new(reader),
                line_number: 0,
                line: String::new(),
            },
            RowStreamFormat::Cbor => {
                RowSource::Cbor(Box::new(ExactBinaryReader::new(reader, limits)?))
            }
        };
        Ok(Self {
            source,
            limits,
            failed: false,
            element: PhantomData,
        })
    }

    /// The container header (`None` for JSON lines).
    pub fn header(&self) -> Option<&ExactBinaryHeader> {
        match &self.source {
            RowSource::Cbor(reader) => Some(reader.header()),
            RowSource::JsonLines { .. } => None,
        }
    }

    /// The next row, or `None` at the (verified) end.
    ///
    /// # Errors
    ///
    /// Decoding errors; for JSON lines a line that is not an array of
    /// canonical decimal strings, or longer than the item limit.
    pub fn read_row(&mut self) -> Result<Option<Vec<T>>, ExactBinaryError> {
        if self.failed {
            return Err(ExactBinaryError::ReaderFailed);
        }
        let result = match &mut self.source {
            RowSource::Cbor(reader) => T::read_row(reader),
            RowSource::JsonLines {
                reader,
                line_number,
                line,
            } => read_json_line_row(reader, line_number, line, self.limits),
        };
        if result.is_err() {
            self.failed = true;
        }
        result
    }
}

fn read_json_line_row<T: ExactRowElement, R: Read>(
    reader: &mut BufReader<R>,
    line_number: &mut u64,
    line: &mut String,
    limits: ExactBinaryLimits,
) -> Result<Option<Vec<T>>, ExactBinaryError> {
    line.clear();
    let read = reader
        .by_ref()
        .take(limits.max_item_bytes.saturating_add(1))
        .read_line(line)
        .map_err(ExactBinaryError::Io)?;
    if read == 0 {
        return Ok(None);
    }
    *line_number += 1;
    let path = format!("line {line_number}");
    if read as u64 > limits.max_item_bytes {
        return Err(ExactBinaryError::ItemTooLarge {
            offset: 0,
            max_item_bytes: limits.max_item_bytes,
        });
    }
    let texts: Vec<String> =
        serde_json::from_str(line).map_err(|_| ExactBinaryError::UnexpectedValue {
            path: path.clone(),
            expected: "a JSON array of decimal strings",
        })?;
    texts
        .iter()
        .enumerate()
        .map(|(index, text)| {
            T::parse_decimal(text, limits.max_integer_bits).map_err(|error| {
                ExactBinaryError::InvalidExactText {
                    path: format!("{path}, entry {index}"),
                    error,
                }
            })
        })
        .collect::<Result<Vec<T>, _>>()
        .map(Some)
}

impl<T: ExactRowElement, R: Read> Iterator for ExactRowReader<T, R> {
    type Item = Result<Vec<T>, ExactBinaryError>;

    /// The next row; `None` at the end or after an error was yielded once.
    fn next(&mut self) -> Option<Self::Item> {
        match self.read_row() {
            Ok(Some(row)) => Some(Ok(row)),
            Ok(None) | Err(ExactBinaryError::ReaderFailed) => None,
            Err(error) => Some(Err(error)),
        }
    }
}
