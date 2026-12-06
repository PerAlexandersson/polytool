//! Canonical encoding and strict, bounded decoding of single exact values.
//!
//! The encoder writes the shortest head for every integer, length and count,
//! bignums (tags 2 and 3) only outside the 64-bit range, and map keys in
//! encoded-byte order.  The decoder accepts exactly that output: it rejects
//! every other form with a typed error, checks each length or count against
//! the remaining input (or the item budget of a stream) before allocating,
//! and bounds nesting depth and integer size.

use super::{ExactBinaryError, ExactBinaryLimits, ExactValue, NonCanonicalReason, UnsupportedItem};
use num_bigint::{BigInt, BigUint, Sign};
use num_rational::BigRational;
use num_traits::{One, ToPrimitive};
use std::cmp::Ordering;
use std::collections::BTreeMap;

const MAJOR_UNSIGNED: u8 = 0;
const MAJOR_NEGATIVE: u8 = 1;
const MAJOR_BYTES: u8 = 2;
const MAJOR_TEXT: u8 = 3;
const MAJOR_ARRAY: u8 = 4;
const MAJOR_MAP: u8 = 5;
const MAJOR_TAG: u8 = 6;
const MAJOR_SIMPLE: u8 = 7;

const POSITIVE_BIGNUM: u8 = 0xc2;
const NEGATIVE_BIGNUM: u8 = 0xc3;
const FALSE: u8 = 0xf4;
const TRUE: u8 = 0xf5;
const NULL: u8 = 0xf6;

/// Largest initial capacity reserved for an array before its elements arrive.
const MAX_PREALLOCATED_ELEMENTS: usize = 1024;

/// Append the shortest head of major type `major` with `argument`.
pub(super) fn write_head(out: &mut Vec<u8>, major: u8, argument: u64) {
    let major = major << 5;
    if argument < 24 {
        out.push(major | argument as u8);
    } else if argument <= 0xff {
        out.extend_from_slice(&[major | 24, argument as u8]);
    } else if argument <= 0xffff {
        out.push(major | 25);
        out.extend_from_slice(&(argument as u16).to_be_bytes());
    } else if argument <= 0xffff_ffff {
        out.push(major | 26);
        out.extend_from_slice(&(argument as u32).to_be_bytes());
    } else {
        out.push(major | 27);
        out.extend_from_slice(&argument.to_be_bytes());
    }
}

fn write_bignum(out: &mut Vec<u8>, tag: u8, magnitude: &BigUint) {
    let bytes = magnitude.to_bytes_be();
    out.push(tag);
    write_head(out, MAJOR_BYTES, bytes.len() as u64);
    out.extend_from_slice(&bytes);
}

/// Append the canonical encoding of the integer `value` to `out`.
pub fn encode_integer_into(value: &BigInt, out: &mut Vec<u8>) {
    if value.sign() == Sign::Minus {
        // CBOR stores a negative n as -1 - n.
        let argument = value.magnitude() - 1u32;
        match argument.to_u64() {
            Some(small) => write_head(out, MAJOR_NEGATIVE, small),
            None => write_bignum(out, NEGATIVE_BIGNUM, &argument),
        }
    } else {
        match value.magnitude().to_u64() {
            Some(small) => write_head(out, MAJOR_UNSIGNED, small),
            None => write_bignum(out, POSITIVE_BIGNUM, value.magnitude()),
        }
    }
}

/// Append the canonical encoding of the rational `value` (the array
/// `[numerator, denominator]`) to `out`.
pub fn encode_rational_into(value: &BigRational, out: &mut Vec<u8>) {
    write_head(out, MAJOR_ARRAY, 2);
    encode_integer_into(value.numer(), out);
    encode_integer_into(value.denom(), out);
}

/// Canonical encoding of an integer polynomial: the array of its coefficients
/// in ascending degree.
pub fn encode_integer_polynomial(coefficients: &[BigInt]) -> Vec<u8> {
    let mut out = Vec::with_capacity(1 + coefficients.len() * 2);
    encode_integer_row_into(coefficients, &mut out);
    out
}

pub(super) fn encode_integer_row_into(coefficients: &[BigInt], out: &mut Vec<u8>) {
    write_head(out, MAJOR_ARRAY, coefficients.len() as u64);
    for coefficient in coefficients {
        encode_integer_into(coefficient, out);
    }
}

/// Canonical encoding of a rational polynomial: the array of its coefficients
/// in ascending degree, each a `[numerator, denominator]` pair.
pub fn encode_rational_polynomial(coefficients: &[BigRational]) -> Vec<u8> {
    let mut out = Vec::with_capacity(1 + coefficients.len() * 4);
    encode_rational_row_into(coefficients, &mut out);
    out
}

pub(super) fn encode_rational_row_into(coefficients: &[BigRational], out: &mut Vec<u8>) {
    write_head(out, MAJOR_ARRAY, coefficients.len() as u64);
    for coefficient in coefficients {
        encode_rational_into(coefficient, out);
    }
}

/// Canonical encoding of `value`.
pub fn encode_value(value: &ExactValue) -> Vec<u8> {
    let mut out = Vec::new();
    encode_value_into(value, &mut out);
    out
}

/// Order of map keys: by encoded bytes, which for text keys is length first,
/// then bytewise (RFC 8949 §4.2.1).
pub(super) fn canonical_key_order(left: &str, right: &str) -> Ordering {
    left.len()
        .cmp(&right.len())
        .then_with(|| left.as_bytes().cmp(right.as_bytes()))
}

/// Append the canonical encoding of `value` to `out`.
pub fn encode_value_into(value: &ExactValue, out: &mut Vec<u8>) {
    match value {
        ExactValue::Null => out.push(NULL),
        ExactValue::Boolean(false) => out.push(FALSE),
        ExactValue::Boolean(true) => out.push(TRUE),
        ExactValue::Integer(integer) => encode_integer_into(integer, out),
        ExactValue::Text(text) => {
            write_head(out, MAJOR_TEXT, text.len() as u64);
            out.extend_from_slice(text.as_bytes());
        }
        ExactValue::Array(values) => {
            write_head(out, MAJOR_ARRAY, values.len() as u64);
            for value in values {
                encode_value_into(value, out);
            }
        }
        ExactValue::Map(entries) => {
            write_head(out, MAJOR_MAP, entries.len() as u64);
            let mut keys: Vec<&String> = entries.keys().collect();
            keys.sort_by(|left, right| canonical_key_order(left, right));
            for key in keys {
                write_head(out, MAJOR_TEXT, key.len() as u64);
                out.extend_from_slice(key.as_bytes());
                encode_value_into(&entries[key], out);
            }
        }
    }
}

/// Decode exactly one canonical value from `bytes`.
///
/// # Errors
///
/// Any non-canonical or unsupported encoding, a violated limit, a truncated
/// value, or bytes after the value ([`ExactBinaryError::TrailingData`]).
pub fn decode_value(
    bytes: &[u8],
    limits: ExactBinaryLimits,
) -> Result<ExactValue, ExactBinaryError> {
    let mut source = SliceSource { bytes, position: 0 };
    let value = Decoder::new(&mut source, limits)
        .decode_top()?
        .ok_or(ExactBinaryError::Truncated { offset: 0 })?;
    if source.position < bytes.len() {
        return Err(ExactBinaryError::TrailingData {
            offset: source.position as u64,
        });
    }
    Ok(value)
}

/// Validate and skip the first canonical CBOR value in a slice.
///
/// On success, advance `input` to the remaining bytes. On error, leave the
/// slice unchanged. This function validates a bare value. For container records use
/// [`super::ExactBinaryReader`] to verify the header, count, and digest.
///
/// ```
/// use polytool::exact_binary::{skip_value, ExactBinaryLimits};
///
/// let mut bytes = &[0x82, 0x01, 0x02, 0xf6][..]; // [1, 2], then null
/// skip_value(&mut bytes, ExactBinaryLimits::default())?;
/// assert_eq!(bytes, &[0xf6]);
/// # Ok::<(), polytool::exact_binary::ExactBinaryError>(())
/// ```
///
/// # Errors
///
/// The same encoding and limit errors as [`decode_value`] for the first
/// value, including [`ExactBinaryError::Truncated`] for empty input.
pub fn skip_value(input: &mut &[u8], limits: ExactBinaryLimits) -> Result<(), ExactBinaryError> {
    let mut source = SliceSource {
        bytes: input,
        position: 0,
    };
    let mut decoder = Decoder::new(&mut source, limits);
    let head = decoder.read_head()?;
    decoder.decode_with_head::<false>(head, 0)?;
    *input = &input[source.position..];
    Ok(())
}

/// Decode an integer polynomial encoded by [`encode_integer_polynomial`].
///
/// # Errors
///
/// The errors of [`decode_value`], and [`ExactBinaryError::UnexpectedValue`]
/// unless the value is an array of integers.
pub fn decode_integer_polynomial(
    bytes: &[u8],
    limits: ExactBinaryLimits,
) -> Result<Vec<BigInt>, ExactBinaryError> {
    decode_value(bytes, limits)?.to_integer_polynomial()
}

/// Decode a rational polynomial encoded by [`encode_rational_polynomial`].
///
/// # Errors
///
/// The errors of [`decode_value`], and [`ExactBinaryError::UnexpectedValue`]
/// unless the value is an array of canonical `[numerator, denominator]` pairs.
pub fn decode_rational_polynomial(
    bytes: &[u8],
    limits: ExactBinaryLimits,
) -> Result<Vec<BigRational>, ExactBinaryError> {
    decode_value(bytes, limits)?.to_rational_polynomial()
}

/// A byte source for the decoder: a slice, or a stream that also digests
/// what it delivers.
pub(super) trait Source {
    /// The next byte, or `None` at the end of the input.
    fn next_byte(&mut self) -> Result<Option<u8>, ExactBinaryError>;
    /// Deliver exactly `length` bytes in nonempty chunks.
    fn read_chunks(
        &mut self,
        length: usize,
        visit: impl FnMut(&[u8]),
    ) -> Result<(), ExactBinaryError>;
    /// Append exactly `length` bytes to `out`, growing `out` only as bytes
    /// arrive; [`ExactBinaryError::Truncated`] if the input ends first.
    fn read_into(&mut self, length: usize, out: &mut Vec<u8>) -> Result<(), ExactBinaryError> {
        self.read_chunks(length, |bytes| out.extend_from_slice(bytes))
    }
    /// Bytes consumed so far.
    fn offset(&self) -> u64;
    /// Bytes left, when known (slices).
    fn remaining(&self) -> Option<u64>;
}

pub(super) struct SliceSource<'a> {
    pub(super) bytes: &'a [u8],
    pub(super) position: usize,
}

impl Source for SliceSource<'_> {
    fn next_byte(&mut self) -> Result<Option<u8>, ExactBinaryError> {
        let byte = self.bytes.get(self.position).copied();
        if byte.is_some() {
            self.position += 1;
        }
        Ok(byte)
    }

    fn read_chunks(
        &mut self,
        length: usize,
        mut visit: impl FnMut(&[u8]),
    ) -> Result<(), ExactBinaryError> {
        let end = self
            .position
            .checked_add(length)
            .filter(|end| *end <= self.bytes.len())
            .ok_or(ExactBinaryError::Truncated {
                offset: self.bytes.len() as u64,
            })?;
        if length != 0 {
            visit(&self.bytes[self.position..end]);
        }
        self.position = end;
        Ok(())
    }

    fn offset(&self) -> u64 {
        self.position as u64
    }

    fn remaining(&self) -> Option<u64> {
        Some((self.bytes.len() - self.position) as u64)
    }
}

/// One decoded head: major type and argument.
struct Head {
    offset: u64,
    major: u8,
    additional: u8,
    argument: u64,
}

/// Decide whether to retain a top-level map field's array elements.
pub(super) type ArrayFilter<'a> =
    dyn FnMut(&BTreeMap<String, ExactValue>, &str, usize) -> bool + 'a;

pub(super) struct Decoder<'s, S: Source> {
    source: &'s mut S,
    limits: ExactBinaryLimits,
    item_start: u64,
    scratch: Vec<u8>,
}

impl<'s, S: Source> Decoder<'s, S> {
    pub(super) fn new(source: &'s mut S, limits: ExactBinaryLimits) -> Self {
        let item_start = source.offset();
        Self {
            source,
            limits,
            item_start,
            scratch: Vec::new(),
        }
    }

    /// Decode one value, or `None` if the input is at its end.
    pub(super) fn decode_top(&mut self) -> Result<Option<ExactValue>, ExactBinaryError> {
        self.decode_top_with_array_filter(None)
    }

    pub(super) fn decode_top_with_array_filter(
        &mut self,
        filter: Option<&mut ArrayFilter<'_>>,
    ) -> Result<Option<ExactValue>, ExactBinaryError> {
        self.item_start = self.source.offset();
        let Some(initial) = self.source.next_byte()? else {
            return Ok(None);
        };
        let head = self.finish_head(self.item_start, initial)?;
        if head.major == MAJOR_MAP {
            self.decode_map::<true>(head, 0, filter).map(Some)
        } else {
            self.decode_with_head::<true>(head, 0).map(Some)
        }
    }

    fn truncated(&self) -> ExactBinaryError {
        ExactBinaryError::Truncated {
            offset: self.source.offset(),
        }
    }

    fn byte(&mut self) -> Result<u8, ExactBinaryError> {
        self.source.next_byte()?.ok_or_else(|| self.truncated())
    }

    /// Bytes this item may still consume.
    fn budget(&self) -> u64 {
        self.limits
            .max_item_bytes
            .saturating_sub(self.source.offset() - self.item_start)
    }

    fn read_head(&mut self) -> Result<Head, ExactBinaryError> {
        let offset = self.source.offset();
        let initial = self.byte()?;
        self.finish_head(offset, initial)
    }

    fn finish_head(&mut self, offset: u64, initial: u8) -> Result<Head, ExactBinaryError> {
        if self.source.offset() - self.item_start > self.limits.max_item_bytes {
            return Err(ExactBinaryError::ItemTooLarge {
                offset,
                max_item_bytes: self.limits.max_item_bytes,
            });
        }
        let major = initial >> 5;
        let additional = initial & 0x1f;
        let unsupported = |item| ExactBinaryError::Unsupported { offset, item };
        if major == MAJOR_SIMPLE {
            return match additional {
                20..=22 => Ok(Head {
                    offset,
                    major,
                    additional,
                    argument: 0,
                }),
                25..=27 => Err(unsupported(UnsupportedItem::Float)),
                28..=30 => Err(unsupported(UnsupportedItem::ReservedHead)),
                31 => Err(unsupported(UnsupportedItem::IndefiniteLength)),
                _ => Err(unsupported(UnsupportedItem::SimpleValue)),
            };
        }
        let (width, minimum) = match additional {
            0..=23 => {
                return Ok(Head {
                    offset,
                    major,
                    additional,
                    argument: u64::from(additional),
                })
            }
            24 => (1, 24),
            25 => (2, 0x100),
            26 => (4, 0x1_0000),
            27 => (8, 0x1_0000_0000),
            28..=30 => return Err(unsupported(UnsupportedItem::ReservedHead)),
            _ => return Err(unsupported(UnsupportedItem::IndefiniteLength)),
        };
        if width > self.budget() {
            return Err(ExactBinaryError::ItemTooLarge {
                offset,
                max_item_bytes: self.limits.max_item_bytes,
            });
        }
        let mut argument = 0u64;
        for _ in 0..width {
            argument = (argument << 8) | u64::from(self.byte()?);
        }
        if argument < minimum {
            return Err(ExactBinaryError::NonCanonical {
                offset,
                reason: NonCanonicalReason::NonShortestHead,
            });
        }
        Ok(Head {
            offset,
            major,
            additional,
            argument,
        })
    }

    /// Check a length or element count (in bytes, at least) against the
    /// remaining input and the item budget.
    fn check_length(&self, head: &Head, bytes_needed: u64) -> Result<usize, ExactBinaryError> {
        if let Some(remaining) = self.source.remaining() {
            if bytes_needed > remaining {
                return Err(ExactBinaryError::Truncated {
                    offset: self.source.offset() + remaining,
                });
            }
        }
        if bytes_needed > self.budget() {
            return Err(ExactBinaryError::ItemTooLarge {
                offset: head.offset,
                max_item_bytes: self.limits.max_item_bytes,
            });
        }
        usize::try_from(bytes_needed).map_err(|_| ExactBinaryError::ItemTooLarge {
            offset: head.offset,
            max_item_bytes: self.limits.max_item_bytes,
        })
    }

    fn check_integer_bits(&self, offset: u64, bits: u64) -> Result<(), ExactBinaryError> {
        if bits > self.limits.max_integer_bits {
            Err(ExactBinaryError::IntegerTooLarge {
                offset,
                max_bits: self.limits.max_integer_bits,
            })
        } else {
            Ok(())
        }
    }

    /// In validation-only mode the return value is discarded by the caller.
    fn decode_with_head<const RETAIN: bool>(
        &mut self,
        head: Head,
        depth: usize,
    ) -> Result<ExactValue, ExactBinaryError> {
        match head.major {
            MAJOR_UNSIGNED => {
                self.check_integer_bits(
                    head.offset,
                    u64::from(64 - head.argument.leading_zeros()),
                )?;
                Ok(if RETAIN {
                    ExactValue::Integer(BigInt::from(head.argument))
                } else {
                    ExactValue::Null
                })
            }
            MAJOR_NEGATIVE => {
                let magnitude = u128::from(head.argument) + 1;
                self.check_integer_bits(head.offset, u64::from(128 - magnitude.leading_zeros()))?;
                Ok(if RETAIN {
                    ExactValue::Integer(-BigInt::from(magnitude))
                } else {
                    ExactValue::Null
                })
            }
            MAJOR_BYTES => Err(ExactBinaryError::Unsupported {
                offset: head.offset,
                item: UnsupportedItem::ByteString,
            }),
            MAJOR_TEXT if !RETAIN => {
                self.skip_text(&head)?;
                Ok(ExactValue::Null)
            }
            MAJOR_TEXT => self.decode_text(&head).map(ExactValue::Text),
            MAJOR_ARRAY => self.decode_array(head, depth, |_| RETAIN),
            MAJOR_MAP => self.decode_map::<RETAIN>(head, depth, None),
            MAJOR_TAG => self.decode_bignum::<RETAIN>(&head),
            _ => Ok(match head.additional {
                20 => ExactValue::Boolean(false),
                21 => ExactValue::Boolean(true),
                _ => ExactValue::Null,
            }),
        }
    }

    fn decode_array(
        &mut self,
        head: Head,
        depth: usize,
        retain: impl FnOnce(usize) -> bool,
    ) -> Result<ExactValue, ExactBinaryError> {
        let depth = self.enter(&head, depth)?;
        let count = self.check_length(&head, head.argument)?;
        let mut values = Vec::new();
        if retain(count) {
            values.reserve(count.min(MAX_PREALLOCATED_ELEMENTS));
            for _ in 0..count {
                let element = self.read_head()?;
                values.push(self.decode_with_head::<true>(element, depth)?);
            }
        } else {
            for _ in 0..count {
                let element = self.read_head()?;
                self.decode_with_head::<false>(element, depth)?;
            }
        }
        Ok(ExactValue::Array(values))
    }

    fn decode_map<const RETAIN: bool>(
        &mut self,
        head: Head,
        depth: usize,
        mut filter: Option<&mut ArrayFilter<'_>>,
    ) -> Result<ExactValue, ExactBinaryError> {
        let depth = self.enter(&head, depth)?;
        let count = self.check_length(&head, head.argument.saturating_mul(2))? / 2;
        let mut entries = BTreeMap::new();
        let mut previous: Option<String> = None;
        for _ in 0..count {
            let key_head = self.read_head()?;
            if key_head.major != MAJOR_TEXT {
                return Err(ExactBinaryError::Unsupported {
                    offset: key_head.offset,
                    item: UnsupportedItem::NonTextMapKey,
                });
            }
            let key_offset = key_head.offset;
            let key = self.decode_text(&key_head)?;
            if let Some(previous) = &previous {
                let reason = match canonical_key_order(previous, &key) {
                    Ordering::Less => None,
                    Ordering::Equal => Some(NonCanonicalReason::DuplicateMapKey),
                    Ordering::Greater => Some(NonCanonicalReason::UnsortedMapKeys),
                };
                if let Some(reason) = reason {
                    return Err(ExactBinaryError::NonCanonical {
                        offset: key_offset,
                        reason,
                    });
                }
            }
            let value_head = self.read_head()?;
            if RETAIN {
                let value = match filter.as_deref_mut() {
                    Some(retain) if value_head.major == MAJOR_ARRAY => {
                        self.decode_array(value_head, depth, |count| retain(&entries, &key, count))?
                    }
                    _ => self.decode_with_head::<true>(value_head, depth)?,
                };
                entries.insert(key.clone(), value);
            } else {
                self.decode_with_head::<false>(value_head, depth)?;
            }
            previous = Some(key);
        }
        Ok(ExactValue::Map(entries))
    }

    fn enter(&self, head: &Head, depth: usize) -> Result<usize, ExactBinaryError> {
        if depth >= self.limits.max_depth {
            return Err(ExactBinaryError::DepthLimit {
                offset: head.offset,
                max_depth: self.limits.max_depth,
            });
        }
        Ok(depth + 1)
    }

    fn decode_text(&mut self, head: &Head) -> Result<String, ExactBinaryError> {
        let length = self.check_length(head, head.argument)?;
        let mut bytes = Vec::new();
        self.source.read_into(length, &mut bytes)?;
        String::from_utf8(bytes).map_err(|_| ExactBinaryError::InvalidUtf8 {
            offset: head.offset,
        })
    }

    fn skip_text(&mut self, head: &Head) -> Result<(), ExactBinaryError> {
        let mut remaining = self.check_length(head, head.argument)?;
        self.scratch.clear();
        // Keep only an incomplete UTF-8 suffix (at most three bytes) between chunks.
        let mut valid = true;
        while remaining != 0 {
            let count = remaining.min(8192);
            self.source.read_into(count, &mut self.scratch)?;
            remaining -= count;
            if valid {
                if let Err(error) = std::str::from_utf8(&self.scratch) {
                    if error.error_len().is_none() && remaining != 0 {
                        self.scratch.drain(..error.valid_up_to());
                        continue;
                    }
                    valid = false;
                }
            }
            self.scratch.clear();
        }
        if valid {
            Ok(())
        } else {
            Err(ExactBinaryError::InvalidUtf8 {
                offset: head.offset,
            })
        }
    }

    fn decode_bignum<const RETAIN: bool>(
        &mut self,
        head: &Head,
    ) -> Result<ExactValue, ExactBinaryError> {
        let negative = match head.additional {
            2 => false,
            3 => true,
            _ => {
                return Err(ExactBinaryError::Unsupported {
                    offset: head.offset,
                    item: UnsupportedItem::Tag,
                })
            }
        };
        let content = self.read_head()?;
        if content.major != MAJOR_BYTES {
            return Err(ExactBinaryError::Unsupported {
                offset: content.offset,
                item: UnsupportedItem::Tag,
            });
        }
        if content.argument <= 8 {
            return Err(ExactBinaryError::NonCanonical {
                offset: head.offset,
                reason: NonCanonicalReason::BignumInIntegerRange,
            });
        }
        // At least 8 * (length - 1) + 1 bits: refuse before reading.
        self.check_integer_bits(
            head.offset,
            (content.argument - 1).saturating_mul(8).saturating_add(1),
        )?;
        let length = self.check_length(&content, content.argument)?;
        self.scratch.clear();
        let mut leading_byte = None;
        let mut carry = negative;
        self.source.read_chunks(length, |bytes| {
            if RETAIN {
                self.scratch.extend_from_slice(bytes);
            }
            // Adding one to the argument of a negative bignum gains a bit
            // exactly when every significant bit of the argument is one.
            let tail = if leading_byte.is_none() {
                let first = bytes[0];
                leading_byte = Some(first);
                carry &= first & first.wrapping_add(1) == 0;
                &bytes[1..]
            } else {
                bytes
            };
            carry = carry && tail.iter().all(|&b| b == 0xff);
        })?;
        let first = leading_byte.expect("bignum length was checked above");
        if first == 0 {
            return Err(ExactBinaryError::NonCanonical {
                offset: head.offset,
                reason: NonCanonicalReason::BignumLeadingZero,
            });
        }
        let bits = content.argument * 8 - u64::from(first.leading_zeros()) + u64::from(carry);
        self.check_integer_bits(head.offset, bits)?;
        if !RETAIN {
            return Ok(ExactValue::Null);
        }
        let mut magnitude = BigUint::from_bytes_be(&self.scratch);
        if negative {
            magnitude += BigUint::one();
        }
        let sign = if negative { Sign::Minus } else { Sign::Plus };
        Ok(ExactValue::Integer(BigInt::from_biguint(sign, magnitude)))
    }
}
