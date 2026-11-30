//! Canonical text and byte encodings of exact integers and rationals.
//!
//! Decimal conversion of a big integer costs time quadratic in its length;
//! hexadecimal and byte forms are linear.  This module provides strict,
//! canonical codecs for machine-to-machine exchange:
//!
//! - [`format_integer`] / [`parse_integer`] with an [`IntegerEncoding`]:
//!   decimal (`-123`, the default everywhere in polytool) or hexadecimal
//!   (`-0x7b`).  Hexadecimal is lowercase with a mandatory `0x` prefix after
//!   the optional `-`, has no leading zeros, and zero is `0x0`.  The prefix
//!   means a hexadecimal string can never be read as a decimal one, or the
//!   reverse.
//! - [`format_rational`] / [`parse_rational`]: `numerator/denominator` with
//!   both parts in the chosen encoding, the denominator positive and coprime
//!   to the numerator; an integer is written without `/1`.
//! - [`integer_to_bytes`] / [`integer_from_bytes`]: one sign byte (`0x00`
//!   non-negative, `0x01` negative) followed by the minimal magnitude in the
//!   chosen [`ByteOrder`] (zero has an empty magnitude).
//!
//! Every parser accepts exactly the canonical form produced by the matching
//! formatter (so `format(parse(text)) == text` for every accepted `text`),
//! returns a typed [`ExactEncodingError`] otherwise, and enforces a
//! `max_bits` limit on the absolute value of every integer *before* it
//! allocates or converts the digits.
//!
//! Binary containers of whole rows, polynomials and reports are in
//! [`crate::exact_binary`]; its integers use the same minimal magnitudes.
//!
//! ```
//! use num_bigint::BigInt;
//! use polytool::exact_encoding::{format_integer, parse_integer, IntegerEncoding};
//!
//! let value = BigInt::from(-255);
//! let hex = format_integer(&value, IntegerEncoding::Hex);
//! assert_eq!(hex, "-0xff");
//! assert_eq!(parse_integer(&hex, IntegerEncoding::Hex, 64).unwrap(), value);
//! assert!(parse_integer("-0xFF", IntegerEncoding::Hex, 64).is_err()); // uppercase
//! assert!(parse_integer("0xff", IntegerEncoding::Decimal, 64).is_err());
//! ```

use num_bigint::{BigInt, BigUint, Sign};
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Zero};
use std::fmt;

/// Text encoding of exact integers.
#[derive(Clone, Copy, Debug, Default, Eq, Hash, PartialEq)]
pub enum IntegerEncoding {
    /// Canonical decimal: an optional `-`, then `0` or digits without a
    /// leading zero.  `-0` and `+` are rejected.
    #[default]
    Decimal,
    /// Canonical hexadecimal: an optional `-`, the mandatory prefix `0x`, then
    /// lowercase digits without a leading zero (`0x0` for zero; `-0x0` is
    /// rejected).
    Hex,
}

impl IntegerEncoding {
    /// The command-line spelling: `decimal` or `hex`.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Decimal => "decimal",
            Self::Hex => "hex",
        }
    }
}

/// Byte order of the magnitude in [`integer_to_bytes`] and [`integer_from_bytes`].
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum ByteOrder {
    /// Most significant byte first.
    BigEndian,
    /// Least significant byte first.
    LittleEndian,
}

/// Why a rational string is not canonical.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub enum NonCanonicalRationalReason {
    /// The denominator is zero.
    ZeroDenominator,
    /// The denominator carries a sign; the sign belongs to the numerator.
    SignedDenominator,
    /// The denominator is one; an integer is written without `/1`.
    UnitDenominator,
    /// Numerator and denominator have a common factor (including `0/d`).
    CommonFactor,
}

impl NonCanonicalRationalReason {
    fn message(self) -> &'static str {
        match self {
            Self::ZeroDenominator => "zero denominator",
            Self::SignedDenominator => "signed denominator (the sign belongs to the numerator)",
            Self::UnitDenominator => "denominator 1 (write the integer alone)",
            Self::CommonFactor => "numerator and denominator are not coprime",
        }
    }
}

/// A rejected exact integer or rational encoding.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub enum ExactEncodingError {
    /// The input (or a part of a rational) is empty.
    Empty,
    /// A byte that the encoding does not allow, at byte `position` of the
    /// integer's text (uppercase hex digits, `+`, spaces, `_`, ...).
    InvalidCharacter {
        /// Zero-based byte offset within the integer's text.
        position: usize,
    },
    /// A hexadecimal integer without the mandatory `0x` prefix.
    MissingHexPrefix,
    /// A redundant leading zero digit or magnitude byte.
    LeadingZero,
    /// A negative zero (`-0`, `-0x0`, or sign byte `0x01` with an empty magnitude).
    NegativeZero,
    /// The absolute value has more than `max_bits` bits.
    TooManyBits {
        /// The caller's limit.
        max_bits: u64,
        /// A lower bound on the bit length of the rejected value (exact for
        /// hexadecimal and bytes, a bound for decimal).
        minimum_bits: u64,
    },
    /// The sign byte of a byte encoding is neither `0x00` nor `0x01`.
    InvalidSignByte {
        /// The rejected byte.
        byte: u8,
    },
    /// A rational string that is not in lowest terms with a positive
    /// denominator.
    NonCanonicalRational {
        /// What is wrong with it.
        reason: NonCanonicalRationalReason,
    },
}

impl fmt::Display for ExactEncodingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "empty exact number"),
            Self::InvalidCharacter { position } => {
                write!(
                    f,
                    "invalid character at byte {position} of an exact integer"
                )
            }
            Self::MissingHexPrefix => write!(f, "hexadecimal integer without the 0x prefix"),
            Self::LeadingZero => write!(f, "non-canonical integer: leading zero"),
            Self::NegativeZero => write!(f, "non-canonical integer: negative zero"),
            Self::TooManyBits {
                max_bits,
                minimum_bits,
            } => write!(
                f,
                "integer has at least {minimum_bits} bits, more than the limit of {max_bits}"
            ),
            Self::InvalidSignByte { byte } => {
                write!(f, "invalid sign byte 0x{byte:02x} (expected 0x00 or 0x01)")
            }
            Self::NonCanonicalRational { reason } => {
                write!(f, "non-canonical rational: {}", reason.message())
            }
        }
    }
}

impl std::error::Error for ExactEncodingError {}

/// Canonical text of `value` in `encoding`.
///
/// Hexadecimal output is linear in the size of `value`; decimal output is
/// [`BigInt`]'s `Display` (quadratic for large values).
pub fn format_integer(value: &BigInt, encoding: IntegerEncoding) -> String {
    match encoding {
        IntegerEncoding::Decimal => value.to_string(),
        IntegerEncoding::Hex => {
            if value.is_zero() {
                return "0x0".to_string();
            }
            let mut text = String::with_capacity(value.bits() as usize / 4 + 4);
            if value.sign() == Sign::Minus {
                text.push('-');
            }
            text.push_str("0x");
            hex_digits(value.magnitude(), &mut text);
            text
        }
    }
}

/// Parse the canonical text of an integer in `encoding` whose absolute value
/// has at most `max_bits` bits.
///
/// # Errors
///
/// Any non-canonical or malformed input (see [`IntegerEncoding`]), and
/// [`ExactEncodingError::TooManyBits`], which is detected from the number of
/// digits before any conversion.
pub fn parse_integer(
    text: &str,
    encoding: IntegerEncoding,
    max_bits: u64,
) -> Result<BigInt, ExactEncodingError> {
    let bytes = text.as_bytes();
    let (negative, body_start) = match bytes.first() {
        None => return Err(ExactEncodingError::Empty),
        Some(b'-') => (true, 1),
        Some(_) => (false, 0),
    };
    let body = &bytes[body_start..];
    let magnitude = match encoding {
        IntegerEncoding::Decimal => parse_decimal_magnitude(body, body_start, max_bits)?,
        IntegerEncoding::Hex => parse_hex_magnitude(body, body_start, max_bits)?,
    };
    if negative && magnitude.is_zero() {
        return Err(ExactEncodingError::NegativeZero);
    }
    let sign = if negative { Sign::Minus } else { Sign::Plus };
    Ok(BigInt::from_biguint(sign, magnitude))
}

/// Bit length of a non-zero value whose leading digit is `leading` and which
/// has `digit_count` digits in base `2^bits_per_digit`.
fn power_of_two_radix_bits(digit_count: usize, leading: u8, bits_per_digit: u64) -> u64 {
    let leading_bits = u64::from(8 - leading.leading_zeros() as u8);
    (digit_count as u64 - 1)
        .saturating_mul(bits_per_digit)
        .saturating_add(leading_bits)
}

fn check_bits(minimum_bits: u64, max_bits: u64) -> Result<(), ExactEncodingError> {
    if minimum_bits > max_bits {
        Err(ExactEncodingError::TooManyBits {
            max_bits,
            minimum_bits,
        })
    } else {
        Ok(())
    }
}

fn parse_decimal_magnitude(
    digits: &[u8],
    offset: usize,
    max_bits: u64,
) -> Result<BigUint, ExactEncodingError> {
    if digits.is_empty() {
        return Err(ExactEncodingError::Empty);
    }
    if let Some(position) = digits.iter().position(|byte| !byte.is_ascii_digit()) {
        return Err(ExactEncodingError::InvalidCharacter {
            position: offset + position,
        });
    }
    if digits.len() > 1 && digits[0] == b'0' {
        return Err(ExactEncodingError::LeadingZero);
    }
    if digits == b"0" {
        return Ok(BigUint::zero());
    }
    // 10^(d-1) <= value, and 33219/10000 < log2(10), so this is a lower bound
    // on the bit length that needs no conversion.
    let lower_bound = (digits.len() as u64 - 1).saturating_mul(33_219) / 10_000 + 1;
    check_bits(lower_bound, max_bits)?;
    let value = BigUint::parse_bytes(digits, 10).expect("validated decimal digits");
    check_bits(value.bits(), max_bits)?;
    Ok(value)
}

fn parse_hex_magnitude(
    body: &[u8],
    offset: usize,
    max_bits: u64,
) -> Result<BigUint, ExactEncodingError> {
    if body.is_empty() {
        return Err(ExactEncodingError::Empty);
    }
    let Some(digits) = body.strip_prefix(b"0x") else {
        return Err(ExactEncodingError::MissingHexPrefix);
    };
    if digits.is_empty() {
        return Err(ExactEncodingError::Empty);
    }
    if let Some(position) = digits
        .iter()
        .position(|&byte| HEX_DIGIT_VALUES[usize::from(byte)] == NOT_A_HEX_DIGIT)
    {
        return Err(ExactEncodingError::InvalidCharacter {
            position: offset + 2 + position,
        });
    }
    let value = |byte: u8| HEX_DIGIT_VALUES[usize::from(byte)];
    if digits.len() > 1 && digits[0] == b'0' {
        return Err(ExactEncodingError::LeadingZero);
    }
    if digits == b"0" {
        return Ok(BigUint::zero());
    }
    check_bits(
        power_of_two_radix_bits(digits.len(), value(digits[0]), 4),
        max_bits,
    )?;
    // Pack the digits into big-endian bytes (an odd count gets a leading zero
    // nibble): `from_bytes_be` is several times faster than `from_radix_be`.
    let mut packed = Vec::with_capacity(digits.len().div_ceil(2));
    let (head, pairs) = digits.split_at(digits.len() % 2);
    packed.extend(head.iter().map(|&byte| value(byte)));
    packed.extend(
        pairs
            .chunks_exact(2)
            .map(|pair| (value(pair[0]) << 4) | value(pair[1])),
    );
    Ok(BigUint::from_bytes_be(&packed))
}

/// Marks a byte that is not a lowercase hexadecimal digit in [`HEX_DIGIT_VALUES`].
const NOT_A_HEX_DIGIT: u8 = 0xff;

/// The value of every lowercase hexadecimal digit, [`NOT_A_HEX_DIGIT`] for
/// every other byte.
const HEX_DIGIT_VALUES: [u8; 256] = {
    let mut table = [NOT_A_HEX_DIGIT; 256];
    let mut digit = 0;
    while digit < 10 {
        table[b'0' as usize + digit] = digit as u8;
        digit += 1;
    }
    let mut letter = 0;
    while letter < 6 {
        table[b'a' as usize + letter] = 10 + letter as u8;
        letter += 1;
    }
    table
};

/// Lowercase hexadecimal digits of a nonzero magnitude, without leading zeros.
fn hex_digits(magnitude: &BigUint, text: &mut String) {
    const DIGITS: &[u8; 16] = b"0123456789abcdef";
    let bytes = magnitude.to_bytes_be();
    let mut digits = Vec::with_capacity(2 * bytes.len());
    for byte in &bytes {
        digits.push(DIGITS[usize::from(byte >> 4)]);
        digits.push(DIGITS[usize::from(byte & 0x0f)]);
    }
    let start = usize::from(digits.len() > 1 && digits[0] == b'0');
    text.push_str(std::str::from_utf8(&digits[start..]).expect("ASCII digits"));
}

/// Canonical text of `value`: `numerator` for an integer, otherwise
/// `numerator/denominator`, both parts in `encoding`.
///
/// [`BigRational`] is always in lowest terms with a positive denominator, so
/// the result is canonical.
pub fn format_rational(value: &BigRational, encoding: IntegerEncoding) -> String {
    let numerator = format_integer(value.numer(), encoding);
    if value.denom().is_one() {
        numerator
    } else {
        format!("{numerator}/{}", format_integer(value.denom(), encoding))
    }
}

/// Parse the canonical text of a rational whose numerator and denominator
/// each have at most `max_bits` bits.
///
/// # Errors
///
/// The integer errors of [`parse_integer`] for either part, and
/// [`ExactEncodingError::NonCanonicalRational`] for a zero, signed or unit
/// denominator or a common factor.
pub fn parse_rational(
    text: &str,
    encoding: IntegerEncoding,
    max_bits: u64,
) -> Result<BigRational, ExactEncodingError> {
    let Some((numerator_text, denominator_text)) = text.split_once('/') else {
        return Ok(BigRational::from_integer(parse_integer(
            text, encoding, max_bits,
        )?));
    };
    let numerator = parse_integer(numerator_text, encoding, max_bits)?;
    if denominator_text.starts_with('-') {
        return Err(ExactEncodingError::NonCanonicalRational {
            reason: NonCanonicalRationalReason::SignedDenominator,
        });
    }
    let denominator = parse_integer(denominator_text, encoding, max_bits).map_err(|error| {
        match error {
            // Report positions relative to the whole rational.
            ExactEncodingError::InvalidCharacter { position } => {
                ExactEncodingError::InvalidCharacter {
                    position: position + numerator_text.len() + 1,
                }
            }
            other => other,
        }
    })?;
    let reason = if denominator.is_zero() {
        Some(NonCanonicalRationalReason::ZeroDenominator)
    } else if denominator.is_one() {
        Some(NonCanonicalRationalReason::UnitDenominator)
    } else if !numerator.gcd(&denominator).is_one() {
        Some(NonCanonicalRationalReason::CommonFactor)
    } else {
        None
    };
    if let Some(reason) = reason {
        return Err(ExactEncodingError::NonCanonicalRational { reason });
    }
    Ok(BigRational::new_raw(numerator, denominator))
}

/// Sign byte (`0x00` for zero and positive values, `0x01` for negative ones)
/// followed by the minimal magnitude of `value` in `order`.  Zero is the
/// single byte `0x00`.
pub fn integer_to_bytes(value: &BigInt, order: ByteOrder) -> Vec<u8> {
    let mut bytes = Vec::with_capacity(value.bits() as usize / 8 + 2);
    bytes.push(u8::from(value.sign() == Sign::Minus));
    if !value.is_zero() {
        match order {
            ByteOrder::BigEndian => bytes.extend(value.magnitude().to_bytes_be()),
            ByteOrder::LittleEndian => bytes.extend(value.magnitude().to_bytes_le()),
        }
    }
    bytes
}

/// Decode the output of [`integer_to_bytes`] for a value with at most
/// `max_bits` bits.
///
/// # Errors
///
/// An empty input, a sign byte other than `0x00`/`0x01`, a zero most
/// significant magnitude byte, a negative zero, or a magnitude with more than
/// `max_bits` bits (checked from the byte count before conversion).
pub fn integer_from_bytes(
    bytes: &[u8],
    order: ByteOrder,
    max_bits: u64,
) -> Result<BigInt, ExactEncodingError> {
    let Some((&sign_byte, magnitude)) = bytes.split_first() else {
        return Err(ExactEncodingError::Empty);
    };
    let negative = match sign_byte {
        0 => false,
        1 => true,
        byte => return Err(ExactEncodingError::InvalidSignByte { byte }),
    };
    let most_significant = match order {
        ByteOrder::BigEndian => magnitude.first(),
        ByteOrder::LittleEndian => magnitude.last(),
    };
    let Some(&most_significant) = most_significant else {
        return if negative {
            Err(ExactEncodingError::NegativeZero)
        } else {
            Ok(BigInt::zero())
        };
    };
    if most_significant == 0 {
        return Err(ExactEncodingError::LeadingZero);
    }
    check_bits(
        power_of_two_radix_bits(magnitude.len(), most_significant, 8),
        max_bits,
    )?;
    let magnitude = match order {
        ByteOrder::BigEndian => BigUint::from_bytes_be(magnitude),
        ByteOrder::LittleEndian => BigUint::from_bytes_le(magnitude),
    };
    let sign = if negative { Sign::Minus } else { Sign::Plus };
    Ok(BigInt::from_biguint(sign, magnitude))
}

#[cfg(test)]
mod tests;
