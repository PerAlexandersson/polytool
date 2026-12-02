//! The exact value tree and its typed conversions (rationals, polynomials).

use super::ExactBinaryError;
use num_bigint::BigInt;
use num_integer::Integer;
use num_rational::BigRational;
use num_traits::{One, Signed, ToPrimitive};
use std::collections::BTreeMap;

/// One value of the exact CBOR subset.
///
/// Rationals and polynomials have no variant of their own: a rational is the
/// array `[numerator, denominator]` and a polynomial the array of its
/// coefficients in ascending degree.  Use [`Self::from_rational`],
/// [`Self::from_integer_polynomial`] and the `to_*` accessors, which check
/// canonical form.
///
/// With the default `serde` integration a value serializes as the obvious
/// JSON (integers as numbers, failing outside the 64-bit range).
#[derive(Clone, Debug, Default, Eq, Hash, PartialEq)]
pub enum ExactValue {
    /// CBOR null.
    #[default]
    Null,
    /// CBOR false or true.
    Boolean(bool),
    /// An integer of any size.
    Integer(BigInt),
    /// A UTF-8 text string.
    Text(String),
    /// An array.
    Array(Vec<ExactValue>),
    /// A map with text keys (encoded in canonical key order).
    Map(BTreeMap<String, ExactValue>),
}

impl From<BigInt> for ExactValue {
    fn from(value: BigInt) -> Self {
        Self::Integer(value)
    }
}

impl From<&BigInt> for ExactValue {
    fn from(value: &BigInt) -> Self {
        Self::Integer(value.clone())
    }
}

macro_rules! exact_value_from_primitive_integer {
    ($($type:ty),*) => {$(
        impl From<$type> for ExactValue {
            fn from(value: $type) -> Self {
                Self::Integer(BigInt::from(value))
            }
        }
    )*};
}

exact_value_from_primitive_integer!(i8, i16, i32, i64, i128, isize, u8, u16, u32, u64, u128, usize);

impl From<bool> for ExactValue {
    fn from(value: bool) -> Self {
        Self::Boolean(value)
    }
}

impl From<&str> for ExactValue {
    fn from(value: &str) -> Self {
        Self::Text(value.to_string())
    }
}

impl From<String> for ExactValue {
    fn from(value: String) -> Self {
        Self::Text(value)
    }
}

impl From<&BigRational> for ExactValue {
    fn from(value: &BigRational) -> Self {
        Self::from_rational(value)
    }
}

impl From<Vec<ExactValue>> for ExactValue {
    fn from(values: Vec<ExactValue>) -> Self {
        Self::Array(values)
    }
}

impl From<BTreeMap<String, ExactValue>> for ExactValue {
    fn from(entries: BTreeMap<String, ExactValue>) -> Self {
        Self::Map(entries)
    }
}

fn unexpected(path: &str, expected: &'static str) -> ExactBinaryError {
    ExactBinaryError::UnexpectedValue {
        path: path.to_string(),
        expected,
    }
}

impl ExactValue {
    /// A map from `(key, value)` pairs; a later duplicate key replaces an
    /// earlier one.
    pub fn map<K: Into<String>, V: Into<ExactValue>>(
        entries: impl IntoIterator<Item = (K, V)>,
    ) -> Self {
        Self::Map(
            entries
                .into_iter()
                .map(|(key, value)| (key.into(), value.into()))
                .collect(),
        )
    }

    /// The canonical array `[numerator, denominator]` of `value`.
    pub fn from_rational(value: &BigRational) -> Self {
        Self::Array(vec![
            Self::Integer(value.numer().clone()),
            Self::Integer(value.denom().clone()),
        ])
    }

    /// The array of the integer coefficients `coefficients` (ascending degree).
    pub fn from_integer_polynomial(coefficients: &[BigInt]) -> Self {
        Self::Array(coefficients.iter().cloned().map(Self::Integer).collect())
    }

    /// The array of the rational coefficients `coefficients` (ascending
    /// degree), each a `[numerator, denominator]` pair.
    pub fn from_rational_polynomial(coefficients: &[BigRational]) -> Self {
        Self::Array(coefficients.iter().map(Self::from_rational).collect())
    }

    /// The integer, if this is one.
    pub fn as_integer(&self) -> Option<&BigInt> {
        match self {
            Self::Integer(value) => Some(value),
            _ => None,
        }
    }

    /// The text, if this is a text string.
    pub fn as_text(&self) -> Option<&str> {
        match self {
            Self::Text(text) => Some(text),
            _ => None,
        }
    }

    /// The elements, if this is an array.
    pub fn as_array(&self) -> Option<&[ExactValue]> {
        match self {
            Self::Array(values) => Some(values),
            _ => None,
        }
    }

    /// The entries, if this is a map.
    pub fn as_map(&self) -> Option<&BTreeMap<String, ExactValue>> {
        match self {
            Self::Map(entries) => Some(entries),
            _ => None,
        }
    }

    /// The value at `key` of a map (`None` for other values or a missing key).
    pub fn get(&self, key: &str) -> Option<&ExactValue> {
        self.as_map()?.get(key)
    }

    /// The rational of a canonical `[numerator, denominator]` array.
    ///
    /// # Errors
    ///
    /// [`ExactBinaryError::UnexpectedValue`] unless this is a two-integer
    /// array with a positive denominator coprime to the numerator.
    pub fn to_rational(&self) -> Result<BigRational, ExactBinaryError> {
        self.to_rational_at("value")
    }

    pub(super) fn to_rational_at(&self, path: &str) -> Result<BigRational, ExactBinaryError> {
        let expected = "a rational [numerator, denominator] in lowest terms";
        let [Self::Integer(numerator), Self::Integer(denominator)] =
            self.as_array().ok_or_else(|| unexpected(path, expected))?
        else {
            return Err(unexpected(path, expected));
        };
        if !denominator.is_positive() || !numerator.gcd(denominator).is_one() {
            // gcd(0, d) = d, so zero must be [0, 1].
            return Err(unexpected(path, expected));
        }
        Ok(BigRational::new_raw(numerator.clone(), denominator.clone()))
    }

    /// The coefficients of an integer polynomial (an array of integers).
    ///
    /// # Errors
    ///
    /// [`ExactBinaryError::UnexpectedValue`] for any other value.
    pub fn to_integer_polynomial(&self) -> Result<Vec<BigInt>, ExactBinaryError> {
        self.to_integer_polynomial_at("value")
    }

    pub(super) fn to_integer_polynomial_at(
        &self,
        path: &str,
    ) -> Result<Vec<BigInt>, ExactBinaryError> {
        let values = self
            .as_array()
            .ok_or_else(|| unexpected(path, "an array of integers"))?;
        values
            .iter()
            .enumerate()
            .map(|(index, value)| {
                value
                    .as_integer()
                    .cloned()
                    .ok_or_else(|| unexpected(&format!("{path}/{index}"), "an integer"))
            })
            .collect()
    }

    /// The coefficients of a rational polynomial (an array of canonical
    /// `[numerator, denominator]` pairs).
    ///
    /// # Errors
    ///
    /// [`ExactBinaryError::UnexpectedValue`] for any other value.
    pub fn to_rational_polynomial(&self) -> Result<Vec<BigRational>, ExactBinaryError> {
        self.to_rational_polynomial_at("value")
    }

    pub(super) fn to_rational_polynomial_at(
        &self,
        path: &str,
    ) -> Result<Vec<BigRational>, ExactBinaryError> {
        let values = self
            .as_array()
            .ok_or_else(|| unexpected(path, "an array of rationals"))?;
        values
            .iter()
            .enumerate()
            .map(|(index, value)| value.to_rational_at(&format!("{path}/{index}")))
            .collect()
    }

    /// True when this value would be read as a container trailer if written
    /// as a top-level record.
    pub(super) fn resembles_trailer(&self) -> bool {
        matches!(
            self.get("end"),
            Some(Self::Text(text)) if text == super::EXACT_BINARY_FORMAT
        )
    }
}

impl serde::Serialize for ExactValue {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::{Error, SerializeMap, SerializeSeq};
        match self {
            Self::Null => serializer.serialize_unit(),
            Self::Boolean(value) => serializer.serialize_bool(*value),
            Self::Integer(value) => {
                if let Some(small) = value.to_i64() {
                    serializer.serialize_i64(small)
                } else if let Some(large) = value.to_u64() {
                    serializer.serialize_u64(large)
                } else {
                    Err(S::Error::custom(
                        "integer outside the 64-bit range has no JSON number form",
                    ))
                }
            }
            Self::Text(text) => serializer.serialize_str(text),
            Self::Array(values) => {
                let mut sequence = serializer.serialize_seq(Some(values.len()))?;
                for value in values {
                    sequence.serialize_element(value)?;
                }
                sequence.end()
            }
            Self::Map(entries) => {
                let mut map = serializer.serialize_map(Some(entries.len()))?;
                for (key, value) in entries {
                    map.serialize_entry(key, value)?;
                }
                map.end()
            }
        }
    }
}
