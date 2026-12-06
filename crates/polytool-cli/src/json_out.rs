//! JSON fragments and result printing shared by the CLI report adapters.
//!
//! This is also the one place that knows the global `--integer-encoding`:
//! every writer of exact integer strings goes through [`json_bigint_vec`],
//! [`encode_integer_strings`] or [`json_text`] / [`print_json_result`] (row documents go
//! through `polytool::rows_document` with the same encoding).  With `hex` the integer strings
//! are canonical hexadecimal (`0x1f`, `-0xff`, rationals `0x1/0x2`) and the
//! schema identifier gains the suffix [`HEX_SCHEMA_SUFFIX`].

use num_bigint::BigInt;
use polytool::exact_encoding::{format_integer, parse_integer, parse_rational, IntegerEncoding};
use polytool_json::ToJson;
use serde_json::Value;
use std::sync::OnceLock;

/// Largest bit length of an integer read from hexadecimal JSON or a coefficient
/// list (the limit of the exact binary decoder).
pub(crate) const MAX_JSON_INPUT_INTEGER_BITS: u64 = 1 << 26;

/// Suffix of a schema identifier whose integers are hexadecimal.
pub(crate) const HEX_SCHEMA_SUFFIX: &str = "+hex";

/// Keys whose string values are display text, never exact numbers: they keep
/// their decimal spelling under every encoding.
const TEXT_KEYS: &[&str] = &[
    "polynomial",
    "label",
    "name",
    "id",
    "sequence",
    "reason",
    "reference",
    "comparison",
    "text",
    "expression",
    "schema",
];

static INTEGER_ENCODING: OnceLock<IntegerEncoding> = OnceLock::new();

/// Record the global `--integer-encoding` (called once, before the handler).
pub(crate) fn set_integer_encoding(encoding: IntegerEncoding) {
    let _ = INTEGER_ENCODING.set(encoding);
}

/// The encoding of exact integers in JSON output and input.
pub(crate) fn integer_encoding() -> IntegerEncoding {
    INTEGER_ENCODING.get().copied().unwrap_or_default()
}

/// True for a canonical decimal integer or rational (`-12`, `3/4`).
fn is_canonical_decimal_number(text: &str) -> bool {
    let canonical_integer = |part: &str, allow_negative: bool| {
        let digits = match part.strip_prefix('-') {
            Some(rest) if allow_negative => rest,
            _ => part,
        };
        !digits.is_empty()
            && digits.bytes().all(|byte| byte.is_ascii_digit())
            && (digits == "0" || !digits.starts_with('0'))
            && !(digits == "0" && part.starts_with('-'))
    };
    match text.split_once('/') {
        None => canonical_integer(text, true),
        Some((numerator, denominator)) => {
            canonical_integer(numerator, true) && canonical_integer(denominator, false)
        }
    }
}

/// Rewrite, in place, every decimal integer or rational string of a JSON
/// value produced under the decimal encoding into the global encoding, and
/// add the `+hex` suffix to a `schema` string.  Strings under a display-text
/// key (see `TEXT_KEYS`) are left alone.  A no-op for the decimal encoding.
///
/// This is the generic path for reports a library function has already
/// rendered as decimal strings; writers that hold the integers (rows, `sequence`)
/// format them directly and skip the decimal text.
pub(crate) fn encode_integer_strings(value: &mut Value) {
    if integer_encoding() == IntegerEncoding::Decimal {
        return;
    }
    encode_value(value, false);
}

fn encode_value(value: &mut Value, is_text: bool) {
    match value {
        Value::String(text) if !is_text && is_canonical_decimal_number(text) => {
            let encoded = text
                .split('/')
                .map(|part| {
                    let integer = parse_integer(part, IntegerEncoding::Decimal, u64::MAX)
                        .expect("a canonical decimal integer parses");
                    format_integer(&integer, IntegerEncoding::Hex)
                })
                .collect::<Vec<_>>()
                .join("/");
            *text = encoded;
        }
        Value::Array(items) => items
            .iter_mut()
            .for_each(|item| encode_value(item, is_text)),
        Value::Object(map) => {
            for (key, item) in map.iter_mut() {
                if key == "schema" {
                    if let Value::String(schema) = item {
                        if !schema.ends_with(HEX_SCHEMA_SUFFIX) {
                            schema.push_str(HEX_SCHEMA_SUFFIX);
                        }
                    }
                } else {
                    encode_value(item, TEXT_KEYS.contains(&key.as_str()));
                }
            }
        }
        _ => {}
    }
}

/// Rewrite, in place, every canonical hexadecimal integer or rational string
/// of a JSON input into decimal (the inverse of [`encode_integer_strings`]),
/// and strip a `+hex` schema suffix.  Strings that look hexadecimal (a `0x`
/// after an optional `-`) but are not canonical are an error, as is an
/// integer of more than [`MAX_JSON_INPUT_INTEGER_BITS`] bits.  A no-op for the
/// decimal encoding.
///
/// # Errors
///
/// The message names the offending string.
pub(crate) fn decode_integer_strings(value: &mut Value) -> Result<(), String> {
    if integer_encoding() == IntegerEncoding::Decimal {
        return Ok(());
    }
    decode_value(value, false)
}

fn looks_hexadecimal(text: &str) -> bool {
    text.split('/')
        .any(|part| part.strip_prefix('-').unwrap_or(part).starts_with("0x"))
}

fn decode_value(value: &mut Value, is_text: bool) -> Result<(), String> {
    match value {
        Value::String(text) if !is_text && looks_hexadecimal(text) => {
            let rational = parse_rational(text, IntegerEncoding::Hex, MAX_JSON_INPUT_INTEGER_BITS)
                .map_err(|error| format!("invalid hexadecimal number {text:?}: {error}"))?;
            *text = if text.contains('/') {
                format!("{}/{}", rational.numer(), rational.denom())
            } else {
                rational.numer().to_string()
            };
        }
        Value::Array(items) => {
            for item in items {
                decode_value(item, is_text)?;
            }
        }
        Value::Object(map) => {
            for (key, item) in map.iter_mut() {
                if key == "schema" {
                    if let Value::String(schema) = item {
                        if let Some(stripped) = schema.strip_suffix(HEX_SCHEMA_SUFFIX) {
                            *schema = stripped.to_string();
                        }
                    }
                } else {
                    decode_value(item, TEXT_KEYS.contains(&key.as_str()))?;
                }
            }
        }
        _ => {}
    }
    Ok(())
}

/// Print a complete JSON result, or fail before writing data on an error.
/// Integer strings and the schema identifier follow `--integer-encoding`.
pub(crate) fn print_json_result<T: ToJson>(result: Result<T, String>, compact: bool) {
    let text = result.and_then(|value| {
        if integer_encoding() == IntegerEncoding::Decimal {
            return write_json(&value, compact);
        }
        let mut value = value.to_json_value().map_err(|error| error.to_string())?;
        encode_integer_strings(&mut value);
        write_json(&value, compact)
    });
    match text {
        Ok(text) => println!("{text}"),
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    }
}

/// Compact JSON text of a wire value, with integer strings and schema
/// identifiers in the global `--integer-encoding`.
pub(crate) fn json_text<T: ToJson>(value: &T) -> String {
    if integer_encoding() == IntegerEncoding::Decimal {
        return value
            .to_json_string()
            .expect("wire structs serialize to JSON");
    }
    let mut value = value
        .to_json_value()
        .expect("wire structs serialize to JSON");
    encode_integer_strings(&mut value);
    value.to_string()
}

fn write_json<T: ToJson>(value: &T, compact: bool) -> Result<String, String> {
    if compact {
        value.to_json_string()
    } else {
        value.to_json_string_pretty()
    }
    .map_err(|error| error.to_string())
}

/// True when `input` contains no character that JSON output must escape.
///
/// Only printable ASCII other than `"` and `\` qualifies, which covers every
/// decimal integer string; anything else takes the character-by-character path.
fn needs_no_escaping(input: &str) -> bool {
    input
        .bytes()
        .all(|byte| (0x20..0x7f).contains(&byte) && byte != b'"' && byte != b'\\')
}

/// Append `input` as a quoted JSON string to `out`.
fn push_json_string(out: &mut String, input: &str) {
    out.push('"');
    if needs_no_escaping(input) {
        out.push_str(input);
    } else {
        for ch in input.chars() {
            match ch {
                '"' => out.push_str("\\\""),
                '\\' => out.push_str("\\\\"),
                '\n' => out.push_str("\\n"),
                '\r' => out.push_str("\\r"),
                '\t' => out.push_str("\\t"),
                c if c.is_control() => out.push_str(&format!("\\u{:04x}", c as u32)),
                c => out.push(c),
            }
        }
    }
    out.push('"');
}

pub(crate) fn json_string(input: &str) -> String {
    let mut out = String::with_capacity(input.len() + 2);
    push_json_string(&mut out, input);
    out
}

pub(crate) fn json_bigint_vec(values: &[BigInt]) -> String {
    use std::fmt::Write;
    // Decimal and hexadecimal digits are never escaped, so each value is written straight into
    // the output buffer between quotes.
    let encoding = integer_encoding();
    let mut out = String::with_capacity(2 + values.len() * 4);
    out.push('[');
    for (position, value) in values.iter().enumerate() {
        if position > 0 {
            out.push(',');
        }
        out.push('"');
        match encoding {
            IntegerEncoding::Decimal => {
                write!(out, "{value}").expect("writing to a String cannot fail");
            }
            IntegerEncoding::Hex => out.push_str(&format_integer(value, encoding)),
        }
        out.push('"');
    }
    out.push(']');
    out
}

pub(crate) fn json_usize_vec(values: &[usize]) -> String {
    format!(
        "[{}]",
        values
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",")
    )
}

pub(crate) fn json_string_vec(values: &[String]) -> String {
    format!(
        "[{}]",
        values
            .iter()
            .map(|value| json_string(value))
            .collect::<Vec<_>>()
            .join(",")
    )
}

pub(crate) fn json_bool_option(value: Option<bool>) -> String {
    value
        .map(|v| if v { "true" } else { "false" }.to_string())
        .unwrap_or_else(|| "null".to_string())
}
