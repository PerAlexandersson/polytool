//! JSON fragments and result printing shared by the CLI report adapters.

use num_bigint::BigInt;

/// Print a complete JSON result, or fail before writing data on an error.
pub(crate) fn print_json_result<T: serde::Serialize>(result: Result<T, String>, compact: bool) {
    let text = result.and_then(|value| {
        if compact {
            serde_json::to_string(&value)
        } else {
            serde_json::to_string_pretty(&value)
        }
        .map_err(|error| error.to_string())
    });
    match text {
        Ok(text) => println!("{text}"),
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    }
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
    // Decimal digits are never escaped, so each value is written straight into
    // the output buffer between quotes.
    let mut out = String::with_capacity(2 + values.len() * 4);
    out.push('[');
    for (position, value) in values.iter().enumerate() {
        if position > 0 {
            out.push(',');
        }
        out.push('"');
        write!(out, "{value}").expect("writing to a String cannot fail");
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
