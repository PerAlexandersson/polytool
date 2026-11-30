//! `polytool root-enclosures`: exact rational root enclosures with
//! multiplicities and exact interval tests.

use crate::input::error_text;
use crate::input::read_stdin_or_exit;
use crate::json_out::{decode_integer_strings, print_json_result};
use polytool::recurrence::{
    root_enclosures, verify_root_enclosures, RootEnclosureReport, RootEnclosureRequest,
    ROOT_ENCLOSURES_SCHEMA,
};

pub(crate) fn cmd_root_enclosures(args: &[String]) {
    let mut compact = false;
    let mut verify = false;
    for arg in args {
        match arg.as_str() {
            "--compact" => compact = true,
            "--verify" => verify = true,
            "--json" => {}
            other => {
                eprintln!("unknown option: {other}; parameters belong in the JSON request");
                std::process::exit(2);
            }
        }
    }
    let input = read_stdin_or_exit();
    // Under --integer-encoding hex the request or report may use hexadecimal
    // integers; they are turned into the decimal strings the library reads.
    let input = match decode_hex_input(&input) {
        Ok(input) => input,
        Err(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
    };
    if verify {
        let outcome = serde_json::from_str::<RootEnclosureReport>(&input)
            .map_err(error_text)
            .and_then(|report| {
                verify_root_enclosures(&report).map_err(error_text)?;
                Ok(serde_json::json!({
                    "schema": ROOT_ENCLOSURES_SCHEMA,
                    "verified": true,
                    "polynomials": report.items.len(),
                }))
            });
        print_json_result(outcome, compact);
        return;
    }
    let outcome = serde_json::from_str::<RootEnclosureRequest>(&input)
        .map_err(error_text)
        .and_then(|request| root_enclosures(&request).map_err(error_text));
    print_json_result(outcome, compact);
}

/// The input with hexadecimal integer strings (and a `+hex` schema) turned
/// into decimal; unchanged under the decimal encoding.
fn decode_hex_input(input: &str) -> Result<String, String> {
    if crate::json_out::integer_encoding() == polytool::exact_encoding::IntegerEncoding::Decimal {
        return Ok(input.to_string());
    }
    let mut value: serde_json::Value = serde_json::from_str(input).map_err(error_text)?;
    decode_integer_strings(&mut value)?;
    serde_json::to_string(&value).map_err(error_text)
}
