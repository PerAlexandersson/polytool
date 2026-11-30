//! `polytool convert`: JSON documents to exact binary containers and back.

use crate::row_output::{exit_on_binary_error, refuse_binary_terminal};
use polytool::exact_binary::{
    json_document_to_exact_binary, write_exact_binary_as_json, ExactBinaryLimits,
    ExactBinaryReader, ExactBinaryWriter, JsonLayout,
};
use std::io::{BufRead, BufReader, Read};

/// Largest JSON input `convert` reads (the document is parsed in memory).
const MAX_JSON_INPUT_BYTES: u64 = 256 * 1024 * 1024;

/// First byte of every container: a CBOR map with six entries (the header).
const CONTAINER_FIRST_BYTE: u8 = 0xa6;

pub(crate) fn cmd_convert(args: &[String]) {
    let mut to_binary = false;
    let mut layout = JsonLayout::Pretty;
    let mut index = 0;
    while index < args.len() {
        match args[index].as_str() {
            "--json" => to_binary = false,
            "--compact" => layout = JsonLayout::Compact,
            "--format" => {
                index += 1;
                to_binary = match args.get(index).map(String::as_str) {
                    Some("json") => false,
                    Some("cbor") => true,
                    _ => crate::input::usage_error("convert", "--format expects json or cbor"),
                };
            }
            other => {
                crate::input::usage_error("convert", &format!("unknown convert option: {other}"))
            }
        }
        index += 1;
    }
    if to_binary {
        refuse_binary_terminal("convert");
    }
    let input = crate::input::open_command_input().unwrap_or_else(|error| {
        eprintln!("{error}");
        std::process::exit(2);
    });
    let mut input = BufReader::new(input);
    let first = match input.fill_buf() {
        Ok(buffer) => buffer.first().copied(),
        Err(error) => {
            eprintln!("failed to read the input: {error}");
            std::process::exit(2);
        }
    };
    let limits = ExactBinaryLimits::default();
    let out = crate::row_output::stdout_writer();
    if first == Some(CONTAINER_FIRST_BYTE) {
        let reader =
            ExactBinaryReader::new(input, limits).unwrap_or_else(|e| exit_on_binary_error(e));
        if to_binary {
            copy_container(reader, out);
        } else if let Err(error) = write_exact_binary_as_json(reader, out, layout) {
            exit_on_binary_error(error);
        }
        return;
    }
    let mut text = Vec::new();
    if let Err(error) = input.take(MAX_JSON_INPUT_BYTES + 1).read_to_end(&mut text) {
        eprintln!("failed to read the input: {error}");
        std::process::exit(2);
    }
    if text.len() as u64 > MAX_JSON_INPUT_BYTES {
        eprintln!("JSON input exceeds the {MAX_JSON_INPUT_BYTES}-byte limit of convert");
        std::process::exit(2);
    }
    let document: serde_json::Value = serde_json::from_slice(&text).unwrap_or_else(|error| {
        eprintln!("input is neither an exact binary container nor JSON: {error}");
        std::process::exit(2);
    });
    drop(text);
    if to_binary {
        if let Err(error) = json_document_to_exact_binary(&document, out, limits) {
            exit_on_binary_error(error);
        }
        return;
    }
    // JSON to JSON: validate through the container and write the canonical layout.
    let (bytes, _) = json_document_to_exact_binary(&document, Vec::new(), limits)
        .unwrap_or_else(|error| exit_on_binary_error(error));
    let reader = ExactBinaryReader::new(bytes.as_slice(), limits)
        .unwrap_or_else(|error| exit_on_binary_error(error));
    if let Err(error) = write_exact_binary_as_json(reader, out, layout) {
        exit_on_binary_error(error);
    }
}

/// Re-encode a verified container record by record (canonical input comes
/// out byte for byte).
fn copy_container<R: Read>(mut reader: ExactBinaryReader<R>, out: impl std::io::Write) {
    let mut writer = ExactBinaryWriter::new(out, &reader.header().clone())
        .unwrap_or_else(|error| exit_on_binary_error(error));
    loop {
        match reader.read_value() {
            Ok(Some(record)) => {
                if let Err(error) = writer.write_value(&record) {
                    exit_on_binary_error(error);
                }
            }
            Ok(None) => break,
            Err(error) => exit_on_binary_error(error),
        }
    }
    if let Err(error) = writer.finish() {
        exit_on_binary_error(error);
    }
}
