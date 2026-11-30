//! Specification of `polytool convert` (JSON and exact binary containers).
use crate::cli::spec::{switch, CommandSpec, InputKind, OutputKind, COMMAND};

pub(crate) const CONVERT: CommandSpec = CommandSpec {
    name: "convert",
    group: "Data exchange",
    summary: "Convert rows documents and reports between JSON and exact binary (CBOR)",
    usage: &[
        "convert --format cbor [--input <FILE|->] > rows.cbor",
        "convert [--format json] [--compact] [--input <FILE|->]",
    ],
    description: r#"Convert between JSON documents and exact binary containers: deterministic CBOR
sequences (RFC 8742) of a header, one record per row (or one report) and a
trailer with the record count and a SHA-256 of the preceding bytes. Exact
integers are native CBOR integers (bignums above 64 bits), so stock CBOR
readers get big integers without decimal parsing. The input format is
detected: a container starts with byte 0xa6, anything else is read as JSON.

Rows documents of `oeis generate --format json` (schema polytool.oeis-rows.v1)
and `recurrence-generate --format json` (polytool.recurrence-rows.v1) become
rows containers; any other JSON without floating-point numbers becomes a report
container (numbers as integers, strings as text). Converting back writes the
same JSON byte for byte when its object keys are sorted, as in every polytool
rows document: `polytool convert --format cbor | polytool convert` is the
identity on them.

--format json (the default) writes indented JSON (--compact: one line);
JSON input is re-validated and rewritten. --format cbor writes a container and
refuses a terminal; container input is verified and re-encoded."#,
    input: InputKind::Text,
    output: OutputKind::Formats {
        values: &["json", "cbor"],
        default: "json",
    },
    flags: &[switch(
        "compact",
        "Write JSON on one line (default: indented like the rows commands)",
    )],
    details: r#"Limits: JSON input up to 256 MiB (parsed in memory); container input is streamed,
with nesting depth 128, integers up to 2^26 bits and items up to 1 GiB. Rows
are written as they are read; a container whose trailer is missing or does not
match fails with status 2 after the rows before the failure. The format is
specified in doc/binary-format.md."#,
    examples: &[
        "polytool oeis generate A008292 --count 100 --format json | polytool convert --format cbor > a008292.cbor",
        "polytool convert --input a008292.cbor",
        "polytool recurrence-generate --recurrence rec.json --count 50 --format cbor | polytool convert --compact",
    ],
    exit_codes: &[
        (0, "converted"),
        (
            2,
            "unreadable or invalid input, unsupported JSON (floats), a truncated or corrupt container, or binary output to a terminal",
        ),
    ],
    see_also: &[
        "oeis generate",
        "recurrence-generate",
        "topic:output-formats",
    ],
    run: Some(crate::convert::cmd_convert),
    ..COMMAND
};
