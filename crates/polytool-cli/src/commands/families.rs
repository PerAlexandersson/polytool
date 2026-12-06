//! Specifications for the curated family catalog.
use crate::cli::spec::{option, positional, switch, CommandSpec, OutputKind, COMMAND};
pub(super) const LIST: CommandSpec = CommandSpec {
    name: "list",
    summary: "List bundled OEIS and PT-F families in ID order",
    flags: &[
        option("query", "TEXT", "Case-insensitive ID/title substring"),
        option(
            "generator-status",
            "STATUS",
            "Filter generator validation: validated, verified or experimental",
        ),
        option(
            "proof-status",
            "STATUS",
            "Filter the real-rootedness attestation",
        ),
        option("layout", "LAYOUT", "Table keyword: tabl or tabf"),
        option(
            "fields",
            "KEYS",
            "Comma-separated summary fields, or * for all",
        ),
        option("limit", "N", "Maximum matching entries to return"),
        option("offset", "N", "Skip this many matching entries"),
    ],
    output: OutputKind::JsonSwitch,
    examples: &["polytool families list --proof-status theorem_proved --json"],
    ..COMMAND
};
pub(super) const SHOW: CommandSpec = CommandSpec {
    name: "show",
    summary: "Show family metadata, proof references and defining recurrence",
    positionals: &[positional("ID", "A###### or PT-F####")],
    flags: &[switch(
        "include-code",
        "Include Python, Sage and Mathematica code",
    )],
    output: OutputKind::JsonOnly,
    examples: &["polytool families show PT-F0001"],
    ..COMMAND
};
pub(super) const GENERATE: CommandSpec = CommandSpec {
    name: "generate",
    summary: "Generate complete exact coefficient rows for a bundled family",
    positionals: &[positional("ID", "A###### or PT-F####")],
    flags: &[
        option("count", "N", "Number of complete rows").default("8").deprecated(&["rows"]),
        option("from-index", "K", "First displayed row (default: catalog start)").integer().deprecated(&["start-row"]),
        option("max-terms", "N", "B-file cap, in whole rows"),
        switch("include-experimental", "Permit experimental generators"),
    ],
    output: OutputKind::Formats {
        values: &["polynomial", "rows", "text", "terms", "triangle", "json", "jsonl", "rows-json", "csv", "bfile", "cbor"],
        default: "polynomial",
    },
    details: "JSON rows have n, polynomial and complete coefficients (including trailing zeros). \
        The rows-json format streams coefficient arrays for binary interchange with cbor. \
        Strict bfile needs a verified OEIS prefix. PT-F exponential rows support ranks through 1000.",
    examples: &["polytool families generate PT-F0001 --count 9 --format rows", "polytool families generate A008292 --from-index 3 --count 2 --json"],
    ..COMMAND
};
const EXPORT: CommandSpec = CommandSpec {
    name: "export-oeis", summary: "Print copyable OEIS draft blocks and a proposal TOML skeleton",
    description: "Generate a conservative 240-byte data prefix in at most three 80-byte OEIS lines, plus a b-file bounded to 10,000 terms and 1 MiB. Review authors, search date, keywords and generator adapter in the proposal skeleton. This command does not submit anything.",
    positionals: &[positional("ID","A###### or PT-F####")],
    flags: &[option("count","N","Number of complete rows to generate, 1..512").default("12"), option("bfile","FILE","Write b-file here (create new file; never overwrite)")],
    output: OutputKind::JsonSwitch,
    examples: &["polytool families export-oeis PT-F0001 --count 40 --bfile packing.txt", "polytool families export-oeis PT-F0002 --json"], ..COMMAND
};
const VALIDATE: CommandSpec = CommandSpec {
    name: "validate",
    summary: "Validate all bundled sidecars, references and reproduced rows",
    flags: &[option(
        "lean-export",
        "FILE",
        "Optional public proof-owner JSON declaration list at pinned commits",
    )],
    output: OutputKind::JsonSwitch,
    examples: &["polytool families validate --json"],
    ..COMMAND
};
pub(crate) const FAMILIES: CommandSpec = CommandSpec {
    name:"families", group:"OEIS families", summary:"Curated sequence families, proof attestations and OEIS submission drafts",
    description:"One overview of bundled OEIS families and curated submission-bound families. Canonical OEIS generators/statuses are inherited, with curated JSON metadata and non-OEIS exp-rows or recurrence generators. This catalog is separate from an automated discovery census.",
    examples: &["polytool families list --query packing", "polytool families generate PT-F0001 --count 9", "polytool families export-oeis PT-F0002 --json"],
    subcommands:&[LIST,SHOW,GENERATE,EXPORT,VALIDATE], run:Some(crate::families::cmd_families),
    see_also:&["oeis","exp-rows"], ..COMMAND
};
