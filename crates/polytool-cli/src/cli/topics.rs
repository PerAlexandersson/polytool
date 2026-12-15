//! `polytool help <topic>` pages: concepts shared by many commands.
//!
//! The `exit-codes` and `compatibility` pages end with tables generated from
//! the command specification, so they cannot drift from the commands.

use crate::cli::spec::{TopicSpec, EXIT_ANSWERED};
use crate::commands::COMMANDS;

pub(crate) const TOPICS: &[TopicSpec] = &[
    TopicSpec {
        name: "getting-started",
        title: "A five-minute tour of polytool",
        body: GETTING_STARTED,
    },
    TopicSpec {
        name: "input",
        title: "Input formats: polynomials, rationals, JSON, --input",
        body: INPUT,
    },
    TopicSpec {
        name: "coefficient-order",
        title: "Coefficient order: ascending, and the three exceptions",
        body: COEFFICIENT_ORDER,
    },
    TopicSpec {
        name: "indexing",
        title: "Indices: index, --first-index and --from-index",
        body: INDEXING,
    },
    TopicSpec {
        name: "output-formats",
        title: "Output: --format, --json, --compact, stdout and stderr",
        body: OUTPUT_FORMATS,
    },
    TopicSpec {
        name: "json-schemas",
        title: "JSON schema identifiers and their versioning policy",
        body: JSON_SCHEMAS,
    },
    TopicSpec {
        name: "exit-codes",
        title: "Exit statuses of every command",
        body: EXIT_CODES,
    },
    TopicSpec {
        name: "budgets",
        title: "Search budgets and what happens when one is exhausted",
        body: BUDGETS,
    },
    TopicSpec {
        name: "recurrence-json",
        title: "The polytool.recurrence.v1 record, wrappers and menus",
        body: RECURRENCE_JSON,
    },
    TopicSpec {
        name: "compatibility",
        title: "Renamed commands and flags, and their deprecated spellings",
        body: COMPATIBILITY,
    },
];

pub(crate) fn find(name: &str) -> Option<&'static TopicSpec> {
    TOPICS.iter().find(|topic| topic.name == name)
}

pub(crate) fn render(topic: &TopicSpec) -> String {
    let mut text = format!(
        "{}\n\n{}\n",
        topic.title,
        crate::cli::wrap_paragraphs(topic.body.trim_end())
    );
    match topic.name {
        "exit-codes" => text.push_str(&exit_code_table()),
        "compatibility" => text.push_str(&deprecated_spelling_table()),
        "json-schemas" => {
            text.push_str(&json_schema_table());
            text.push_str(&format!(
                "\n{}\n",
                crate::cli::wrap_paragraphs(JSON_SCHEMAS_NOTES)
            ));
        }
        _ => {}
    }
    text
}

fn exit_code_table() -> String {
    let mut text = String::from("\nPer command:\n");
    for command in COMMANDS
        .iter()
        .filter(|command| command.superseded_by.is_none())
    {
        let mut pages = vec![(command.name.to_string(), command)];
        for sub in command.subcommands {
            pages.push((format!("{} {}", command.name, sub.name), sub));
        }
        for (name, spec) in pages {
            let codes = if spec.exit_codes.is_empty() {
                EXIT_ANSWERED
            } else {
                spec.exit_codes
            };
            let codes: Vec<String> = codes
                .iter()
                .map(|(code, meaning)| format!("{code} {meaning}"))
                .collect();
            text.push_str(&format!("  {name}\n      {}\n", codes.join("\n      ")));
        }
    }
    text
}

fn deprecated_spelling_table() -> String {
    let mut text = String::from("\nDeprecated spellings (old -> new):\n");
    for command in COMMANDS {
        if let Some(replacement) = command.superseded_by {
            text.push_str(&format!("  {} -> {replacement}\n", command.name));
            continue;
        }
        let mut pages = vec![(command.name.to_string(), command)];
        for sub in command.subcommands {
            pages.push((format!("{} {}", command.name, sub.name), sub));
        }
        for (name, spec) in pages {
            for alias in spec.deprecated_aliases {
                text.push_str(&format!("  {alias} -> {name}\n"));
            }
            let mut flags: Vec<String> = Vec::new();
            for (flag, _) in spec.all_flags() {
                for old in flag.deprecated {
                    flags.push(format!("--{old} -> --{}", flag.name));
                }
            }
            if !flags.is_empty() {
                text.push_str(&format!("  {name}:\n"));
                for line in flags {
                    text.push_str(&format!("      {line}\n"));
                }
            }
        }
    }
    text
}

const GETTING_STARTED: &str = "\
Every command reads its input from stdin (or from --input FILE) and writes its \
answer to stdout; progress notes, warnings and errors go to stderr. Polynomials \
are dense coefficient lists in ascending degree order, one per line.

Generate a family, check it, and look for a recurrence:
  polytool sequence eulerian 8 --format rows > eulerian.txt
  polytool real-rooted --input eulerian.txt
  polytool properties --json < eulerian.txt
  polytool family-check --require-real-rooted --require-weak-interlacing < eulerian.txt
  polytool recurrence find --json < eulerian.txt > recurrence.json
  polytool recurrence generate --recurrence recurrence.json --count 10

Work with the bundled OEIS families:
  polytool oeis list
  polytool oeis info A008292
  polytool oeis generate A008292 --count 8 --format rows | polytool interlacing

Pipe JSON between commands: --json (or --format json) gives a stable, versioned \
JSON report (see `polytool help json-schemas`); exact integers are JSON strings.

Next steps: `polytool help <command>` for any command, `polytool help input`, \
`polytool help indexing` and `polytool help exit-codes`.";

const INPUT: &str = "\
Polynomial input (most commands): one polynomial per line on stdin, or in the \
file named by --input FILE (`--input -` is stdin).
  1, 3, 2              dense coefficients a_0, a_1, ..., a_d (ascending)
  [1, 3, 2]            brackets ([], {}, ()) are allowed
  1 3 2                whitespace-separated coefficients
  1 + 3t + 2t^2        expanded notation (integer-coefficient commands)
  # a comment          blank lines and lines starting with # are skipped

Coefficients are arbitrary-size integers. Commands that read rational \
coefficient lists (recurrence, bernstein-expansion, ehrhart-to-hstar) also \
accept exact rationals such as 3/7, but not expanded notation.

Errors name the physical input line (`line 5: coefficient 2: ...`), while \
reported indices count only polynomial lines. The input is limited to 16 MiB \
and a polynomial to the library's coefficient limit.

JSON input: root-enclosures, recurrence transform, recurrence implicit, \
recurrence search-representations, bicyclic-sieving and `recurrence --space` \
read one JSON document; their help pages list the request fields. Commands \
that consume a recurrence take --recurrence FILE (or `-` for stdin), which may \
be a polytool.recurrence.v1 record, a theorem wrapper or a representation menu \
(see `polytool help recurrence-json`).";

const COEFFICIENT_ORDER: &str = "\
Coefficient lists are in ascending degree order everywhere: entry i is the \
coefficient of t^i, so `1, 3, 2` is 1 + 3t + 2t^2. JSON reports use the same \
order. The exceptions are explicit in their names:

  enumerate-real-rooted --leading-coefficients-descending A0,A1,...
      gives the leading coefficients first (descending); its output is ascending.
  recurrence generate --descending
      prints each generated row highest degree first.
  bkw-scout --symbol '1; -x; 1'
      lists the coefficients of z^0, z^1, ... (ascending in z); each is a
      polynomial in x.

  bkw certify --recurrence recurrence.json --json
      uses ascending rational coefficient rows in the seeded recurrence JSON.

Triangles (oeis generate --format triangle, b-files) list row n, then row n+1, \
each row in ascending order.";

const INDEXING: &str = "\
An index is the position of a polynomial P_n in a sequence; a row is a row of a \
triangle or table. Two options set indices, with different meanings:

  --first-index K   labels the first input row: it is P_K. Defaults differ by
                    command and are shown in each help page: recurrence
                    numbers the retained rows from 1 (rows dropped by
                    --skip-prefix still count when --first-index is given),
                    cyclic-sieving-sequence starts at 0, brenti-recognize,
                    pf-network and left-production use 1 (P_0 = 1 implicit).
  --from-index K    selects where the output starts (recurrence generate,
                    oeis generate); earlier indices are computed but not shown.

Reports: a zero-based `index` is a position in the input list (real-rooted, \
properties, ... JSON items); `first_index` is the sequence index of the first \
polynomial (recurrence JSON, transform schedules, root-enclosures). OEIS row \
JSON carries both `first_row` (old name) and `first_index` with equal values.";

const OUTPUT_FORMATS: &str = "\
Every command with structured output accepts --format FORMAT and the shorthand \
--json (= --format json); `polytool help <command>` lists its formats and the \
default. Text output is for reading; JSON output is for scripts and is \
versioned (see `polytool help json-schemas`).

JSON-only commands (root-enclosures, recurrence transform, recurrence implicit, \
recurrence search-representations, recurrence --space/--verify-space) print \
pretty JSON by default and accept --compact for one line; --json is accepted \
there as a no-op.

Exact values: integers and rationals that can exceed 2^53 are JSON strings \
(\"12345678901234567890\", \"3/7\"); small counts and indices are numbers.

Exact binary: oeis generate and recurrence generate also accept --format cbor, \
a deterministic CBOR sequence (a header, one record per row with native big \
integers, and a trailer with the row count and a SHA-256). `polytool convert` \
turns their JSON documents (and other float-free JSON) into such containers and \
back, byte for byte; the format is specified in doc/binary-format.md.

Rows commands stream: oeis generate and recurrence generate write each row as it \
is generated (except --format bfile), so an error in a late row leaves the \
earlier rows on stdout before status 2; a container then has no trailer.

Streams: the answer goes to stdout; progress notes, deprecation warnings and \
errors go to stderr, so `polytool ... --json | jq` stays valid. A closed pipe \
(`polytool ... | head`) ends the program quietly with status 141.";

const JSON_SCHEMAS: &str = "\
Machine-readable reports carry a `schema` key `polytool.<name>.v<N>`. Within a \
version, keys are only added, never removed or renamed; a renamed key keeps \
being emitted under its old name next to the new one. A breaking change bumps \
the version. Simple per-polynomial reports (real-rooted, interlacing, \
properties, gamma-expansion, ...) have the shape {\"items\": [...]} without a \
schema key.

`polytool verify` replays every report marked `replay` below, dispatching on its \
schema; the MCP tool verify_report and the web page replay those marked `MCP, web` \
through the same registry. The --verify switches of the producing commands are \
aliases of `polytool verify`.";

const JSON_SCHEMAS_NOTES: &str = "\
Nested certificates (polytool.recurrence-real-rootedness-theorem.v1, \
polytool.toeplitz-region-certificate.v1, polytool.image_recurrence.v1 and the \
polytool.recurrence-*-lift(s).v1 lift reports) are replayed with the report that \
contains them. polytool.recurrence-rows.v1 (recurrence generate --json) is named \
only in exact binary containers; the JSON has no schema key.

Exact binary containers (--format cbor, convert) have the format name \
polytool.exact-binary with an integer format_version (1) in their header, which \
also names the schema of the JSON document they mirror.

In polytool.bkw-certification.v1, the circle criterion gives result proved with
empty conditional_on. Its circle.provenance is exactly:
  circle criterion for Hessenberg Toeplitz symbols due to Per Alexandersson and sqrt-of-2, building on Shapiro–Štampach (arXiv:1702.00741)
A real limit spectrum alone gives inconclusive: it does not imply
real-rootedness of every row. conditional_on is reserved and always empty.";

/// The schema table of `help json-schemas`, from the replay registry.
fn json_schema_table() -> String {
    let mut text = String::from("\n");
    for entry in polytool_json::replay::REPORT_SCHEMAS {
        let mut producers = Vec::new();
        if let Some(command) = entry.command {
            producers.push(command.to_string());
        }
        if let Some(tool) = entry.tool {
            producers.push(format!("MCP {tool}"));
        }
        match entry.replay {
            Some(replay) if replay.service => producers.push("replay: CLI, MCP, web".into()),
            Some(_) => producers.push("replay: CLI".into()),
            None => {}
        }
        text.push_str(&format!(
            "  {}\n      {}\n",
            entry.schema,
            producers.join("; ")
        ));
    }
    text
}

const EXIT_CODES: &str = "\
General rule:
  0  answered, or proved (a replayed certificate is valid)
  1  a negative answer or not proved, only for commands whose purpose is a
     verdict (recurrence prove, bkw certify, family-check with --require-*,
     certificate commands such as tnn-network); commands that report a batch
     of answers (real-rooted, properties, interlacing) or a search result
     (recurrence find) exit 0 with a negative answer
  2  usage error or invalid input (also a failed replay); stdout stays empty
  3  inconclusive: a search budget was exhausted before a decision (the
     partial report is still printed)
  101 internal error (a failed self-check or a panic; please report it)
  141 stdout was closed early (broken pipe)";

const BUDGETS: &str = "\
Searches are bounded by deterministic budgets: the same budget gives the same \
answer on every machine (time limits are only used by `oeis evidence`).

  --max-candidates N        recurrence, oeis add, recurrence veronese-lifts:
                            candidate configurations inspected
  --max-work N              recurrence: deterministic work units (solve sizes)
  --max-search-nodes N      brenti-recognize, pf-network: search-tree nodes
  --max-integer-search-nodes N  brenti-recognize, pf-network: integer search
                            per column (old spelling --max-integer-nodes)
  --max-results, --max-search-nodes, --max-coefficient-bits
                            enumerate-real-rooted
  --max-iterations N        bkw-scout: Durand--Kerner iterations
  --max-start-delay N       recurrence prove
  --max-representation-candidates N  recurrence prove: finder configurations
                            per alternative-representation pass
  --max-lift-candidates N   recurrence prove: catalog families certified by
                            the catalog-lift stage
  --max-affine-coordinates N  recurrence prove: coordinates x = a u + b tried
                            by the affine-coordinate stage
  --per-entry-timeout-seconds S  oeis evidence (wall clock)
  limits {...}              JSON requests of recurrence --space,
                            recurrence search-representations, recurrence implicit

When a budget is exhausted the answer is never a negative: the report says so \
(`budget_exhausted`, `inconclusive`, `incomplete_budget`, `resource_limit`). \
recurrence, recurrence --representations, recurrence --space, brenti-recognize \
and pf-network then exit with status 3; enumerate-real-rooted exits 0 with status \
resource_limit and an initial segment of the sorted list. Each command's help \
page lists its exit statuses.";

const RECURRENCE_JSON: &str = "\
`polytool recurrence find --json` prints a polytool.recurrence.v1 record:
  schema                 \"polytool.recurrence.v1\"
  first_index            index n of the first initial polynomial
  initial_polynomials    seed rows (ascending coefficient strings)
  recurrence.terms       one term per (offset, derivative order, sign) with an
                         exact coefficient polynomial in t and n
  search                 options and diagnostics of the search that found it

Commands that consume a recurrence (recurrence generate, recurrence degree, \
recurrence prove, recurrence theorems, recurrence veronese-lifts) take \
--recurrence FILE or --recurrence - (stdin) and also accept two wrappers: a \
polytool.recurrence-theorems.v1 report (its recurrence_json is used) and a \
polytool.recurrence-representations.v1 menu, from which --candidate N \
(zero-based) selects one entry; a menu with several entries requires \
--candidate. Extracting a recurrence from a report does not verify the \
report's claims.

With --lean-name NAME the record also has lean (a definition NAME : \u{2115} \u{2192} \
\u{211d}[X]) or lean_reason. Lean output supports every left-hand factor that is not \
identically zero in t at an index of the recursive case. A factor f(n) is \
divided inside C. A factor that depends on t is written f(n) q(n, t), and the \
recursive case is a quotient (...) / q in \u{211d}[X]. That quotient is Euclidean \
division: q divides the sum on the supplied rows, which is checked, and a \
proof has to show it for all n. Searching with \
--max-denominator-variable-degree 0 admits only factors f(n), and may find \
another rule, often with derivatives.

A record fitted to rows is a candidate: it reproduces the rows it was fitted \
and verified on, which is evidence, not a proof for all n.";

const COMPATIBILITY: &str = "\
Old spellings keep working. Each use prints one warning on stderr (stdout is \
unchanged); set POLYTOOL_DEPRECATION_WARNINGS=0 to silence the warnings. The \
spellings used by published scripts (the recurrence search flags, --rows, \
--first-row, --start-row, --offset and the recurrence-* commands) are frozen: \
they will not be removed in the 0.x series.

Naming rules: names are spelled out; `index` is a position in a sequence and \
`row` a row of a triangle; --first-index labels the first input row and \
--from-index selects where output starts; --count is the number of rows or \
polynomials to produce; options that widen a search start with --try-; limits \
start with --max-. A renamed JSON key is emitted under both names, and the MCP \
server accepts both request field names.";
