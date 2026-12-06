//! The clap-driven CLI contract: help pages and topics, `help --json`,
//! did-you-mean errors, universal options (`--flag=value`, `--json`/`--format`,
//! `--input`) and the old-versus-new spelling table (identical stdout, a
//! deprecation warning on stderr for the old spelling only).

use crate::common::{run_polytool_snapshot_with_deadline as run, snapshot_inputs as inputs};
use serde_json::Value;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use crate::common::{stderr, stdout};

fn input(name: &str) -> String {
    std::fs::read_to_string(inputs().join(name)).unwrap()
}

fn index() -> Value {
    let output = run(&["help", "--json"], "");
    assert!(output.status.success());
    serde_json::from_slice(&output.stdout).unwrap()
}

/// Every command and subcommand path in the index.
fn command_paths(index: &Value) -> Vec<(Vec<String>, Value)> {
    let mut paths = Vec::new();
    for command in index["commands"].as_array().unwrap() {
        let name = command["name"].as_str().unwrap().to_string();
        paths.push((vec![name.clone()], command.clone()));
        for sub in command["subcommands"].as_array().unwrap() {
            let sub_name = sub["name"].as_str().unwrap().to_string();
            paths.push((vec![name.clone(), sub_name], sub.clone()));
        }
    }
    paths
}

#[test]
fn every_page_has_usage_examples_and_exit_status() {
    let index = index();
    for (path, spec) in command_paths(&index) {
        let words: Vec<&str> = path.iter().map(String::as_str).collect();
        let page = stdout(&run(&[&words[..], &["--help"]].concat(), ""));
        for section in ["Usage:", "Examples:", "Exit status:"] {
            assert!(page.contains(section), "{path:?} lacks {section}\n{page}");
        }
        assert!(!spec["examples"].as_array().unwrap().is_empty(), "{path:?}");
        let via_help = run(&[&["help"][..], &words[..]].concat(), "");
        assert!(via_help.status.success(), "{path:?}");
        assert_eq!(stdout(&via_help), page, "{path:?}");
        assert_eq!(stdout(&run(&[&words[..], &["-h"]].concat(), "")), page);
    }
}

#[test]
fn topics_are_listed_and_non_empty() {
    let index = index();
    let top = stdout(&run(&["--help"], ""));
    let topics = index["topics"].as_array().unwrap();
    for name in [
        "getting-started",
        "input",
        "coefficient-order",
        "indexing",
        "output-formats",
        "json-schemas",
        "exit-codes",
        "budgets",
        "recurrence-json",
        "compatibility",
    ] {
        assert!(topics.iter().any(|topic| topic["name"] == name), "{name}");
        assert!(top.contains(name), "{name} missing from the overview");
        let output = run(&["help", name], "");
        assert!(output.status.success(), "{name}");
        assert!(stdout(&output).lines().count() > 5, "{name}");
    }
    let compatibility = stdout(&run(&["help", "compatibility"], ""));
    assert!(compatibility.contains("--max-rec-len -> --max-recurrence-length"));
    assert!(compatibility.contains("--rows -> --count"));
    let exit_codes = stdout(&run(&["help", "exit-codes"], ""));
    assert!(exit_codes.contains("family-check"));
}

#[test]
fn help_json_lists_flags_aliases_and_topics() {
    let index = index();
    assert_eq!(index["schema"], "polytool.commands.v1");
    let recurrence = index["commands"]
        .as_array()
        .unwrap()
        .iter()
        .find(|command| command["name"] == "recurrence")
        .unwrap();
    let find = recurrence["subcommands"]
        .as_array()
        .unwrap()
        .iter()
        .find(|command| command["name"] == "find")
        .unwrap();
    let flags = find["flags"].as_array().unwrap();
    let flag = flags
        .iter()
        .find(|flag| flag["name"] == "max-recurrence-length")
        .unwrap();
    assert_eq!(flag["deprecated_aliases"][0], "--max-rec-len");
    assert_eq!(flag["default"], "5");
    assert!(flags.iter().any(|flag| flag["name"] == "json"));
    let gamma = index["commands"]
        .as_array()
        .unwrap()
        .iter()
        .find(|command| command["name"] == "gamma-expansion")
        .unwrap();
    assert_eq!(gamma["aliases"][0], "gamma");
}

#[test]
fn usage_errors_point_to_help_and_suggest_corrections() {
    for (args, expected) in [
        (vec!["real-rooted", "--jsn"], "--json"),
        (vec!["recurrence", "--max-idx"], "--max-index-degree"),
        (vec!["real-roote"], "real-rooted"),
        (vec!["recurrence", "generat"], "generate"),
        (vec!["real-rooted", "--format", "latex"], "possible values"),
    ] {
        let output = run(&args, "");
        assert_eq!(output.status.code(), Some(2), "{args:?}");
        assert!(output.stdout.is_empty(), "{args:?}");
        let message = stderr(&output);
        assert!(message.contains(expected), "{args:?}: {message}");
        assert!(
            message
                .trim_end()
                .lines()
                .last()
                .unwrap()
                .starts_with("Run `polytool"),
            "{args:?}: {message}"
        );
    }
    let output = run(&["help", "recurence"], "");
    assert_eq!(output.status.code(), Some(2));
    assert!(stderr(&output).contains("polytool help recurrence"));
    let output = run(&["help", "oeis", "generat"], "");
    assert_eq!(output.status.code(), Some(2));
    assert!(stderr(&output).contains("polytool help oeis generate"));

    let output = run(&[], "");
    assert_eq!(output.status.code(), Some(1));
    assert!(output.stdout.is_empty());
    assert!(stderr(&output).contains("Start here"));
}

#[test]
fn positional_values_starting_with_two_dashes_stay_positional() {
    // `--t` is the expression -(-t); after `--` it is a positional value, never an option.
    let output = run(&["stability", "--", "--t"], "");
    assert_eq!(output.status.code(), Some(0), "{}", stderr(&output));
    assert!(stdout(&output).starts_with("0: degree=1 "));
    // The positional is analysed, not standard input (a degree-2 row).
    let output = run(&["stability", "--", "--region"], "1,0,1\n");
    assert_eq!(output.status.code(), Some(0), "{}", stderr(&output));
    assert!(stdout(&output).starts_with("0: degree=1 "));
    for (args, expected) in [
        (vec!["sequence", "--", "--x", "3"], "unknown sequence: --x"),
        (
            vec!["oeis", "info", "--", "--bogus"],
            "unknown bundled family: --BOGUS",
        ),
        (
            vec!["oeis", "info", "--", "--json"],
            "unknown bundled family: --JSON",
        ),
        (
            vec!["families", "show", "--", "--x"],
            "unknown bundled family: --X",
        ),
    ] {
        let output = run(&args, "");
        assert_eq!(output.status.code(), Some(2), "{args:?}");
        assert!(
            stderr(&output).contains(expected),
            "{args:?}: {}",
            stderr(&output)
        );
    }
}

#[test]
fn extreme_numeric_values_are_usage_errors_or_answers() {
    let largest = u64::MAX.to_string();
    for (args, input, expected) in [
        (
            vec!["bernstein-expansion", "--degree", largest.as_str()],
            "1,2,1\n",
            "expected a value at most 100000",
        ),
        (
            vec![
                "enumerate-real-rooted",
                "--degree",
                largest.as_str(),
                "--leading-coefficients-descending",
                "1,0,-3",
            ],
            "",
            "expected a value at most 100000",
        ),
        (
            vec!["bernstein-expansion", "--degree", "100001"],
            "1,2,1\n",
            "expected a value at most 100000",
        ),
        (
            vec!["stapledon", largest.as_str()],
            "1,4,1\n",
            "the degree bound must be at most 100000",
        ),
        (
            vec!["stapledon", "100001"],
            "1,4,1\n",
            "the degree bound must be at most 100000",
        ),
    ] {
        let output = run(&args, input);
        assert_eq!(
            output.status.code(),
            Some(2),
            "{args:?}: {}",
            stderr(&output)
        );
        assert!(
            stderr(&output).contains(expected),
            "{args:?}: {}",
            stderr(&output)
        );
    }
    // Search margins have no bound: an unreachable margin finds nothing, and
    // so many extra rows fit on every row but the held-out ones.
    let geometric = "1\n2\n4\n8\n16\n32\n";
    let output = run(
        &["recurrence", "find", "--fit-extra-rows", largest.as_str()],
        geometric,
    );
    assert_eq!(output.status.code(), Some(0), "{}", stderr(&output));
    assert!(stdout(&output).starts_with("P(n) = 2 P(n-1)"));
    for extra in [&[][..], &["--no-held-out-rows"][..]] {
        let mut args = vec![
            "recurrence",
            "find",
            "--min-equation-margin",
            largest.as_str(),
        ];
        args.extend_from_slice(extra);
        let output = run(&args, geometric);
        assert_eq!(
            output.status.code(),
            Some(0),
            "{args:?}: {}",
            stderr(&output)
        );
        assert!(stderr(&output).contains("No recurrence found"), "{args:?}");
    }
    let index = index();
    let degree = index["commands"]
        .as_array()
        .unwrap()
        .iter()
        .find(|command| command["name"] == "bernstein-expansion")
        .unwrap()["flags"]
        .as_array()
        .unwrap()
        .iter()
        .find(|flag| flag["name"] == "degree")
        .unwrap()
        .clone();
    assert_eq!(degree["maximum"], 100000);
}

#[test]
fn completion_covers_subcommands_flags_and_topics() {
    for shell in ["bash", "zsh", "fish"] {
        let script = stdout(&run(&["completions", shell], ""));
        for word in ["real-rooted", "generate", "max-recurrence-length"] {
            assert!(script.contains(word), "{shell}: {word}");
        }
        if shell != "fish" {
            assert!(script.contains("getting-started"), "{shell}: topics");
        }
    }
}

/// Values for flags and positionals when probing that every documented
/// option is accepted by its handler.
fn probe_args(path: &[String], spec: &Value) -> Vec<Vec<String>> {
    let mut base: Vec<String> = path.to_vec();
    for positional in spec["positionals"].as_array().unwrap() {
        if positional["required"] == true {
            let value = match positional["name"].as_str().unwrap() {
                "NAME" => "eulerian",
                "SHELL" => "bash",
                name if name.contains("A-NUMBER") || name == "ID" => "A008292",
                _ => "3",
            };
            base.push(value.to_string());
        }
    }
    let mut runs = Vec::new();
    for flag in spec["flags"].as_array().unwrap() {
        // A generic filename would persist in the shared read-only fixtures and
        // change later --input probes. Creation/no-overwrite has its own test.
        if path[0] == "families"
            && path.get(1).is_some_and(|name| name == "export-oeis")
            && flag["long"] == "--bfile"
        {
            continue;
        }
        let mut args = base.clone();
        args.push(flag["long"].as_str().unwrap().to_string());
        let arity = flag["arity"].as_u64().unwrap() as usize;
        let choices = flag["choices"].as_array().unwrap();
        for _ in 0..arity {
            let value = choices
                .first()
                .and_then(Value::as_str)
                .unwrap_or("1")
                .to_string();
            args.push(value);
        }
        runs.push(args);
    }
    runs
}

#[test]
fn every_documented_flag_reaches_its_handler() {
    let index = index();
    for (path, spec) in command_paths(&index) {
        // These maintain catalog files, read external OEIS data or time
        // benchmarks; their flags are covered by their own tests.
        if matches!(path[0].as_str(), "bench")
            || (path[0] == "oeis"
                && matches!(
                    path.get(1).map(String::as_str),
                    Some("add" | "check" | "evidence")
                ))
            || !spec["subcommands"].as_array().unwrap().is_empty()
        {
            continue;
        }
        for args in probe_args(&path, &spec) {
            let words: Vec<&str> = args.iter().map(String::as_str).collect();
            let output = run(&words, "");
            let message = stderr(&output).to_lowercase();
            assert!(
                !message.contains("unexpected argument")
                    && !message.contains("unknown option")
                    && !message.contains(&format!("unknown {} option", path[0])),
                "{words:?} was not accepted: {message}"
            );
        }
    }
}

#[test]
fn universal_options_are_equivalent() {
    let rows = input("mixed-roots.txt");
    let json = stdout(&run(&["real-rooted", "--json"], &rows));
    assert_eq!(
        stdout(&run(&["real-rooted", "--format", "json"], &rows)),
        json
    );
    assert_eq!(stdout(&run(&["real-rooted", "--format=json"], &rows)), json);
    assert_eq!(
        stdout(&run(
            &["real-rooted", "--json", "--input", "mixed-roots.txt"],
            ""
        )),
        json
    );
    assert_eq!(
        stdout(&run(&["real-rooted", "--json", "--input=-"], &rows)),
        json
    );
    let text = stdout(&run(&["real-rooted"], &rows));
    assert_eq!(
        stdout(&run(&["real-rooted", "--json", "--format", "text"], &rows)),
        text
    );
    let euler = input("eulerian.txt");
    let spaced = stdout(&run(
        &["recurrence", "--max-recurrence-length", "2"],
        &euler,
    ));
    assert_eq!(
        stdout(&run(&["recurrence", "--max-recurrence-length=2"], &euler)),
        spaced
    );
    // Values that start with a dash are values, not options.
    let output = run(
        &[
            "bkw-scout",
            "--symbol=1; -x; 1",
            "--grid",
            "5",
            "--top",
            "1",
        ],
        "",
    );
    assert!(output.status.success(), "{}", stderr(&output));
    let missing = run(&["real-rooted", "--input", "no-such-file.txt"], "");
    assert_eq!(missing.status.code(), Some(2));
    assert!(stderr(&missing).contains("no-such-file.txt"));
    // JSON-only commands accept --format json and reject --format text.
    let request = r#"{"polynomials":[["-1","0","1"]]}"#;
    let default = stdout(&run(&["root-enclosures"], request));
    assert_eq!(
        stdout(&run(&["root-enclosures", "--format", "json"], request)),
        default
    );
    assert_eq!(
        run(&["root-enclosures", "--format", "text"], request)
            .status
            .code(),
        Some(2)
    );
}

/// `(old arguments, new arguments, stdin file)`: identical stdout and exit
/// status; the old spelling warns on stderr, the new one does not.
const RENAMES: &[(&[&str], &[&str], &str)] = &[
    (
        &[
            "recurrence",
            "--json",
            "--min-rec-len",
            "1",
            "--max-rec-len",
            "2",
            "--min-var-deg",
            "0",
            "--max-var-deg",
            "2",
            "--min-idx-deg",
            "0",
            "--max-idx-deg",
            "1",
            "--min-diff-deg",
            "0",
            "--max-diff-deg",
            "1",
            "--min-margin",
            "1",
            "--fit-extra-rows",
            "1",
        ],
        &[
            "recurrence",
            "--json",
            "--min-recurrence-length",
            "1",
            "--max-recurrence-length",
            "2",
            "--min-variable-degree",
            "0",
            "--max-variable-degree",
            "2",
            "--min-index-degree",
            "0",
            "--max-index-degree",
            "1",
            "--min-derivative-order",
            "0",
            "--max-derivative-order",
            "1",
            "--min-equation-margin",
            "1",
            "--fit-extra-rows",
            "1",
        ],
        "eulerian.txt",
    ),
    (
        &[
            "recurrence",
            "--json",
            "--max-rec-len",
            "1",
            "--max-var-deg",
            "1",
            "--max-idx-deg",
            "1",
            "--inhomogeneous",
            "--min-inhomo-var-deg",
            "0",
            "--max-inhomo-var-deg",
            "1",
            "--min-inhomo-idx-deg",
            "0",
            "--max-inhomo-idx-deg",
            "1",
            "--alternating-sign",
            "--max-candidates",
            "200",
        ],
        &[
            "recurrence",
            "--json",
            "--max-recurrence-length",
            "1",
            "--max-variable-degree",
            "1",
            "--max-index-degree",
            "1",
            "--try-inhomogeneous",
            "--min-inhomogeneous-variable-degree",
            "0",
            "--max-inhomogeneous-variable-degree",
            "1",
            "--min-inhomogeneous-index-degree",
            "0",
            "--max-inhomogeneous-index-degree",
            "1",
            "--try-alternating-sign",
            "--max-candidates",
            "200",
        ],
        "eulerian.txt",
    ),
    (
        &[
            "recurrence",
            "--json",
            "--max-rec-len",
            "1",
            "--denominator",
            "--max-denom-var-deg",
            "1",
            "--max-denom-idx-deg",
            "1",
            "--no-verify",
            "--max-laurent-x-power",
            "1",
            "--max-candidates",
            "200",
        ],
        &[
            "recurrence",
            "--json",
            "--max-recurrence-length",
            "1",
            "--try-denominator",
            "--max-denominator-variable-degree",
            "1",
            "--max-denominator-index-degree",
            "1",
            "--no-held-out-rows",
            "--max-laurent-power",
            "1",
            "--max-candidates",
            "200",
        ],
        "eulerian.txt",
    ),
    (
        &[
            "recurrence-generate",
            "--recurrence",
            "eulerian-recurrence.json",
            "--rows",
            "5",
        ],
        &[
            "recurrence",
            "generate",
            "--recurrence",
            "eulerian-recurrence.json",
            "--count",
            "5",
        ],
        "",
    ),
    (
        &[
            "recurrence-generate",
            "--recurrence",
            "-",
            "--additional",
            "2",
            "--json",
        ],
        &[
            "recurrence",
            "generate",
            "--recurrence",
            "-",
            "--additional-count",
            "2",
            "--json",
        ],
        "eulerian-recurrence.json",
    ),
    (
        &[
            "recurrence-generate",
            "--recurrence",
            "eulerian-recurrence.json",
            "--rows",
            "6",
            "--format",
            "bfile",
            "--first-row",
            "2",
            "--offset",
            "0",
            "--reversed",
        ],
        &[
            "recurrence",
            "generate",
            "--recurrence",
            "eulerian-recurrence.json",
            "--count",
            "6",
            "--format",
            "bfile",
            "--from-index",
            "2",
            "--first-term-index",
            "0",
            "--descending",
        ],
        "",
    ),
    (
        &[
            "recurrence-degree",
            "--recurrence",
            "eulerian-recurrence.json",
            "--rows",
            "12",
        ],
        &[
            "recurrence",
            "degree",
            "--recurrence",
            "eulerian-recurrence.json",
            "--count",
            "12",
        ],
        "",
    ),
    (
        &[
            "oeis",
            "generate",
            "A008292",
            "--start-row",
            "3",
            "--rows",
            "3",
            "--format",
            "json",
        ],
        &[
            "oeis",
            "generate",
            "A008292",
            "--from-index",
            "3",
            "--count",
            "3",
            "--format",
            "json",
        ],
        "",
    ),
    (
        &["family-check", "--recurrence", "--json"],
        &["family-check", "--find-recurrence", "--json"],
        "eulerian.txt",
    ),
    (
        &[
            "enumerate-real-rooted",
            "--degree",
            "4",
            "--leading-desc",
            "1,0,-6",
        ],
        &[
            "enumerate-real-rooted",
            "--degree",
            "4",
            "--leading-coefficients-descending",
            "1,0,-6",
        ],
        "",
    ),
    (
        &[
            "brenti-recognize",
            "--first-row",
            "1",
            "--max-integer-nodes",
            "1000",
            "--max-span",
            "2",
            "--json",
        ],
        &[
            "brenti-recognize",
            "--first-index",
            "1",
            "--max-integer-search-nodes",
            "1000",
            "--max-target-span",
            "2",
            "--json",
        ],
        "eulerian.txt",
    ),
    (
        &[
            "pf-network",
            "--first-row",
            "1",
            "--max-integer-nodes",
            "1000",
            "--max-length",
            "2",
            "--json",
        ],
        &[
            "pf-network",
            "--first-index",
            "1",
            "--max-integer-search-nodes",
            "1000",
            "--max-step-length",
            "2",
            "--json",
        ],
        "eulerian.txt",
    ),
    (
        &["left-production", "--first-row", "0", "--json"],
        &["left-production", "--first-index", "0", "--json"],
        "eulerian.txt",
    ),
    (
        &[
            "enumerate-real-rooted",
            "--degree",
            "4",
            "--leading-coefficients-descending",
            "1,0,-6",
            "--max-nodes",
            "50",
        ],
        &[
            "enumerate-real-rooted",
            "--degree",
            "4",
            "--leading-coefficients-descending",
            "1,0,-6",
            "--max-search-nodes",
            "50",
        ],
        "",
    ),
    (
        &["bicyclic-sieving", "--order1", "2", "--order2", "2"],
        &[
            "bicyclic-sieving",
            "--q-group-order",
            "2",
            "--t-group-order",
            "2",
        ],
        "bicyclic-identity.txt",
    ),
    (
        &["recurrence", "--latex"],
        &["recurrence", "--format", "latex"],
        "eulerian.txt",
    ),
    (
        &["cyclic-sieving-sequence", "--offsets", "0,1", "--json"],
        &[
            "cyclic-sieving-sequence",
            "--order-offsets",
            "0,1",
            "--json",
        ],
        "eulerian.txt",
    ),
    (
        &[
            "bkw-scout",
            "--symbol",
            "1; -x; 1",
            "--grid",
            "5",
            "--grid-re",
            "5",
            "--grid-im",
            "7",
            "--tol",
            "1e-10",
            "--max-iter",
            "50",
            "--min-imag",
            "0.01",
            "--top",
            "2",
        ],
        &[
            "bkw-scout",
            "--symbol",
            "1; -x; 1",
            "--grid",
            "5",
            "--real-grid-points",
            "5",
            "--imaginary-grid-points",
            "7",
            "--tolerance",
            "1e-10",
            "--max-iterations",
            "50",
            "--min-imaginary-part",
            "0.01",
            "--top",
            "2",
        ],
        "",
    ),
];

/// The deprecated command spellings that `RENAMES` does not reach (it covers
/// `recurrence-generate` and `recurrence-degree`), with their standard input.
/// With `RENAMES` and the frozen invocations of `cli_compatibility`, these are
/// the only tests that call old spellings; every other test uses the canonical
/// paths.
const DEPRECATED_COMMANDS: &[(&[&str], &[&str], &str)] = &[
    (
        &["recurrence-transform", "--compact"],
        &["recurrence", "transform", "--compact"],
        r#"{"oeis_id":"A008292","row_count":5,
            "transformation":{"kind":"f_polynomial",
            "schedule":{"first_index":1,"first_degree":0,"step":1}}}"#,
    ),
    (
        &["recurrence-implicit", "--compact"],
        &["recurrence", "implicit", "--compact"],
        r#"{"oeis_id":"A065826","row_count":6,
            "transformation":{"kind":"diagonal","weight":{"kind":"inverse_binomial","m":1}}}"#,
    ),
    (
        &["recurrence-search-representations", "--compact"],
        &["recurrence", "search-representations", "--compact"],
        r#"{"oeis_id":"A007318","row_count":8,"limits":{"max_depth":1},
            "transformations":[{"kind":"diagonal",
            "weight":{"kind":"factorial_power","power":1}}]}"#,
    ),
    (
        &["recurrence-veronese-lifts", "--json"],
        &["recurrence", "veronese-lifts", "--json"],
        r#"{"schema":"polytool.recurrence.v1","first_index":0,
            "initial_polynomials":[["1"],["1"]],"recurrence":{"terms":[
            {"offset":1,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["2"]]}},
            {"offset":2,"deriv_order":0,"sign":"none","coeff":{"coeffs":[["-1","1"]]}}]}}"#,
    ),
    (
        &["recurrence-theorems", "--json"],
        &["recurrence", "theorems", "--json"],
        "eulerian-recurrence.json",
    ),
    (
        &["recurrence-prove", "--json"],
        &["recurrence", "prove", "--json"],
        "eulerian-recurrence.json",
    ),
];

/// Old and new spellings: the same exit status and standard output, and a
/// deprecation warning for the old spelling only.
fn assert_same_output(old: &[&str], new: &[&str], stdin: &str) {
    let old_output = run(old, stdin);
    let new_output = run(new, stdin);
    assert_eq!(
        old_output.status.code(),
        new_output.status.code(),
        "{new:?}"
    );
    assert!(
        new_output.status.code().is_some_and(|code| code != 2),
        "{new:?}: {}",
        stderr(&new_output)
    );
    assert_eq!(
        stdout(&old_output),
        stdout(&new_output),
        "{old:?} vs {new:?}"
    );
    assert!(
        stderr(&old_output).contains("is deprecated"),
        "{old:?} did not warn: {}",
        stderr(&old_output)
    );
    assert!(
        !stderr(&new_output).contains("is deprecated"),
        "{new:?} warned: {}",
        stderr(&new_output)
    );
}

#[test]
fn every_deprecated_command_spelling_still_works() {
    for (old, new, stdin) in DEPRECATED_COMMANDS {
        let stdin = if stdin.ends_with(".json") {
            input(stdin)
        } else {
            stdin.to_string()
        };
        assert_same_output(old, new, &stdin);
    }
}

/// The shorthands `recurrence --space` and `recurrence --verify-space` (no
/// deprecation warning) are `recurrence spaces` and `recurrence verify-spaces`.
#[test]
fn recurrence_space_shorthands_are_the_spaces_subcommands() {
    let request = input("spaces-request.json");
    let report = run(&["recurrence", "spaces"], &request);
    for (shorthand, path, stdin) in [
        ("--space", "spaces", request.clone()),
        ("--verify-space", "verify-spaces", stdout(&report)),
    ] {
        let old = run(&["recurrence", shorthand], &stdin);
        let new = run(&["recurrence", path], &stdin);
        assert_eq!(old.status.code(), new.status.code(), "{shorthand}");
        assert!(new.status.success(), "{path}: {}", stderr(&new));
        assert_eq!(stdout(&old), stdout(&new), "{shorthand}");
    }
}

#[test]
fn old_and_new_spellings_give_identical_output() {
    for (old, new, file) in RENAMES {
        let stdin = if file.is_empty() {
            String::new()
        } else {
            input(file)
        };
        assert_same_output(old, new, &stdin);
    }
}

#[test]
fn deprecation_warnings_can_be_silenced() {
    let output = crate::common::polytool_command()
        .args(["oeis", "generate", "A008292", "--rows", "2"])
        .env("POLYTOOL_DEPRECATION_WARNINGS", "0")
        .output()
        .unwrap();
    assert!(output.status.success());
    assert!(output.stderr.is_empty(), "{}", stderr(&output));
}

#[test]
fn renamed_json_keys_are_emitted_under_both_names() {
    let output = run(
        &[
            "oeis",
            "generate",
            "A008292",
            "--count",
            "2",
            "--from-index",
            "2",
            "--json",
        ],
        "",
    );
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["first_row"], 2);
    assert_eq!(report["rows"][0]["n"], report["first_row"]);
    for command in ["brenti-recognize", "pf-network"] {
        let output = run(
            &[command, "--json", "--first-index", "1"],
            &input("eulerian.txt"),
        );
        let report: Value = serde_json::from_slice(&output.stdout).unwrap();
        assert_eq!(report["options"]["first_index"], 1, "{command}");
        assert_eq!(report["options"]["first_row_index"], 1, "{command}");
    }
    let output = run(
        &["left-production", "--json", "--first-index", "0"],
        &input("eulerian.txt"),
    );
    let report: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(report["first_index"], report["first_row_index"]);
}

#[cfg(unix)]
#[test]
fn getting_started_commands_run() {
    let page = stdout(&run(&["help", "getting-started"], ""));
    let binary = PathBuf::from(env!("CARGO_BIN_EXE_polytool"));
    let path = format!(
        "{}:{}",
        binary.parent().unwrap().display(),
        std::env::var("PATH").unwrap_or_default()
    );
    let dir = std::env::temp_dir().join(format!("polytool-getting-started-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let commands: Vec<&str> = page
        .lines()
        .filter_map(|line| line.strip_prefix("  "))
        .filter(|line| line.starts_with("polytool "))
        .collect();
    assert!(commands.len() >= 6);
    for command in commands {
        let output = Command::new("sh")
            .args(["-c", command])
            .current_dir(&dir)
            .env("PATH", &path)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        assert!(output.status.success(), "{command}: {}", stderr(&output));
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Every option typed as an integer in the specification rejects a malformed
/// value before its handler runs, with the same message, exit status 2 and a
/// pointer to the command's help.
#[test]
fn typed_options_reject_malformed_numbers_uniformly() {
    let index: serde_json::Value =
        serde_json::from_slice(&run(&["help", "--json"], "").stdout).unwrap();
    let mut checked = 0;
    let mut stack: Vec<(String, &serde_json::Value)> = index["commands"]
        .as_array()
        .unwrap()
        .iter()
        .map(|command| (command["name"].as_str().unwrap().to_string(), command))
        .collect();
    while let Some((path, command)) = stack.pop() {
        for sub in command["subcommands"].as_array().into_iter().flatten() {
            stack.push((format!("{path} {}", sub["name"].as_str().unwrap()), sub));
        }
        for flag in command["flags"].as_array().into_iter().flatten() {
            let (kind, name) = (flag["value_kind"].as_str(), flag["name"].as_str().unwrap());
            let bad = match kind {
                Some("natural" | "positive" | "integer") => "1.5",
                Some("real") => "x",
                _ => continue,
            };
            let long = format!("--{name}");
            let mut args: Vec<&str> = path.split(' ').collect();
            args.push(long.as_str());
            for _ in 0..flag["arity"].as_u64().unwrap() {
                args.push(bad);
            }
            let output = run(&args, "");
            let message = stderr(&output);
            assert_eq!(output.status.code(), Some(2), "{args:?}: {message}");
            assert!(
                message.starts_with(&format!("error: invalid value '{bad}' for '--{name}")),
                "{args:?}: {message}"
            );
            assert!(
                message.contains(&format!("polytool help {path}")),
                "{args:?}: {message}"
            );
            checked += 1;
        }
    }
    assert!(checked > 100, "{checked}");
}

#[test]
fn format_synonyms_are_hidden_aliases_of_one_value() {
    let index = index();
    for (old, new) in [
        ("b-file", "bfile"),
        ("poly", "polynomial"),
        ("table", "triangle"),
    ] {
        let generate = |format: &str| {
            run(
                &[
                    "oeis", "generate", "A008292", "--count", "3", "--format", format,
                ],
                "",
            )
        };
        let (old_output, new_output) = (generate(old), generate(new));
        assert!(
            new_output.status.success(),
            "{new}: {}",
            stderr(&new_output)
        );
        assert_eq!(old_output.status.code(), new_output.status.code(), "{old}");
        assert_eq!(stdout(&old_output), stdout(&new_output), "{old} vs {new}");
    }
    let oeis = index["commands"]
        .as_array()
        .unwrap()
        .iter()
        .find(|command| command["name"] == "oeis")
        .unwrap();
    let generate = oeis["subcommands"]
        .as_array()
        .unwrap()
        .iter()
        .find(|command| command["name"] == "generate")
        .unwrap();
    let formats = generate["output"]["formats"].as_array().unwrap();
    for hidden in [
        "b-file",
        "poly",
        "polynomials",
        "json-lines",
        "table",
        "coefficients",
    ] {
        assert!(
            !formats.contains(&Value::from(hidden)),
            "{hidden} is listed"
        );
    }
}
