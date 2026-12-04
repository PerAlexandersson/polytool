//! Command-line arguments of the `polytool-mcp` binary.
//!
//! The parser lives in the library so that its tests run in the library test
//! binary; the server binary has no unit tests of its own.

use crate::ReportStoreConfig;

/// Name of the server binary.
pub const BIN_NAME: &str = "polytool-mcp";
const CONTACT: &str = "Per Alexandersson (@PerAlexandersson, <per.w.alexandersson@gmail.com>)";

/// What the server binary does for its command-line arguments.
#[derive(Debug, Eq, PartialEq)]
pub enum StartupMode {
    /// Serve over stdio.
    Serve {
        /// Report-store configuration.
        report_store: ReportStoreConfig,
        /// The `--threads` value, if given.
        threads: Option<String>,
        /// The `--max-concurrent-tool-calls` value, if given.
        max_concurrent_tool_calls: Option<String>,
    },
    Help,
    Version,
}

/// Parse the command line (`args[0]` is the program name).
pub fn parse_args(args: &[String]) -> Result<StartupMode, String> {
    if args.len() == 2 {
        match args[1].as_str() {
            "--help" | "-h" => return Ok(StartupMode::Help),
            "--version" | "-V" => return Ok(StartupMode::Version),
            _ => {}
        }
    }
    let mut config = ReportStoreConfig::from_env()?;
    let mut no_store = false;
    let mut threads = None;
    let mut max_concurrent_tool_calls = None;
    let mut arguments = args.iter().skip(1);
    while let Some(flag) = arguments.next() {
        if flag == "--no-report-store" {
            no_store = true;
            continue;
        }
        if ![
            "--report-dir",
            "--report-max-bytes",
            "--report-max-age-seconds",
            "--report-cache-max-bytes",
            "--threads",
            "--max-concurrent-tool-calls",
        ]
        .contains(&flag.as_str())
        {
            return Err(format!("unknown option: {flag}"));
        }
        let value = arguments
            .next()
            .ok_or_else(|| format!("missing value for {flag}"))?;
        match flag.as_str() {
            "--threads" => {
                crate::parallel_setting::parse_thread_count(value)?;
                threads = Some(value.clone());
            }
            "--max-concurrent-tool-calls" => {
                crate::tool_execution::parse_max_concurrent_tool_calls(value)?;
                max_concurrent_tool_calls = Some(value.clone());
            }
            "--report-dir" if value.is_empty() => {
                return Err("report directory must not be empty".into())
            }
            "--report-dir" => config.directory = Some(value.into()),
            "--report-max-bytes" => {
                config.max_bytes = value
                    .parse()
                    .map_err(|_| format!("invalid value for {flag}"))?
            }
            "--report-cache-max-bytes" => {
                config.cache_max_bytes = value
                    .parse()
                    .map_err(|_| format!("invalid value for {flag}"))?
            }
            "--report-max-age-seconds" => {
                config.max_age = std::time::Duration::from_secs(
                    value
                        .parse()
                        .map_err(|_| format!("invalid value for {flag}"))?,
                )
            }
            _ => unreachable!(),
        }
    }
    if no_store {
        config.directory = None;
    }
    Ok(StartupMode::Serve {
        report_store: config,
        threads,
        max_concurrent_tool_calls,
    })
}

/// The `--help` text.
pub fn help_text() -> String {
    format!(
        "\
{name} {version}
{description}

Usage:
  {name} [--report-dir DIR] [--no-report-store] [--threads N|auto]
  {blank:width$} [--max-concurrent-tool-calls N]
  {name} --help
  {name} --version

Options:
  -h, --help       Print this help text and exit
  -V, --version    Print version information and exit
  --report-dir DIR              Store full reports in DIR (overrides environment)
  --no-report-store             Disable storage, even with a configured directory
  --report-max-bytes N          Store capacity in bytes (default 536870912)
  --report-max-age-seconds N    Report lifetime in seconds (default 1209600)
  --report-cache-max-bytes N    In-memory cache of reports stored by this process, in
                                report JSON bytes (default 67108864; 0 disables;
                                results never depend on it)
  --threads N|auto              Threads for parallel regions (default 1; results never
                                depend on it; a request can lower it with parallel:false)
  --max-concurrent-tool-calls N Tool computations running at once, 1..256 (default: the
                                number of CPUs); later calls wait, tool_help never waits

Environment:
  POLYTOOL_MCP_REPORT_DIR, POLYTOOL_MCP_REPORT_MAX_BYTES,
  POLYTOOL_MCP_REPORT_MAX_AGE_SECONDS, POLYTOOL_MCP_REPORT_CACHE_MAX_BYTES.
  No directory is chosen implicitly.
  POLYTOOL_MCP_THREADS (N or auto; --threads wins; then POLYTOOL_THREADS).
  POLYTOOL_MCP_MAX_CONCURRENT_TOOL_CALLS (--max-concurrent-tool-calls wins).

MCP usage:
  Run without arguments from an MCP client. The server uses stdio transport and
  exposes tools only; it does not provide resources, prompts, sampling, HTTP, or
  arbitrary filesystem access. With a report directory configured it stores
  full reports and accepts only content-addressed report ids for reads.

find_recurrence arguments:
  Provide exactly one of polynomials, coefficients, expressions, or text.
  Search controls are top-level: skip_prefix; min_recurrence_length;
  max_recurrence_length; min_variable_degree; max_variable_degree;
  min_index_degree; max_index_degree; min_derivative_order;
  max_derivative_order; try_inhomogeneous; min_inhomogeneous_variable_degree;
  max_inhomogeneous_variable_degree; min_inhomogeneous_index_degree;
  max_inhomogeneous_index_degree; try_denominator; try_alternating_sign;
  try_laurent; max_laurent_power; max_denominator_variable_degree;
  max_denominator_index_degree; min_equation_margin; no_held_out_rows;
  fit_extra_rows; modular_prefilter; and max_candidates. The names used up to 0.6.0
  (min_rec_len, max_var_deg, max_idx_deg, ...) are accepted as aliases.
  Legacy nested options remain accepted; top-level values take precedence.
  Set include_code=true to include Mathematica, Python, Sage, and recurrence JSON.
  Omitting include_code returns the compact response.

Parallelism:
  find_recurrence, find_recurrence_representations and discover_recurrence_proofs accept
  parallel:false to run that request on one thread; it can only lower the server's thread
  count, never raise it. Results, counters and budgets do not depend on the thread count.

Concurrency and cancellation:
  Tool computations run off the protocol loop, at most --max-concurrent-tool-calls at a
  time, so tools/list, tool_help and cancellations are always answered. A cancelled call
  (notifications/cancelled) stops at the next budget point of its search; a panicking
  tool returns an internal error and the server keeps serving.

Contact:
  Report issues in the Git repository, or contact {contact}.
",
        name = BIN_NAME,
        blank = "",
        width = BIN_NAME.len(),
        version = env!("CARGO_PKG_VERSION"),
        description = env!("CARGO_PKG_DESCRIPTION"),
        contact = CONTACT,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(values: &[&str]) -> Vec<String> {
        values.iter().map(|value| value.to_string()).collect()
    }

    #[test]
    fn parses_cli_flags() {
        assert!(matches!(
            parse_args(&args(&["polytool-mcp"])),
            Ok(StartupMode::Serve { .. })
        ));
        assert_eq!(
            parse_args(&args(&["polytool-mcp", "--help"])),
            Ok(StartupMode::Help)
        );
        assert_eq!(
            parse_args(&args(&["polytool-mcp", "-h"])),
            Ok(StartupMode::Help)
        );
        assert_eq!(
            parse_args(&args(&["polytool-mcp", "--version"])),
            Ok(StartupMode::Version)
        );
        assert!(parse_args(&args(&["polytool-mcp", "--bad"])).is_err());
        assert!(parse_args(&args(&["polytool-mcp", "--help", "extra"])).is_err());
    }

    #[test]
    fn threads_flag_is_validated() {
        let Ok(StartupMode::Serve { threads, .. }) =
            parse_args(&args(&["polytool-mcp", "--threads", "4"]))
        else {
            panic!("valid thread count");
        };
        assert_eq!(threads.as_deref(), Some("4"));
        assert!(matches!(
            parse_args(&args(&["polytool-mcp", "--threads", "auto"])),
            Ok(StartupMode::Serve {
                threads: Some(_),
                ..
            })
        ));
        for bad in ["0", "lots", "1025"] {
            assert!(parse_args(&args(&["polytool-mcp", "--threads", bad])).is_err());
        }
        assert!(parse_args(&args(&["polytool-mcp", "--threads"])).is_err());
    }

    #[test]
    fn max_concurrent_tool_calls_flag_is_validated() {
        let Ok(StartupMode::Serve {
            max_concurrent_tool_calls,
            ..
        }) = parse_args(&args(&["polytool-mcp", "--max-concurrent-tool-calls", "2"]))
        else {
            panic!("valid bound");
        };
        assert_eq!(max_concurrent_tool_calls.as_deref(), Some("2"));
        for bad in ["0", "257", "many"] {
            assert!(
                parse_args(&args(&["polytool-mcp", "--max-concurrent-tool-calls", bad])).is_err()
            );
        }
        assert!(parse_args(&args(&["polytool-mcp", "--max-concurrent-tool-calls"])).is_err());
        assert!(help_text().contains("--max-concurrent-tool-calls N"));
    }

    #[test]
    fn help_mentions_transport_and_contact() {
        let help = help_text();
        assert!(help.contains("stdio transport"));
        assert!(help.contains("Search controls are top-level"));
        assert!(help.contains("max_candidates"));
        assert!(help.contains("include_code=true"));
        assert!(help.contains(CONTACT));
    }

    #[test]
    fn report_flags_override_defaults_and_no_store_wins() {
        let Ok(StartupMode::Serve {
            report_store: config,
            ..
        }) = parse_args(&args(&[
            "polytool-mcp",
            "--report-dir",
            "reports",
            "--report-max-bytes",
            "1024",
            "--report-max-age-seconds",
            "60",
            "--report-cache-max-bytes",
            "0",
        ]))
        else {
            panic!("valid report flags");
        };
        assert_eq!(config.directory, Some("reports".into()));
        assert_eq!(config.max_bytes, 1024);
        assert_eq!(config.max_age, std::time::Duration::from_secs(60));
        assert_eq!(config.cache_max_bytes, 0);
        let Ok(StartupMode::Serve {
            report_store: config,
            ..
        }) = parse_args(&args(&[
            "polytool-mcp",
            "--no-report-store",
            "--report-dir",
            "reports",
        ]))
        else {
            panic!("valid disable flag");
        };
        assert!(config.directory.is_none());
        for flags in [
            vec!["--report-dir"],
            vec!["--report-dir", ""],
            vec!["--report-max-bytes", "bad"],
            vec!["--report-max-age-seconds", "-1"],
            vec!["--report-cache-max-bytes", "-1"],
        ] {
            let mut values = vec!["polytool-mcp"];
            values.extend(flags);
            assert!(parse_args(&args(&values)).is_err());
        }
    }
}
