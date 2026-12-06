//! Thread control of the server: the process-wide thread count and the per-request opt-out.
//!
//! The thread count is chosen once, at server start (`--threads N|auto` or
//! `POLYTOOL_MCP_THREADS`, then the library's `POLYTOOL_THREADS`, default one). A request
//! can only lower it: `parallel: false` runs that request sequentially, on the calling
//! thread. Results do not depend on either setting.

/// Environment variable with the server's thread count (`N` or `auto`).
pub const MCP_THREADS_ENVIRONMENT_VARIABLE: &str = "POLYTOOL_MCP_THREADS";

/// Text of `tool_help {"tool":"parallelism"}`.
pub const HELP: &str = "Thread-level parallelism. The server chooses one thread count at start: \
`--threads N|auto`, else POLYTOOL_MCP_THREADS, else POLYTOOL_THREADS, else one thread. \
find_recurrence (also with `representations:true`) and discover_recurrence_proofs accept \
`parallel:false`, which runs that request sequentially; a request can only lower the setting \
(there is one pool of one size), never raise it. Results, counters, candidate counts, budget \
outcomes and reports are byte-identical for every thread count and with or without \
`parallel:false`; only the elapsed time differs.";

/// Run `operation`, sequentially when the request sets `parallel` to `false`.
pub(crate) fn run<R>(parallel: Option<bool>, operation: impl FnOnce() -> R) -> R {
    if parallel == Some(false) {
        polytool::parallel::sequential(operation)
    } else {
        operation()
    }
}

/// Parse a thread count (`N` or `auto`).
pub fn parse_thread_count(text: &str) -> Result<polytool::parallel::ThreadCount, String> {
    text.parse()
        .map_err(|error| format!("invalid thread count: {error}"))
}

/// Apply the server's thread count: `option` (from `--threads`) wins over the environment
/// variable `POLYTOOL_MCP_THREADS`; with neither, the library default applies
/// (`POLYTOOL_THREADS`, else one thread).
pub fn configure_thread_count(option: Option<&str>) -> Result<(), String> {
    let text = match option {
        Some(text) => Some(text.to_string()),
        None => std::env::var(MCP_THREADS_ENVIRONMENT_VARIABLE).ok(),
    };
    let Some(text) = text else {
        return Ok(());
    };
    let threads = parse_thread_count(&text).map_err(|error| {
        format!("{error} (from {MCP_THREADS_ENVIRONMENT_VARIABLE} or --threads)")
    })?;
    polytool::parallel::set_thread_count(threads).map_err(|error| error.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parallel_false_forces_sequential_regions() {
        use exact_algebra::parallel::test_hooks::with_thread_count;
        use polytool::parallel::region_thread_count;
        with_thread_count(4, || {
            assert_eq!(run(None, region_thread_count), 4);
            assert_eq!(run(Some(true), region_thread_count), 4);
            assert_eq!(run(Some(false), region_thread_count), 1);
        });
        assert_eq!(run(Some(true), || 7), 7);
        assert_eq!(run(None, || 7), 7);
    }

    #[test]
    fn thread_counts_are_validated() {
        assert!(parse_thread_count("4").is_ok());
        assert!(parse_thread_count("auto").is_ok());
        for bad in ["0", "-1", "lots", "1025", ""] {
            assert!(parse_thread_count(bad).is_err(), "{bad}");
        }
    }

    /// Responses do not depend on the thread count or on the per-request opt-out.
    #[test]
    fn tool_results_are_identical_with_and_without_threads() {
        use crate::requests::{DiscoverRecurrenceProofsRequest, FindRecurrenceRequest};
        use crate::server::PolynomialToolsServer;
        use exact_algebra::parallel::test_hooks::with_thread_count;
        use rmcp::handler::server::wrapper::Parameters;

        let pascal = "1\n1,1\n1,2,1\n1,3,3,1\n1,4,6,4,1\n1,5,10,10,5,1\n1,6,15,20,15,6,1\n\
                      1,7,21,35,35,21,7,1\n1,8,28,56,70,56,28,8,1";
        let record = serde_json::json!({
            "schema":"polytool.recurrence.v1", "first_index":0,
            "initial_polynomials":[["1"]],
            "recurrence":{"terms":[{"offset":1,"deriv_order":0,"sign":"none",
                "coeff":{"coeffs":[["1","1"],["1"]]}}]}
        })
        .to_string();
        let server = PolynomialToolsServer::new();
        let run = |parallel: Option<bool>| {
            let find = |request: FindRecurrenceRequest| {
                serde_json::to_value(
                    server
                        .find_recurrence(Parameters(request))
                        .map(|response| response.0),
                )
                .unwrap()
            };
            let request = FindRecurrenceRequest {
                text: Some(pascal.to_string()),
                parallel,
                ..Default::default()
            };
            let representations = server
                .find_recurrence(Parameters(FindRecurrenceRequest {
                    representations: Some(true),
                    ..request.clone()
                }))
                .map(|response| serde_json::to_value(response.0).unwrap())
                .map_err(|error| error.message.to_string());
            let proofs = server
                .discover_recurrence_proofs(Parameters(DiscoverRecurrenceProofsRequest {
                    recurrence_json: Some(record.clone().into()),
                    parallel,
                    ..Default::default()
                }))
                .map(|response| serde_json::to_value(response.0).unwrap())
                .map_err(|error| error.message.to_string());
            (find(request), representations, proofs)
        };
        let reference = with_thread_count(1, || run(None));
        for threads in [1, 4] {
            for parallel in [None, Some(true), Some(false)] {
                assert_eq!(
                    with_thread_count(threads, || run(parallel)),
                    reference,
                    "{threads} threads, parallel {parallel:?}"
                );
            }
        }
    }
}
