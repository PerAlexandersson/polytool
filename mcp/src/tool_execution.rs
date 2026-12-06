//! How tool calls run: off the runtime's worker threads, a bounded number at a time, and
//! cancellable.
//!
//! The tool bodies are synchronous exact computations. Every tool except `tool_help` runs
//! on tokio's blocking pool, so the protocol loop (`initialize`, `tools/list`, `tool_help`
//! and cancellation notifications) keeps answering while computations run. At most
//! `--max-concurrent-tool-calls` computations run at once (default: the number of available
//! CPUs, at most [`MAXIMUM_CONCURRENT_TOOL_CALLS`]); later calls wait for a slot in arrival
//! order, and a call cancelled while it waits never starts. The bound is not tokio's
//! `max_blocking_threads`, because standard input and output use the same blocking pool.
//!
//! A `notifications/cancelled` for a running call requests an interruption
//! ([`polytool::parallel::InterruptionFlag`]): the library searches stop at their next
//! budget point (recurrence candidates and work units, enumeration and network-search
//! nodes, representation-search steps, proof-discovery stages, the stability and dominance
//! time guards, and the shape, support, candidate, row and stage checks of the space,
//! implicit, refinement, BKW and Veronese tools), the slot is freed and no response is
//! sent. A computation without budget
//! points runs to its end, keeping its slot until then. A panic in a tool body becomes a
//! JSON-RPC internal error (-32603) of that call; the server keeps serving.

use crate::server::PolynomialToolsServer;
use polytool::parallel::{interruption_requested, with_interruption_flag, InterruptionFlag};
use rmcp::handler::server::tool::ToolCallContext;
use rmcp::model::{CallToolRequestParams, CallToolResponse, CallToolResult};
use rmcp::service::RequestContext;
use rmcp::{ErrorData as McpError, RoleServer};

/// Environment variable with the bound on concurrently running tool computations;
/// `--max-concurrent-tool-calls` wins.
pub const MAX_CONCURRENT_TOOL_CALLS_ENVIRONMENT_VARIABLE: &str =
    "POLYTOOL_MCP_MAX_CONCURRENT_TOOL_CALLS";

/// Largest accepted bound: tokio's blocking pool has 512 threads, which standard input and
/// output share with the tool computations.
pub const MAXIMUM_CONCURRENT_TOOL_CALLS: usize = 256;

/// Environment variable that enables the test-only tools `test_hook_wait_for_interruption`
/// and `test_hook_panic` (value `1`). They are not listed by `tools/list`.
pub const TEST_HOOKS_ENVIRONMENT_VARIABLE: &str = "POLYTOOL_MCP_TEST_HOOKS";

/// The one tool that runs on the runtime itself: it only reads static text.
const INLINE_TOOLS: [&str; 1] = ["tool_help"];

/// Longest wait of `test_hook_wait_for_interruption`.
const TEST_HOOK_MAXIMUM_WAIT: std::time::Duration = std::time::Duration::from_secs(600);

/// The default bound: the number of available CPUs.
pub fn default_max_concurrent_tool_calls() -> usize {
    std::thread::available_parallelism()
        .map(std::num::NonZeroUsize::get)
        .unwrap_or(1)
        .clamp(1, MAXIMUM_CONCURRENT_TOOL_CALLS)
}

/// Parse a bound on concurrently running tool computations (`1..=256`).
pub fn parse_max_concurrent_tool_calls(text: &str) -> Result<usize, String> {
    match text.parse::<usize>() {
        Ok(count) if (1..=MAXIMUM_CONCURRENT_TOOL_CALLS).contains(&count) => Ok(count),
        _ => Err(format!(
            "invalid number of concurrent tool calls `{text}`: expected an integer from 1 to \
             {MAXIMUM_CONCURRENT_TOOL_CALLS}"
        )),
    }
}

/// The server's bound: `option` (from `--max-concurrent-tool-calls`) wins over the
/// environment variable `POLYTOOL_MCP_MAX_CONCURRENT_TOOL_CALLS`; with neither, the
/// number of available CPUs.
pub fn configured_max_concurrent_tool_calls(option: Option<&str>) -> Result<usize, String> {
    let text = match option {
        Some(text) => Some(text.to_string()),
        None => std::env::var(MAX_CONCURRENT_TOOL_CALLS_ENVIRONMENT_VARIABLE).ok(),
    };
    match text {
        Some(text) => parse_max_concurrent_tool_calls(&text).map_err(|error| {
            format!(
                "{error} (from {MAX_CONCURRENT_TOOL_CALLS_ENVIRONMENT_VARIABLE} or \
                 --max-concurrent-tool-calls)"
            )
        }),
        None => Ok(default_max_concurrent_tool_calls()),
    }
}

/// Whether the test-only tools are enabled in this process.
pub(crate) fn test_hooks_enabled() -> bool {
    std::env::var_os(TEST_HOOKS_ENVIRONMENT_VARIABLE).is_some_and(|value| value == "1")
}

/// Run one `tools/call` request (module documentation).
pub(crate) async fn call_tool(
    server: &PolynomialToolsServer,
    request: CallToolRequestParams,
    context: RequestContext<RoleServer>,
) -> Result<CallToolResponse, McpError> {
    if INLINE_TOOLS.contains(&request.name.as_ref()) {
        return route(server, request, context).await;
    }
    let cancellation = context.ct.clone();
    let slot = tokio::select! {
        biased;
        () = cancellation.cancelled() => return Err(cancelled_error()),
        slot = server.tool_call_slots.clone().acquire_owned() => {
            slot.expect("the tool-call semaphore is never closed")
        }
    };
    let name = request.name.clone();
    let interruption = InterruptionFlag::new();
    let server = server.clone();
    let runtime = tokio::runtime::Handle::current();
    let computation_flag = interruption.clone();
    let mut computation = tokio::task::spawn_blocking(move || {
        let _slot = slot;
        with_interruption_flag(&computation_flag, || {
            runtime.block_on(route_or_test_hook(&server, request, context))
        })
    });
    // Also interrupts the computation when this future is dropped unfinished (the
    // runtime shuts down after the session ended).
    let _interrupt_when_dropped = InterruptWhenDropped(interruption.clone());
    let joined = tokio::select! {
        joined = &mut computation => joined,
        () = cancellation.cancelled() => {
            interruption.request_interruption();
            computation.await
        }
    };
    match joined {
        Ok(result) => result,
        Err(error) if error.is_panic() => Err(McpError::internal_error(
            format!(
                "tool `{name}` panicked: {}",
                panic_message(error.into_panic().as_ref())
            ),
            None,
        )),
        Err(_) => Err(cancelled_error()),
    }
}

/// The router's call of the requested tool.
async fn route(
    server: &PolynomialToolsServer,
    request: CallToolRequestParams,
    context: RequestContext<RoleServer>,
) -> Result<CallToolResponse, McpError> {
    server
        .tool_router
        .call(ToolCallContext::new(server, request, context))
        .await
}

/// [`route`], or a test-only tool when they are enabled.
async fn route_or_test_hook(
    server: &PolynomialToolsServer,
    request: CallToolRequestParams,
    context: RequestContext<RoleServer>,
) -> Result<CallToolResponse, McpError> {
    if server.test_hooks {
        match request.name.as_ref() {
            "test_hook_wait_for_interruption" => {
                let start = std::time::Instant::now();
                while !interruption_requested() && start.elapsed() < TEST_HOOK_MAXIMUM_WAIT {
                    std::thread::sleep(std::time::Duration::from_millis(5));
                }
                return Ok(CallToolResult::structured(
                    serde_json::json!({"interrupted": interruption_requested()}),
                )
                .into());
            }
            "test_hook_panic" => panic!("test_hook_panic was called"),
            _ => {}
        }
    }
    route(server, request, context).await
}

/// Requests an interruption when dropped; harmless after the computation has ended.
struct InterruptWhenDropped(InterruptionFlag);

impl Drop for InterruptWhenDropped {
    fn drop(&mut self) {
        self.0.request_interruption();
    }
}

fn cancelled_error() -> McpError {
    McpError::internal_error("the tool call was cancelled", None)
}

fn panic_message(payload: &(dyn std::any::Any + Send)) -> &str {
    payload
        .downcast_ref::<&str>()
        .copied()
        .or_else(|| payload.downcast_ref::<String>().map(String::as_str))
        .unwrap_or("non-text panic payload")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounds_are_validated() {
        assert_eq!(parse_max_concurrent_tool_calls("1"), Ok(1));
        assert_eq!(parse_max_concurrent_tool_calls("256"), Ok(256));
        for bad in ["0", "257", "-1", "lots", ""] {
            assert!(parse_max_concurrent_tool_calls(bad).is_err(), "{bad}");
        }
        assert_eq!(configured_max_concurrent_tool_calls(Some("3")), Ok(3));
        assert!(configured_max_concurrent_tool_calls(Some("0")).is_err());
        let default = default_max_concurrent_tool_calls();
        assert!((1..=MAXIMUM_CONCURRENT_TOOL_CALLS).contains(&default));
    }
}
