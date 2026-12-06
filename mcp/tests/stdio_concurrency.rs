//! Stdio concurrency: tool calls beyond the concurrency bound leave the protocol loop
//! responsive, a cancelled search or BKW certification stops and frees its slot, and a
//! panicking tool returns an internal error. The test-only tools are enabled with `POLYTOOL_MCP_TEST_HOOKS=1`.

use serde_json::{json, Value};
use std::io::{BufRead, BufReader, Write};
use std::process::{Child, ChildStdin, Command, Stdio};
use std::sync::mpsc::{channel, Receiver, RecvTimeoutError};
use std::time::{Duration, Instant};

/// Generous limit for a response that must come promptly (debug builds, loaded machines).
const PROMPT: Duration = Duration::from_secs(20);

struct Server {
    child: Child,
    stdin: ChildStdin,
    messages: Receiver<Value>,
    /// Responses received while waiting for another id.
    received: Vec<Value>,
}

impl Server {
    fn start(max_concurrent_tool_calls: usize) -> Self {
        let mut child = Command::new(env!("CARGO_BIN_EXE_polytool-mcp"))
            .args([
                "--no-report-store",
                "--max-concurrent-tool-calls",
                &max_concurrent_tool_calls.to_string(),
            ])
            .env("POLYTOOL_MCP_TEST_HOOKS", "1")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .expect("spawn polytool-mcp");
        let stdin = child.stdin.take().expect("child stdin");
        let stdout = BufReader::new(child.stdout.take().expect("child stdout"));
        let (sender, messages) = channel();
        std::thread::spawn(move || {
            for line in stdout.lines() {
                let Ok(line) = line else { break };
                let value: Value = serde_json::from_str(&line).expect("json message");
                if sender.send(value).is_err() {
                    break;
                }
            }
        });
        let mut server = Self {
            child,
            stdin,
            messages,
            received: Vec::new(),
        };
        server.send(json!({
            "jsonrpc": "2.0", "id": 0, "method": "initialize",
            "params": {
                "protocolVersion": "2025-06-18",
                "capabilities": {},
                "clientInfo": {"name": "stdio-concurrency", "version": "0"}
            }
        }));
        server.response(0, PROMPT).expect("initialize response");
        server.send(json!({"jsonrpc": "2.0", "method": "notifications/initialized"}));
        server
    }

    fn send(&mut self, value: Value) {
        writeln!(self.stdin, "{value}").expect("write request");
        self.stdin.flush().expect("flush request");
    }

    fn call(&mut self, id: i64, name: &str, arguments: Value) {
        self.send(json!({
            "jsonrpc": "2.0", "id": id, "method": "tools/call",
            "params": {"name": name, "arguments": arguments}
        }));
    }

    fn cancel(&mut self, id: i64) {
        self.send(json!({
            "jsonrpc": "2.0", "method": "notifications/cancelled",
            "params": {"requestId": id, "reason": "test"}
        }));
    }

    /// The response to `id`, if it arrives within `timeout`.
    fn response(&mut self, id: i64, timeout: Duration) -> Option<Value> {
        if let Some(position) = self.received.iter().position(|m| m["id"] == id) {
            return Some(self.received.remove(position));
        }
        let deadline = Instant::now() + timeout;
        loop {
            let remaining = deadline.saturating_duration_since(Instant::now());
            match self.messages.recv_timeout(remaining) {
                Ok(message) if message["id"] == id => return Some(message),
                Ok(message) => self.received.push(message),
                Err(RecvTimeoutError::Timeout) => return None,
                Err(RecvTimeoutError::Disconnected) => panic!("server closed stdout"),
            }
        }
    }

    /// A `tools/list` round trip, answered promptly.
    fn assert_lists_tools(&mut self, id: i64) {
        self.send(json!({"jsonrpc": "2.0", "id": id, "method": "tools/list"}));
        let started = Instant::now();
        let list = self.response(id, PROMPT).expect("tools/list is answered");
        assert!(started.elapsed() < PROMPT);
        let tools = list["result"]["tools"].as_array().expect("tool list");
        assert!(tools.iter().any(|tool| tool["name"] == "find_recurrence"));
        assert!(!tools.iter().any(|tool| tool["name"]
            .as_str()
            .is_some_and(|name| name.starts_with("test_hook"))));
    }

    /// A small real tool call, answered within `timeout`.
    fn parse_polynomial(&mut self, id: i64, timeout: Duration) -> Option<Value> {
        self.call(
            id,
            "parse_polynomials",
            json!({"polynomials": [{"expression": "1+2*x+x^2"}]}),
        );
        self.response(id, timeout)
    }

    /// The server uses (almost) no CPU for a second, where `/proc` exists: no cancelled
    /// computation is still running.
    fn assert_not_computing(&self) {
        if let Some(before) = self.cpu_seconds() {
            std::thread::sleep(Duration::from_secs(1));
            let used = self.cpu_seconds().unwrap() - before;
            assert!(
                used < 0.5,
                "the server still computes: {used} s of CPU in 1 s"
            );
        }
    }

    /// CPU seconds (user plus system) used by the server so far, where `/proc` exists.
    fn cpu_seconds(&self) -> Option<f64> {
        let stat = std::fs::read_to_string(format!("/proc/{}/stat", self.child.id())).ok()?;
        let fields: Vec<&str> = stat.rsplit_once(')')?.1.split_whitespace().collect();
        let ticks: f64 = fields[11].parse::<f64>().ok()? + fields[12].parse::<f64>().ok()?;
        // The kernel's USER_HZ, 100 on every Linux platform Rust supports.
        Some(ticks / 100.0)
    }
}

impl Drop for Server {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

fn assert_parsed(response: &Value) {
    assert_eq!(
        response["result"]["structuredContent"]["items"][0]["coefficients"],
        json!(["1", "2", "1"]),
        "{response}"
    );
}

#[test]
fn stuck_calls_beyond_the_bound_leave_the_protocol_loop_responsive() {
    let mut server = Server::start(2);
    let stuck: Vec<i64> = (10..15).collect();
    for &id in &stuck {
        server.call(id, "test_hook_wait_for_interruption", json!({}));
    }
    // Two calls hold the slots, three wait; the protocol loop still answers.
    server.assert_lists_tools(1);
    server.send(json!({
        "jsonrpc": "2.0", "id": 2, "method": "tools/call",
        "params": {"name": "tool_help", "arguments": {"tool": "find_recurrence"}}
    }));
    let help = server.response(2, PROMPT).expect("tool_help is answered");
    assert_eq!(
        help["result"]["structuredContent"]["tool"],
        "find_recurrence"
    );
    // A real computation waits for a slot ...
    assert!(server
        .parse_polynomial(3, Duration::from_millis(1500))
        .is_none());
    // ... and runs once the stuck calls are cancelled (running and waiting ones alike).
    for &id in &stuck {
        server.cancel(id);
    }
    let parsed = server.response(3, PROMPT).expect("the waiting call runs");
    assert_parsed(&parsed);
    server.assert_lists_tools(4);
    // Cancelled calls are not answered.
    for id in stuck {
        assert!(server.response(id, Duration::ZERO).is_none(), "{id}");
    }
}

#[test]
fn a_cancelled_search_stops_and_frees_its_slot() {
    let mut server = Server::start(1);
    // Forty pseudo-random rows without a recurrence and wide bounds: this search inspects
    // tens of thousands of candidates and runs for minutes when not cancelled.
    let mut state = 1u64;
    let mut coefficient = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) % 101
    };
    let rows: Vec<String> = (0..40)
        .map(|_| {
            (0..12)
                .map(|_| (coefficient() as i64 - 50).to_string())
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect();
    server.call(
        1,
        "find_recurrence",
        json!({
            "text": rows.join("\n"),
            "max_rec_len": 6, "max_var_deg": 6, "max_idx_deg": 4,
            "max_derivative_order": 2, "try_denominator": true
        }),
    );
    assert!(
        server.response(1, Duration::from_secs(2)).is_none(),
        "the search must still be running"
    );
    server.cancel(1);
    // With one slot, the next computation runs only after the search has returned.
    let parsed = server
        .parse_polynomial(2, PROMPT)
        .expect("the cancelled search frees its slot");
    assert_parsed(&parsed);
    server.assert_not_computing();
    assert!(server.response(1, Duration::ZERO).is_none());
}

#[test]
fn a_cancelled_bkw_certification_stops_at_its_next_row() {
    let mut server = Server::start(1);
    // P_n = q P_(n-1) - P_(n-2) with q = 2 T_8(x/2) and P_0 = 2: the rows 2 T_(8n)(x/2) are
    // real-rooted, so no route proves the family and the exact row search checks all 200
    // rows, of degrees up to 1600 (about 45 s in a debug build when not cancelled).
    let q = json!(["2", "0", "-16", "0", "20", "0", "-8", "0", "1"]);
    server.call(
        1,
        "bkw_certify",
        json!({"recurrence_json": {
            "schema": "polytool.recurrence.v1", "first_index": 0,
            "initial_polynomials": [["2"], q],
            "recurrence": {"terms": [
                {"offset": 1, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [q]}},
                {"offset": 2, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["-1"]]}}
            ]}
        }}),
    );
    assert!(
        server.response(1, Duration::from_secs(2)).is_none(),
        "the certification must still be running"
    );
    server.cancel(1);
    let parsed = server
        .parse_polynomial(2, PROMPT)
        .expect("the cancelled certification frees its slot");
    assert_parsed(&parsed);
    server.assert_not_computing();
    assert!(server.response(1, Duration::ZERO).is_none());
}

#[test]
fn a_panicking_tool_returns_an_internal_error() {
    let mut server = Server::start(1);
    server.call(1, "test_hook_panic", json!({}));
    let response = server.response(1, PROMPT).expect("an error response");
    assert_eq!(response["error"]["code"], -32603, "{response}");
    assert!(response["error"]["message"]
        .as_str()
        .unwrap()
        .contains("panicked"));
    // The slot is free again and the server keeps serving.
    let parsed = server
        .parse_polynomial(2, PROMPT)
        .expect("the server serves");
    assert_parsed(&parsed);
    server.assert_lists_tools(3);
}
