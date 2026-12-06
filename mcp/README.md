# polytool MCP server

`stability_univariate` accepts exact Gaussian-rational expressions with `I`
or ascending coefficient arrays. It returns compact circular-region root
counts by default; `detail:"full"` includes replay certificates. With report
storage configured and `detail:full`, `report_id` retrieves evidence through `read_report`.
Use `tool_help` with `{"tool":"stability_univariate"}` for syntax and limits,
or see [the stability guide](../doc/stability.md).

`polytool-mcp` is a local Model Context Protocol server for
`polytool`. It exposes exact univariate polynomial computations to MCP
clients over stdio.

Recurrence records follow one rule: every tool returns `recurrence_json` as
a JSON object (`find_recurrence`, `find_recurrence_representations`,
`get_oeis_sequence`), and every tool that takes `recurrence_json`
(`generate_recurrence_rows`, `recurrence_theorems`,
`discover_recurrence_proofs`, `find_veronese_section_lifts`,
`certify_veronese_section_lift`, `bkw_certify`) accepts that object, or its
JSON text, unchanged. `report_json` is JSON text, while `request` and
`report` are JSON objects.

`bkw_certify` accepts a `polytool.recurrence.v1` record with seeds,
`max_index` (optional, default and maximum 200), and `radius`
(optional rational string). It returns `polytool.bkw-certification.v1`:
exact sparse BKW decisions, separate finite refutations, and public
quadratic-product proofs or Toeplitz circle proofs. The circle route gives
`proved`, with simple real zeros and consecutive rows strictly interlacing;
its exact provenance is "circle criterion for Hessenberg Toeplitz symbols due to Per Alexandersson and
sqrt-of-2, building on Shapiro–Štampach (arXiv:1702.00741)".
A real limit set alone is never
an all-row proof. Replay through the library or `polytool bkw certify --verify`.

`bkw_dominance` takes exactly one of `characteristic` and `symbol`. Each is a
string of semicolon-separated coefficients, each coefficient a rational
polynomial in `x`. The tool decides whether some nonreal `x` gives `P(x, t)`
two or more dominant roots, the spectral half of a BKW argument. Optional
fields are `compiler` (`automatic`, `radial` or `first-order`),
`max_terms` (at most 200000) and `include_smtlib`. The response follows
`polytool.bkw-dominance.v1` and has one of three statuses:

- `nonreal_dominance_failure`, with evidence;
- `unique_simple_dominant_root`, with a reason;
- `formula`, with the route, the formula size and the optional SMT-LIB text.

A term limit or the 50-second guard gives `resource_limit`. The MCP tool never
runs a solver; use `polytool bkw dominance --solver` for that. See
`doc/dominance-queries.md`.

For standard Hessenberg tails through bandwidth three, `toeplitz_region`
records exact Schmidt-Spitzer region membership in rational normalized
coordinates and the generating input/output hashes. A certified real limit
spectrum alone gives `inconclusive` because it does not imply real-rootedness
of every row. The stable `conditional_on` field is reserved and always empty.
The circle theorem can give `proved` beyond that range.

The server is intentionally small:

- stdio transport only
- tools only; no resources, prompts, sampling or HTTP server; optional report storage
- structured JSON results for agent-friendly use
- exact arithmetic inherited from `polytool`

## Build identity and installed-binary check

`polytool-mcp --version` prints `polytool-mcp 0.9.0 (git <12-hex-commit>)`.
The MCP initialization response uses the same version and commit in
`serverInfo.version`. Both reuse the library's build-time Git metadata (the last commit affecting
the Polytool subtree, or the repository commit in a standalone checkout);
source archives without Git metadata build normally and show `git unknown`.
The existing `POLYTOOL_GIT_COMMIT` build override also applies to the MCP server.

From the source checkout, compare the installed binary with its package
version and the last commit affecting the Polytool subtree:

```sh
./mcp/check-installed.sh
./mcp/check-installed.sh /path/to/polytool-mcp
```

The default binary follows the installer's `BIN_DIR` / `PREFIX` settings,
otherwise `$HOME/.local/bin/polytool-mcp`. The check prints `current` and exits
0 when both version and commit match; a missing, unusable or outdated binary
prints `stale: rebuild with install.sh` and exits 1. Rebuild with
`./mcp/install.sh`, then restart the MCP client to load the new server.
Without checkout Git metadata the check exits 2 because freshness cannot be
verified. This is a commit check: it does not detect uncommitted source edits,
and it does not build or install anything.

The initialization instructions group all registered tools by task. Use
`tool_help {"tool": "NAME"}` for individual syntax and limits (every tool
returns its description and input schema; `stability_univariate`,
`discover_interlacing_refinements`, `generate_exponential_rows` and the
topic `parallelism` have extended pages); the sections
below and linked guides document the tools in detail. The stdio regression
checks the capability map against the complete tool list.

## Interlacing refinement discovery

`discover_interlacing_refinements` takes `{request, verify?: false}` and
returns `polytool.interlacing-refinement.v1`. Supply a defining scalar or
vector recurrence, or finite refined vectors, plus optional candidate maps
and search limits. Exact intertwining, target recovery, initial ordering
and preservation are separate checks. Set `verify: true` with a saved report
to replay it. See [interlacing refinements](../doc/interlacing-refinements.md)
for the coefficient encoding, exact scale intervals and supported preservers.

`check_polynomial_family` always emits `parse_errors`, including `[]` for
coefficient-list input without parse failures.

## Comparing recurrence representations

`find_recurrence_representations` accepts the same polynomial input forms and
top-level search controls as `find_recurrence`. For example, pass
`max_recurrence_length: 3`, `max_derivative_order: 2`, `max_variable_degree: 3`, `max_index_degree: 1`,
`try_denominator: true`, `max_denominator_variable_degree: 0`, `max_denominator_index_degree: 1`, and
`max_candidates: 2000` alongside the rows.

The result uses `polytool.recurrence-representations.v1`, shared with the CLI
and browser. `representations` holds preferred exact fits, `frontier` indexes
the nondominated choices, and `coverage` records requested length/order cells.
The budget applies globally; `budget_exhausted` can return useful partial
results. Denominators are never implicitly enabled in this mode.

Each candidate includes its checked start, actual complexity, held-out count,
and a nested `recurrence_json` object, which `generate_recurrence_rows` and the
other consumers accept as it is. `include_code` is accepted for request
compatibility but does not remove this structural object; the menu does not
generate separate Mathematica/Python/Sage strings.

`evidence: "exact_fit"` means finite-data verification, not an all-rank proof.
One preferred fit is retained per length/order pair; neither the menu nor an
empty cell is a complete description of the annihilating ideal. See the
[recurrence documentation](../doc/cli-recurrence.md#several-recurrence-representations)
for the precise frontier, index, normalization and coverage conventions.

## Complete recurrence spaces

`find_recurrence_spaces` takes `{"request": {...}}`, where the inner object is
exactly the `--space` request documented in the
[recurrence documentation](../doc/cli-recurrence.md#complete-recurrence-spaces-and-certificates).
For example:

```json
{"request": {
  "source": {"coefficients": [["0", "1"]], "seeds": [["1"]]},
  "shapes": [{"kind": "box", "length": 1, "derivative_order": 1,
              "index_degree": 1, "variable_degree": 1, "leading_index_degree": 1}]
}}
```

It returns `polytool.recurrence-spaces.v1` with the full bounded kernel,
independent successor projections, rank certificates and absence duals.
Source-certified positives are conditional on the supplied defining recurrence;
without a source, positives remain finite fits. Negative certificates apply only
to the requested support, and resource exhaustion never proves nonexistence.

`verify_recurrence_spaces` takes `{"report": {...}, "expected_request": {...}}`.
The optional expected request binds verification to independent assumptions;
omitting it checks consistency against the embedded request. It reports
`verified_completed_claims` and `incomplete_shapes`. Both tools enforce the
shared default ceilings (requests may lower them), and a 1 MiB JSON input cap.
The legacy tools and their schemas are unchanged.

The same request also accepts `indexed_source` for monic polynomial-index
sources (`coefficients[lag][n_power][X_power]`), shape kind
`automatic_variable_degree`, and `include_leader_coverage: true`. Reports then
include the common polynomial propagator and its safe prefix cutoff, the
proved RHS X-degree cap preserving all allowed leaders, and the sum-of-squares
leader combination. Index and leader bounds remain explicit; the combination
can increase coefficient degrees. Replay checks these extra certificates.
See the Hermite and automatic-bound examples in the
[recurrence documentation](../doc/cli-recurrence.md#automatic-variable-degree-collective-leaders-and-indexed-sources). No installed
server upgrade is implied by a source checkpoint.

## Coordinate transformations

`transform_recurrence` takes `{"request": {...}}`, where the inner object is the
`polytool recurrence transform` request documented in the
[transformation documentation](../doc/cli-recurrence-transforms.md):

```json
{"request": {
  "oeis_id": "A008292", "row_count": 8, "search": {},
  "transformation": {"kind": "f_polynomial",
    "schedule": {"first_index": 1, "first_degree": 0, "step": 1}}
}}
```

It returns `polytool.recurrence-transform.v1` with the exact row map, inverse
and image conditions, transformed states, exact reconstruction, condition
statuses, the transported rule (`transported_identity`, conditional on the
supplied source rule) and the optional independent fit (`finite_fit`), kept
separately. `verify_recurrence_transform` takes `{"report": {...}}` and replays
it exactly. Both enforce the default resource ceilings and the 1 MiB input cap.

An optional `"root_domain": {}` in the request attaches root-domain
information (root implications with direction and hypothesis statuses, claims
labelled by evidence, the Rolle recurrence match and exact root enclosures);
see the
[root-domain documentation](../doc/cli-recurrence-transforms.md#root-domain-information-for-transformed-results).
Supplied assumptions and the whole section are replayed
by `verify_recurrence_transform`.

`exact_root_enclosures` takes `{"request": {"polynomials": [["0", "-2", "0", "1"]],
"max_width": "1/100", "interval": {"lower": {"value": "-2"}, "upper":
{"value": "2"}}}}` and returns `polytool.root-enclosures.v1`: rational
enclosures with multiplicities, degree, valuation and exact interval verdicts.

## Build

From the repository root:

```sh
cargo build --release --manifest-path mcp/Cargo.toml --target-dir target
```

The binary is:

```text
target/release/polytool-mcp
```

Human-facing command-line help is available without starting the MCP server:

```sh
polytool-mcp --help
polytool-mcp --version
```

Running `polytool-mcp` with no arguments starts the stdio MCP server. In that
mode, stdout is reserved for MCP protocol messages.

## Install

For a local user install, run the installer from the repository root:

```sh
./mcp/install.sh
```

By default the script:

- builds `polytool-mcp` in release mode
- uses `target` under the repository root as the Cargo target directory
- copies the binary to `$HOME/.local/bin/polytool-mcp`
- prints an MCP client configuration snippet with the absolute binary path

Useful options:

```sh
# Install somewhere else
./mcp/install.sh --prefix "$HOME/.local"

# Put the binary directly in a specific directory
./mcp/install.sh --bin-dir "$HOME/bin"

# Use a specific Cargo binary
./mcp/install.sh --cargo /home/user/.rustup/toolchains/stable-x86_64-unknown-linux-gnu/bin/cargo

# Reuse an already-built binary from BUILD_DIR/release/polytool-mcp
./mcp/install.sh --build-dir /tmp/polytool-mcp-target --skip-build
```

If your shell resolves `cargo`, `rustc`, or `rustdoc` through a wrapper that does
not work in your environment, point the installer at the rustup toolchain
binaries directly:

```sh
env \
  RUSTC=/path/to/rustup/toolchain/bin/rustc \
  RUSTDOC=/path/to/rustup/toolchain/bin/rustdoc \
  ./mcp/install.sh --cargo /path/to/rustup/toolchain/bin/cargo
```

On another computer, install Rust with `rustup`, clone the repository, and run
the same installer. Cargo will fetch the Rust dependencies from crates.io.

## MCP client configuration

Use an absolute path to the compiled binary. A typical local configuration is:

```json
{
  "mcpServers": {
    "polytool": {
      "command": "/absolute/path/to/polytool/target/release/polytool-mcp"
    }
  }
}
```

The server writes MCP protocol messages to stdout. Do not add debugging prints to
stdout; diagnostics should go to stderr.

For troubleshooting:

```sh
polytool-mcp --help
polytool-mcp --version
```

## Polynomial input format

All coefficient vectors are in ascending degree order:

```text
[a0, a1, a2] = a0 + a1 t + a2 t^2
```

Most tools accept one of these forms:

```json
{ "coefficients": [1, 11, 11, 1] }
```

```json
{ "expression": "1 + 11t + 11t^2 + t^3" }
```

A polynomial input requires exactly one of `coefficients` or `expression`.
Coefficients are exact integers of any size, given as JSON integers or, for
values outside a client's safe-integer range, as decimal strings (for example
`{ "coefficients": ["1267650600228229401496703205376", 1] }`).  Floating-point
JSON numbers are rejected.

Batch tools accept exactly one of:

```json
{
  "polynomials": [
    { "coefficients": [1, 11, 11, 1] },
    { "expression": "1 + 26t + 66t^2 + 26t^3 + t^4" }
  ]
}
```

```json
{
  "text": "1, 11, 11, 1\n1 + 26t + 66t^2 + 26t^3 + t^4"
}
```

Text batches use the same parser as the library:

- comma-separated coefficients: `1, 2, 3`
- whitespace-separated coefficients: `1 2 3`
- bracketed coefficient lists: `[1, 2, 3]`
- expanded polynomial notation: `1 + 2t + 3t^2`

Blank lines and lines beginning with `#` are ignored in text batches.

## Output format

Every tool returns structured MCP output. `rmcp` also includes the same compact
JSON in a text content block for compatibility with clients that do not read
`structuredContent`.

In 0.7.0, `discover_recurrence_proofs` defaults to a compact library summary.
Pass exactly one of `oeis_id` and `recurrence_json`. `detail: "full"` restores
the complete report unchanged. With a store configured, summaries include
`report: {id, uri, path, bytes}`. Use `verify_recurrence_proofs {report_id}`
for exact replay and `read_report {report_id, select?, max_bytes?}` for
evidence. Without selection it returns an outline of at most 2 KiB; selection
uses RFC 6901 pointers with one optional `*` segment (expanded to concrete
pointers), defaulting to 8 KiB and capped at 64 KiB. Values that do not fit
are omitted and `truncated` is true. Discovery also accepts `select` beside
its summary. Attestations remain conditional; `refute: true` enables the
separate exact BKW refutation stage.

Configure storage with `--report-dir DIR` or `POLYTOOL_MCP_REPORT_DIR`
(the flag wins). No implicit directory is used. `--no-report-store` disables
it. The store writes regular files only, with deterministic SHA-256 ids,
atomic writes and hash-checked reads. Reads refresh modification times.
At startup and every 64 writes, the oldest files are evicted after 14 days or
above 512 MiB. Override these defaults with `--report-max-age-seconds N` and
`--report-max-bytes N`, or `POLYTOOL_MCP_REPORT_MAX_AGE_SECONDS` and
`POLYTOOL_MCP_REPORT_MAX_BYTES`. A failed write gives `report.stored: false`
without failing discovery; disabled storage omits the report block. Missing
handles can be restored by rerunning discovery. Read tools accept report ids
only and never arbitrary filesystem paths.

The server also keeps the typed values behind the reports it stored itself in a
bounded in-memory cache, so a chained `verify_recurrence_proofs {report_id}` or
`read_report` skips re-reading, re-hashing and re-parsing the file (and
`read_report` reuses one parsed view across calls). The bound counts report JSON
bytes, default 64 MiB, least recently used first; set it with
`--report-cache-max-bytes N` or `POLYTOOL_MCP_REPORT_CACHE_MAX_BYTES` (0
disables it). Results never depend on it: a hit requires the stored file to
still exist with the recorded length (and refreshes its modification time like
a read); otherwise, after a restart, and for reports written by another process,
the file is read with the hash check as before. Measured on a 400 KB report
(A184366), `read_report` drops from 2.8 ms to 0.25 ms, while
`verify_recurrence_proofs` is dominated by the exact replay (2.2 s; parsing is
about 0.1% of it). The URI is an identifier;
resource links and resource reads are reserved for a later release.

## Threads

The server can use several threads for one heavy request (the candidate search of
`find_recurrence`, `find_recurrence_representations` and `discover_recurrence_proofs`).
Choose the count at start with `--threads N|auto` or `POLYTOOL_MCP_THREADS=N|auto` (the
flag wins; without either, `POLYTOOL_THREADS` applies, else one thread, as before). The
count is fixed for the process: there is one pool of one size. Those three tools accept
`parallel: false`, which runs that request sequentially; a request can only lower the
setting, never raise it. Results, counters, candidate counts, budget outcomes and
reports do not depend on the thread count or on `parallel`, only the running time does
(`tool_help {"tool": "parallelism"}` states this, and the tool regression suite compares
requests with and without `parallel: false`).

## Concurrency and cancellation

Tool computations run off the protocol loop, on tokio's blocking pool, so
`initialize`, `tools/list`, `tool_help` and cancellation notifications are answered
while long calls run. At most `--max-concurrent-tool-calls N` computations run at once
(or `POLYTOOL_MCP_MAX_CONCURRENT_TOOL_CALLS=N`; the flag wins; default the number of
available CPUs; 1 to 256, since standard input and output share tokio's 512-thread
blocking pool). Later calls wait for a slot in arrival order; `tool_help` never waits.
The bound is independent of `--threads`, which sizes the one pool that parallel regions
of all calls share.

A `notifications/cancelled` for a waiting call removes it from the queue. For a running
call it requests an interruption (`polytool::parallel::InterruptionFlag`, which parallel
regions pass on to their tasks): the computation stops at the next budget point of its
search, frees its slot and sends no response. The budget points are the candidates and
work units of the recurrence searches (`find_recurrence`,
`find_recurrence_representations`, `check_polynomial_family` with a recurrence search,
and the fits inside `search_recurrence_representations` and
`discover_recurrence_proofs`), the steps of `search_recurrence_representations`, the
stages of `discover_recurrence_proofs`, the nodes of `enumerate_real_rooted`,
`recognize_brenti_strip_digraph` and `recognize_pf_network`, the time guards of
`stability_univariate` and `bkw_dominance`, the shapes of `find_recurrence_spaces`, the
supports, representatives and condition searches of `search_implicit_relations`, the
stages of `transform_recurrence_implicit`, the candidates of
`discover_interlacing_refinements`, the stages and checked rows of `bkw_certify`, the
moduli and candidates of `find_veronese_section_lifts` and the steps of
`certify_veronese_section_lift` (also in the replays `verify_implicit_relation_search`,
`verify_recurrence_implicit` and `discover_interlacing_refinements` with `verify`).
Other tools are short or bounded by their input limits; a cancelled call of such a tool
runs to its end and keeps its slot until then. Closing the session interrupts every running call the same way. Interruption never
changes the result of a call that is not cancelled.

A panic in a tool body is answered with a JSON-RPC internal error (`-32603`, message
`tool `NAME` panicked: ...`) for that call; the server keeps serving. The tests set
`POLYTOOL_MCP_TEST_HOOKS=1`, which enables two unlisted test tools
(`test_hook_wait_for_interruption`, `test_hook_panic`); clients never need it.

`list_oeis_sequences` defaults to 50 entries and fields `id,name,status`.
Use `query` (case-insensitive id/name substring), `status`, `layout`, `limit`
(1–1000), `offset` and `fields` (`["*"]` for all metadata). `count` is this
page's count, `total` is the filtered count and `next_offset` is null at the
end. Experimental entries still need `include_experimental: true`.
`get_oeis_sequence` always includes canonical `recurrence_json` as an object;
generated code requires `include_code: true`.

Integer values that may exceed machine size are serialized as strings. Rational
values are serialized as strings such as `"3/2"` or `"1"`.

For batch tools, invalid polynomial lines become per-item errors. Invalid
top-level request shapes, such as providing both `text` and `polynomials`, are
reported as MCP invalid-params errors. Arguments that do not deserialize into
the tool's input type (wrong JSON types or unknown fields) are instead returned
as a tool result with `isError: true` and a `failed to deserialize parameters:
...` text block, so that clients can show them to the model.

## Exponential-family rows

`generate_exponential_rows` accepts `{"request":{"family":{"unmarked":
{"kind":"sizes","sizes":[1,2]},"marked":{"kind":"sizes","sizes":[7]}},
"rows":[304,305],"check":"first_failure","summary":true}}`.
It returns exact rows/checks and separately labelled symbolic routes.
See [the guide](../doc/cli-exp-rows.md) for all schemas, bounds and finite-rank
certificates. `tool_help` exposes that guide as well. Inputs are bounded to
512 rows, rank 1000, generation degree 256 or checked degree 64, 65536 total
coefficients and 256-bit structured-weight rationals; composed ranks are capped at 128.
Finite success is evidence only; k=8 obstruction claims remain under review.

Series expressions are also accepted by `generate_exponential_rows`, for example
`{"kind":"series_expression","expression":"exp(z)-1-z-z^2/2"}` for either
block specification. The shared [expression grammar](../doc/cli-exp-rows.md#exact-series-expressions)
includes exact rational arithmetic, exp/log/inverse, composition, derivatives,
finite polynomial truncation, and ordinary/exponential coefficient lists.
Expression inputs are bounded to rank 128, 2048 bytes, 128 nodes, depth 16,
exponents/list degrees 64, derivative lookahead degree 144, and 4096 bits per
literal/intermediate numerator or denominator. Sign diagnostics distinguish
structural nonnegativity from finite negative witnesses or unknown signs.

## Tools

### Implicit relations and equivalent representations

| Tool | Input and result |
| --- | --- |
| `assess_generating_description` | Structured `description` with seeds and defining relations; assesses all-index uniqueness and remaining obligations. A finite fit alone is not a generating description. |
| `transform_recurrence_implicit` | Structured `request` for an exact diagonal coefficient map or derivative antecedent; returns `polytool.recurrence-implicit.v1` with transported relations and reconstruction evidence. |
| `verify_recurrence_implicit` | Saved `report` from the implicit transform; rechecks the recorded algebra and reconstruction. |
| `search_implicit_relations` | Structured `request` with source rows/rule and bounded operator shapes; returns `polytool.recurrence-implicit-search.v1`, including exact relation and completeness evidence where available. |
| `verify_implicit_relation_search` | Saved implicit-search `report`; replays the search and embedded certificates. |
| `search_recurrence_representations` | Structured `request` with `source_recurrence`, `oeis_id`, or finite `rows`, transformation list and `limits`; bounded queue search returns ranked scalar/vector descriptions, edges and explicit budget events in `polytool.recurrence-representation-search.v1`. |
| `verify_recurrence_representation_search` | Saved representation-search `report`; regenerates the search, replays each transform and complete-space certificate, and reconstructs source rows. |

The structured requests follow the library schemas, documented in the
[implicit transform guide](../doc/cli-recurrence-transforms.md) and
[representation search guide](../doc/cli-recurrence-representations.md).
Each replay tool returns `verified: true` only after its checks pass; a
verified finite fit retains its finite scope.

### Catalog generation and network certificates

- `generate_oeis_rows`: `{"id":"A008292","count":8}` generates exact
  coefficient strings, with native indices. Optional `from_index` selects
  the native starting row; the skipped and the returned rows together are
  at most 200 (`from_index + count <= first index + 200`). The old names
  `rows` and `first_row` are accepted. Experimental records require
  `include_experimental: true`.
- `recognize_pf_network`: polynomial rows (`text` or `polynomials`) and
  bounded step/search options; searches height-invariant planar networks.
  A verified network gives PF/real-rooted nonpositive rows for the supplied
  prefix. An exhausted search is inconclusive; it does not refute PF.
- `check_left_production_matrix`: polynomial rows starting with degree zero
  or one; at most 32 rows. Computes the exact left production block and
  checks TNN, regenerated rows and Toeplitz windows. A successful certificate
  proves PF rows for this finite triangle; a failure rejects this sufficient
  criterion only. The response includes a network or a failure witness.

### CLI and library scope

MCP exposes a bounded selection of library operations; complete CLI parity is
not a policy. Direct `bkw effective` GF/factorization requests and
`bkw effective --verify` remain CLI/library operations: their elimination and
supplier searches do not yet have a dedicated MCP request budget contract.
`discover_recurrence_proofs` can still use the effective-BKW route on a
recurrence, and its recorded route can be replayed through
`verify_recurrence_proofs`.

`stability verify` also remains CLI/library only. `stability_univariate`
computes new certificates under MCP limits (degree 32, 256-bit rational parts,
batch 512); it does not accept arbitrary saved certificates for replay.
Use `polytool stability verify` or the exact-stability library verifier for
that operation. `read_report` retrieves stored evidence without verifying it.


### `parse_polynomials`

Parse and normalize one or more polynomials.

Example arguments:

```json
{
  "text": "1, 11, 11, 1\n1 + 2t + t^2"
}
```

Returns `items`, each with `index`, `ok`, and either normalized polynomial data
(`polynomial`, `coefficients` as decimal strings, `degree`) or an `error`.
Coefficients of any size are accepted.

### `check_polynomial_family`

Run the common research checks in one exact batch.  The tool accepts either
explicit polynomials, text input, or one of the built-in standard sequences.
It reports polynomial properties, consecutive interlacing data, optional finite
`Lace(A)` total-nonnegativity checks, and optional recurrence search.  It also
returns a Markdown summary suitable for a project note.

Example with a generated sequence:

```json
{
  "sequence": "eulerian",
  "max_n": 6,
  "options": {
    "require_real_rooted": true,
    "require_gamma_positive": true,
    "check_consecutive_interlacing": true
  }
}
```

Example with the Athanasiadis--Wagner pairwise-but-not-fully-interlacing
triple:

```json
{
  "polynomials": [
    { "coefficients": [2, 1] },
    { "coefficients": [8, 6, 1] },
    { "coefficients": [3, 4, 1] }
  ],
  "lace": {
    "block_rows": 1,
    "block_columns": 3,
    "max_minor_size": 3,
    "include_matrix": true
  }
}
```

The `all_required_checks_passed` field uses conservative defaults:
real-rootedness is required, while gamma-positivity, log-concavity,
palindromicity, and consecutive interlacing are reported but only required
when their `require_*` flags are set.  A requested `lace` check is required to
be TNN, and a requested recurrence search is required to find a recurrence.

All inputs (`polynomials`, `text` and the generated `sequence` rows) may have
coefficients of any size.  The per-polynomial `coefficients`, the
`gamma_coefficients` and the optional `lace.matrix` are returned as decimal
strings; the gamma expansion of a palindromic row is exact even when its gamma
coefficients exceed 64 bits.  The bounded-minors Lace check and the recurrence
search use exact arithmetic for any size.
The `lace` truncation is limited to 16384 matrix rows and 16384 block columns
(each on its own, so `block_columns: 0` does not admit an arbitrary `block_rows`),
16384 matrix cells and 250000 checked minors; a larger request is reported in
`lace.error`.

### `polynomial_properties`

Compute standard properties for each input polynomial:

- real-rooted
- simple roots
- palindromic, ignoring initial zeros
- gamma-positive, ignoring initial zeros
- gamma coefficients
- log-concave
- ultra-log-concave

This tool accepts arbitrary-size integer coefficients.  In explicit
`polynomials` input, write coefficients that may exceed `i64` as strings.
Returned coefficients and gamma coefficients are strings so JSON clients do not
lose precision.

Returns `items`, one per input: `index`, `ok` (and `error` when the input does
not parse), then the fields of `polytool properties --json`: `polynomial`
(display text), `coefficients`, `degree`, the verdicts and `gamma_coefficients`
(`null` when the polynomial is not palindromic).  The zero polynomial has
`coefficients: []` and `degree: null`.  Without the `ok` keys the document
equals the CLI's (see "Shared output shapes" below).

Example arguments:

```json
{
  "polynomials": [
    { "coefficients": [1, 11, 11, 1] },
    { "coefficients": ["1000000000000000000000000000000000000000000", "2", "1"] }
  ]
}
```

### `coefficient_tests`

Check Newton inequalities and Kurtz's sufficient condition for each polynomial.
When Kurtz holds, the response marks that the criterion implies real-rootedness.
Each item carries `index`, `ok`, the polynomial's `polynomial`, `coefficients`
and `degree`, and the criteria `newton` and `kurtz` (`reason` is `null` when a
criterion applies), as in `polytool coefficient-tests --json`.

Example arguments:

```json
{
  "text": "1000,1110,111,1\n1,4,6,4,1"
}
```

### `check_interlacing_pair`

Check strict and weak interlacing for two polynomials.

This tool accepts arbitrary-size integer coefficients.  In explicit coefficient
input, write coefficients that may exceed `i64` as strings.

Example arguments:

```json
{
  "p": { "coefficients": [-2, 1] },
  "q": { "coefficients": [3, -4, 1] }
}
```

Returns normalized `p` and `q` (each `{polynomial, coefficients, degree}`), plus
`strict`, `weak`, and a status string.
Returned coefficients are strings so JSON clients do not lose precision.
`strict` and `weak` can be `null` when degrees are incompatible or a required
real-rootedness condition fails.

Example with coefficients beyond `i64`:

```json
{
  "p": { "coefficients": ["-100000000000000000000", "1"] },
  "q": {
    "coefficients": [
      "9999999999999999999999999999999999999999",
      "-200000000000000000000",
      "1"
    ]
  }
}
```

### `check_interlacing_sequence`

Apply `check_interlacing_pair` to consecutive pairs in a batch.

This tool accepts arbitrary-size integer coefficients and returns normalized
polynomials with string coefficients.

Clients implemented in JavaScript should quote coefficients outside
`[-9007199254740991, 9007199254740991]`.  An unquoted larger value may already
have been rounded before the MCP request reaches Rust; the server rejects a
floating-point JSON value with an actionable diagnostic instead of treating it
as exact.  For large local batches, the compiled `polytool interlacing` CLI can
also read comma-separated arbitrary-size integers directly from standard
input, avoiding JSON serialization entirely.

Example arguments:

```json
{
  "text": "1, 4, 1\n1, 11, 11, 1\n1, 26, 66, 26, 1"
}
```

Returns parsed `items` (`index`, `ok`, `polynomial`, `coefficients`, `degree`)
and pairwise `pairs` (`pair_index`, `left_index`, `right_index`, `ok`, then the
fields of `check_interlacing_pair`; a pair next to an input that does not parse
has `ok: false` and `error` instead), as in `polytool interlacing --json`.

### `check_interlacing_profile`

For each row, check previous rows backward and stop at the first failure.  This
is useful for quickly profiling how long the local interlacing chain persists.

This tool accepts arbitrary-size integer coefficients and returns normalized
polynomials with string coefficients.

Example arguments:

```json
{
  "text": "1\n1, 1\n1, 2, 1\n1, 0, 1"
}
```

Returns `items`, one per input, as in `polytool interlacing-profile --json`:
`index`, `ok`, the polynomial's `polynomial`, `coefficients` and `degree`,
`previous_count`, `checked_previous_count`, `interlacing_previous_count`,
strict/weak counts, the successful previous indices, and the checked pair
reports `previous`.  The checked pair reports are ordered backward from the
immediately previous row and include the first failure when there is one.  An
input that does not parse is an error item and ends the backward scan of every
later row.

### `real_roots`

Return rational midpoint representatives from the existing Sturm isolation
helper, or `real_rooted: false`.  Midpoints are neither roots nor certified
bounds; use `exact_root_enclosures` for certified enclosures.

Example arguments:

```json
{
  "polynomials": [
    { "expression": "t^2 - 1" },
    { "expression": "t^2 + 1" }
  ]
}
```

Coefficients of any size are accepted; the returned normalized polynomial has
its coefficients as decimal strings.

### `find_recurrence`

Search adaptively for a recurrence in a polynomial sequence.

Provide exactly one input source:

- `coefficients`: dense coefficient vectors, one polynomial per row;
- `expressions`: polynomial expressions such as `"1 + 4*x + x^2"`;
- `polynomials`: explicit polynomial objects (`coefficients` or `expression`);
- `text`: newline-separated polynomial data.

Integer coefficients of any size are accepted in every form (as JSON integers or
decimal strings); `coefficients` rows may also contain exact rational strings.
`find_recurrence_representations` takes the same inputs and names each row that
fails to parse in its error.

Flat compact-result example (all search controls are top-level):

```json
{
  "coefficients": [[1], [2], [4], [8], [16]],
  "min_recurrence_length": 1,
  "max_recurrence_length": 1,
  "max_variable_degree": 0,
  "max_index_degree": 0,
  "max_derivative_order": 0,
  "max_candidates": 1,
  "include_code": false
}
```

Explicit polynomial example:

```json
{
  "polynomials": [
    { "coefficients": [1] },
    { "coefficients": [1] },
    { "coefficients": [2] },
    { "coefficients": [3] },
    { "coefficients": [5] },
    { "coefficients": [8] }
  ]
}
```

The raw `tools/list` schema exposes every search control as an ordinary
top-level property:

- `skip_prefix`: ignore leading input rows;
- `min_recurrence_length`, `max_recurrence_length`: recurrence-length bounds;
- `min_variable_degree`, `max_variable_degree`: polynomial-variable degree bounds;
- `min_index_degree`, `max_index_degree`: recurrence-index degree bounds;
- `min_derivative_order`, `max_derivative_order`: derivative-order bounds;
- `try_inhomogeneous`: search for an additive inhomogeneous term;
- `min_inhomogeneous_variable_degree`, `max_inhomogeneous_variable_degree`: its variable-degree bounds;
- `min_inhomogeneous_index_degree`, `max_inhomogeneous_index_degree`: its index-degree bounds;
- `try_denominator`: search for a nonconstant left-hand denominator;
- `try_alternating_sign`: search terms multiplied by `(-1)^n`;
- `try_laurent`: after the historical passes, also try left-hand factors
  with a power `x^e` and other normalization charts (default true in the
  MCP tools; the library default is false);
- `max_laurent_power`: largest such power `e` (default 2);
- `max_denominator_variable_degree`, `max_denominator_index_degree`: denominator degree bounds;
- `min_equation_margin`: minimum excess of equations over unknowns;
- `fit_extra_rows`: add rows to the fit before holdout verification;
- `no_held_out_rows`: disable holdout verification;
- `modular_prefilter`: enable the modular inconsistency prefilter;
- `max_candidates`: deterministic outer-candidate budget.

The abbreviated names used up to version 0.6.0 (`min_rec_len`, `max_var_deg`,
`max_idx_deg`, `max_diff_deg`, `min_inhomo_var_deg`, `max_denom_idx_deg`,
`max_laurent_x_power`, `min_margin`, `no_verify`, ...) are still accepted as
aliases; see "Renamed request fields" in `doc/mcp.md`.

For compatibility, the same search controls may still be nested under
`options`. If a field is supplied in both places, its top-level value wins:

```json
{
  "coefficients": [[1], [2], [4], [8], [16]],
  "options": { "max_recurrence_length": 3, "max_variable_degree": 0 },
  "max_recurrence_length": 1
}
```

`verbose` is intentionally not exposed through MCP, so the server never writes
search traces into the stdio protocol stream.
`modular_prefilter` defaults to `true`; set it to `false` only when comparing
against the slower exact-only search path.
`max_candidates` is the same deterministic outer-candidate budget as the CLI
option: zero evaluates no candidates, the Nth candidate may succeed, and
exhaustion is returned only if another candidate remains. Omitting it preserves
the unbounded search.

When a recurrence is found, the response includes:

- `recurrence`: compact plaintext recurrence
- `latex`
- `mathematica`
- `sage`
- `python`: exact standalone Python code using `fractions.Fraction`
- `recurrence_json`: the found recurrence record with initial values, as an
  object, suitable for `generate_recurrence_rows` or `polytool recurrence
  generate`
- search metadata such as `unknowns`, `equations`, `fit_polynomials`,
  `verification_polynomials`, `candidates_tried`, and `candidates_considered`

`recurrence_json` is always present when a recurrence is found. The generated
code (`mathematica`, `sage`, `python`) is opt-in: set `include_code: true`.

Every response includes a `status`: `found`, `not_found`,
`budget_exhausted`, or `invalid_input`. In particular, `budget_exhausted` is
distinct from completing the configured search space with `not_found`.

When the found recurrence matches a supported interlacing theorem, the
additive field `theorem_matches` lists conditional theorem-match objects (the
same objects as in `polytool.recurrence-theorems.v1`, see
`recurrence_theorems`); the field is omitted otherwise. Rows after
`skip_prefix` are labeled from 1, as in `recurrence_json`. A match states the
exactly checked hypotheses, the conclusion, the interlacing window, a finite
comparison of the supplied rows with the canonical boundary rows, and the
remaining obligations. It is separate from the finite-fit statistics and never
proves that the recurrence holds for all `n`.

### `generate_recurrence_rows`

Generate or extend coefficient rows from `recurrence_json` returned by
`find_recurrence`.

Example arguments:

```json
{
  "recurrence_json": { "...": "the recurrence_json object returned by find_recurrence" },
  "count": 20
}
```

Use exactly one of (the old names `rows` and `additional` are accepted):

- `count`: total number of rows to return, including initial rows;
- `additional_count`: append this many rows after the initial rows.

The response contains `first_index`, `row_count`, and `polynomials`, where
coefficients are exact rational strings in ascending powers of `t`.

### `recurrence_theorems`

Check a supplied `recurrence_json` record (`polytool.recurrence.v1`, e.g. from
`find_recurrence`) against the supported interlacing theorems:

- `weighted_renewal_window`: `P_n = sum_j r_j t^j P_(n-1-ell*j)` with `r_0 = 1`,
  nonnegative coefficients and real-rooted `R(z) = sum_j r_j z^j`;
  `P_n << P_(n+s)` for `d*s <= d*ell+1`, `d = deg R`;
- `fixed_delay_predecessor_window`: `P_n = P_(n-1) + w(n) t P_(n-L)` with `w`
  polynomial in `n` and certified nonnegative on every integer `n >= 1` (exact
  Taylor-shift certificate, not sampling); `Q_A << Q_B` for `B - A <= L`, with
  canonical boundary `Q_(max(0, n-L))`.

Example arguments: `{"recurrence_json": "{ ... }"}`. The response uses
`polytool.recurrence-theorems.v1`: `recurrence_json`, `finite_evidence`
(always `finite_evidence_only`), `theorem_matches` and `rejected_theorems`
(theorem and reason). Each match has `theorem`, `status:
"conditional_theorem_match"`, `family`, `hypotheses` (each with its exact
`check`), `conclusion`, `window` (`inequality`, `max_step`, `statement`),
`boundary` (`status` `canonical`, `canonical_after_relabel`, `mismatch` or
`insufficient_rows`, with the contract and row counts),
`remaining_obligations`, `proof_status: "paper_proof_not_lean_checked"` and
`reference`. Predecessor matches embed the replayable `variable_predecessor`
certificate.

### `find_veronese_section_lifts`

Search for parent sequences `P_n(x)` whose Veronese coefficient section
`V_(r,j)(P_n)(y) = sum_k [x^(r k + j)] P_n(x) y^k` is the sequence `Q_n(y)` of
a supplied `recurrence_json` record (`polytool.recurrence.v1`), for every
`n >= n0`.  A real-rooted parent with coefficients of one sign has zero or
real-rooted sections, so a lift can transfer real-rootedness to `Q_n`.

Supported input: derivative-free terms without `(-1)^n` factors and with
coefficients independent of `n`, a constant or no denominator, no
inhomogeneous term, order at most 12.  Optional bounds: `max_modulus` (2 to 6,
default 4), `parent_rows` (parent rows checked exactly, default 12, at most
64) and `max_candidates` (candidate parents per modulus, default 256, at most
4096).

Example arguments:

```json
{
  "recurrence_json": "{\"schema\":\"polytool.recurrence.v1\",\"first_index\":0,\"initial_polynomials\":[[\"1\"],[\"1\"]],\"recurrence\":{\"terms\":[{\"offset\":1,\"deriv_order\":0,\"sign\":\"none\",\"coeff\":{\"coeffs\":[[\"2\"]]}},{\"offset\":2,\"deriv_order\":0,\"sign\":\"none\",\"coeff\":{\"coeffs\":[[\"-1\",\"1\"]]}}]}}",
  "max_modulus": 3
}
```

The response is `polytool.recurrence-veronese-lifts.v1`:
`input_characteristic_polynomial` (`[i][j]` is the coefficient of `L^i y^j`,
exact strings) with `input_characteristic_polynomial_text`, `lifts`,
`rejected_candidates`, `skipped_moduli`, `exhausted_budget` and, when supplied
rows that do not follow the recurrence were dropped, `tail_first_index`.  Each
lift has `modulus`, `residue`, `status` (`proved_product_parent`,
`proved_parent_route`, `parent_real_rootedness_open`, `parent_row_zero`, `parent_row_mixed_signs` or
`parent_row_not_real_rooted`), `failing_row_index`, `statement`, the parent
characteristic polynomial `G(L, x)`, the section characteristic polynomial
`N(L, y)` and the `cofactor` `chi / N` (each with a `_text` form),
`parent_recurrence` (a `polytool.recurrence.v1` record with the parent seeds,
accepted by `generate_recurrence_rows`) and `parent_row_check`.  For the
example the first lift is `G = L - 1 - x` with seed `1`, the parent `(1 + x)^n`,
status `proved_product_parent`.  It and `proved_parent_route` (an open parent
proved by the shared parent provers) are proofs; an open status
is finite evidence, and an empty `lifts` list means only that the bounded
search found nothing.

### `certify_veronese_section_lift`

Certify one candidate lift `Q_n = lambda(n) V_(r,j)(P_(n+s))` of the sequence
`Q_n(y)` of a supplied `recurrence_json` (`polytool.recurrence.v1`; index-
dependent coefficients, derivatives on earlier rows and a denominator
`f(n, y)` are allowed; homogeneous, no `(-1)^n` factors, order at most 12),
and try to prove its parent.  The `candidate` object has `modulus` (2 to 4),
`residue`, `parent` (a `polytool.recurrence.v1` record whose denominator is
free of `x`), `index_shift` (`|s| <= 4`, default 0) and `gauge`
(`{"kind": "none"}` (default), `{"kind": "ratio", "numerator": [...],
"denominator": [...], "initial_value": "..."}` for
`lambda(n)/lambda(n-1) = a(n)/b(n)` and `lambda(n0)`, or `{"kind": "closed",
"numerator": [...], "denominator": [...]}`; ascending exact strings in `n`).
Optional: `checked_rows` (default 16, at most 64), `attestations` (at most 8
objects `{"label", "recurrence", "first_index", "statement", "source"}`) and
`try_root_domain` (default true).

Example arguments (the even sections of `(1 + x)^n`):

```json
{
  "recurrence_json": "{\"schema\":\"polytool.recurrence.v1\",\"first_index\":0,\"initial_polynomials\":[[\"1\"],[\"1\"]],\"recurrence\":{\"terms\":[{\"offset\":1,\"deriv_order\":0,\"sign\":\"none\",\"coeff\":{\"coeffs\":[[\"2\"]]}},{\"offset\":2,\"deriv_order\":0,\"sign\":\"none\",\"coeff\":{\"coeffs\":[[\"-1\",\"1\"]]}}]}}",
  "candidate": {
    "modulus": 2,
    "residue": 0,
    "parent": {"schema": "polytool.recurrence.v1", "first_index": 0,
               "initial_polynomials": [["1"]],
               "recurrence": {"terms": [{"offset": 1, "deriv_order": 0, "sign": "none",
                                         "coeff": {"coeffs": [["1", "1"]]}}]}}
  }
}
```

The response is `polytool.recurrence-veronese-certificate.v1`: `candidate`,
`input_first_index`, `identifying_rows`, `rows_compared`, `identity`
(`status` `certified` with `kind: "forward_division"` and the replayable
`certificate`, `supported_by_rows` with `rows`, or `refuted` with `index`),
`parent_proof` (`status` `proved`, `conditional_on_attestation`, `not_proved`
or `refuted`, the `route` `periodic_product`, `paper_theorem`, `root_domain`
or `attestation`, every `attempt` and the checked parent rows), `verdict`
(`proved`, `conditional_on_attestation`, `identity_certified_parent_open`,
`identity_certified_parent_refuted`, `identity_supported_by_rows` or
`identity_refuted`), `statement`, `lean_replay: "not_attempted"` and `notes`.
Only `proved` shows that every `Q_n` is zero or real-rooted with nonpositive
roots; `supported_by_rows` is finite evidence.  For the example the verdict
is `proved` by a periodic product parent.

### `resultant`

Compute the exact resultant of two polynomials.

This tool accepts arbitrary-size integer coefficients. In explicit coefficient
input, write coefficients that may exceed `i64` as strings. Returned normalized
polynomial coefficients and the resultant are strings.

Example arguments:

```json
{
  "p": { "coefficients": [1, 0, 1] },
  "q": { "coefficients": [-1, 1] }
}
```

### `discriminant`

Compute exact discriminants for one or more polynomials.

This tool accepts arbitrary-size integer coefficients. In explicit coefficient
input, write coefficients that may exceed `i64` as strings. Returned normalized
polynomial coefficients and discriminants are strings.

Example arguments:

```json
{
  "text": "1, 0, -3, 1\n-1, 0, 1"
}
```

### `ehrhart_hstar`

Convert between h*-vectors and Ehrhart polynomial coefficient vectors.

h*-vectors and common-denominator numerator vectors accept arbitrary-size
integer entries. Entries that may exceed `i64` should be sent as strings. The
returned h*-vector and Ehrhart coefficients are exact strings.

h*-vector to Ehrhart polynomial:

```json
{
  "mode": "hstar_to_ehrhart",
  "hstar": [1, 1, 0]
}
```

Ehrhart polynomial to h*-vector using rational strings:

```json
{
  "mode": "ehrhart_to_hstar",
  "ehrhart_coefficients": ["1", "2", "1"]
}
```

Ehrhart polynomial to h*-vector using a common denominator:

```json
{
  "mode": "ehrhart_to_hstar",
  "numerator_coefficients": [2, 3, 1],
  "denominator": 2
}
```

### `analyze_decomposition`

Analyze symmetric decomposition, R-transform data, interlacing checks, and
magic-basis coordinates.  Coefficients of any size are accepted, and the
returned polynomials (`coefficients`, `reciprocal`, `a`, `b`, the f-polynomial
and R-transform data) list their coefficients as decimal strings.

Example arguments:

```json
{
  "polynomials": [
    { "coefficients": [1, 3, 1] }
  ]
}
```

### `hstar_inequalities`

Check named Ehrhart h*-vector inequalities.  The report includes basic
conditions, Stanley, Hibi and Stapledon inequalities, the Balletti-Higashitani universal
Scott inequality when applicable, and Stapledon-derived nonnegativity checks.
Failures include the named inequality and reference text.  `dimension` is at
most 4096 (larger values are rejected as invalid parameters).

Example arguments:

```json
{
  "text": "1,20,1,0",
  "dimension": 3
}
```

### `cyclic_sieving`

Profile or check one polynomial against one cyclic group order.  If
`fixed_counts` is omitted, the tool returns exact root-of-unity evaluations.  If
`fixed_counts` is supplied, it checks the CSP equalities.  Alternatively,
`orbit_sizes` (a multiset of divisors of `order`) describes a concrete action;
it is converted to fixed-point counts and also compared orbit by orbit
(`orbit_sizes_check`).  The response always includes `orbit_decomposition`
(Alexandersson--Amini, arXiv:1804.01447): the reduced residues `f mod q^n - 1`,
`integral` (Desarmenien: `c_j = c_gcd(j,n)`) with `violating_classes`, the
predicted `orbits` (`orbit_count` `a_r` and `element_count` `S_k`), the
`fixed_points`, `natural_coefficients`, `cone_condition` (all orbit counts
nonnegative) and `realizable`.  All integers are strings.

```json
{
  "polynomial": { "coefficients": [1, 1] },
  "order": 2,
  "fixed_counts": [2, 0]
}
```

### `bicyclic_sieving`

Bicyclic sieving for `C_n1 x C_n2` and `f(q, t)` given as a matrix with
`matrix[i][j]` the coefficient of `q^i t^j`.  The tool reduces modulo
`(q^n1 - 1, t^n2 - 1)`, evaluates exactly at all root-of-unity pairs, reports
`integral`, and if `c_(j1,j2) = c_(gcd(j1,n1),gcd(j2,n2))` the coordinates
`product_coordinates` in the basis `h_r1(q) h_r2(t)`.  These are not orbit
counts and may be negative (`1 + q t` on `C_2 x C_2` gives `1, -1, -1, 2`).
With `fixed_table` (an `n1 x n2` table of `fix(g1^d1 g2^d2)`) it checks the CSP
equalities and lists `mismatches`.

```json
{
  "matrix": [[1, 0], [0, 1]],
  "q_group_order": 2,
  "t_group_order": 2,
  "fixed_table": [[2, 0], [0, 2]]
}
```

### `cyclic_sieving_sequence`

For a sequence `P_n(q)`, profile candidate orders
`n-2,n-1,n,n+1,n+2,n+3` by default.  Use `first_index` when the first input row
is not indexed by zero.  Optional fixed counts are keyed by `index` and `order`.
Every positive candidate order `first_index + position + offset` must be at most
10000, as for `cyclic_sieving`; non-positive orders are skipped, and an index
that overflows is rejected as an invalid parameter.

```json
{
  "text": "1,1\n1,1,1",
  "first_index": 2
}
```

### `check_tnn_network`

Decide exactly whether the coefficient triangle `r_{n,k} = [t^k] P_n` of monic
rows `P_0, P_1, ...` with `deg P_n = n` is lower-unitriangular and totally
nonnegative (TNN).  Give exactly one of `polynomials`, `text` (both as monic
rows; `P_0 = 1` is prepended when the first row has degree 1) or `matrix`
(a square lower-triangular matrix, or triangular rows with `n + 1` entries in
row `n`).  At most 128 rows.

The response has `input_mode`, `input_rows`, `prepended_p0`,
`coefficient_matrix`, `tnn`, `failure` (`kind`, `message`, `row`, `col`,
`value`, and for `kind = "not_tnn"` a `witness` minor with zero-based `rows`,
`cols` and exact `value`), `lambda` (weights of the canonical planar network
`Gamma_N(lambda)`; `lambda[n][k]` is the weight of the vertical edge
`(n+1,k) -> (n,k)`), `certificate_verified` (the network's path matrix
re-evaluates exactly to the input), optional `chain`, and a fixed `note`.
Integers and rationals are strings.

With `"chain": true` the response adds the chain polynomials `p_0 = 1`,
`p_n = t * sum_{k<n} r_{n,k} p_k` with `real_rooted`,
`roots_in_minus_one_zero`, consecutive `interlacing`, `conclusion_holds` and
`contradicts_theorem`.  Brändén--Saud Maia Leite (arXiv:2412.06595,
Theorem 3.7) prove the conclusion whenever the triangle is TNN.

Guardrail: TNN of the triangle does **not** make the row polynomials
real-rooted.  `[[1,0,0],[1,1,0],[1,1,1]]` is TNN (`lambda = [["1"], ["1", "0"]]`)
although its last row is `1 + t + t^2`; the tool reports no row
real-rootedness at all.

```json
{
  "text": "1,1\n1,2,1\n1,3,3,1",
  "chain": true
}
```

Pascal's triangle gives `tnn: true`, every `lambda` weight `"1"`, and chain
polynomials `1, t, t + 2t^2, t + 6t^2 + 6t^3` that are real-rooted in
`[-1, 0]` and interlace.  The matrix `[[1], [1, 1], [2, 0, 1]]` gives
`failure.kind = "not_tnn"` with the witness rows `[1, 2]`, columns `[0, 1]`,
value `"-2"`.

### `recognize_brenti_strip_digraph`

Search exactly for a planar strip digraph (edges from column `x` to `x + 1`
depending only on the height, with monotone targets) whose path counts from
`(0,0)` to `(n,k)` are the coefficients of the input rows.  Give `polynomials`
or `text` (rows `P_1, P_2, ...` with `P_0 = 1` implicit, or `P_0, P_1, ...`
with `first_index: 0`).  Optional bounds: `max_target_span`, `weights`
(`"rational"` or `"integer"`), `max_search_nodes` (default and maximum
1000000) and `max_integer_search_nodes` (default 10000, maximum 100000).  At
most 64 rows of degree at most 64.

The response has `options`, `rows`, `verdict` (`certified`,
`impossible_within_bounds` or `inconclusive`), `certified`, `digraph`
(`num_heights`, `outgoing[y]` as `{to, weight}`), `row_indices`,
`certificate_verified`, `supports_checked`, `obstruction`, `reason`,
`message` and a fixed `note`.

Guardrail: a certificate proves, by Lindström--Gessel--Viennot, that the
coefficient matrix of `P_0, ..., P_N` is TNN.  It does **not** prove that the
rows are real-rooted or Pólya frequency sequences: `[1 + t, 1 + t + t^2]` is
certified.  Brenti's PF theorem needs digraphs invariant under height shifts,
which these are not.  Only the supplied prefix is covered.

```json
{
  "text": "0,1\n0,1,1\n0,1,3,1\n0,1,7,6,1",
  "weights": "integer"
}
```

The Stirling rows are certified with edges `y -> y` of weight `y` and
`y -> y + 1` of weight 1; the Eulerian rows `1,1\n1,4,1\n1,11,11,1` are
`impossible_within_bounds`.

### `generate_sequence`

Generate standard polynomial sequences.

Generated coefficients use arbitrary-size integers and are returned as strings.

Supported `sequence` values:

- `eulerian`
- `narayana`
- `type_b_eulerian`
- `chebyshev_t`
- `chebyshev_u`
- `hermite`

Example arguments:

```json
{
  "sequence": "eulerian",
  "max_n": 6
}
```

### `enumerate_real_rooted`

List every real-rooted integer polynomial of one degree with prescribed
leading coefficients (the Greaves--Syatriadi derivative-tower search with exact
certified endpoints; the same operation as `polytool enumerate-real-rooted`).
Reducible polynomials and repeated roots are included.

Example arguments:

```json
{
  "degree": 3,
  "leading_coefficients_descending": [1, 0, -3],
  "max_results": 100
}
```

`leading_coefficients_descending` lists `a_0, a_1, ..., a_(t-1)` of
`a_0 x^n + a_1 x^(n-1) + ... + a_n` in **descending** order, with
`3 <= t <= n + 1` and `a_0 != 0` of either sign (JSON integers or exact decimal
strings; `leading_desc` is accepted as an alias). The result has the fields of
the CLI's JSON output: `command`, `degree`, `leading_coefficients_descending`,
`output_coefficient_order` (always `ascending`), `status`, `limit_reached`,
`limits`, `count`, `polynomials` and `stats`. Each polynomial is a list of exact
integer strings `c_0, ..., c_n` in **ascending** order, sorted
lexicographically by `(a_t, ..., a_n)`; for the example the five polynomials
`x^3 - 3x + c`, `c = -2, ..., 2`.

`status` is `complete` (the full set, possibly empty) or `resource_limit` (an
initial segment of the full sorted set; `limit_reached` is `max_nodes`,
`max_results` or `max_coefficient_bits`). The server enforces ceilings that the
CLI does not: degree at most 32, at most 256 bits per prescribed coefficient,
`max_search_nodes` (alias `max_nodes`) default 5000 and at most 25000,
`max_results` default 500 and at most 2000, `max_coefficient_bits` default 1024 and at most 2048. A larger value
is an `invalid_params` error, and the budgets cannot be lifted. A complete
enumeration is a certified finite computation for one prefix, not a statement
about a family.

## Development

Run the MCP server tests:

```sh
cargo test --manifest-path mcp/Cargo.toml
```

Run the polytool baseline checks:

```sh
cargo test
cargo test --manifest-path web/Cargo.toml
```

Format the MCP package:

```sh
cargo fmt --manifest-path mcp/Cargo.toml
```

## Support

Report issues in the Git repository, or contact Per Alexandersson
(@PerAlexandersson, <per.w.alexandersson@gmail.com>).

## General recurrence proof discovery

`matrix_orbit` takes a structured `request` with `recurrence` and optional
`state_system` (`matrix`, `start_vector`, `projection`). It uses bounded
automatic realization or a supplied stationary polynomial state system,
checks the exact universal affine interlacing pencils and scalar identity,
and returns `polytool.matrix-orbit.v1`. Set `verify: true` and pass a saved
report as `request` to replay it. The conclusion is nonzero real-rootedness,
without consecutive interlacing. See
[matrix-orbit algorithms and bounds](../doc/matrix-orbits.md).

`discover_recurrence_proofs` takes `recurrence_json` and optional
`max_start_delay` (default 3, at most 16), `max_representation_candidates`
(default 300, at most 2000, 0 disables the alternative-representation stage)
`max_lift_candidates` (default 6, at most 100, 0 disables the catalog-lift
stage) and `max_affine_coordinates` (default 8, at most 64, 0 disables the
affine-coordinate stage).
It tries the eight general theorem families of the parent cascade (product,
three-term, Liu--Wang, derivative lag, Ma--Wang interval, Liu--Wang
three-term, iterated preserver, hypergeometric row) without catalogue
lookup, then the tail after rows that are zero or not real-rooted, then
alternative rules from the recurrence finder, each used only after an
all-index equality certificate, and last the catalog lifts: a normalized
identification with a bundled OEIS catalog family or a backward basis-map
lift, whose parent polytool proves by the stages above (`catalog_lifts`;
a parent that is only flagged `lean_proved` gives the status
`conditional_on_attestation`, never `proved`), then the affine coordinates:
the criteria on the record in exact coordinates `x = a u + b` derived from
the rule, a proof mapped back to `x` (`affine_coordinates`).
`verify_recurrence_proofs` takes
`report_json` and replays the recorded routes (every attempt, the tail and
every equality certificate; the attempts must be of exactly the criteria
the current search records, so reports saved before a criterion was added
are recomputed). A proved
result concerns the recurrence-defined sequence; finite fits require a
separate all-index identity. Lean replay is not attempted. See
[the proof-discovery guide](../doc/proof-discovery.md).

## Curated families

`list_families`, `get_family`, `generate_family_rows` and `export_family_oeis`
cover the curated OEIS and submission-bound catalog. Generation/export accept
`{"id":"PT-F0001","count":9}` (count 1–64). Lists are paged (limit 1–100);
exports return draft blocks, proposal TOML and b-file text without writing or
submitting. See [the family guide](../doc/cli-families.md) for metadata, proof scope and limits.
