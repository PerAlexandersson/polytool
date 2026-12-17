# MCP server

See [exponential-family rows](cli-exp-rows.md) for the exact labelled-block
generator, CLI/MCP syntax, symbolic routes and finite-rank certificates.

The repository also contains a local Model Context Protocol server in
`mcp/`. It exposes the exact polynomial routines to MCP clients over stdio.

Build, install and client-configuration instructions (including
`polytool-mcp --help` and `--version`), the tools-only transport and the output
conventions are documented in [`../mcp/README.md`](../mcp/README.md) (sections
"Build", "Install", "MCP client configuration" and "Output format").

Every tool description in `tools/list` is at most 600 bytes; the request
grammar of the tools that take a structured `request` (transforms, searches,
Veronese lifts, networks) is served by `tool_help {"tool": NAME}`.
`verify_report` replays any replayable report by its `schema` key, through the
same registry as `polytool verify` and the web page.

Available MCP tools:

- `stability_univariate`: exact circular-region root counts over the Gaussian
  rationals. Compact summaries by default; `detail:"full"` includes evidence.
  With `detail:full`, configured storage returns `report_id` for `read_report`. `tool_help`
  documents syntax and limits. See [stability.md](stability.md).

- `read_report`: bounded outlines or selected evidence from a stored report id.

- `bkw_certify`: exact stationary-recurrence limit-set certificates, separate
  finite row refutations, public quadratic-product proofs and Toeplitz circle
  proofs. Circle nonnegativity is checked exactly; the circle route gives
  `proved`, with simple real zeros and consecutive rows strictly interlacing.
  Its exact provenance is "circle criterion for Hessenberg Toeplitz symbols due to Per Alexandersson and
  sqrt-of-2, building on Shapiro–Štampach (arXiv:1702.00741)".
  `circle.lean_declarations` records
  `RealRooted.Toeplitz.Circle.strictInterl_of_circleNonneg` and
  `RealRooted.Toeplitz.Circle.roots_card_of_circleNonneg`, from
  `RealRooted/Toeplitz/CircleCriterion.lean`.
  Versioned Schmidt-Spitzer regions certify standard Hessenberg limit spectra
  through tail bandwidth three. A real limit spectrum alone gives
  `inconclusive`: it does not imply real-rootedness of every row. The stable
  `conditional_on` field is reserved and always empty. Region evaluations
  include rational coordinates and input/output SHA-256 hashes.
  Takes a seeded recurrence object, optional `max_index` (at most
  200) and optional rational `radius` (the older `max_row_index`,
  `maximum_row_index` and `circle_radius` are accepted too). The report embeds its input for
  exact library or CLI replay; no Lean replay is claimed.

- `parse_polynomials`
- `check_polynomial_family`
- `polynomial_properties`
- `check_interlacing_pair`
- `check_interlacing_sequence`
- `check_interlacing_profile`
- `real_roots`
- `find_recurrence`
- `generate_recurrence_rows`
- `resultant`
- `discriminant`
- `ehrhart_hstar`
- `analyze_decomposition`
- `generate_sequence`
- `check_tnn_network`
- `recognize_brenti_strip_digraph`
- `recognize_pf_network`
- `check_left_production_matrix`
- `transform_recurrence`
- `transform_recurrence_implicit`
- `assess_generating_description`
- `search_recurrence_representations`
- `search_implicit_relations`
- `verify_report`
- `enumerate_real_rooted`
- `find_veronese_section_lifts`
- `certify_veronese_section_lift`

`enumerate_real_rooted` takes `{"degree", "leading_coefficients_descending",
"max_results", "max_search_nodes", "max_coefficient_bits"}` (the options of
`polytool enumerate-real-rooted`; the prefix `a_0, a_1, ...` is descending,
`leading_desc` is accepted as an alias) and returns the fields of its JSON
output with ascending exact integer strings.  Unlike the CLI, the MCP server
bounds the work: degree at most 32, at most 33 prefix coefficients of at most
256 bits, `max_search_nodes` (alias `max_nodes`) default 5000 and at most 25000, `max_results` default 500
and at most 2000, `max_coefficient_bits` default 1024 and at most 2048.  A
larger value is rejected and a limit cannot be lifted.  A budget that stops the
search yields `status: "resource_limit"` with `limit_reached`, never an empty
"complete" answer.

`check_tnn_network` and `recognize_brenti_strip_digraph` return the same
fields as the JSON output of `polytool tnn-network` and
`polytool brenti-recognize` (without the `schema` tag), including the fixed
guardrail `note`: TNN of the coefficient matrix, and a strip-digraph
certificate, say nothing about real-rootedness of the row polynomials.
`recognize_pf_network` and `check_left_production_matrix` mirror
`polytool pf-network` and `polytool left-production`; their certificates do
prove PF (real-rooted) rows, and their notes say what they do not prove (at
most 64 rows of degree at most 64 and steps of length and rise at most 8 for
`recognize_pf_network`; at most 32 rows for `check_left_production_matrix`).

`find_veronese_section_lifts` takes `{"recurrence_json", "max_modulus",
"parent_rows", "max_candidates"}` (the options of
`polytool recurrence veronese-lifts`) and returns its
`polytool.recurrence-veronese-lifts.v1` report: parents `P_n(x)` whose
coefficient sections are the supplied sequence, each with its
`parent_recurrence` record (usable with `generate_recurrence_rows`) and a
status, of which `proved_product_parent` and `proved_parent_route` are
proofs (`tail_first_index` names the first used row when supplied rows that
do not follow the recurrence were dropped).  The MCP server
bounds the work: recurrence order at most 12, `max_modulus` at most 6,
`parent_rows` default 12 and at most 64, `max_candidates` default 256 and at
most 4096.

`certify_veronese_section_lift` takes `{"recurrence_json", "candidate",
"checked_rows", "attestations", "try_root_domain"}` and returns the
`polytool.recurrence-veronese-certificate.v1` report of
`recurrence::certify_veronese_section_lift` for one candidate lift
`Q_n = lambda(n) V_(r,j)(P_(n+s))`: the identity status (`certified` with a
replayable forward-division certificate, `supported_by_rows` or `refuted`),
the parent proof and the verdict, of which only `proved` is a proof.  The MCP
server bounds the work: input and parent order at most 12, modulus at most 4,
`|index_shift|` at most 4, derivative order at most 6, `checked_rows` default
16 and at most 64, at most 8 attestations, and the library's budget of 10000
operator terms.

Every MCP tool that takes polynomial coefficients accepts arbitrary-size exact
integers: `parse_polynomials`, `check_polynomial_family`,
`polynomial_properties`, `coefficient_tests`, the interlacing tools,
`real_roots`, `analyze_decomposition`, `resultant`, `discriminant`,
`ehrhart_hstar`, `hstar_inequalities`, the cyclic-sieving tools, the network
tools, `find_recurrence` (also with `representations: true`, including
`polynomials`, `expressions` and `text` rows), and sequence generation.  A
coefficient may be a JSON integer (read exactly within the 64-bit range, up to
`u64::MAX`) or a quoted decimal string, which is the form to use beyond that
range and beyond the client's safe-integer range; a floating-point JSON number
such as `1e30` is rejected.  Recurrence
`coefficients` rows may also be exact rational strings such as `"3/7"`.
Responses return integers as decimal strings, including the coefficients of
`parse_polynomials`, `real_roots`, `analyze_decomposition` and
`check_polynomial_family` (item coefficients, gamma coefficients and the Lace
matrix).  The remaining integer-typed arguments are indices and sizes, not
coefficients.

`find_recurrence` exposes all adaptive-search controls as top-level MCP
arguments. For example, a compact exact search can use:

```json
{
  "coefficients": [[1], [2], [4], [8], [16]],
  "max_recurrence_length": 1,
  "max_variable_degree": 0,
  "max_index_degree": 0,
  "max_derivative_order": 0,
  "include_code": false
}
```

Supply search controls at the top level, including with `representations: true`. Generated code is omitted by default in 0.7.0;
`include_code: true` restores it.

Tool calls run off the protocol loop, at most `--max-concurrent-tool-calls N`
at a time (default: the number of CPUs; later calls wait, `tool_help` never
does), so `tools/list`, `tool_help` and cancellations are always answered. A
cancelled call stops at the next budget point of its search (recurrence
candidates and work units, enumeration and network-search nodes,
representation-search steps, proof-discovery stages, the stability and
dominance time guards) and frees its slot; a panicking tool returns a JSON-RPC
internal error and the server keeps serving. See "Concurrency and
cancellation" in [`mcp/README.md`](../mcp/README.md).

See [`mcp/README.md`](../mcp/README.md) for request schemas, examples, and
development notes.

## General recurrence proof discovery

`discover_recurrence_proofs` takes exactly one of `recurrence_json` and
`id` (A-number or PT-F identifier) and optional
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
The default response is `polytool.recurrence-proof-summary.v1`, computed by
the library, with a persistent `report` handle when a store is configured.
`detail: "full"` returns the complete report unchanged. Optional `select`
returns selected full-report fields beside the summary (RFC 6901 pointers,
one `*` segment permitted per pointer, selected data capped at 8 KiB).
`refute: true` enables the separate exact BKW refutation stage; it is off
by default. Attestations remain conditional, never proved.

`verify_report` takes exactly one of
`report` (the object or its JSON text) and `report_id` and replays the recorded routes (every attempt, the tail and
every equality certificate; the attempts must be of exactly the criteria
the current search records, so reports saved before a criterion was added
are recomputed). A proved
result concerns the recurrence-defined sequence; finite fits require a
separate all-index identity. Lean replay is not attempted. See
[the proof-discovery guide](proof-discovery.md).

`read_report {report_id, select?, max_bytes?}` returns a bounded outline
(at most 2 KiB) without `select`, or a mapping of concrete JSON pointers to
their values. A wildcard expands array elements or object values; `~0` and
`~1` escape tilde and slash. The selected response budget defaults to 8 KiB
and is at most 64 KiB. Values that do not fit are omitted and `truncated`
is true; no invalid partial JSON is returned.

Enable storage with `--report-dir DIR` or `POLYTOOL_MCP_REPORT_DIR`; the flag
takes precedence. No implicit directory is used. `--no-report-store` disables
it even when configured. Full reports are regular files with ids formed from
the first 32 SHA-256 hex digits of their compact library serialization.
Reads validate ids and hashes and refresh modification times. The store
evicts oldest reports at startup and every 64 writes, with defaults of 14 days
and 512 MiB. Flags `--report-max-age-seconds` and `--report-max-bytes` override
`POLYTOOL_MCP_REPORT_MAX_AGE_SECONDS` and `POLYTOOL_MCP_REPORT_MAX_BYTES`.
Failed writes leave the summary available with `report.stored: false`.
An evicted or unknown handle can be restored by rerunning the deterministic
computation. Reports read from disk are hash-checked, which detects
corruption. Reports this server process wrote itself are also kept, typed,
in an in-memory cache (64 MiB of report JSON by default;
`--report-cache-max-bytes` / `POLYTOOL_MCP_REPORT_CACHE_MAX_BYTES`, 0
disables it); a cache hit checks that the file still exists with the
recorded length but serves the in-memory value without re-hashing, so a
same-length corruption of the stored file is not reported while the entry is
cached. Verification still replays the mathematical evidence. Resources and resource links are not yet exposed.

`list_families` returns 50 summaries by default (limit 1–1000) with `id`
and `title`. Filter by `generator_status`, `proof_status`,
`query` or `layout` (tabl/tabf). Select keys with `fields` or request
`["*"]`. Read `items`, `count`, `total` and `next_offset` on each page.
`get_family` includes canonical `recurrence_json`, displayed `recurrence_data`
and optional code (`include_code: true`). For proof discovery, pass the
A-number or PT-F identifier directly as `id`.

Every tool returns `recurrence_json` as a JSON object (`find_recurrence`
always, when a recurrence is found; `include_code` adds only the generated
code), and every tool that takes `recurrence_json` accepts that object, or
its JSON text, unchanged.

## Shared output shapes

`polynomial_properties`, `coefficient_tests`, `check_interlacing_pair`,
`check_interlacing_sequence` and `check_interlacing_profile` return the
documents of `polytool properties`, `coefficient-tests`, `interlacing` and
`interlacing-profile --json`, built from the same library wire structs
(`polytool::wire`); the server only adds `ok` (and `error` for an input that
does not parse) to each item. A polynomial is `polynomial` (display text),
`coefficients` (exact ascending decimal strings without trailing zeros) and
`degree`, flattened into an item about one polynomial and nested as `p` and
`q` in a pair; the zero polynomial has `"coefficients": []` and
`"degree": null`, in these tools and in every other response that reports a
normalized polynomial. Absent values are `null`. A parity test compares each
tool with the CLI's snapshot.

## Renamed request fields

After 0.6.0, polytool renamed request fields so that a tool field, the matching CLI flag
and the JSON key use the same spelled-out words (`max_index_degree` is
`--max-index-degree`). The old names remain accepted as aliases, so existing
clients keep working; the published tool schemas show the new names only.

| Old field | New field | Tools |
|-----------|-----------|-------|
| `min_rec_len`, `max_rec_len` | `min_recurrence_length`, `max_recurrence_length` | find_recurrence, recurrence options |
| `min_var_deg`, `max_var_deg` | `min_variable_degree`, `max_variable_degree` | same |
| `min_idx_deg`, `max_idx_deg` | `min_index_degree`, `max_index_degree` | same |
| `min_diff_deg`, `max_diff_deg` | `min_derivative_order`, `max_derivative_order` | same |
| `min/max_inhomo_var_deg`, `min/max_inhomo_idx_deg` | `min/max_inhomogeneous_variable_degree`, `min/max_inhomogeneous_index_degree` | same |
| `max_denom_var_deg`, `max_denom_idx_deg` | `max_denominator_variable_degree`, `max_denominator_index_degree` | same |
| `max_laurent_x_power`, `min_margin`, `no_verify` | `max_laurent_power`, `min_equation_margin`, `no_held_out_rows` | same |
| `first_row_index` | `first_index` | recognize_brenti_strip_digraph, recognize_pf_network, check_left_production_matrix |
| `rows`, `first_row` | `count`, `from_index` | generate_family_rows |
| `rows`, `additional` | `count`, `additional_count` | generate_recurrence_rows |
| `maximum_start_delay` | `max_start_delay` | discover_recurrence_proofs |
| `offsets` | `order_offsets` | cyclic_sieving_sequence |
| `max_nodes` | `max_search_nodes` | enumerate_real_rooted |
| `max_row_index`, `maximum_row_index` | `max_index` | bkw_certify |
| `order1`, `order2` | `q_group_order`, `t_group_order` | bicyclic_sieving (also the response keys) |

Responses are additive: `first_index` is reported next to `first_row`
(OEIS tools) and next to `first_row_index` (planar-network tools).



Recurrence search/family presentation uses the same checked seed prefix as the
CLI. The Python, Mathematica and Sage exports use exactly `recurrence_json.initial_polynomials`, after `skip_prefix` and in
the record's numbering. Plain `recurrence` strings retain fitted scaling;
LaTeX is normalized. `recurrence_json` adds `presentation`,
`normalized_recurrence`. Supplying `lean_name` to `find_recurrence` (also
with `representations: true`) requests checked `lean` or `lean_reason`;
without it neither field is present. Lean restores skipped input rows as initial
cases and numbers the full input from zero. Add `lean_theorems: true` to append
the splits and applicable nonzero theorem stubs and report the observed
`real_rooted_from_index` in the recurrence record. The `latex` field contains
the complete normalized formula, seed rows and range (or missing-seed reason);
a left-hand zero comment appears only when the zero set is nonempty. JSON
always carries the exact zero strings, including an empty array when applicable.
Scalar factors are printed without parentheses.

The additive `lean` and `lean_reason` response fields mirror the nested record;
both require `lean_name` and are omitted with `include_code: false` in
`find_recurrence`. Lean uses plain numerals,
subtraction, no unit multipliers/divisors, `NAME n` or `NAME (n + j)` with
literal `0 < j < B`, and line breaks between top-level summands/factors,
never inside casts or parenthesized atoms. Definition names that are Lean
keywords/reserved words or clash with `open Polynomial` or the binder are
rejected with a typed invalid-input error explaining the reason.
Representation menus use `NAME_0`, `NAME_1`, ... and retain checked definitions
alongside refusal reasons for unsupported candidates. These are finite fits;
semantic read-back is not Lean compilation or an all-index proof.

The existing `discover_recurrence_proofs` and `verify_report`
tools also handle `parity_product` through the shared library: exact
stationary cubic recognition, a gcd divisor lattice bounded by 4096,
Casoratian seed compatibility and two nonrecursive factor proofs. The
additive `certificate.parity_product` payload retains those proofs for replay.
If that Casoratian fails, the route can certify independent products on
the two parity sections. The additive `independent_sections` field records
both exact index-section identities, three identifying products per section,
and rational seed scalars; the existing `factor_proofs` list has four entries.
All factors use existing residue-class/Liu-Wang or index-section checks.
These independent products transfer real-rootedness only, without consecutive
interlacing or simplicity. Fully scalar rules with scalar seeds use existing
routes. Shared-factor output is unchanged.
For shared-factor products, weak adjacent interlacing is transferred only
when both factors certify it;
no simplicity or strictness is asserted. No new tool or request flag is added.
The library-only `certify_constant_coefficient_index_subsequence` construction
has no separate MCP endpoint.

The same tools handle `product_representation`, tried last: ratio relations
by residue class proposed from exact rows and proved for every index by
identities in `Q[n, x]`, then the product theorem on every class. The
`certificate.product_representation` payload keeps the polynomials and the
product reports for replay.

`matrix_orbit` accepts `{request: {recurrence, state_system?}, verify?: false}`
and returns the library's `polytool.matrix-orbit.v1` report. A supplied system
has a polynomial `matrix`, polynomial `start_vector`, and constant
`projection`, all with exact rational-string coefficients. Without a system,
the library searches bounded companion, threshold and separated-characteristic
realizations. `verify_report` replays a saved report.
The standard `discover_recurrence_proofs` and `verify_report`
tools also handle automatic `matrix_orbit` attempts and their additive
certificate payload. Only nonzero real-rootedness is concluded; no temporal
interlacing is asserted. See [matrix-orbit bounds and algorithms](matrix-orbits.md).

## Interlacing refinement discovery

`discover_interlacing_refinements` takes `{request}`.
The request has exactly one of `recurrence`, `source`, or finite `states`,
with optional `candidates` and `limits`. `verify_report` replays a saved
`polytool.interlacing-refinement.v1` report exactly.
See [interlacing refinements](interlacing-refinements.md) for the input
encoding, proof obligations and finite-evidence statuses.

`check_polynomial_family` always emits `parse_errors`, including `[]` for
coefficient-list input with no parse failures.

The authoritative tool reference is [mcp/README.md](../mcp/README.md), with
coverage checked against `tools/list`. It also documents the CLI-only
`bkw effective` request/replay and `stability verify` exceptions.

Additional registered tools include `bicyclic_sieving`, `exact_root_enclosures`,
`find_recurrence_spaces` and `recurrence_theorems`;
see that reference for their request shapes, limits and proof scope.

## Curated families

`list_families`, `get_family`, `generate_family_rows` and `export_family_oeis`
cover the curated OEIS and submission-bound catalog. Generation and export accept
`{"id":"PT-F0001","count":9}` (generation covers the first 200 rows, export accepts 1–64). Lists are paged (limit 1–1000);
exports return draft blocks, proposal TOML and b-file text without writing or
submitting. See [the family guide](cli-families.md) for metadata, proof scope and limits.
