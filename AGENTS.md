# Polytool contributor guide

## Standalone build

- The crate must build standalone.  Its manifest, tests, examples, build script,
  and published sources must not use path dependencies outside this directory
  (the in-tree `crates/`, `mcp/`, `web/`, and `python/` packages are fine).
- Validate with `cargo metadata --locked --format-version 1 --no-deps`.
- Keep build output (`target/`, `pkg/`, and similar) out of the source tree,
  for example by setting `CARGO_TARGET_DIR`.

## Layout and where new code goes

- The library is split into layered crates under `crates/`; the `polytool`
  crate (`src/lib.rs`) is a facade that re-exports all of them, so public paths
  stay `polytool::<module>::...`.  Users normally depend on the facade; a
  consumer that needs only a few layers may depend on those layer crates
  directly (same paths under `polytool_core::`, `polytool_oeis::`, ...), which
  keeps edits in the proof layers from rebuilding it.  Each layer depends only on the layers above
  it in this list and re-exports them at its root (`pub use <lower>::*`), so
  `crate::vec_poly`, `crate::recurrence::Recurrence` and similar paths work in
  every layer:
  - `polytool-core`: the general methods and the recurrence model.
    Polynomial types and arithmetic (`polynomial`, `vec_poly`, `numeric`,
    `parse`); real-rootedness, interlacing, log-concavity, gamma-positivity,
    resultants and Ehrhart/h* conversion (`real_rootedness`, with the exact
    backend `crates/exact-real-roots` re-exported as `root_count`; `sturm`,
    `sturm_cf`; `real_rooted_enumeration`); `linalg`; `factorization`
    (including cyclotomic polynomials); `integer_range_sign` and
    `index_real_rootedness`; `basis`, `decomposition`, `coefficient_tests`,
    `complex_roots`, `hurwitz`; `power_series`,
    `exponential_rows`; `digest`, `exact_encoding`, `exact_binary`;
    `family_check`; `parallel`; standard sequences (`sequences`); and
    `recurrence`: the recurrence model (`recurrence/base`: types, evaluation,
    verification, display, export, JSON, counting), the Ore-algebra adapter
    (`recurrence/algebra.rs`, over `crates/ore-algebra`) and the error types
    (`RecurrenceError`, `TransformError`, `OeisSequenceError`).
  - `polytool-oeis`: the bundled OEIS catalog `oeis` (data in
    `data/oeis-catalog.jsonl` at this directory's root, generated into
    `$OUT_DIR` by `crates/polytool-oeis/build.rs`; record schema in
    `crates/polytool-oeis/src/oeis_catalog_schema.rs`); curated
    submission-bound families `families` (strict sidecars in `data/families/`,
    guide `doc/cli-families.md`); `rows_document`; `row_checks`. Keep
    canonical OEIS generators and proof flags in the OEIS catalog; sidecars
    supply background and public links.
  - `polytool-recurrence`: the recurrence searches, merged into the
    `recurrence` namespace: `fit`, `closed_form`, public
    `generating_function`, `transform`, `implicit`, `root_domain`,
    `refinement`, `representation`, `leading_coefficient`, modular
    prefiltering, and the small types the proof routes share with them
    (`LiftHypothesis`, `QuadraticNumber`, the affine pencil checks).
  - `polytool-theorems`: the real-rootedness theorem routes
    `recurrence/lift/parent_theorems` (the checks, their registry and
    certificates, and the parts of proof discovery they use), `bkw`, and the
    exact lift algebra the theorems share with the lifts (Veronese sections,
    section operators and certificates, the Hadamard-factor annihilators,
    the preserver menu and its transfer theorems).
  - `polytool-proofs`: the lifts in `recurrence/lift` (Veronese, symmetric
    companion, Hadamard and row factors, gamma, preserver images, basis
    maps, catalog lifts, structural closure), the parent cascade
    `parent_proof`, the proof-discovery driver `discovery` and `renewal`;
    its `recurrence` module is the complete namespace the facade exports.
  - `polytool-combinatorics`: leaf certificates built on core only:
    `tnn_network`, `pf_network`, `left_production`, `interlacing_matrix`,
    `brenti_sequence`, `brenti_recognition`, `cyclic_sieving`,
    `hstar_inequalities`.
  - `polytool-json` (on top of `polytool-proofs`, used by the front ends
    only): the JSON conversions `ToJson` and `FromJson` of the reports and
    requests that the CLI, MCP and web read and write. serde's code is
    generic over the (de)serializer and is generated wherever a type is
    converted, so the front ends call these non-generic methods instead of
    `serde_json::{from_str, from_value, to_value, to_string_pretty}` on a
    library type; that keeps the serde code of each report in one unit. A
    new report a front end reads or writes gets an entry there with the
    conversions it uses.
  - `polytool`: the facade (re-exports, no build script), plus `stability`
    (`crates/exact-stability` with its CLI/MCP parser and wire forms), which
    only the front ends use, so consumers of the layer crates do not build it.
  - `polytool-cli` (the `polytool` binary; front end like `mcp/` and `web/`):
    the command code is its library part, so its unit tests build once, and
    the binary target (`src/main.rs`, `test = false`) only calls
    `polytool_cli::main`. It owns `clap`.
  - `polytool-version`: the Git-commit stamp (`build.rs`) of `--version` and
    of the MCP server version. It is the only crate that reruns its build
    script after a commit, so a commit rebuilds it, `polytool-cli` and
    `polytool-mcp`, but not the facade, a layer crate, `polytool-json` or the
    web crate.
- Put new code in the lowest layer whose dependencies it needs.  A module
  must not reach into a higher layer; move a shared type down instead.
  Items that a higher layer needs but that are not public API are
  `#[doc(hidden)] pub` (search modules such as `recurrence::implicit` are
  hidden public modules for the same reason).  Each layer crate keeps its
  module list in `src/lib.rs` and its root re-exports; keep them in sync when
  a module is added, renamed or removed.
- The CLI is `crates/polytool-cli/src/`: `cli.rs` builds the clap parser from the
  declarative specification (types in `crates/polytool-cli/src/cli/spec.rs`, topic pages
  in `crates/polytool-cli/src/cli/topics.rs`)
  and normalizes the arguments for the handlers; `commands.rs` and
  `commands/*.rs` hold every command's specification (flags, deprecated
  spellings, help text, examples, exit codes), which also drives help pages,
  `help --json` and completion. Each subcommand (or close group) has its own
  handler module; `input` and `json_out` hold the shared input reading and
  JSON fragments. A new flag goes into the command's specification and its
  handler; a rename keeps the old spelling in `.deprecated(&[...])`. CLI
  integration tests live in `crates/polytool-cli/tests/integration/` (they
  need the package's binary); their help snapshots and frozen invocation
  outputs stay in `tests/snapshots/cli/` of this directory, which the MCP
  parity test also reads (re-bless deliberately with
  `POLYTOOL_BLESS_CLI_HELP=1`; the frozen invocation outputs are a
  compatibility promise).  `mcp/`, `web/` and `python/` (PyO3 bindings,
  `doc/python.md`) are adapters over the library, not separate
  implementations.  Put mathematics in the library
  and keep adapters thin.
- The web page `web/index.html` is markup only. Styles are in `web/app.css` and the
  classic (non-module) scripts in `web/js/`, loaded in the order listed in
  `index.html`, so a later file may use earlier globals. Third-party files (KaTeX)
  live unchanged in `web/vendor/`; the page makes no third-party request on load. `ASSET_VERSION`
  (`js/config.js`) must equal the `?v=` query on every local asset in `index.html`;
  bump it for every change to a served file (`web/tests/page_source.cjs` and
  `web/tests/page-assets.test.cjs` check this). The two Web Workers are still created
  from blob strings (`createWorker` in `js/recurrence.js`, `createTransformWorker`
  in `js/transform.js`) that import `pkg/polytool_web.js`; deployments must copy
  `app.css` and `js/*.js` next to `index.html`.
- `recurrence.rs`, `real_rootedness.rs` and `linalg.rs` are facades: their
  private submodules are split by concern and re-exported, so public paths stay
  `polytool::recurrence::*` etc. Add new code to the matching submodule and
  re-export it from the facade. The `recurrence` namespace spans four crates:
  `polytool-core` (`base`, the model), `polytool-recurrence` (`closed_form`,
  `fit`, public `generating_function`, `transform`, `implicit`, `root_domain`,
  `refinement`, `representation`, `leading_coefficient`), `polytool-theorems`
  (the theorem part of `lift`) and `polytool-proofs` (the lifts); each crate's
  `recurrence` module glob re-exports the one below.
  Each group has a `<group>.rs` or `<group>/mod.rs` facade that re-exports its
  members; a cross-group helper inside one crate is `pub(in crate::recurrence)`,
  and one used by a higher crate is `#[doc(hidden)] pub`. The MCP crate
  (`mcp/src/`) is split the same way (requests, responses, parsing, server,
  tests).
- Reuse before adding: look for an existing helper in `vec_poly`, `numeric` and
  `real_rootedness` before writing a new coefficient-vector routine, and build
  new real-rootedness checks on `is_real_rooted*` or `exact-real-roots` rather
  than on floating-point root finders.
- `data/oeis-catalog.jsonl` is the single source of the OEIS catalog.  Add or
  replace entries with `polytool oeis add` (it writes canonical, sorted lines
  with provenance) rather than by hand; never change an existing entry's
  recurrence without a reason recorded in its provenance, and re-bless
  `tests/fixtures/oeis-catalog-fingerprints.tsv` only for intentional changes
  (`POLYTOOL_BLESS_OEIS_FINGERPRINTS=1`).
  `crates/polytool-oeis/src/oeis_catalog_schema.rs` is included by both
  `crates/polytool-oeis/build.rs` and `crates/polytool-oeis/src/oeis/mod.rs`,
  so it has no inner attributes or `use` items.

## Mathematical and API conventions

- Define coefficient-ring and field operations in `exact_algebra::coefficient_ring`.
  Use the same traits for sparse
  Gröbner coefficients. Numeric resource limits can use `exact_algebra::LimitExceededError`.
- Preserve exact arithmetic.  Do not replace exact PRS, Bézout, rational, or
  `BigInt` routines with floating-point heuristics.  Use the documented `BigInt`
  APIs when `i64` coefficients can overflow, and keep explicit overflow and
  shape contracts.
- Coefficient vectors are in ascending degree order: entry `i` is the coefficient
  of `t^i`.  Preserve the documented directed-degree and zero-polynomial
  conventions, and add focused tests whenever behavior changes.
- Zero-polynomial representation differs by layer: `vec_poly` arithmetic returns
  `[0]` (use `vec_poly::trim`), while `Polynomial::coeffs()` and
  `vec_poly::strip_trailing_zeros` give the empty vector.  Parsers do not trim.
- `i64` entry points are convenience wrappers.  Generic `Polynomial<i64>` and
  `vec_poly` arithmetic panics on overflow (checked, in release builds too);
  `*_bigint` / `*_bigint_coeffs` functions never overflow.  Document any panic in
  a `# Panics` section and prefer returning `Result`/`Option` for invalid input.
- Interlacing functions return `Option<bool>`: `None` means the degrees do not
  admit that directed test, not "false".  `check_weak_interlacing(f, g)` tests
  `f << g`; use `interlaces_either_order` for the undirected question.
- Public names are fully spelled out (`denominator`, not `denom`) and name what
  a function returns or the algorithm it uses (`approximate_real_roots`,
  `is_totally_nonnegative_neville`); `is_*` returns `bool`, `check_*` a
  `Result` or `Option<bool>`.  Fallible functions return a typed error with
  `Display` and `std::error::Error` impls, not `String` (`recurrence::RecurrenceError`
  covers the recurrence reports, searches and replays; keep any `String` fields of
  serialized report structs, whose JSON schemas are fixed).  A public function
  that panics on caller-reachable invalid input documents it in a `# Panics`
  section, or returns an error when it is meant to be fallible.  When a public item is
  renamed or removed, keep a `#[deprecated(since = "...", note = "renamed to
  `new_name`")]` alias for one release, use the new name internally (Clippy runs
  with `-D warnings`), and list the old and new names in `CHANGELOG.md`.
- Diagnostic report types (`*Report`, `*Check`, `*Error`) are serialized by the
  CLI and MCP server.  Document every public field (meaning, indexing base,
  coefficient order, units), and treat renaming or reordering fields as a schema
  change.
- A passing finite check (coefficient tests, h* inequalities, TNN of a finite
  truncation, a floating-point BKW scout) is evidence, not a proof; say so in the
  rustdoc of such functions.

## CLI and documentation

- Keep CLI help detailed and AI-friendly.  Machine-readable commands must retain
  stable JSON schemas; serialize exact integers as strings where the JSON number
  model could lose precision.
- Update the documentation and focused tests in the same change when public API,
  CLI input/output, exactness guarantees, or standalone build behavior changes.
  `README.md` is a short landing page; the detailed material lives in `doc/`
  (`cli*.md` for the CLI reference, `library.md`, `mcp.md` and `mcp/README.md`, `python.md`,
  `web.md`, `development.md`, `algorithms.md`) and in `CHANGELOG.md`.  Put CLI
  details in the matching `doc/cli*.md` page and release notes in `CHANGELOG.md`.
- Every module starts with `//!` documentation (purpose, entry points,
  conventions, related modules).  Public items need rustdoc: each package's
  `[lints.rust]` table in `Cargo.toml` sets `missing_docs`,
  `rust_2018_idioms` and `forbid(unsafe_code)` (kept identical to the root
  `[workspace.lints]`, since the standalone repository has no workspace;
  `mcp/` omits `missing_docs` because its doc comments become the published
  tool schemas), and Clippy with `-D warnings` enforces it, also in the
  generated OEIS catalog, whose generator emits accessor docs.  Examples and
  integration tests need a `//!` line too.  Doc examples must compile as doctests and
  must not use APIs newer than the declared `rust-version` (1.82).
- This directory is published as a standalone repository: do not put local
  paths, private project names or workflow notes into code, comments, docs or
  fixtures.

## Verification

- Everyday loop: `cargo test -p polytool -p polytool-core -p polytool-oeis
  -p polytool-recurrence -p polytool-theorems -p polytool-proofs
  -p polytool-combinatorics` runs
  focused unit and integration tests on small inputs (the unit tests live in
  the layer crates; `-p polytool` alone runs the library integration tests;
  `-p polytool-<layer>` tests one layer; `-p polytool-cli` runs the CLI's
  unit, integration and help-snapshot tests). In the standalone repository the
  layers and the CLI are not workspace members: run `cargo test` for the
  facade and `cargo test --manifest-path crates/polytool-<crate>/Cargo.toml`
  for each layer and for `polytool-cli` (CI first makes the checkout one
  workspace with `scripts/ci-workspace.py`). All integration modules share the single
  `tests/integration/main.rs` test binary and `tests/integration/common/mod.rs`
  helpers; select a module with `cargo test -p polytool --test integration
  module_name::`.
- The full test tier is the ignored tests in modules named `full_tests`: the
  catalog sweeps, workload fingerprints and expensive regressions, including
  the expensive BKW regressions and the MCP tool regression. Run it from the
  same build with `-- --ignored full_tests` (put new expensive tests into such
  a module; there are no test features). The full pre-merge check runs it
  automatically; `--quick` skips tests and MSRV checks. Other explicitly
  ignored audits, differential tests and timing runs remain opt-in, including
  the degree-40 fibre screen. For the complete
  discovery fingerprint gate use `cargo test -p polytool --release --test
  integration discovery_fingerprints::every_ -- --ignored` without blessing.
- Use an external `CARGO_TARGET_DIR` for generated build output. Standalone
  web and MCP scripts default to `${XDG_CACHE_HOME:-$HOME/.cache}/polytool/target`;
  configure `CARGO_TARGET_DIR`, `POLYTOOL_WASM_DIR` or installer `--build-dir`
  to choose another external destination. Avoid concurrent builds from different
  source checkouts in the same target directory.
- Run focused library and CLI tests before broader checks. Include
  `cargo test --manifest-path crates/exact-algebra/Cargo.toml --features parallel`
  when changing the shared exact kernels.
- Before finishing a change run `cargo fmt --all -- --check` (in the standalone
  repository also `cargo fmt --manifest-path crates/polytool-<layer>/Cargo.toml
  -- --check` for each layer),
  `rustfmt --edition 2021 --check crates/polytool-theorems/src/recurrence/lift/parent_theorems/*.rs crates/polytool-theorems/src/recurrence/lift/parent_theorems/*/mod.rs`
  from this directory (route modules are declared by a macro),
  and, with `P="-p polytool -p polytool-core -p polytool-oeis -p polytool-recurrence
  -p polytool-theorems -p polytool-proofs -p polytool-combinatorics -p polytool-json
  -p polytool-cli -p polytool-version -p exact-real-roots -p exact-algebra
  -p ore-algebra"`, `cargo clippy --locked $P --all-targets --features polytool/examples
  -- -D warnings` (the example programs build only with the `examples` feature),
  `cargo test --locked $P --doc`,
  `RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps $P`
  and `cargo +1.82 check --locked $P`.
- `cargo test -p polytool-oeis --lib oeis::tests -- --include-ignored` checks the catalog data file (canonical lines,
  provenance tiers, recorded fingerprints) without external data.  With a
  local OEIS copy, `polytool oeis check --oeis-data DIR` re-validates every
  entry term by term.
- Verify that `cargo package --list` excludes agent notes, CI configuration,
  and benchmark output, while retaining `data/oeis-catalog.jsonl` and the
  recurrence fixtures that `polytool bench recurrence-fixtures` reads by
  default (from this directory, two levels above `crates/polytool-cli`).
- After a dependency change, refresh the six standalone lockfiles for the
  library, CLI, fuzz targets, MCP server, web app and Python bindings as
  described in `doc/development.md`.
- Preserve unrelated changes when editing.
