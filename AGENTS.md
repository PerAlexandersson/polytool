# Polytool contributor guide

## Standalone build

- The crate must build standalone.  Its manifest, tests, examples, build script,
  and published sources must not use path dependencies outside this directory
  (the in-tree `crates/`, `mcp/`, `web/`, and `python/` packages are fine).
- Validate with `cargo metadata --locked --format-version 1 --no-deps`.
- Keep build output (`target/`, `pkg/`, and similar) out of the source tree,
  for example by setting `CARGO_TARGET_DIR`.

## Layout and where new code goes

- `src/lib.rs` documents every public module and re-exports the main entry
  points; keep its module list in sync when a module is added, renamed or
  removed.
- Module map (library crate):
  - polynomial types and arithmetic: `polynomial` (`Polynomial<C>`, `CoeffRing`),
    `vec_poly` (arithmetic on plain `&[C]` coefficient vectors), `numeric`
    (binomials, factorials, q-analogues), `parse` (text to coefficients);
  - real-rootedness, interlacing, log-concavity, gamma-positivity, resultants,
    Ehrhart/h* conversion: `real_rootedness`; its default exact backend is the
    separate `exact-real-roots` crate (`crates/exact-real-roots`), re-exported as
    `root_count`; `sturm` and `sturm_cf` hold the Sturm-chain routes;
    `real_rooted_enumeration` enumerates real-rooted integer polynomials with
    a prescribed leading prefix (exact antiderivative-shift kernel);
  - linear algebra, total non-negativity, determinants: `linalg`;
  - recurrence search and renewal recognition: `recurrence`, `renewal`;
    exact reduced rational row generating functions and Riordan decomposition:
    the public `recurrence::generating_function` group; the
    exact Ore algebra of shifts and derivatives (operators, pseudo-division,
    common left multiples, image annihilators) is the separate `ore-algebra`
    crate (`crates/ore-algebra`), adapted for the recurrence module in
    `recurrence/implicit/algebra.rs`; bundled
    OEIS families: `oeis` (data in `data/oeis-catalog.jsonl`, generated into
    `$OUT_DIR` by `build.rs`; record schema in `src/oeis_catalog_schema.rs`);
    curated submission-bound sequence families: `families` (strict sidecars in
    `data/families/`, derived OEIS metadata, generator replay and OEIS exports;
    guide `doc/cli-families.md`). Keep canonical OEIS generators and proof
    flags in the OEIS catalog; sidecars supply background and public links;
  - structured diagnostics: `coefficient_tests`, `hstar_inequalities`,
    `cyclic_sieving`, `decomposition`, `basis`, `bkw`;
    `family_check` selects the first failed finite-family requirement from
    supplied verdicts; `oeis::source` owns the typed OEIS text parsers;
  - planar-network and TNN certificates: `tnn_network`, `brenti_sequence`,
    `brenti_recognition`, `interlacing_matrix`; Pólya frequency certificates
    for rows: `pf_network` (height-invariant networks), `left_production`
    (Chen--Fu--Ruan left production matrices);
  - standard sequences: `sequences` (with `deco` and `literature`).
- The CLI is `src/bin/polytool/`: `cli.rs` builds the clap parser from the
  declarative specification (types in `src/bin/polytool/cli/spec.rs`, topic pages
  in `src/bin/polytool/cli/topics.rs`)
  and normalizes the arguments for the handlers; `commands.rs` and
  `commands/*.rs` hold every command's specification (flags, deprecated
  spellings, help text, examples, exit codes), which also drives help pages,
  `help --json` and completion. Each subcommand (or close group) has its own
  handler module; `input` and `json_out` hold the shared input reading and
  JSON fragments. A new flag goes into the command's specification and its
  handler; a rename keeps the old spelling in `.deprecated(&[...])`. Help
  snapshots live in `tests/snapshots/cli/` (re-bless deliberately with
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
  private submodules (under `src/recurrence/`, `src/real_rootedness/`,
  `src/linalg/`) are split by concern and re-exported, so public paths stay
  `polytool::recurrence::*` etc. Add new code to the matching submodule and
  re-export it from the facade. `src/recurrence/` is grouped one level deeper
  (`base`, `closed_form`, `fit`, public `generating_function`, `transform`, `implicit`, `root_domain`,
  `representation`, `lift`, and `leading_coefficient` with degree laws and
  leading-coefficient certificates);
  each group has a `<group>.rs` or `<group>/mod.rs` facade that re-exports its members, and a
  cross-group helper is `pub(in crate::recurrence)`. The MCP crate (`mcp/src/`)
  is split the same way (requests, responses, parsing, server, tests).
- Reuse before adding: look for an existing helper in `vec_poly`, `numeric` and
  `real_rootedness` before writing a new coefficient-vector routine, and build
  new real-rootedness checks on `is_real_rooted*` or `exact-real-roots` rather
  than on floating-point root finders.
- `data/oeis-catalog.jsonl` is the single source of the OEIS catalog.  Add or
  replace entries with `polytool oeis add` (it writes canonical, sorted lines
  with provenance) rather than by hand; never change an existing entry's
  recurrence without a reason recorded in its provenance, and re-bless
  `tests/fixtures/oeis-catalog-fingerprints.tsv` only for intentional changes
  (`POLYTOOL_BLESS_OEIS_FINGERPRINTS=1`).  `src/oeis_catalog_schema.rs` is
  included by both `build.rs` and `src/oeis/mod.rs`, so it has no inner
  attributes or `use` items.

## Mathematical and API conventions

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

- Everyday loop: `cargo test -p polytool` runs focused unit and integration
  tests on small inputs. All integration modules share the single
  `tests/integration/main.rs` test binary and `tests/integration/common/mod.rs`
  helpers; select a module with `cargo test -p polytool --test integration
  module_name::`.
- `cargo test -p polytool --features full-tests` also runs the catalog sweeps,
  workload fingerprints and expensive regressions that the default tier
  ignores, including the expensive BKW regressions. MCP has its own
  `full-tests` feature for the corresponding tool regression. The full
  pre-merge check enables both features automatically;
  `--quick` skips tests and MSRV checks. Pre-existing explicitly ignored
  audits, differential tests and timing runs remain opt-in, including the
  degree-40 fibre screen even with `full-tests`. For the complete
  discovery fingerprint gate use `cargo test -p polytool --release --test
  integration discovery_fingerprints::every_ -- --ignored` without blessing.
- Use an external `CARGO_TARGET_DIR` for generated build output. Standalone
  web and MCP scripts default to `${XDG_CACHE_HOME:-$HOME/.cache}/polytool/target`;
  configure `CARGO_TARGET_DIR`, `POLYTOOL_WASM_DIR` or installer `--build-dir`
  to choose another external destination. Avoid concurrent builds from different
  source checkouts in the same target directory.
- Run focused library and CLI tests before broader checks. Include
  `cargo test --manifest-path crates/exact-algebra/Cargo.toml --features test-hooks`
  when changing the shared exact kernels.
- Before finishing a change run `cargo fmt --all -- --check`,
  `rustfmt --edition 2021 --check src/recurrence/lift/parent_theorems/*.rs src/recurrence/lift/parent_theorems/*/mod.rs`
  from this directory (route modules are declared by a macro),
  `cargo clippy --locked -p polytool -p exact-real-roots -p exact-algebra -p ore-algebra --all-targets -- -D warnings`,
  `cargo test --locked -p polytool -p exact-real-roots -p exact-algebra -p ore-algebra --doc`,
  `RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps -p polytool -p exact-real-roots -p exact-algebra -p ore-algebra`
  and `cargo +1.82 check --locked -p polytool -p exact-real-roots -p exact-algebra -p ore-algebra`.
- `cargo test --features full-tests --lib oeis::tests` checks the catalog data file (canonical lines,
  provenance tiers, recorded fingerprints) without external data.  With a
  local OEIS copy, `polytool oeis check --oeis-data DIR` re-validates every
  entry term by term.
- Verify that `cargo package --list` excludes agent notes, CI configuration,
  and benchmark output, while retaining `data/oeis-catalog.jsonl` and the
  recurrence fixtures used by the installed `bench recurrence-fixtures` command.
- Preserve unrelated changes when editing.
