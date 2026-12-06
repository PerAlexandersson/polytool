# Development

The standalone regression fixture `tests/fixtures/realrooted-declarations.txt`
records all `RealRooted.*` citations in `src/` and `crates/polytool-*/src/`, including comments. After
checking a citation against the current public Lean declaration and its
statement, run `python3 scripts/realrooted-declarations.py` to regenerate it
(`--check` compares without writing). The Rust integration test checks this
inventory without requiring a Lean checkout. This guards citation spelling;
it does not claim Lean replay or independently verify the cited statements.

## Documentation site

Source API documentation uses Rust's `//!` and `///` comments. Build it with
`cargo doc --locked --no-deps`. To combine the guides, executable-derived
command reference, curated families and searchable rustdoc for all four core libraries, install
Python 3.10 or later and Pandoc, then run from the repository root:

```sh
python3 scripts/build-docs.py --output /tmp/polytool-docs
python3 -m http.server --directory /tmp/polytool-docs 8000
```

The output directory must be new or empty and outside the source workspace.
The builder uses a fresh external Cargo target directory, checks local guide
links and rejects symbolic links in the site. It renders every `doc/*.md`
guide, gathers command names from `polytool help --json`, and gathers details
from each command's `--help`, including OEIS maintenance subcommands. A new
command is one `CommandSpec` in `crates/polytool-cli/src/commands/` (registered in
`commands.rs`): its flags, help text, examples and exit codes drive the clap
parser, the help pages, `polytool help --json` and completion. The CLI tests
(`crates/polytool-cli/tests/integration/`) check that every page has usage,
examples and exit status, that every documented flag reaches its handler, and
compare the pages with the snapshots in `tests/snapshots/cli/help`
(`POLYTOOL_BLESS_CLI_HELP=1 cargo test --manifest-path crates/polytool-cli/Cargo.toml
--test integration cli_help_and_aliases::` re-blesses them after a deliberate
change).

`build-docs.py` options: `--target-dir DIR` reuses a Cargo target directory
outside the workspace (its `doc/` is rebuilt each run); `--binary PATH` takes
help output from an existing `polytool` instead of building one;
`--command-source scrape` forces the `--help` scraping path.
`--lean-export FILE` checks manual family mappings against a local proof-owner
declaration export at pinned commits.

The builder also runs `families validate`, renders a filterable index and one
page for every catalog family, and generates the first rows, OEIS draft blocks,
b-files and proposal skeletons through the built CLI. See the
[family guide](cli-families.md) for schema and proof-link conventions.

The command reference has two sources. When `polytool help --json` describes
commands richly (entries with `usage`, `description`, `options`, `examples` or
`exit_codes`, nested `subcommands`, and an optional top-level `topics` list of
`{name, title, body}`), the builder writes one page per command under
`doc/commands/` and per topic under `doc/topics/`, indexed by the command
reference. If the JSON only lists names and summaries (or the binary has no
`help --json`), it falls back to scraping each command's `--help`. Every
`doc/*.md` guide is included automatically (the Python guide also gets a
navigation entry); guides not named on the front page are listed under "More
guides". Rustdoc for `polytool`, `ore-algebra`, `exact-real-roots` and
`exact-algebra` is published under `/api/`.

## Continuous integration

Three workflows in `.github/workflows/` run on pushes to `main` and on pull
requests (newer pushes cancel running pull-request runs); `python.yml` runs
only when the bindings, the library sources or its own files change. Pushes
and pull requests run the checks and tests only. The release artifacts (the
MCP release binary, the uploaded static web site, the Python wheels on every
operating system and the sdist) are built only for a release tag (`v*` for
`ci.yml`, `python-v*` for `python.yml`) or a manual run (`workflow_dispatch`).

`ci.yml`:

- `workflows`: `actionlint` 1.7.12 (release archive pinned by SHA-256, with
  shellcheck on the `run:` scripts) over every
  workflow, so an invalid expression or context fails the pull request instead
  of making GitHub reject the workflow file.
- The library jobs build one workspace: `scripts/ci-workspace.py` appends a
  `[workspace]` table over `crates/*` (without `mcp`, `web`, `python` and
  `fuzz`) to `Cargo.toml`, adds the CLI's locked packages to `Cargo.lock` and
  fails unless the workspace resolves from the committed lockfiles, so each
  crate compiles once per job and the later steps run with `--locked`. Do not
  commit its changes; to reproduce a job locally, run it on an export
  (`git archive`).
- `lint`: locked standalone dependency resolution before cache actions and a
  locked library/CLI check (the command-line program `crates/polytool-cli` has
  its own committed `Cargo.lock`), the package check, then on the workspace
  formatting, clippy (with the example programs and the `exact-algebra` test
  hooks) and the doctests of every crate.
- `test-facade`: the library integration tests and the CLI's unit, integration
  and help-snapshot tests, then the full test tier (`-- --ignored full_tests`).
- `test-layers`: the unit tests of the layer crates (including the OEIS catalog
  data tests, `oeis::tests`), then their full test tier.
- `exact`: clippy and tests of `exact-algebra` (with its fallback hook),
  `exact-real-roots`, `ore-algebra` and `exact-stability`, each through its own
  manifest, so without the thread pool that the workspace enables.
- `threads`: the default tier of the workspace without the exact crates, with
  `POLYTOOL_THREADS=4`.
- `companions`: MCP formatting, clippy, tests and full test tier; `cargo check`
  of the web crate and of the fuzz targets in `fuzz/`.
- `msrv`: matrix over `polytool`, `polytool-cli`, `ore-algebra`, `exact-real-roots`,
  `exact-algebra`, `mcp` and
  `web`; each job reads the package's declared `rust-version` (currently 1.82,
  and 1.89 for `mcp`) and runs `cargo check --lib --bins` on that toolchain.
  An exact crate without a committed `Cargo.lock` is first resolved
  by stable Cargo with `CARGO_RESOLVER_INCOMPATIBLE_RUST_VERSIONS=fallback`,
  so dependency releases that need a newer Rust are skipped. Raise an MSRV
  only in the manifest.
- `mcp-release` (release tags and manual runs only): `cargo build --release` of
  `polytool-mcp`, the stdio smoke test in release mode, and the binary uploaded
  as artifact `polytool-mcp-linux-x86_64`. The `companions` job runs the same
  smoke test in debug mode on every push and pull request.
- `web-native` builds the default CLI for parity tests and runs the native
  `polytool-web` wrapper tests. It disables native debug symbols to keep the
  CLI transfer small.
- `web-wasm` runs in parallel. It checks the wasm32 target, builds the
  no-modules bundle with pinned wasm-pack, stages the site once and runs the
  Chromium smoke test against it on Ubuntu 24.04 with Playwright 1.55.0.
  It saves screenshots on failure. Branch pushes and pull requests use
  `bash web/build.sh --no-opt`, which keeps Rust's release profile and skips
  wasm-opt. Release tags and manual runs use the fully optimized default.
- `web` downloads the CLI and the browser-tested site. The Node suite checks
  the wasm32 dependency graph against the committed web lockfile. It runs
  `web/tests/string_safety.mjs` and every `web/tests/*.test.cjs` with the real
  WASM exports, CLI parity and site provenance checks enabled. The two
  intermediate artifacts expire after one day. On tags and manual runs,
  this job uploads the tested site as `polytool-web-site` for 14 days.

The Rust build jobs use `Swatinem/rust-cache`. See “Web application” below
for the local commands.

`fuzz.yml` runs weekly (and on demand): each fuzz target in `fuzz/` for five
minutes on nightly with `cargo fuzz`, keeping crashing inputs as artifacts.

`discovery-sweep.yml` runs weekly (and on demand): the full proof-discovery
fingerprint sweep (see "Proof-discovery fingerprints" below) in release mode
with `POLYTOOL_THREADS=4`. When a fingerprint changes, the complete reports are
uploaded as `discovery-reports`; explain the change and re-bless the fixture.

`python.yml` checks the bindings crate (formatting, clippy, Rust tests, MSRV
1.85), builds the abi3 wheel and the release CLI once and runs pytest with both
under CPython 3.10 and 3.13; the wheel and source distributions are built only
for `python-v*` tags and manual runs.

`docs.yml` builds the site with `scripts/build-docs.py` (which fails on broken
local links, unresolved guide links and symbolic links), checks that the front
page, command reference, family index/seed pages/b-file, and the rustdoc entry points (the facade, the five layer crates and the three exact kernels) exist, and uploads
the Pages artifact. Pull requests only build. A push to `main`, or a manual run
on `main` with `publish` left enabled, deploys to GitHub Pages through the
`github-pages` environment. One-time setup: in the repository settings set
Pages source to "GitHub Actions". The site is separate from the WebAssembly
application.

### Refreshing standalone lockfiles

Each of the six standalone Cargo roots has its own `Cargo.lock`:

| Build | Lockfile |
| --- | --- |
| Library and its tests | `Cargo.lock` |
| Command-line program | `crates/polytool-cli/Cargo.lock` |
| Fuzz targets | `fuzz/Cargo.lock` |
| MCP server | `mcp/Cargo.lock` |
| Web app | `web/Cargo.lock` |
| Python bindings | `python/Cargo.lock` |

After changing dependencies, refresh all six from the root of a standalone
checkout or export, before running `scripts/ci-workspace.py`. To carry an
existing resolution into the MCP, web and Python builds, first copy the
reference lockfile to each of those three paths. Cargo keeps the applicable
pins and removes unrelated packages. Preserve the fuzz lock as the starting
point for its fuzz-only dependencies.

```sh
for dir in . crates/polytool-cli fuzz mcp web python; do
    cargo metadata --offline --format-version 1 --manifest-path "$dir/Cargo.toml" >/dev/null || exit 1
done
bash scripts/check-lockfiles.sh --offline
```

The offline check needs all locked crates in the local Cargo cache. For an
intentional version upgrade, select the new version with
`cargo update --manifest-path <manifest> -p <crate> --precise <version>`
in each affected root. Review and commit the resulting lockfile diffs with
the dependency change. CI validates all six graphs before creating its
temporary library workspace.

## Checks

Run the everyday core tests (focused regressions on small inputs). The unit
tests live in the layer crate that owns the code, so name the facade and the
layers; `cargo test -p polytool` alone runs only the library integration tests
and the facade doctests, and `cargo test -p polytool-cli` runs the CLI's unit,
integration and help-snapshot tests:

```sh
cargo test -p polytool -p polytool-core -p polytool-oeis -p polytool-recurrence \
    -p polytool-theorems -p polytool-proofs -p polytool-combinatorics -p polytool-cli
```

A change inside one layer can be tested with that crate alone, for example
`cargo test -p polytool-recurrence`. That form needs a workspace in which the
layers are members (as in the development monorepo, or CI after
`scripts/ci-workspace.py`). In this standalone repository they are path
dependencies of `polytool`, and Cargo refuses `-p` for a non-member with
dev-dependencies, so test the facade with `cargo test` and each layer and the
CLI through its manifest:

```sh
cargo test
for manifest in crates/polytool-*/Cargo.toml; do cargo test --manifest-path "$manifest"; done
```

The full test tier (catalog sweeps, workload fingerprints and expensive
regressions) is the ignored tests in modules named `full_tests`; run it with
`-- --ignored full_tests` added to the same commands (CI runs it after the
default tier, from the same build). Other explicitly ignored audits and timing
runs do not match that filter and are selected by name with `--ignored`. The
BKW sparse-cubic row-48 regression, quartic boundary certification and CLI
replay regression belong to the full tier. Small real-limit examples still
check the inconclusive verdict, replay and stale-report rejection in the
default tier. The degree-40 fibre screen is not in the full tier; run it
separately when investigating that screen:

```sh
cargo test --release --test integration degree_forty_fibre_screen -- --ignored
```
Library integration tests are modules of one `tests/integration/main.rs` binary;
`cargo test -p polytool --test integration module_name::` selects one module.
The CLI's integration tests are the same kind of binary in
`crates/polytool-cli/tests/integration/` (`cargo test -p polytool-cli --test
integration module_name::`, or `--manifest-path crates/polytool-cli/Cargo.toml`
in the standalone repository); they run the `polytool` binary of that package.
Use an external `CARGO_TARGET_DIR` to keep generated artifacts outside the
source checkout. Avoid concurrent builds from different source checkouts in
the same target directory.

The dense rational solver and its independent differential tests live in
`exact-algebra`. Run its tests, including the optional fallback hook, explicitly:

```sh
cargo test --manifest-path crates/exact-algebra/Cargo.toml --features test-hooks
```

Consumer tests engage that guard as
`exact_algebra::integer_elimination::ForcedFallback` through a dev-dependency on
`exact-algebra` with the `test-hooks` feature. The library crates of Polytool
have no test features of their own: every test build of a layer enables the
hooks through such a dev-dependency, so all of them share one `exact-algebra`.

The parallel facade (`exact_algebra::parallel`) is off by default in
`exact-algebra`; test its parallel paths (order, first success under adversarial
durations, cancellation, panic propagation, hook-forced sequential execution,
thread-count control) with both features, and its sequential fallback without:

```sh
cargo test --manifest-path crates/exact-algebra/Cargo.toml --features parallel,test-hooks
cargo test --manifest-path crates/exact-algebra/Cargo.toml
```

## Determinism gate

Every parallel region goes through `polytool::parallel` and must give
byte-identical output for every thread count. `tests/integration/parallel_determinism.rs`
holds the gate (its CLI half is the module of the same name in
`crates/polytool-cli/tests/integration/`): `assert_deterministic_across_thread_counts(label, closure)` runs
the closure under 1, 2 and 8 threads (scoped thread counts of the
`exact-algebra` test hooks, which polytool's dev-dependency enables in test
builds), plainly, and at 2 and 8 threads also under one seed each of the stress
schedule that delays every task by a seeded pseudo-random amount, and compares the serialized
outputs byte for byte after removing the documented timing fields (JSON keys
and `Debug` fields ending in `_ms` or `_seconds`). The default tier applies it to
the adaptive recurrence search on small fixtures, to a work-budget ladder (five
work limits around each fixture's exhaustion point and a candidate limit), and,
through the CLI, to every quick `bench kernels` case at `--jobs 1/4` (also with
`POLYTOOL_TEST_PARALLEL_STRESS_SEED`, honoured by test-hooks builds), to
`--emit-cases`/`--check-results` with `--jobs` and to a recurrence-fixture run at
`--threads 1/4`. Since the adaptive search evaluates candidates speculatively
(issue #91), the gate also runs work ladders one unit below, at and above the
work used after a spread of candidates (where a speculative total stops fitting
and the candidate is replayed), candidate limits alone and with a work limit,
the denominator escalation and left-hand variation passes, a search without a
recurrence and the representation search; the unit tests of
`crates/polytool-recurrence/src/recurrence/fit/adaptive/tests.rs` compare the speculative and sequential
loops on further ladders and check that windows were dispatched. A change that
adds a parallel region adds its workloads to this module:

```sh
cargo test -p polytool --test integration parallel_determinism::
cargo test --manifest-path crates/polytool-cli/Cargo.toml --test integration parallel_determinism::
POLYTOOL_THREADS=4 cargo test -p polytool
POLYTOOL_THREADS=4 cargo test --manifest-path crates/polytool-cli/Cargo.toml
```

The second command runs the default tier with a four-thread pool for regions
outside the gate's scoped thread counts; results must not change. Benchmarks
record `threads` (and `jobs` where cases run concurrently); time with one job.

The gate also covers `--jobs` of `bench recurrence-fixtures` (TSV and JSON, at 1, 2 and
8 jobs, with a stress seed) and `bench real-rootedness`, and the refusal of
`bench compare` across different `jobs`/`threads`. The full-tier catalog sweeps
(`crates/polytool-oeis/src/oeis/tests.rs`, `tests/integration/discovery_fingerprints.rs`) run their entries
through `ordered_map` and compare results in catalog order, so
`POLYTOOL_THREADS=8 cargo test --release -p polytool -- --ignored full_tests` and the
ignored discovery sweep (`--test integration discovery_fingerprints::every_ -- --ignored`)
use eight cores with the same verdicts; the failing entry named is the first in catalog
order. In the discovery sweep each entry runs sequentially in its own thread when more
than one thread is configured, and the per-entry limit is wall-clock time under that load.
The web crate must stay free of thread crates: `node --test web/tests/no-thread-dependencies.test.cjs`
checks the wasm32 dependency tree (and, with `POLYTOOL_WASM_DIR`, the built module) for rayon.

Run the MCP server tests:

```sh
cargo test --locked --manifest-path mcp/Cargo.toml
cargo test --locked --manifest-path mcp/Cargo.toml -- --ignored full_tests
```

The MCP quartic real-limit regression is in the full test tier; the default
tier keeps a small inconclusive certificate and stale-report checks.

The build scripts keep generated output in an external cache. Both accept
`CARGO_TARGET_DIR`, defaulting to
`${XDG_CACHE_HOME:-$HOME/.cache}/polytool/target`. `web/build.sh` finds `wasm-pack`
on `PATH` (override with `WASM_PACK`) and writes its release no-modules bundle
to `POLYTOOL_WASM_DIR`, defaulting to `$CARGO_TARGET_DIR/web-pkg`. Stage that
bundle as `pkg/` beside the page when serving the app. The MCP installer also
accepts `--build-dir`; its install destination is still configured by `--prefix`
or `--bin-dir`. For example:

```sh
POLYTOOL_WASM_DIR="$HOME/.cache/polytool/web-pkg" bash web/build.sh
CARGO_TARGET_DIR="$HOME/.cache/polytool/target" bash mcp/install.sh
```

Run the web wrapper tests:

```sh
cargo test --locked --manifest-path web/Cargo.toml
node web/tests/string_safety.mjs
node --test web/tests/*.test.cjs
```

### Web application

`web/stage-site.sh OUTPUT_DIR [WASM_DIR]` stages the complete static site the
application serves: `index.html`, `favicon.svg`, `app.css`, `js/*.js`,
`vendor/` (KaTeX), `pkg/polytool_web.js`, `pkg/polytool_web_bg.wasm` and `provenance.json`
(schema `polytool.web-site.v1`: source commit, web crate and asset versions,
`rustc` and `wasm-pack` versions, and the SHA-256 of every file). Without
`WASM_DIR` it builds the bundle first with `web/build.sh`. It refuses a bundle
whose package version differs from the web crate. Serve `OUTPUT_DIR` as is.
With Playwright and Chromium installed, run the CLI parity and browser checks
from the repository root.

```sh
export CARGO_TARGET_DIR="${CARGO_TARGET_DIR:-${XDG_CACHE_HOME:-$HOME/.cache}/polytool/target}"
cargo build --manifest-path crates/polytool-cli/Cargo.toml --bin polytool
POLYTOOL_WASM_DIR=/tmp/web-pkg bash web/build.sh --no-opt
bash web/stage-site.sh /tmp/polytool-web-site /tmp/web-pkg
node web/tests/string_safety.mjs
POLYTOOL_WASM_DIR=/tmp/polytool-web-site/pkg POLYTOOL_SITE_DIR=/tmp/polytool-web-site \
  POLYTOOL_CLI="$CARGO_TARGET_DIR/debug/polytool" node --test web/tests/*.test.cjs
POLYTOOL_SITE_DIR=/tmp/polytool-web-site node web/tests/recurrence_browser.cjs
```

`web/tests/site-bundle.test.cjs` checks the staged site (every asset the page
loads, the WASM module, no extra files, matching versions, the provenance
hashes); it is skipped without `POLYTOOL_SITE_DIR`. The browser test needs
Playwright with Chromium (see [cli-recurrence.md](cli-recurrence.md), browser
verification); `POLYTOOL_SITE_DIR` serves the staged site, otherwise it serves
`web/` with the bundle from `POLYTOOL_WASM_DIR`.

The Node tests read the page as a browser does: `index.html`, then `app.css`
and `js/*.js` (`POLYTOOL_HTML` may name a staged `index.html`, whose sibling
`app.css` and `js/` are used). With `POLYTOOL_WASM_DIR` naming a built
no-modules bundle, the Node tests also
run the real WASM exports. With `POLYTOOL_CLI` naming a `polytool` binary as
well, `recurrence-transforms.test.cjs` checks that the CLI and the browser
produce identical transform and implicit reports and that each replays the
other's reports.

The browser test also checks the shell: routes (`#workflow/tab`), the tab
keyboard pattern, help tips by focus and by tap, stale-result banners,
example auto-run, the input-use notice, and that loading the page makes no
third-party request. `shell.test.cjs`, `page-ids.test.cjs` and
`properties-render.test.cjs` unit-test the route parser, the status tones,
the element ids the scripts rely on, the verdict wording, the spoken forms of
polynomials and badges, and exactness of large coefficients. For an
accessibility pass, run axe-core over a staged site in a browser (it is not a
dependency of the repository).

## Adding a real-rootedness theorem route

The theorem routes of `recurrence::check_real_rootedness_theorem`, of the
proof discovery (`recurrence::discover_recurrence_proofs`) and of the parent
cascade (`recurrence::prove_parent_real_rootedness`) are listed once, in the
private registry `crates/polytool-theorems/src/recurrence/lift/parent_theorems/registry.rs`.
Its `theorem_routes!` table generates `ROUTES`, in the order of
`RealRootednessTheorem::ALL`. A new route has these implementation touch points:

1. one module under `crates/polytool-theorems/src/recurrence/lift/parent_theorems/` with the check at
   the supplied seeds, its public wrapper `check_..._theorem` (a call of
   `check_real_rootedness_theorem`) and its registry entry `ROUTE`: the
   base reference, the check, the start policy (`MovesStart` or `OwnStarts`),
   the preference among proofs at different starts, the certificate name, the
   discovery policy (`Always` or `WhenApplicable`), the residue-class,
   index-section and degree-law-reversal menu flags, and the `ParentPolicy` (stage, requested region,
   whether an attempt that does not apply is recorded). Set the discovery
   phase (`Direct` or `AfterDirectLifts`), any late-stage eligibility check,
   parent replay policy (`RecordedRoute`), and discovery replay membership
   (`Direct` or `TrailingClosure`, with its existing rejection message).
   Branch-specific references
   and Lean declarations remain in the check's report;
2. one row in `theorem_routes!`: variant, module, stable serialized name,
   summary, public exports, and variant documentation. The position determines
   discovery, menu and within-stage cascade order. Module declarations,
   exports through `recurrence`, both public enums, `ALL`, names and both
   parent mappings are generated. `RealRootednessTheorem::reference` reads
   the route's base reference; `lean_declarations_in` provides the declarations
   of its matched report, including supporting declarations of composed checks;
3. when the route carries a certificate, one row in `route_certificates!` in
   `crates/polytool-theorems/src/recurrence/lift/parent_theorems/certificate.rs`: typed variant, replay module, existing-style
   public accessor, and sub-check delay-bound validation. The enum and every
   dispatch are generated from that row; the replay implementation stays in
   the route module;
4. documentation: the prose lists (the module
   documentation of `parent_theorems` and `parent_proof`, `doc/library.md`,
   `doc/proof-discovery.md`, the CLI and MCP help), a CHANGELOG entry, and a
   checked example when useful. CLI/MCP descriptions are handwritten prose;
   the registry does not rewrite them.

Add mathematical regression tests with the route. Extend the independent
policy expectations and deliberately update output fixtures only for an
intentional behavior change. A mechanical registry change must pass existing
fingerprints and description snapshots without blessing. Direct discovery
replay requires the exact current attempt membership and order. The optional
trailing closure is replayed separately when recorded; its existing omission
policy is unchanged. Parent replay uses the recorded route alone when a newer
cascade chooses another route.

The registry's unit tests and `tests/integration/route_registry.rs` check that every
theorem has one route in the frozen order, that the names are the serialized
names, and that every theorem has its parent route. They also freeze the
region, recording, phase, replay and menu policies. Consumer menus such as
the atlas seeding menu remain explicit consumer choices; a new table row
does not enroll a route in those menus automatically.

The table generates module declarations, so rustfmt does not discover those
modules through `cargo fmt`. Format the file and directory modules explicitly with
`rustfmt --edition 2021 crates/polytool-theorems/src/recurrence/lift/parent_theorems/*.rs crates/polytool-theorems/src/recurrence/lift/parent_theorems/*/mod.rs` from the
Polytool directory. The workspace check runs the matching formatting check.

The theorem report's Serde contract lives in the private
`crates/polytool-theorems/src/recurrence/lift/parent_theorems/wire.rs`: `ReportWire` owns the typed
input fields, and `ReportWireRef` borrows the public report for serialization.
Keep their field order, defaults, skip rules and diagnostic name synchronized.
Parsing checks the structure; replay checks the theorem/certificate agreement.
The raw corpus in `tests/fixtures/theorem-report-wire.jsonl` was captured with
the original derives. It freezes compact and pretty bytes, parse errors and
verification errors, including duplicate raw keys and omitted/null fields.

## Proof-discovery fingerprints

`tests/integration/discovery_fingerprints.rs` is the evidence gate for refactorings of the
theorem routes. For every bundled OEIS catalog family (930 entries) it hashes
the complete JSON of `recurrence::discover_recurrence_proofs` (default
options, so including the catalog-lift and affine-coordinate stages on the
records the other stages leave unproved) and of `recurrence::prove_parent_real_rootedness` (first index, no
attestations, root-domain route enabled) and compares both with
`tests/fixtures/discovery-report-fingerprints.tsv`; a behaviour-preserving
change leaves every line unchanged, and a change of results re-blesses the
file with every changed entry explained. A sample of 48 cheaper entries
runs in the full test tier; the ignored full sweep takes about 50 s at one thread in
release mode (about 7 s with `POLYTOOL_THREADS=8`; each entry has a limit of 120 s, `POLYTOOL_DISCOVERY_ENTRY_SECONDS`):

```text
cargo test --release --test integration discovery_fingerprints::every_ -- --ignored
```

The `discovery-sweep.yml` workflow runs this sweep every week.

The same sample and sweep check the library summary's status, first-index and
zero-class scope and its 2 KiB budget. Optional audit output also records
`summary_bytes`; the fingerprint fixture columns remain unchanged.
The MCP response budgets live in [`../mcp/src/tests_budgets.rs`](../mcp/src/tests_budgets.rs).
Stored compact report bytes are checked against the frozen discovery
fingerprints. The stdio smoke test checks handle-based discovery, inspection
and replay and ratchets tools/list description and input-schema sizes using
[`../mcp/tests/fixtures/tool-list-budget.tsv`](../mcp/tests/fixtures/tool-list-budget.tsv).

Re-bless only for an intentional change of results:
`POLYTOOL_BLESS_DISCOVERY_FINGERPRINTS=1 cargo test --release --test
integration discovery_fingerprints::every_ -- --ignored`.

Library integration tests share the exact-rational constructors in
`tests/integration/common/mod.rs`, and CLI integration tests the helpers in
`crates/polytool-cli/tests/integration/common/mod.rs` (running the `polytool`
binary with standard input, reading its output, the Polytool directory with
the shared fixtures and snapshots); import them from `crate::common`.

## Ore-algebra workloads

`tests/integration/ore_algebra_workloads.rs` runs a fixed set of real workloads of the
`ore-algebra` crate (image recurrences of the preserver menu shapes,
basis-map elimination, annihilator systems, difference and substitution
image annihilators, right pseudo-division of large dividends) and compares
a fingerprint of each complete output with
`tests/fixtures/ore-algebra-workload-fingerprints.tsv`.  The Hadamard-factor
workloads are compared only by the ignored full test; the smaller workload
fingerprint test runs in the full test tier. Timings (median and
minimum of `ORE_WORKLOAD_REPEAT` runs, filtered by `ORE_WORKLOAD_ONLY`):

```text
cargo test --release --test integration ore_algebra_workloads::time_ -- --ignored --nocapture
```

Re-bless the fingerprints only for an intentional change of results:
`POLYTOOL_BLESS_ORE_WORKLOADS=1 cargo test --release --test
integration ore_algebra_workloads::every_ -- --ignored`.

## Linear-algebra workloads

`tests/integration/linalg_workloads.rs` runs a fixed set of real workloads of the exact
linear algebra (`linalg`) and of the recurrence fit built on it: adaptive
searches on catalog families (Eulerian, Narayana, type-B Eulerian, shifted
Legendre with `try_laurent`, Hermite with denominators, a sequence without a
recurrence), the Hadamard-factor lifts of the 321- and 123-avoiding
permutation families, `solve_linear_system_with_rank` and
`rational_kernel_with_certificate` on integer, sparse and rational matrices
and on Hankel-type matrices of Eulerian rows.  The kernel workloads also
record the smallest `max_operations` and `max_coefficient_bits` at which the
kernel still succeeds, so the budget accounting is pinned as well as the
result.  The test compares a fingerprint of each complete output (every rule,
counter and certificate, no timings) with
`tests/fixtures/linalg-workload-fingerprints.tsv`; the slower items (the
default-option searches and the lifts) are compared only by the ignored full
test; the smaller workload fingerprint test runs in the full test tier.
Timings (median and minimum of `LINALG_WORKLOAD_REPEAT` runs, filtered
by `LINALG_WORKLOAD_ONLY`):

```text
cargo test --release --test integration linalg_workloads::time_ -- --ignored --nocapture
```

Re-bless the fingerprints only for an intentional change of results:
`POLYTOOL_BLESS_LINALG_WORKLOADS=1 cargo test --release --test integration
linalg_workloads::every_ -- --ignored`.

To profile, `valgrind --tool=callgrind` on the test binary (with
`LINALG_WORKLOAD_ONLY` set to one workload) works where `perf` does not.  The
elimination used to spend about 80% of these workloads in the gcd reductions of
`num_rational`; `crates/polytool-core/src/linalg/integer_elimination.rs` now does it on integer rows
(see its module documentation), and the remaining cost is `num_bigint`
multiplication and exact division.

The integer update now combines delayed target-row scaling with elimination and
sets the eliminated pivot-column entry to zero without computing cancelling
products. The integer square solver uses the same integer back substitution as
the general solver, reducing fractions only for final solution coordinates.
These changes preserve the integer update results and rational certificate budgets.

Rational square systems now clear denominators once per augmented row using
the same helper as general integer elimination. Integer-only rows retain their
direct conversion path, and rational elimination remains an exact fallback.
`benchmark_rational_square --size 48 --repeat 5` measures integer, row-scaled,
mixed-denominator, fractional-RHS and Hilbert systems with known exact solutions.
Setup and solution comparison are outside the timer; denominator clearing is
included. Use separate binaries and alternate their order for comparisons.
The `singular_early` and `singular_late` cases check rejection near the first
and last pivot; their exact expected result is `None`. Proven singularity
returns immediately, while a non-exact division still requests the fallback.
The `bidiagonal` and `block_diagonal` cases measure sparse nonsingular systems.
Square elimination now also keeps a level for each row, skipping rows with a
zero pivot-column entry. A selected pivot row is brought to the current level;
target updates fuse scaling and elimination, dividing by the target's own
level. The existing integer rescaling helper checks every exact division.

Exact solves stop when a row proves `0 = c` with nonzero `c`; this path returns
no rank. Kernel and certificate computations still request complete reduction.
`benchmark_exact_solving` measures six bounded recurrence searches (including
500- and 1,500-candidate cutoffs) and emits JSON Lines with exact outcome keys.
Build separate release executables before and after a change, alternate their
order, and compare outcome keys and search options as well as timings. A cutoff
is an incomplete search, not evidence that no recurrence exists.

For integral source rows and derivatives, exact recurrence fitting constructs
the matrix with `BigInt` entries and feeds the existing integer elimination
directly. Fractional sources retain rational construction and row denominator
clearing. Both paths use the same column layout, normalization charts and
verification; integral input does not require integral solution coefficients.

## Examples

The tracked programs in `examples/` are run with
`cargo run [--release] --features examples --example NAME`. They are built only
with the `examples` feature, so an everyday `cargo test` does not link and
relink 24 programs after every library change; CI (`clippy` and the tests of
the `core` job) enables it.

- `bench_bareiss_vs_modular_linalg`: compares BigInt Bareiss and modular/CRT
  leading principal minors.
- `bench_bezout_vs_sturm`: benchmarks Bézout-matrix and Sturm-chain
  real-rootedness and interlacing tests on Eulerian polynomials.
- `bench_positive_real_rooted`: benchmarks exact real-rootedness checks on
  representative polynomial families.
- `bench_streaming_prs`: reproduces the deterministic corpus used to benchmark
  exact root counting.
- `benchmark_recurrence_fixtures`: benchmarks adaptive recurrence search on the
  fixture suite in `fixtures/recurrence-benchmarks/`.
- `benchmark_exact_solving`: benchmarks bounded recurrence searches;
  `--repeat N` and `--only SUBSTRING` select repetitions and cases.
- `benchmark_rational_square`: benchmarks exact square solving with integer and
  fractional inputs; `--size N`, `--repeat N` and `--only SUBSTRING` select cases.
- `brenti_recognition`: recognizes the Pascal rows as rows of a planar strip
  digraph and checks the chain polynomials of a small TNN matrix.
- `generate_recurrence_benchmarks OUT_DIR`: regenerates the synthetic
  recurrence benchmark fixtures into a scratch directory.
- `lazy_rows`: pulls rows lazily from the OEIS catalog, a plain recurrence and a
  named family (`.by_ref().take(k)`, continuing the same iterator, and the
  equivalent batch form).
- `literature_sequence_rows`: exports exact literature families (Delannoy,
  Eulerian-square, Hoggatt) as polytool-compatible coefficient rows.
- `recognize_renewal`: reads recurrence JSON on stdin and reports whether it is
  a weighted renewal recurrence.

See also [web.md](web.md) for the web wrapper and its build.

## RealRooted citation inventory

Run `python3 scripts/realrooted-declarations.py --check` for the offline gate,
and `python3 scripts/realrooted-declarations.py --self-test` for negative controls.
The fixture records actual declarations, namespaces or modules from an
independent source declaration index at the commit in its header. To refresh:

```sh
python3 "$REALROOTED_ROOT/scripts/agent_index.py" --repo "$REALROOTED_ROOT" \
  --output /tmp/realrooted-index.json
python3 scripts/realrooted-declarations.py --inventory /tmp/realrooted-index.json
python3 scripts/realrooted-declarations.py --check --inventory /tmp/realrooted-index.json
```

Use a clean upstream checkout at the intended revision. Regeneration without
an independent inventory is refused; matching a Rust spelling alone cannot
establish a Lean declaration. This checks names only, not theorem statements,
proof compilation or axioms.
