# Changelog

## Unreleased

- `recurrence prove` tests [two Hankel matrices](doc/auxiliary-systems.md#two-hankel-matrices-of-the-reduced-transfer)
  of the reduced transfer of a recovered auxiliary system when no tested
  matrix satisfies the earlier bound. The new residue-cone certificate
  `auxiliary_hankel` (`ResidueConeCertificate::AuxiliaryHankel`) records
  the reduced numerator and denominator; replay recomputes the moments
  and the exact inertia of $H$ and $2sH-H_2$. This proves strict
  interlacing for the transfer $(3+4z)/(1-2z^2)$, which
  [no realization passes](doc/ellipsoidal-residues.md#a-system-beyond-the-previous-matrix-norm-criterion)
  under the matrix norm bound. Existing certificates are unchanged.

- Added [Eulerian rows with a negative lag](doc/library.md#eulerian-rows-with-negative-lag)
  for rational parameters, including a streaming integer generator.
  The lag-two theorem report recognizes the standard seeds and can
  explain [nonreal zeros](doc/negative-euler-threshold.md) for
  $0<m\le1.7454219730979334078652998$,
  [strict ultra-log-concavity](doc/negative-euler-edge.md) for $m\ge1$
  or [strict gamma positivity](doc/negative-euler-gamma.md) for $m\ge3/2+\sqrt2$.
  The new `negative_lag_euler_interlacing_bound` certifies
  [interlacing at each end](doc/negative-euler-finite.md) from a single
  row onward. A [written proof](doc/negative-euler-eventual.md) gives
  eventual strict interlacing for every fixed real $m\ge2$.
  The [Wronskian argument](doc/negative-euler-forward.md) covers
  all such parameters through row 101.
  Exact checks cover all rows through degree 1000 for A157153–A157156.
  The all-degree questions remain open.

- `recurrence prove` recognizes [nine more auxiliary families](doc/auxiliary-interlacing.md),
  including [Schröder paths](doc/schroeder-narayana.md), [Stirling diagonals](doc/diagonal-stirling.md)
  and [two weights on binomial cubes](doc/binomial-cube.md). This adds proofs
  for 13 catalog recurrences, including the constant tail of A184366.
- A [separate exact check](doc/restricted-stirling.md) shows that the
  partition polynomial with blocks of size at most five first has a
  nonreal pair at order 718. A degree-30 polynomial certifies failure
  at every later order and a positive limiting lower bound on the
  proportion of nonreal zeros.

- `recurrence prove` can recover [several auxiliary polynomials](doc/auxiliary-systems.md)
  from a single differential recurrence. It allows signed weights and
  checks the residue inequality exactly, including equality cases.
  Related arguments prove [A168287 through A168290 and A290448](doc/eulerian-residual.md)
  and [A176200 and A176204](doc/eulerian-geometric.md). A046802 now has a
  direct proof of strict interlacing.

- `recurrence prove` now recovers a [coupled differential recurrence](doc/signed-residues.md)
  for A157012 and a [four-state matching recurrence](doc/matching-system.md)
  for A046741, A100898 and A101350. Additional proofs use
  [Fibonacci and Pascal rows](doc/gamma-identity.md) for A119307,
  [signed binomial sums](doc/signed-binomial.md) for A176331 and
  [Jensen polynomials](doc/jensen-products.md) for A390725.

- [`recurrence prove --explain`](doc/cli-recurrence.md#general-proof-discovery)
  follows one proof through the search or shows why the search stopped.
  Successful text reports include the recovered normal form, hypothesis
  statements and evidence. JSON and replay use the existing schema.
- `hypergeometric_row` can [recover polynomial factors](doc/jacobi-products.md#recovering-two-polynomial-factors)
  from both ends of a row and certify strict interlacing. The exact
  check allows repeated and irrational roots of these factors.

- `hypergeometric_row` certifies fourth-order coefficient relations
  directly and proves strict interlacing for eight [Jacobi and multiplier
  families](doc/jacobi-products.md), including A202750 and A370232.
  A direct check recovers higher binomial powers from the supplied operator,
  including the [adaptive fifth-power example](doc/cli-recurrence.md).
- `auxiliary_interlacing` recognizes [cubic denominators](doc/rational-interlacing.md),
  [binomial and Legendre perturbations](doc/perturbed-binomial.md) and
  [real substitutions](doc/real-substitutions.md). This adds automatic
  proofs for A080721, A108558, A118433, A208513, A210039, A225678,
  A277513 and A291977.

- `recurrence prove` recovers [auxiliary sequences](doc/auxiliary-interlacing.md)
  from recurrences and seeds (`auxiliary_interlacing`). This adds automatic
  proofs of strict interlacing for A130749 and A142706 and real-rootedness
  with possible double roots for A111595. The new theorem and certificate
  tags extend the diagnostic lists for unknown variants.

- `hypergeometric_row` recognizes [triangle squares and their
  reversals](doc/triangle-powers.md) and [odd binomial sections
  with Euler factors](doc/recurrence-proof-candidates.md). This adds
  automatic proofs for A095801, A108759, A318397 and A367177.
- `recurrence prove` certifies interlacing for delayed differential
  recurrences, including degree plateaus (`residue_cone`). This proves
  the A108263 recurrence from its first nonzero seed. See
  [the criterion and proof](doc/residue-cone.md).
- `recurrence prove` finds and proves product representations (theorem
  `product_representation`, `recurrence::check_product_representation_theorem`):
  a family stored with a general rule whose rows satisfy
  `B_r(n) P_n = A_r(n, x) P_(n-k)` on the residue classes `r = n mod m`,
  `m, k <= 2`. Exact rows only propose the ratio relations
  `D_r(n, x) P_n = N_r(n, x) P_(n-1)`; an identity in `Q[n, x]` per class proves
  them for every index from the defining rule, and the product theorem proves
  every class. The route runs after every other stage, so records that were
  proved before keep their proof. Three more catalog records are proved.
- Lean recurrence exports (`--format lean`, `--lean-name`, MCP `lean_name`)
  support left-hand factors that depend on `t`. A factor `f(n) q(n, t)` is
  split exactly; the recursive case becomes a quotient `(...) / q` in `ℝ[X]`,
  and the read-back checks that each division on the supplied rows is exact.
  These rules used to be refused with "left-hand factor depends on t".
  `polytool help recurrence-json` lists the supported factors, and how to
  search for a rule whose factor is free of `t`. (#127)
- `oeis rows` reads more irregular triangles. It accepts example rows in braces
  or brackets, tables with a column of consecutive row labels, and row lengths
  with repeating increases, quadratic growth or geometric growth. Entries that
  were read before give the same rows. `OeisRowLengthRule` gains
  `RepeatingIncreases`, `QuadraticGrowth` and `GeometricGrowth`, and the method
  `next_length`; JSON gains the matching `kind` values.
- `recurrence prove` proves first-order derivative rules whose degree stays
  constant on some steps (theorem `degree_pattern`,
  `recurrence::check_degree_pattern_theorem`). The periodic degree law,
  positive leading coefficients and nonnegative coefficients are certified for
  every index; the conclusion is real-rootedness with roots `<= 0` and weak
  interlacing. The route runs after every other stage, so records that were
  proved before keep their proof. (#55)
- `recurrence prove` proves first-order derivative rules through the
  f-polynomial transform `P_n(x) = (1+x)^(d_n) Q_n(x/(1+x))` (theorem
  `f_polynomial_transform`, `recurrence::check_f_polynomial_transform_theorem`).
  The degree bound is certified for every index, the rule and the seeds are
  transported exactly, and a theorem proves the transformed family. (#55)
- The row-hypergeometric theorem (`hypergeometric_row`) also matches
  bilateral multiplier sequences: rows `sum_k binom(M, k) alpha_k
  beta_(M - k) x^k` with nonnegative multiplier sequences on both sides,
  for example normalized Jensen rows of `k -> 1/((a)_k (b)_k)`. A numerator
  factor `j - M - 1 - b` with `b > -1` (hypothesis `co_reciprocal_<i>`,
  decided for every index) gives `k -> 1/(b + 1)_(M - k)`; the proof applies
  `beta` between two reversals at the degree. The matching is tried only
  after the one-sided matching and the three-over-two branch fail, so reports
  proved before are unchanged. Five more catalog records are proved. (#55)

## 0.10.0 — 2026-12-08

First release after 0.9.0. Highlights:

- **Layered crates.** The library is a facade over
  `polytool-{core,oeis,recurrence,theorems,proofs,combinatorics,json}`, the
  command-line program lives in `polytool-cli`, and `polytool/` is one Cargo
  workspace with one lockfile. Consumers can depend on the layer they need;
  builds compile much less.
- **Consistent surfaces.** One recurrence command tree, one exit-code rule, one
  zero-polynomial convention, shared JSON wire structures, one replay entry
  point, one read surface for the OEIS and family catalogs, and a smaller MCP
  tool list (48 tools). MCP calls are bounded, cancellable and panic-safe.
- **New proof routes and exports.** Exact nonreal dominance queries and pencil
  certificates for the BKW spectral half, theorem-backed PF polynomial
  substitution in `exp-rows`, Lean replay exports for reverse-Hermite, Poisson
  and Touchard transforms, and Lean recurrence exports that keep the input
  indices.
- **Speed.** A work budget for the refutation scan of `recurrence prove`,
  parallel BKW and exponential-row scans, and faster row scans.
- **Web app.** Redesigned interface with a first-index field for row tables,
  recurrence formulas and exports.
- **Breaking.** All deprecated aliases are removed, several names follow one
  word per concept (`*_count` accessors, `*Limits` ceilings, typed limit
  errors), and ring traits and limit errors come from `exact-algebra`. See the
  breaking-change sections below.

The web app lets you choose the first input index for row tables, recurrence
formulas and exports, and row-based transforms. Links preserve the index.

The MCP server now uses rmcp 3.11.0, which fixes RUSTSEC-2026-0462 and
generates tool output schemas from the serialized responses.

Lean recurrence exports keep the input indices: rows skipped with
`--skip-prefix` become initial cases, and an explicit `--first-index` is
honoured. `real-rooted --json` reports `real_rooted_from_index`, and recurrence
exports with `--lean-theorems` (MCP `lean_theorems`) report the same index and
append `Splits` and nonzero theorem statements.

`exp-rows` recognizes general PF polynomial substitutions `P(B)-P(0)` as
theorem-backed closures, using the checked RealRooted `SubstitutionPolynomial`
declarations. This includes every positive integer power, keeps the fixed
nonnegative unmarked series of a proved seed, and transfers weak interlacing
only when the seed supplies it. Existing power-of-two and even-quartic route
identifiers are unchanged; the separate non-PF quartic closure remains
paper-only. JSON fields and schema are unchanged, but saved reports whose proof
metadata changes must be regenerated from their requests before complete-report
replay.

`export_reverse_hermite_replay` exports two independently defined two-lag
recurrences intertwined by the reverse-Hermite map (exact lag coefficients and
every seed) together with Lean source that applies
`RealRooted.eq_reverseHermiteTransform_of_lag_two`; the A261139 -> A261318
example and fixtures exercise it. The export does not run Lean and keeps
`lean_replay: "not_attempted"`. The Narayana basis-map theorem now cites the
current RealRooted declaration `IsPFPolynomial.narayanaTransform`, which changes
five discovery-report fingerprints in that string only.

`export_poisson_replay` recognizes homogeneous unit-leader single-lag
differential recurrences as Poisson steps with an exact nonnegative parameter
by checking the factorial coefficient identities in the row index and the
variable, including every derivative up to the factor degree. Its versioned
record and Lean renderer keep the whole seed prefix, the separate factor and
seed PF obligations, and `lean_replay: "not_attempted"`; the generated Lean
builds a conditional `RealRooted.Poisson.RecurrenceCertificate`.

`export_touchard_replay` identifies an independent product recurrence
`P_n = g(n, X) P_(n-1)` with an independent differential recurrence through the
Touchard basis: it recognizes the target with the Poisson exporter at parameter
one, compares the complete factor `S(g)` and every prefix seed, and exports an
all-index Lean identity through
`RealRooted.eq_basisTransform_touchard_of_factor_recurrence`. PF obligations stay
on the transformed factors and seeds, so the source factors may have nonreal
zeros; the export keeps `lean_replay: "not_attempted"`.

The libraries, CLI, MCP, web and Python now share a Cargo workspace and lockfile.
Select packages with `-p`. Fuzzing retains its own lockfile.

Clean development builds spend less time compiling procedural macros. Release
binaries share the parallel recurrence search across candidate iterators and
emit one copy of the recursive route-certificate clone.

### Breaking (Rust API)

| Old | New |
| --- | --- |
| `SparsePolynomial::num_vars` | `SparsePolynomial::variable_count` |
| `CanonicalPlanarNetwork::num_rows` | `CanonicalPlanarNetwork::row_count` |
| `BrentiStripDigraph::num_heights` | `BrentiStripDigraph::height_count` |
| `AdaptiveSearchBudget` | `AdaptiveSearchLimits` |
| `HypergeometricRowRecurrenceBudget` | `HypergeometricRowRecurrenceLimits` |
| `IndexSignBudget` | `IndexSignLimits` |
| `AnnihilatorSystemBudget` | `AnnihilatorSystemLimits` |
| `ImageAnnihilatorBudget` | `ImageAnnihilatorLimits` |
| `DifferenceImageAnnihilatorBudget` | `DifferenceImageAnnihilatorLimits` |
| `RecurrenceError::LimitExceeded(String)` | `RecurrenceError::LimitExceeded(RecurrenceLimitError)` |

The recurrence payload exposes the diagnostic in `message` and an exceeded
numeric upper bound in `ceiling`. CLI and MCP diagnostics retain their wording.

### Breaking (CLI, MCP)

One family catalog serves A-numbers and PT-F identifiers. The OEIS read
commands are aliases for the family commands and return the same output.

| Old | New |
| --- | --- |
| `oeis list`, `list_oeis_sequences` | `families list`, `list_families` |
| `oeis info`, `get_oeis_sequence` | `families show`, `get_family` (code via `--include-code` / `include_code`) |
| `oeis generate`, `generate_oeis_rows` | `families generate`, `generate_family_rows` |
| `name`, ambiguous `status`, `families` / `sequences` lists | `title`, `generator_status` and `proof_status`, paged `items` |
| `--status` for families, OEIS list `--include-experimental` | `--proof-status` and `--generator-status`; unfiltered lists include all IDs |
| Raw JSON coefficient arrays, unindexed family rows | `polytool.family-rows.v2` with `n`, `polynomial`, complete `coefficients`. Use CLI `--format rows-json` for the existing bulk arrays and CBOR interchange. |
| Default family list columns and generated text | Compact lists show `id` and `title`; request attribution and status with `fields`. Generation defaults to eight displayed polynomials; select `--format rows` for coefficient lines. |
| OEIS JSON Lines with repeated `id` | Each JSON line is the same indexed row object used inside `rows`. The catalog ID is supplied by the request. |
| Proof discovery `oeis_id` | `id` accepts either catalog ID format; `oeis_id` remains an input alias. |

- Breaking (Rust library): `CoeffRing` and `FieldRing` now cover sparse Gröbner
  coefficients directly. Implement `CoeffRing::exact_div_i64` for custom rings
  and `Div` for fields. Set `SparsePolynomial::Field` to the coefficient type.
  `groebner::RationalField` aliases `BigRational`. Use `field_div` for the
  former provider's `divide`. Call `Polynomial::{gcd, div_rem, has_simple_roots}`
  for the former polynomial-valued field hooks. `LimitExceededError` is
  available from `exact-algebra` and Polytool.
- Breaking (features): the `test-hooks` features of `exact-algebra` and
  `exact-real-roots` are removed. `integer_elimination::ForcedFallback`,
  `integer_elimination::ForcedFractionFreeRoute` and `parallel::test_hooks`
  are always available; drop `features = ["test-hooks"]` from dev-dependencies.
  Test and normal builds now share one `exact-algebra`, so `cargo build`
  followed by `cargo test` no longer compiles the whole crate stack twice.
- Standalone MCP, web and Python builds now pin their dependencies. The MCP
  installer uses the same locked versions as the release build.
- Add integer row and monomial constructors for `BivarPoly`.
- Web sequence examples now load rows from the bundled OEIS catalog. The picker
  preserves each example’s original coefficients and start row.
- Removed unused Rust APIs: `NormalizedRealRootednessTransfer::{conclusion_record,
  premise_record}`, `ExactBinaryValue::from_rational_polynomial` and
  `ExactBinaryError::is_broken_pipe`. Use the source and target of the directed
  equality, map `ExactBinaryValue::from_rational` into an array, or inspect the
  wrapped I/O error, respectively. The MCP response types use the shared
  coefficient, h-star and cyclic-sieving wire types directly.
- The recurrence fixture benchmark is available as `polytool bench recurrence-fixtures`.
- Web recurrence exports retain every seed through a vanishing left-hand factor
  and every row preceding the fit window, so downloaded rules can regenerate the rows.
- CLI: the usage error of `recurrence find --representations --theorem-matches`
  names `polytool recurrence theorems` instead of the deprecated
  `recurrence-theorems`. The integration tests call only the canonical command
  spellings; one test per deprecated command spelling (`recurrence-X`,
  `recurrence --space`, `recurrence --verify-space`) checks that it still works.
- Web: `check_properties` takes its verdicts from the library function the CLI
  and MCP use (`row_checks::polynomial_property_verdicts_bigint_coeffs`) and
  gains `simple_roots` and `unimodal`; `ASSET_VERSION` is `20261206a`.
- Breaking (JSON, CLI and MCP): `hstar-inequalities` / `hstar_inequalities`
  and `cyclic-sieving` / `cyclic_sieving` (and the candidate orders of
  `cyclic-sieving-sequence`) share wire structs, in the new module
  `polytool_json::combinatorics_wire` (their library reports are in the
  serde-free `polytool-combinatorics`); the CLI/MCP twin parity test covers
  both commands. Old -> new: MCP items write every key, with `null` for an
  absent value (`codegree`, a check's `url`, `index`, `lhs`, `rhs`, `value`;
  a profile's `fixed_counts`, `holds`, `integer_value`; a decomposition's
  `orbits`, `fixed_points`, `cone_condition`, `common_value`;
  `orbit_sizes_check`), and `checks` is `[]` instead of omitted; the cyclic
  sieving profile's `polynomial: {polynomial, coefficients, degree}` object ->
  those keys flattened, as the CLI writes them; the CLI's profile gains
  `degree`. `hstar-inequalities --json` is unchanged.
- Breaking (MCP): both single-result and representation searches require
  top-level search controls. The tool-list changes are:
  - `find_recurrence` `options` (the legacy nested search controls) -> the
    same fields at top level, where they already were accepted (a request
    with `options` is now rejected as an unknown field);
  - `find_recurrence_representations` -> `find_recurrence` with
    `representations: true` (same inputs, same
    `polytool.recurrence-representations.v1` result); the output schema of
    `find_recurrence` is now an open object, since it returns one of the two
    documents;
  - the request grammars of 15 tools (`transform_recurrence`,
    `search_recurrence_representations`, `find_recurrence_spaces`, ...) moved
    from their descriptions in `tools/list` to `tool_help {"tool": NAME}`;
    every description is at most 600 bytes. With the replay merge below,
    `tools/list` shrinks from 57 to 51 tools and from 158.4 KB to 129.2 KB:
    descriptions 32.8 KB -> 15.8 KB, input schemas 61.5 KB -> 47.3 KB; the
    budget file now also bounds output schemas (`output_schema_bytes`, 62.0
    KB) and caps `largest_description_bytes` at 600.
- Breaking (CLI, MCP, web): one replay entry point. The registry
  `polytool_json::replay` maps every report schema to its producer and its
  verifier and replays a report by its `schema` key; `polytool help
  json-schemas` is generated from it. Old -> new:
  - CLI: new command `polytool verify [--input FILE] [--expected-request
    FILE] [--compact]`. The `--verify` switches of `recurrence transform`,
    `recurrence implicit` (also `--verify-search`), `recurrence
    search-representations`, `recurrence prove`, `recurrence degree`,
    `root-enclosures`, `interlacing-refine`, `matrix-orbit`, `bkw certify`,
    `bkw effective` and `exp-rows`, and the subcommands `recurrence
    verify-spaces` and `stability verify`, are aliases of it that also
    require their own schema. Their output is the registry summary
    `{"schema", "verified", ...status fields}` (one line of text,
    `Verified <schema>: ...`, where the command prints text without
    `--json`); `stability verify` writes `"schema": "polytool.stability.v1"`
    instead of `polytool.stability-verification.v1`, and `exp-rows --verify
    --json` prints the summary pretty instead of `{"verified":true}`;
  - MCP: `verify_recurrence_spaces`, `verify_recurrence_transform`,
    `verify_recurrence_implicit`, `verify_recurrence_representation_search`,
    `verify_implicit_relation_search` and `verify_recurrence_proofs`, and
    the `verify: true` switch of `matrix_orbit` and
    `discover_interlacing_refinements` -> `verify_report {report | report_id,
    expected_request?}`, where `report` is the report object or its JSON text
    (`report_json` of `verify_recurrence_proofs` -> `report`). Root-enclosure
    and supplied-recurrence theorem reports now replay through MCP too;
    `tool_help {"tool": "verify_report"}` lists the schemas;
  - web: the exports `verify_recurrence_transform`,
    `verify_recurrence_implicit`, `verify_root_enclosures`,
    `verify_recurrence_theorems`, `verify_recurrence_representation_search`
    and `verify_recurrence_spaces` -> `verify_report`, which now uses the
    registry (an unknown schema says "no replay for schema" instead of "no
    browser replay"); the unused `oeis_text_for_recurrence` and
    `generate_oeis_rows` exports are removed (`polytool recurrence generate
    --format oeis-json|bfile` remains).
- Layering: `polytool-core` no longer depends on `exact-stability`. The
  `stability` module (with `stability::wire` and `stability::dominance_wire`)
  moved to the `polytool` facade, so `polytool::stability::*` is unchanged;
  `polytool_core::stability` is removed (use `polytool::stability` or
  `exact_stability` directly). Consumers of the layer crates no longer build
  `exact-stability`.
- Layering: the coefficient-vector kernel moved below Polytool, into
  `exact-algebra`: `polytool::CoeffRing` is now a re-export of
  `exact_algebra::coefficient_ring::CoeffRing` and `polytool::vec_poly::*` of
  `exact_algebra::vec_poly::*` (same items and behaviour), so crates that
  depend only on `exact-algebra` share it. `FieldRing` and `Polynomial<C>`
  stay in `polytool-core`.
- `recurrence::algebra`: owned values convert between `BivarPoly` and
  `ore_algebra::BivariatePolynomial` without copying the coefficients
  (`From` in both directions; new `BivariatePolynomial::into_rows`).
- New `sequences::StandardSequence`: one table of the six standard sequences
  (names and aliases, titles, symbols, first classical index, generators).
- Proof discovery reports “not refuted within budget” when its automatic row scan
  exhausts its work limit. Use `recurrence prove --max-refutation-row-index N`
  for an explicit scan. BKW and exponential first-failure scans now check rows
  in parallel and report the same first counterexample at every thread count.
- Breaking (features): the `full-tests` and `test-hooks` features of `polytool`,
  `polytool-cli`, the layer crates and `polytool-version`, and the `full-tests`
  feature of `polytool-mcp`, are removed. The full test tier is now the ignored
  tests in `full_tests` modules (`cargo test -- --ignored full_tests`), so the
  default and full tiers share one build. `polytool::linalg::ForcedFallback`
  (behind `test-hooks`) is removed; use
  `exact_algebra::integer_elimination::ForcedFallback` with `exact-algebra`'s
  `test-hooks` feature, which stays, as does `exact-real-roots`'s.
- Development: the dev profile builds dependencies at `opt-level = 1` and the
  exact-arithmetic crates at `opt-level = 2`. CI builds
  the library in parallel workspace jobs,
  builds the Python wheel and CLI once for both pytest legs and caches the
  documentation build.
- Breaking (MCP): one convention for recurrence records. Every tool returns
  `recurrence_json` as a JSON object, and every tool that takes one
  (`generate_recurrence_rows`, `recurrence_theorems`,
  `discover_recurrence_proofs`, `find_veronese_section_lifts`,
  `certify_veronese_section_lift`, `bkw_certify`) accepts the object or its
  JSON text (new request type `RecurrenceJsonInput`). Old -> new:
  `find_recurrence` `recurrence_json` pretty JSON text, only with
  `include_code: true` -> an object, always present when found
  (`include_code` now adds only Mathematica, Python and Sage code, as its
  description and the server instructions say); `get_oeis_sequence`
  `recurrence_json` compact text -> object; `check_polynomial_family`
  `recurrence.recurrence_json` text -> object. The object that
  `find_recurrence_representations` returns, which five consumers rejected
  with "invalid type: map, expected a string", is now accepted everywhere.
- Breaking (JSON, CLI and MCP): one wire format for the polynomial checks.
  The new library module `polytool::wire` (in `polytool-oeis`, with an
  optional `schemars` feature) holds the serde structs of `properties`,
  `coefficient-tests`, `interlacing` and `interlacing-profile`; the CLI prints
  them and the MCP tools `polynomial_properties`, `coefficient_tests`,
  `check_interlacing_pair`, `check_interlacing_sequence` and
  `check_interlacing_profile` return them with only a per-item `ok`/`error`
  envelope. A parity test compares each tool with the CLI's snapshot
  (`tests/snapshots/cli/twins/`). Changes (old -> new):
  - MCP `polynomial_properties`, `coefficient_tests`, the `items` of
    `check_interlacing_sequence` and `parse_polynomials`-style batch items:
    `polynomial: {polynomial, coefficients, degree}` -> the three keys
    flattened into the item (as the CLI and `check_polynomial_family` already
    wrote them); `gamma_coefficients` and a criterion's `reason` are `null`
    instead of omitted;
  - MCP pairs (`check_interlacing_sequence`, `check_polynomial_family`
    `consecutive_pairs`): `result: {p, q, strict, weak, status}` -> those keys
    flattened into the pair;
  - MCP `check_interlacing_profile`: `{items, profile}` -> `{items}`, one
    profile row per input with the polynomial flattened; an input that does
    not parse ends the backward scan of later rows instead of appearing as a
    failed pair;
  - CLI `interlacing --json` and `family-check --json` pairs: `p`, `q`
    display strings -> `{polynomial, coefficients, degree}` objects;
    `interlacing --json` gains the `items` list of the input polynomials;
  - CLI `interlacing-profile --json` rows: gain `coefficients` and `degree`;
  - CLI `coefficient-tests --json`: key order `index, polynomial,
    coefficients, degree` (values unchanged).
  The string helpers of the CLI's JSON writer that these commands used are
  gone.
- Breaking (JSON): one convention for the zero polynomial: `coefficients: []`
  and `degree: null` (display text `0`), as in `polytool::row_checks` and
  `Polynomial::coeffs`. Old -> new: MCP `["0"]`/`0` -> `[]`/`null` in every
  normalized polynomial (properties, interlacing, coefficient tests,
  `parse_polynomials`, family checks, cyclic sieving, the `polynomial` of a
  decomposition);
  `ehrhart-to-hstar --json` `hstar` `["0"]` -> `[]`; CLI `properties` and
  `coefficient-tests` degree `0` -> `null` for the zero polynomial.
- Breaking (CLI and MCP names): the naming residue of #41 (old spellings keep
  working with a deprecation warning, or as hidden aliases):
  - `oeis add --recurrence-json FILE` -> `--recurrence FILE`, as in the other
    commands that read a recurrence record;
  - `brenti-recognize`, `pf-network`, `left-production`: `--first-index` takes
    an integer `N` (0 or 1) instead of the text `0|1`;
  - `enumerate-real-rooted --max-nodes` -> `--max-search-nodes` (MCP
    `max_nodes` -> `max_search_nodes`), as in `brenti-recognize` and
    `pf-network`;
  - `bkw certify --max-row-index` -> `--max-index` (MCP `max_row_index` ->
    `max_index`), as in `bench interlacing`: sequence positions are indices;
  - `recurrence find --latex`, `--python` -> `--format latex|python` (the
    switches are hidden and warn); `bkw-scout --mathematica` -> `--format
    mathematica`, which prints only the Mathematica skeleton (the hidden
    switch keeps its old behaviour and warns);
  - `bicyclic-sieving --order1`, `--order2` -> `--q-group-order`,
    `--t-group-order` (MCP `order1`, `order2` -> `q_group_order`,
    `t_group_order`, also in both JSON outputs);
  - `--format` synonyms are hidden aliases of one canonical value:
    `polynomials`, `poly` -> `polynomial`; `coefficients` -> `rows`; `table`
    -> `triangle`; `json-lines` -> `jsonl`; `b-file` -> `bfile` (`oeis
    generate`, `recurrence generate`);
  - `recurrence implicit --verify-search` -> `--verify`, which replays a
    transport report or a search report (told apart by `schema`).
- Breaking (CLI exit statuses): one rule for every command, stated in
  `polytool help exit-codes`: 0 answered or proved, 1 a negative answer or
  not proved (only for commands whose purpose is a verdict), 2 usage error or
  invalid input, 3 inconclusive within a budget, and 101 an internal error.
  Changed commands (old -> new):
  - `enumerate-real-rooted`: status `resource_limit` 0 -> 3 (the polynomials
    found so far are still printed); an internal certification error 1 -> 101;
  - `bkw certify`: `refuted` 0 -> 1, `inconclusive` 0 -> 3;
  - `bkw effective`: `not_proved` 0 -> 1;
  - `interlacing-refine`: a `not_proved` report with `candidate_limit_reached`
    1 -> 3 (other unproved reports stay 1).
  `matrix-orbit` keeps 1 for `not_proved`: its search menu is fixed, not a
  user budget.
- `parse::parse_polynomial_bigint_with` accepts a caller's decimal integer
  reader and a tighter dense coefficient limit for bounded polynomial inputs.
- `exact_binary::skip_value` validates and advances over a canonical value.
  `ExactBinaryReader::read_value_with_array_filter` can skip array elements
  based on earlier map fields while verifying the complete container. CBOR
  argument bytes in a multibyte head now also respect the item byte limit.
- Removed the last deprecated aliases. Replacements:
  `satisfies_newton_inequalities_bigint` → `satisfies_newton_inequalities_bigint_coeffs`,
  `satisfies_kurtz_condition_bigint` → `satisfies_kurtz_condition_bigint_coeffs`,
  `check_lace_total_nonnegative_i64` → `check_lace_totally_nonnegative_by_minors_i64`
  (returns `InterlacingMatrixError`; use `.map_err(|e| e.to_string())` for the old
  string), `check_lace_tnn_neville_bigint` → `check_lace_totally_nonnegative_neville_bigint`,
  `is_totally_nonnegative` → `is_totally_nonnegative_by_minors`,
  `check_tnn_neville` → `check_totally_nonnegative_neville`,
  `check_tnn_neville_bigint` → `check_totally_nonnegative_neville_bigint`,
  `real_roots` → `approximate_real_roots`. Polytool has no deprecated items left.
- Breaking (build): the command-line program moved out of the `polytool`
  crate into its own package, `crates/polytool-cli`; the binary is still
  called `polytool` and every command, help page, JSON output and exit
  status is unchanged. Install it with
  `cargo install --locked --path crates/polytool-cli` (formerly
  `--path .`), or build it with
  `cargo build --locked --release --manifest-path crates/polytool-cli/Cargo.toml`.
  The package has its own `Cargo.lock` in the standalone repository. The
  facade's `cli` feature is gone, its default features are just `parallel`,
  and it no longer depends on `clap`, `clap_complete` or `polytool-json`.
- Breaking (API): the `polytool::version` module moved to the new crate
  `polytool-version` (`ABBREVIATED_COMMIT_LENGTH`, `build_git_commit` and
  `format_version` keep their names; `build_version` is now private to the
  CLI). That crate holds the Git-commit stamp of the CLI and the MCP server,
  so a new commit rebuilds only it and those two front ends instead of the
  facade and everything that depends on it (the integration tests, the web
  crate). The facade has no build script any more.
- The CLI's unit tests run as tests of the `polytool-cli` library, and its
  integration and help-snapshot tests moved to
  `crates/polytool-cli/tests/integration/` (snapshots stay in
  `tests/snapshots/cli/`); `cargo test -p polytool` now runs the library
  integration tests only.
- Removed the MCP library aliases `TnnNetworkRequest`, `TnnNetworkResponse` and
  `TnnFailureItem` (deprecated since 0.6.0); use
  `TotallyNonnegativeNetworkRequest`, `TotallyNonnegativeNetworkResponse` and
  `TotallyNonnegativeFailureItem`.
- MCP server: tool calls run off the protocol loop, at most
  `--max-concurrent-tool-calls N` at a time (`POLYTOOL_MCP_MAX_CONCURRENT_TOOL_CALLS`;
  default the number of CPUs), so `tools/list`, `tool_help` and cancellations
  are answered while long calls run; before, a few stuck calls blocked every
  runtime worker. `notifications/cancelled` now stops a running search at its
  next budget point and frees its slot, and a panicking tool returns a
  JSON-RPC internal error instead of leaving the call unanswered.
- `parallel::InterruptionFlag`, `with_interruption_flag` and
  `interruption_requested`: cooperative interruption of a running computation,
  passed on to the tasks of parallel regions. The recurrence searches
  (candidates and work units), real-rooted enumeration, Brenti and PF network
  recognition (nodes), representation search (steps) and proof discovery
  (stages) stop at their next budget point once interrupted and report an
  exhausted budget; results without an interruption are unchanged.
- The searches without a work meter are interruptible too:
  `find_recurrence_spaces` (before each shape), `search_implicit_relations`
  (each support, representative and condition search),
  `implicit_transform_recurrence` and `..._with_root_domain` (each stage),
  `discover_interlacing_refinements` (each candidate),
  `bkw::certified::certify_recurrence` (each stage and checked row),
  `find_veronese_section_lifts` (each modulus and candidate) and
  `certify_veronese_section_lift` (each step), and the replays built on them.
  Once interrupted they return `RecurrenceError::BudgetExhausted("the
  computation was interrupted")`, also when an inner fit stopped early, so an
  interrupted run never returns a report. A cancelled MCP call of
  `find_recurrence_spaces`, `search_implicit_relations`,
  `transform_recurrence_implicit`, `discover_interlacing_refinements`,
  `bkw_certify`, `find_veronese_section_lifts` or
  `certify_veronese_section_lift` therefore stops promptly instead of running
  to its end.
- `digest::Sha256::finalize_hex` (and `sha256_hex`) writes the hexadecimal
  digest without one allocation per byte; the digests are unchanged.
- The reciprocal-parameter dominance certificate carries the explicit
  even-gap witness whenever the transformed degree gap is even (always for
  a quadratic composition `φ`), so no verdict relies on the existential
  quadratic case of the degree-gap theorem. JSON: `even_gap_witness`, and
  `existential` is false when it is present.
- Build cost: the new crate `polytool-json` holds the serde code of the
  reports and requests that the CLI, MCP and web read and write (traits
  `ToJson` and `FromJson`, non-generic methods with exactly the output of the
  `serde_json` functions they name). The front ends call it instead of
  generic `serde_json` conversions, which had made serde code about four
  fifths of each front end's compile time and memory. The programs in
  `examples/` now build only with the new `examples` feature
  (`cargo run --features examples --example NAME`), so `cargo test` no longer
  links 24 programs after every change. The MCP argument parser moved to the
  library (`polytool_mcp::command_line`); the server binary has no unit-test
  build.
- Rational powers in recurrence transforms and Ore substitutions use exponentiation
  by squaring and reject exponent magnitudes above `u32::MAX`.
- Ore image-annihilator searches skip ansatz sizes that overflow `usize`.
- BKW dominance performance and correctness: automatic rotational-symmetry
  and trinomial certificates avoid multivariate formulas for several former
  timeout cases. Parameter inversion with uniform root scaling exposes
  degree-gap certificates in additional non-pencil families. Pencil
  quotients lose redundant powers before expansion;
  linear and quadratic quotient disk predicates use direct inequalities;
  first-order fallbacks reuse their existing radial minors. Sparse products
  reserve space from operand sizes instead of their Cartesian product.
  Independent parameter and pencil-level replay now distinguish a
  contradiction from an unavailable check; contradictory replay is inconclusive.
  See `doc/dominance-queries.md` for measured results and
  `doc/quadratic-dominance.md` for a proposed complete univariate quadratic route.
- MCP robustness: `generate_oeis_rows` bounds the rows before `from_index` as
  well (`from_index + count <= first index + 200`); a large `from_index` hung
  the server. `tool_help` answers for every tool (description and input
  schema). `bkw_certify` accepts `recurrence_json` as JSON text, like the
  other tools, as well as an object. Messages name the fields `count`,
  `additional_count` and `from_index`. Integer coefficient strings must be an
  optional sign and decimal digits (`"1_0"` was read as 10).
- CLI: a positional value that starts with `--` after `--` (`polytool
  stability -- --t`) stays positional; it panicked or was read as an option.
  `bernstein-expansion --degree`, `enumerate-real-rooted --degree` and the
  `stapledon` bound accept at most 100000 (exit 2 instead of a panic); help
  and `help --json` (`maximum`) show the bound. Huge
  `--min-equation-margin` and `--fit-extra-rows` values no longer overflow.
- Release builds started inside the repository keep integer overflow checks
  through the workspace release profile.
- Web: `find_recurrence` and `check_interlacing_pairs` report unparsable rows
  instead of searching the remaining, shifted rows; the unused exports
  `compute_resultant` and `compute_discriminant` are removed.
- `certify_hessenberg_limit_screens` trims trailing zero tails (it panicked
  with an index error, and `HessenbergLimitSetScreenReport::verify` panicked
  on a report carrying one); decimal inputs with an exponent but no decimal
  point (`1e-3`) are now accepted.
- `Polynomial<C>::{shift, dilate, stapledon_decomposition, long_division}` use
  the checked coefficient hooks, so `i64`, `i128` and `Ratio<i64>` overflow
  panics with the documented message instead of wrapping in builds without
  overflow checks.
- `RecurrenceDegreeLaw::{degree_at, sign_at, affine_step}` return `None` for a
  malformed law instead of panicking.
- Breaking: `check_interlacing_sturm` follows the `check_interlacing`
  convention: `None` when the degrees do not admit the directed test,
  `Some(false)` for non-real-rooted input (previously the reverse).
- Dominance pencil queries compare the exact level `Re(A(w)/B(w))` with the
  real level interval `I_φ` (issue #122). `A` and `B` were scaled to integers
  separately, so the level was off by the ratio of their denominators:
  `t² − (x³ − 3x)t + 1/4` was reported satisfiable and
  `t² − (x³ − 3x)(t + 1/2) + 1` unsatisfiable. Rational pencil models are now
  confirmed independently at their level (`ModelReplay::LevelConfirmed`), and
  the solver JSON has a `confirmation` field with the confirmed parameter or
  dominant root and level.
- Nonreal dominance queries (issue #121): `exact_stability::dominance`
  (also `polytool::stability::dominance`) decides whether some nonreal `x`
  gives `P(x, t)` two or more dominant roots, the spectral half of a BKW
  argument. Exact prepasses and structural theorems decide many inputs
  outright: zero radius, parameter-free input, every root repeated, the
  degree-gap theorem for `A(t) − φ(x)B(t)` with an explicit witness for even
  gaps, and the complete constant-term cubic classification. Otherwise the
  query compiles to an existential real formula: a coprime pencil in two
  variables, the quadratic criterion, or first-order Schur–Cohn chains with a
  squarefree-support marker and a discriminant fallback. The radial reference
  is kept. `exact_stability::parametric` provides the building blocks: sparse
  integer polynomials in up to four variables, polynomial Schur matrices with
  exact Bareiss minors, sign-chain compilation, and `RealQuery` with exact
  evaluation and SMT-LIB export. It also has an optional subprocess adapter
  for Z3 with exact replay of rational models. New CLI command
  `polytool bkw dominance`; see `doc/dominance-queries.md`.
- The library is split into layered crates (issue #120). `polytool` is now a
  facade over `polytool-core` (polynomials, real-rootedness, interlacing,
  root counting, factorization, linear algebra, sequences, power series,
  exact encodings and the recurrence model), `polytool-oeis` (the bundled
  catalog, family sidecars, row documents and row checks),
  `polytool-recurrence` (the recurrence searches), `polytool-proofs` (proof
  discovery, BKW and renewal) and `polytool-combinatorics` (network, sieving
  and h* certificates), all in `crates/`. Every public path stays valid. A
  change to one layer recompiles only that layer and the ones above it, and
  each compiler invocation is much smaller (see `doc/development.md`). Path
  changes: `Complex64` is defined in `complex_roots` (still re-exported from
  `bkw`); `TransformError` and `OeisSequenceError` are defined with
  `RecurrenceError` (still re-exported from `recurrence` and `oeis`; the
  latter is now also `recurrence::OeisSequenceError`);
  `cyclotomic_polynomial_bigint` is defined in `factorization` (still
  re-exported from `cyclic_sieving` and the crate root). Search modules that
  the proof routes use (`recurrence::implicit`, `recurrence::transform`, ...)
  are hidden public modules. No computed result changes.
- The theorem routes are a layer of their own (issue #120): the new crate
  `polytool-theorems`, between `polytool-recurrence` and `polytool-proofs`,
  holds the real-rootedness theorem checks (`recurrence::check_*_theorem`,
  `RealRootednessTheorem` and its registry, route certificates), `bkw`, the
  affine-coordinate stage, and the exact lift algebra the theorems share
  with the lifts (Veronese sections and section certificates, the
  Hadamard-factor annihilators and certificates, the preserver menu and its
  transfer theorems). `polytool-proofs` keeps the lifts, the parent
  cascade, proof discovery and `renewal`. In a release build at `-j 2` the
  proof layer took 1.72 GB in one compiler call; the two crates now take
  about 1.1 GB each, and the largest call is the binary's (1.3 GB). Every public
  path of the facade stays valid; `MAX_HADAMARD_FACTOR_ROWS` is now defined
  with the Hadamard-factor certificates (still `recurrence::MAX_HADAMARD_FACTOR_ROWS`),
  and items that `polytool-proofs` needs from the theorem layer are hidden
  public items. No computed result changes.
- The `polytool` binary needs the new default `cli` feature, which owns the
  `clap` dependency. The MCP server, the Python bindings and the fuzz targets
  depend on the library without default features and no longer compile clap.
  The Git commit of `--version` is embedded only in the small facade crate,
  so a new commit no longer rebuilds the whole library.
- Web application redesign. The page has an Input card (workflow choice,
  example picker, labelled input with a live summary of what was parsed) and a
  Tool card (tabs Properties, Decomposition, Recurrence, Transform, OEIS; the
  first tab was called Overview), with one primary button and the status line
  per panel. Results lead with a verdict and its evidence label; code, JSON and
  long sections are collapsed; property badges are spelled out ("real-rooted",
  "gamma-positive") instead of codes. Results from an older input are marked
  stale, and tools that do not read the input say so. Help paragraphs became
  (?) tips that work by hover, keyboard focus and tap. Routes take the form
  `#workflow/tab` (old hashes still work) and a bare URL opens the
  polynomial-sequence workflow. Screen readers: ARIA tabs, a main landmark,
  spoken names for badges and polynomials, labelled focusable scroll regions,
  and a status line that states the answer in words. One stylesheet with
  system fonts, a type and spacing scale and a matching dark scheme; no
  sideways scrolling at 375 px. KaTeX 0.16.9 is vendored in `web/vendor/` and
  Google Fonts are gone, so the page makes no third-party request on load.
  No computed result changes.
- Weekly discovery sweep: the new `discovery-sweep.yml` workflow runs the full
  proof-discovery fingerprint sweep over every catalog entry each Monday (and
  on demand), keeping the complete reports as an artifact when a fingerprint
  changes. Pull requests still run the 48-entry sample.
- Web application CI: the web job builds the bundle with a pinned
  `wasm-pack` (0.15.0), stages the complete static site with the new
  `web/stage-site.sh` (page, assets, WASM bundle and a `provenance.json` with
  the source commit, tool versions and file hashes), checks it with
  `web/tests/site-bundle.test.cjs`, and runs the Chromium smoke test
  `web/tests/recurrence_browser.cjs` against it on every push and pull
  request. Release tags and manual runs upload the site as `polytool-web-site`
  (replacing the bare `polytool-web-pkg` bundle).
- CLI internals: every command handler reads its options through one typed
  accessor (`cli::arguments::Arguments`: last occurrence wins, repeats
  accumulate) instead of walking the argument list; the recurrence-search
  options, A-number lists, `--weights` and benchmark formats each have one
  reader. Invocations and output are unchanged.
- Robustness close-out (issue #116): `BrentiError` is renamed
  `BrentiCertificateError` (the old name stays as a deprecated alias), next to
  `BrentiRecognitionError`. Every public `exact-real-roots` entry point is tested
  on zero, all-zero and nonzero-constant inputs and on zero queries. The
  recorded discovery fingerprints of A008518, A181327, A245964 and A361357 are
  re-blessed: since the explained-failures change their reports list the
  rejected `hadamard_factor` attempt under `failed_routes` ("supplied input row
  k disagrees with the row generated by its recurrence"); verdicts are
  unchanged.
- One implementation per polynomial primitive (finishes issue #115): the
  remaining private helpers route to `vec_poly`, `Polynomial<Q>` and
  `exact-algebra`. Weak interlacing divides out the common factor with the
  modular integer gcd (no rational round trip); recurrence fitting uses
  `exact_algebra::rational_reconstruction`; `exact-stability` uses the modular
  integer gcd instead of a primitive remainder sequence. New
  `vec_poly::primitive_integer_part`. Outputs are unchanged (every discovery
  report of the catalog sweep and every `bench kernels --quick` digest is
  byte-identical).
- CI: pushes and pull requests run only the checks and tests. The release
  artifacts (Python wheels for every operating system, the sdist, the MCP
  release binary and the uploaded wasm bundle) are built only for release
  tags (`v*`, `python-v*`) and manual runs.
- Explained failures: computations that could not run no longer pass as
  answers. `refine_root` and `propose_roots_f64` return a typed
  `RootRefinementFailure` / `RootProposalFailure`; the Hessenberg limit screen
  (schema `polytool.hessenberg-limit-screen.v2`, v1 reports still replay) says
  `no_witness_found` with the proposer and refinement failures instead of
  `passes` when no witness could be computed. A renewal theorem's boundary check
  that cannot generate its rows is `not_computed` with the reason (it used to
  compare an empty boundary), and recurrence theorem reports carry
  `product_classification_error` when the product classification fails. Cyclic
  sieving sequences list `rejected_orders` with reasons (CLI, MCP); structural
  closure searches record `failed_routes`; `bkw-scout` reports on stderr how many
  points failed and the first error; compact effective BKW names the failed
  quadratic-pair route; unassessed representation items say why in their note;
  an implicit upgrade without an assessment gives the reason; skipped fitted
  representations are budget events. The derivative interlacing check of
  `is_real_rooted` and the Tarski sign counts now treat a violated invariant as
  a bug (panic) instead of answering `false` or `0`. MCP: `check_tnn_network`
  adds `certificate_failure`, the Brenti and PF recognizers give a failed
  certificate re-check as `reason`, and an invalid report-store environment is
  reported on stderr by `PolynomialToolsServer::new`.
- Typed CLI option values (issue #41): every numeric option carries a value
  kind in the command specification (`natural`, `positive`, `integer` or
  `real`, listed as `value_kind` in `help --json`), and the parser checks it
  before the command runs. 111 options now reject a malformed or out-of-range
  number with the same message, exit status 2 and help pointer (before, the
  wording varied by command, and some commands read their input before
  rejecting an option value). A test checks every typed option.
- Fuzz targets for the text parsers (issue #116): `polynomial_text`
  (`parse_polynomial*`, with a list round trip and `i64`/`BigInt` agreement),
  `stability_text` (`stability::parse`), `recurrence_json`
  (`polytool.recurrence.v1` decoding and the first rows) and `bkw_symbol` (symbol
  parsing and Durand--Kerner at arbitrary points: finite roots or an error). The
  weekly `fuzz` workflow runs all seven targets. Local runs of three to four
  minutes each (0.5M to 59M inputs) found no crash in the library.
- Spelled-out JSON keys for the recurrence search options (issue #41): the
  serialized `AdaptiveSearchOptions` (the `search` field of representation
  menus, the `search_options` provenance of catalog entries) and
  `TransformSearchBounds` (`recurrence transform` requests and reports) use the
  CLI's words, `max_recurrence_length`, `max_variable_degree`,
  `max_index_degree`, `max_derivative_order`, the inhomogeneous and denominator
  degrees, `min_equation_margin`, `no_held_out_rows` and `max_laurent_power`.
  The change is additive during the transition: output carries the new key and
  the old abbreviated key side by side, input accepts either (both present must
  agree), and the frozen-output test records the new keys as additive. The
  bundled catalog's provenance records carry both spellings. The key names of the
  `polytool.recurrence.v1` record itself (`search.options.rec_len`, ...) are
  unchanged.
- MCP/CLI naming parity (issue #41): a test checks every MCP tool with a CLI
  twin against the CLI specification (the `help --json` snapshot): no input
  field may use a deprecated spelling of the twin's flags, and every field is a
  flag of the twin, a request-body field or a recorded MCP-only field with its
  reason. Three MCP fields now use the CLI's words, the old names stay accepted:
  `bkw_certify` `max_row_index` and `radius` (were `maximum_row_index`,
  `circle_radius`), the lace option `block_columns` (was `block_cols`) and the
  family-check option `require_weak_interlacing` (was
  `require_consecutive_weak_interlacing`).
- `recurrence` is a command tree (issue #41, phase 4): `recurrence find`,
  `generate`, `prove`, `theorems`, `transform`, `implicit`,
  `search-representations`, `veronese-lifts`, `degree`, `spaces` and
  `verify-spaces`. `recurrence [OPTIONS]` without a subcommand is still the
  search, and `recurrence --space` / `--verify-space` still select the space
  modes. The top-level `recurrence-*` commands keep working with a deprecation
  warning (silenced by `POLYTOOL_DEPRECATION_WARNINGS=0`) and are left out of the
  overview, `help --json` and completion; `help compatibility` lists them.
  Deprecated command names now warn with "`polytool OLD` is deprecated; use
  `polytool NEW`".
- Polynomial products and thread pools (issue #115, step 4):
  - The fast exact products (word accumulation, Kronecker substitution, one
    common denominator) moved from polytool into
    `exact_algebra::polynomial_product::{integer_polynomial_product,
    rational_polynomial_product}`; `vec_poly::mul` is unchanged, and the
    schoolbook products of `exact-real-roots` and `ore-algebra` now use them.
  - `exact-real-roots` drops its private rayon pool, its `parallel` module and
    its own `ThreadCountError`: the multimodular Sturm--Habicht count runs on
    the shared pool of `exact_algebra::parallel` through the new
    `ordered_map_with_state`. `polytool::parallel` is now a plain re-export of
    that facade, and one `set_thread_count` or `POLYTOOL_THREADS` controls
    every region. Breaking: `exact_real_roots::parallel` is gone; use
    `exact_algebra::parallel` (or `polytool::parallel`). Results are unchanged.
- Square-free parts (issue #115, step 3): `exact-real-roots` now depends on
  `exact-algebra`, and its square-free part (used by root isolation, the
  Uspensky route and the PRS Sturm chains) takes the gcd with the derivative by
  the modular integer gcd instead of a primitive pseudo-remainder sequence;
  content, primitive parts and exact quotients come from
  `exact_algebra::integer_polynomial` as well. Measured on the square-free
  part alone: degree 40 with large coefficients 210 ms -> 0.05 ms,
  `prod_{i<=60} (x + i)` 2.9 ms -> 0.07 ms, `prod_{i<=25} (x - i)^2`
  1.07 ms -> 0.15 ms. Results are unchanged.
- `sturm::SturmChain` (BKW certificates, index sign decisions, the Sturm
  fallback routes) is the primitive integer Sturm chain of `exact-real-roots`
  (new public `exact_real_roots::primitive_sturm_chain_bigint_coeffs`) instead
  of a Euclidean chain over `Q` that was then cleared of denominators; the
  chain polynomials are positive multiples of the old ones up to one global
  sign, so counts and isolating intervals are unchanged. Chain construction:
  Eulerian `A_12` 397 us -> 30 us, `prod_{i<=30} (x + i)` 448 us -> 114 us, a
  degree-30 polynomial with two real roots 4.2 ms -> 0.17 ms.
- Factorials (issue #115): `exact_algebra::factorial::{factorial_bigint,
  falling_factorial_bigint, multinomial_bigint}` behind the `numeric`
  functions of the same names. Factors are packed into words and multiplied in
  a balanced product tree; falling factorials of a positive machine-word range
  use the same route. Results are unchanged.
- Binomials (issue #115, step 2): one exact kernel,
  `exact_algebra::binomial::{binomial_bigint, binomial_row_bigint,
  binomial_u128}`, behind `numeric::binomial_bigint`, the new
  `numeric::binomial_row_bigint` and `numeric::binomial_bigrational`, and the
  binomials of `ore-algebra` and the recurrence module. Values run in machine
  words while they fit and then with single-word big-integer steps; large
  values (`min(k, n-k) >= 32` with `n` small against `k^2`) are multiplied
  from their prime factorization in a balanced product tree. Measured against
  the previous multiplicative loop: all `C(n, k)` with `n <= 40` 7.7x faster,
  `n <= 200` 4.8x, `C(2000, 1000)` 29x, `C(20000, 10000)` 160x; a whole row of
  `n = 1000` through `binomial_row_bigint` 260x faster than separate calls.
  Callers that built rows term by term (Bernstein bases, Jensen polynomials,
  Pólya--Schur symbols, binomial transports) use the row function.
- More private copies removed (issue #115, step 2): the remaining local
  trims, products, Horner evaluations and the integer derivative call
  `vec_poly`; the invariant-module gcd uses
  `exact_algebra::integer_polynomial::gcd` instead of its own modular test and
  pseudo-remainder sequence; `ore-algebra`'s kernel uses
  `exact_algebra::rational_reconstruction`. Results are unchanged.
- `bkw-scout`, `BkwSymbol::roots_at` and `dominant_tie_at` (issue #43): the
  Durand--Kerner start circle uses Fujiwara's root bound
  `2 max_k |a_{n-k}|^(1/k)` instead of the Cauchy bound `1 + max_k |a_k|`,
  whose powers overflowed for large lower coefficients, and a nonfinite
  coefficient, update, root or residual is now `BkwError::RootFinderFailure`
  instead of a "converged" result with NaN roots (`f64::max` ignores NaN). The
  degree-47 symbol of the issue now converges in 48 sweeps to the moduli
  `numpy.roots` gives. New `Complex64::is_finite`.
- Consolidation of private polynomial primitives (issue #115, first step): the
  binomials in `complex_roots`, `factorization::bivariate`,
  `recurrence::lift::normalized_equality` and `basis_map::riordan` use
  `numeric::binomial_bigint` (the `riordan` copy multiplied in unchecked
  `u128`); the factorization helpers over `Q` (`add_q`, `mul_q`, `div_rem_q`,
  `monic_q`, `evaluate_q`, ...) are shims over `vec_poly` and `Polynomial<Q>`,
  so their products use the fast rational kernels instead of a schoolbook loop;
  exact division in the weak-interlacing check goes through
  `Polynomial::div_rem`; the private `usize` gcds use `num_integer`. New
  `vec_poly::trim_in_place`, the in-place form of `vec_poly::trim`. Results are
  unchanged.
- Exact solvers (issue #113): a consistent system with free columns modulo a
  prime now goes straight to the fraction-free elimination; the multimodular
  route could only certify its pivot profile through the whole kernel basis,
  which the solvers do not return. Rational reconstruction in the multimodular
  route is attempted on a geometric schedule of prime counts instead of after
  every prime. Results are unchanged. `recurrence` on the Gaussian binomials at
  `q = 5` (A022169, rows 0 to 50): 9.2 s -> 1.2 s with the default budget and
  identical output to the release before the multimodular route at
  `--max-work 10^12` (505 s, against 810 s for that release on the same
  machine); the fixture sweep is unchanged (19.9 s against 20.6 s, within
  noise).
- Fuzz targets for the exact decoders (issue #103): `fuzz/` (its own Cargo
  workspace, not in the published package) has cargo-fuzz targets for the
  text and byte codecs, single CBOR values and row streams; a weekly
  `fuzz.yml` workflow runs each for five minutes, and the companions CI job
  checks that they compile. Two-minute local runs (2.7M, 20M and 10M inputs)
  found nothing.
- `complex_roots::refine_root` (Newton refinement behind BKW endpoint
  certificates) works on integer mantissas at the common `2^-precision` scale
  instead of reduced dyadic rationals; every operation rounds exactly as
  before (nearest, ties away from zero), so the refined roots are identical
  (differential test against the previous implementation). `bkw certify
  --max-row-index 8` on the quartic real-limit recurrence of the BKW region
  tests: 18 s -> 0.08 s.
- Faster hexadecimal integer codec (`exact_encoding::format_integer` and
  `parse_integer` with `IntegerEncoding::Hex`, used by `--integer-encoding
  hex`): digits are packed through bytes instead of `num-bigint`'s radix-16
  conversion, with a table-driven validator; output and accepted inputs are
  unchanged. At 10^6 bits formatting takes 195 instead of 674 us and parsing
  167 instead of 885 us.
- `bench kernels`: new kernels `integer_format` and `integer_parse` time the
  decimal, hexadecimal and byte codecs of `exact_encoding` from 10^3 to 10^6
  bits (issue #96); `scripts/flint-kernel-oracle.py` computes them too.
- Real-root counting (issue #111): the multimodular Sturm--Habicht count uses
  a third subresultant bound, `|a|^(2k-1) C(n, k) (2R)^(k(k-1))` from the
  pairwise root differences, which is close to the true size for widely
  spaced roots (about half the primes before); the pseudo-remainder probe
  costs products and divisions after `num-bigint`'s algorithms on the
  significant words, predicts the remaining work from the observed
  coefficient growth and treats spent work as sunk; and the exact divisions
  of the subresultant scaling strip powers of two by shifts. On the timing
  grid in `exact-real-roots` the routed count is 2.2x faster in total
  (4.57 s -> 2.03 s; widely spaced roots up to 5x, products of linear factors
  up to 3x). Above 0.05 ms only one near tie between the two routes
  (distinct roots, degree 50, 3.4 ms) is more than 10% slower than the
  pseudo-remainder sequence alone (12%). Counts are unchanged.
- SHA-256 now uses the `sha2` crate (hardware SHA instructions where
  available): `digest::sha256_hex` and the incremental `digest::Sha256` keep
  their API and results, about 7x faster (298 -> 2,085 MB/s on the reference
  machine). This speeds up exact-binary container trailers and
  content-addressed report ids. New dependency: `sha2` 0.10 (MIT/Apache).
- Opt-in hexadecimal integers in CLI JSON (issue #98): the global
  `--integer-encoding decimal|hex` (default `decimal`, output unchanged).
  With `hex`, exact integers in JSON output are canonical hex (`0x1f`,
  `-0xff`, rationals `0x1/0x2`) and every `schema` identifier gains `+hex`
  (for example `polytool.oeis-rows.v1+hex`); display text such as
  `polynomial` stays decimal. Hex input is accepted in coefficient lists and
  in `root-enclosures` JSON under the same flag, never in polynomial
  expressions; non-canonical hex is rejected. Commands that write JSON by
  other routes (listed in `doc/cli.md`) do not yet honour the flag.
- In-process paths (issue #101). New `rows_document` module: streaming
  writers `write_oeis_rows_document` and `write_recurrence_rows_document` of
  the `polytool.oeis-rows.v1` and `polytool.recurrence-rows.v1` documents as
  JSON or exact binary containers (`RowsDocumentFormat`), byte-identical to
  `oeis generate` / `recurrence-generate --format json|cbor`, which now call
  them; `oeis_rows_document_fields` and `recurrence_rows_document_fields`.
  New `row_checks` module: `polynomial_property_verdicts_bigint_coeffs` and
  `_rows`, `real_rootedness_of_bigint_rows`,
  `check_interlacing_pair_bigint_coeffs`, `InterlacingStatus`,
  `check_consecutive_interlacing_bigint_rows`,
  `interlacing_profile_bigint_rows` and `strip_trailing_zeros_bigint`, the
  shared cores of `properties`, `interlacing` and `interlacing-profile` and of
  the MCP property and interlacing tools (batches use `parallel::ordered_map`;
  outputs unchanged). `OeisSequenceDefinition::recurrence_json` gives the
  catalog record that MCP proof discovery uses. `doc/library.md` has a new
  section "Using polytool from another Rust tool".
- MCP: a byte-bounded in-memory cache from `report_id` to the typed report a
  computation stored (`--report-cache-max-bytes`,
  `POLYTOOL_MCP_REPORT_CACHE_MAX_BYTES`, default 64 MiB, 0 disables;
  `ReportStoreConfig::cache_max_bytes`). Chained `verify_recurrence_proofs`
  and `read_report` calls reuse it; a miss reads the stored JSON with the hash
  check. Tool outputs are identical with the cache disabled, enabled and
  evicted.
- Exact data exchange (issues #97, #99, #100). New `exact_encoding` module:
  canonical decimal and hexadecimal (`-0x1f`, lowercase, mandatory prefix, no
  leading zeros) text for integers and rationals (`numerator/denominator`,
  lowest terms) and sign-magnitude bytes in either byte order, with strict
  parsers, typed `ExactEncodingError`s and a `max_bits` limit checked before
  conversion. New `exact_binary` module: `ExactValue` trees (integers of any
  size, text, booleans, null, arrays, maps; rationals as `[numerator,
  denominator]`, polynomials as coefficient arrays) in a strict deterministic
  CBOR subset (shortest heads, bignum tags 2/3 only above 64 bits, sorted
  unique text keys, no floats or other tags), with `ExactBinaryLimits` on
  depth, integer bits and item size; containers as CBOR sequences of a header
  (format `polytool.exact-binary` version 1, schema, producer, value kind,
  metadata), records and a trailer with the record count and the SHA-256 of
  the preceding bytes (`ExactBinaryWriter`, `ExactBinaryReader`; truncation is
  `MissingTrailer`); streaming rows (`write_rows`, `ExactRowReader`, as
  containers or JSON lines); and JSON mirrors (`json_document_to_exact_binary`,
  `write_exact_binary_as_json`, `write_json_rows_document`) for
  `polytool.oeis-rows.v1`, `polytool.recurrence-rows.v1` (the identifier of
  the existing `recurrence-generate --format json` document) and generic
  float-free reports. `digest::Sha256` hashes incrementally. Format
  specification with a worked hex dump in `doc/binary-format.md`.
- CLI: `oeis generate --format cbor` and `recurrence-generate --format cbor`
  write exact binary containers; the new `polytool convert` converts JSON
  documents to containers and back (JSON → CBOR → JSON is byte-identical for
  documents with sorted keys, including every rows document). `oeis generate`
  (all formats but `bfile`) and `recurrence-generate` (`text`, `json`, `cbor`)
  now write each row as it is generated through one buffered stdout, with the
  same bytes as before; a closed pipe exits with status 141, and a row that
  fails to generate now leaves the earlier rows on stdout before status 2
  (previously nothing was printed).
- Per-prime parallelism of the multimodular routes whose prime count is fixed in advance
  (issue #92): the images modulo the primes of `modular_determinant_bigint`,
  `modular_leading_principal_minors_bigint` and of the Sturm--Habicht real-root count are
  computed with `ordered_map` (determinants) or a private ordered map (real-root count) and
  combined by the unchanged in-order CRT/Garner fold, so results are identical for every
  thread count. The determinants compute the provable lower bound of primes in one window,
  then one prime at a time; the real-root count chooses its primes up front. New optional
  feature `parallel` (and `test-hooks`) of `exact-real-roots`, off by default and enabled
  by polytool's `parallel`; it has its own lazily built rayon pool (never nested inside the
  facade's pool) and `exact_real_roots::parallel::{set_thread_count, thread_count}`.
  `polytool::parallel` is now a module re-exporting the facade whose `set_thread_count`
  also configures that pool; `POLYTOOL_THREADS` is read by both. The determinism gate
  covers determinants (n = 20..80), leading minors and root counts (degree 16..200).
- `--jobs` for the benchmark harnesses and catalog sweeps (issue #93) and thread control
  in the adapters (issue #94). `bench recurrence-fixtures` and `bench real-rootedness`
  take `--jobs N` and `--concurrent-timing` like `bench kernels` (shared in
  `bench_jobs.rs`): independent fixtures or checks run through `ordered_map`, output
  order, recurrences, counters and verdicts are those of `--jobs 1`, a timing run
  refuses `--jobs` above 1 without `--concurrent-timing`, `--jobs` must agree with an
  explicit `--threads`, and `--parallelism-profile` needs `--jobs 1`. `--jobs` is the
  outer level: it sizes the one pool, and the candidate search inside a fixture shares
  it, so a run never uses more than N threads. JSON schemas bump to
  `polytool.bench.recurrence-fixtures.v2` and `polytool.bench.real-rootedness.v2`, which
  add `jobs` and `threads` (version 1 files read as one job on one thread);
  `bench compare` and `real-rootedness --baseline` refuse runs whose `jobs` or `threads`
  differ. The `full-tests` catalog sweeps (`src/oeis/tests.rs`, the discovery
  fingerprint sweep) run their entries through the facade and compare in catalog order;
  set `POLYTOOL_THREADS`. Measured wall times (release, 16 cores, shared machine, best
  of runs): `bench recurrence-fixtures` 15.6 s at `--jobs 1`, 5.2 s at 4, 3.1 s at 8
  (bounded by the longest fixture, A176204; `--threads 4`/`8` with `--jobs 1` gives
  5.2 s/3.2 s through the inner search); the discovery fingerprint sweep over the whole
  catalog 47.1 s at one thread, 12.2 s at 4, 7.1 s at 8 (identical fingerprints); the
  catalog unit sweeps are already below 0.2 s. MCP server: `--threads N|auto` and
  `POLYTOOL_MCP_THREADS` at start; `find_recurrence`, `find_recurrence_representations`
  and `discover_recurrence_proofs` accept `parallel: false`, which can only lower a
  request to one thread; `tool_help {"tool":"parallelism"}` and `mcp/README.md` state
  that results never depend on either. Python: `polytool.set_thread_count` and
  `polytool.thread_count`, with the fork caveat in `doc/python.md`. Web:
  `web/tests/no-thread-dependencies.test.cjs` asserts that the wasm32 dependency tree
  (and a built module) has no rayon. The determinism gate covers `--jobs` of both
  harnesses, TSV and JSON, and the compare refusal.
- Ordered speculative candidate evaluation (issue #91): with more than one thread
  (`--threads N`, `POLYTOOL_THREADS`, `set_thread_count`) the adaptive recurrence search
  (all three passes) and the representation search evaluate candidates in windows of four
  per thread through `ordered_first_success`/`ordered_map`, each on a private work meter
  limited to the budget left when its window starts, and commit them in candidate order
  (candidate limit, work added to the search's meter, counters merged). A candidate whose
  work does not fit is replayed on the search's meter, reproducing the one-thread
  exhaustion point; later candidates of a window stop once an earlier one is known to end
  the search. Outcomes, recurrences, counters, `candidates_tried` and `work_units` are
  identical for every thread count and schedule; the `*_ms` timings count committed
  candidates only. One thread, verbose searches and candidate profiling keep the
  sequential loop. New `exact_algebra::parallel::region_thread_count()`. The determinism
  gate adds work ladders around candidate boundaries, candidate limits, the escalation and
  left-hand passes, a failing search and the representation search. Measured on
  `bench recurrence-fixtures` (release): the suite takes 14.9 s at one thread (unchanged)
  and 4.9 / 3.0 / 2.3 s at 4 / 8 / 16 threads; A176204 alone 13.5 s and 4.4 / 2.6 / 1.9 s.
- Deterministic parallelism facade (issues #89, #90): `polytool::parallel` (from
  `exact_algebra::parallel`) with `ordered_map` (results in input order) and
  `ordered_first_success` (speculative windows, cancellation watermark, records up to
  the first success in input order; the first panic in input order propagates), a
  work-estimate threshold for inline execution (200 µs), one dedicated lazily built
  rayon pool (never the global pool), `set_thread_count`/`thread_count`, scoped
  `sequential(...)`, `POLYTOOL_THREADS=N|auto` and the global CLI option
  `--threads N|auto` (before or after the command; listed under `global_flags` in
  `help --json`). The runtime default stays one thread, so results, output and
  timings are unchanged; no library algorithm is parallel yet. New cargo feature
  `parallel` (default in polytool, off in exact-algebra; the web crate builds without
  it, and wasm32 is always sequential); new optional dependency rayon 1.12. Engaged
  thread-local arithmetic test hooks force regions inline. `exact-algebra`'s
  `test-hooks` adds `parallel::test_hooks` (scoped thread counts, seeded stress
  schedule). The determinism gate (`tests/integration/parallel_determinism.rs`)
  compares outputs at 1, 2 and 8 threads, also under stress, for fixture searches, a
  work-budget ladder, `bench kernels` and recurrence-fixture runs.
- `bench kernels --jobs N` computes N cases at a time (issue #93, first use of the
  facade); output order, results and digests are those of `--jobs 1`. Timing runs
  refuse `--jobs` above 1 unless `--concurrent-timing` is given. The JSON output gains
  `jobs` and `threads` (additive; schema stays `polytool.bench.kernels.v1`). Help
  pages show the new global option; the usage line of commands without options now
  reads `[OPTIONS]`.
- Parallelism measurement (issue #88): `bench recurrence-fixtures --parallelism-profile`
  adds per-run candidate time shares and multimodular reduction statistics (calls, primes
  per call, elimination versus reconstruct-and-verify) to the JSON output, through opt-in
  thread-local recorders (`set_candidate_profiling`, `exact_algebra::set_reduction_profiling`);
  results, counters and output without the flag are unchanged.
- Fast rational normalization, phase 2 (issue #79): `exact_algebra::rational` adds
  `divide_big_rationals`, `reduced_big_rational` (the value and form of
  `BigRational::new`), `lcm_bigint`, `least_common_denominator` and
  `clear_big_rational_denominators_with_scale`, all with the word-size and Lehmer gcds of
  `gcd_bigint`. Denominator clearing (`vec_poly::clear_denominators*`,
  `denominators::clear_row_denominators`, `integer_polynomial`), multimodular rational
  reconstruction and its kernel checks, rational reconstruction, the fraction-free
  elimination scales and the remaining `BigRational` operators in hot loops (rational
  polynomial helpers of `recurrence::base`, `factorization`, `ore-algebra`'s univariate
  kernels, leading-coefficient certificates, vector-map fitting, basis maps, Hadamard
  factors, matrix orbits, effective BKW, `integer_range_sign`, Lagrange interpolation)
  use these kernels. Some loops now avoid per-operation normalization:
  `BivarPoly::shift_index` shifts integer numerators over one denominator, rising
  factorials take one reduction, Sturm chains evaluate signs on integer multiples
  homogeneously, the simplest rational in an enclosure is rebuilt from its continued
  fraction, and the Newton screen of structural closures compares cross products. The
  modular polynomial gcd takes its primes from the cached prime stream of the multimodular
  elimination instead of re-testing primality on every call. Public signatures and
  outputs are unchanged; the previous code is kept as test oracles with seeded
  differential tests. Release, `recurrence-prove`: A108263 1.01 s -> 0.65 s, A039692
  0.55 s -> 0.34 s, A060923 0.42 s -> 0.28 s, A101842 0.33 s -> 0.22 s, A184366
  7.0 s -> 2.2 s; a 150-entry catalog sample 17.4 s -> 14.5 s with identical output;
  num-bigint gcd 0.4-1.8% of instructions (was 20-29%), all gcds 2-10%.
- Modular leading principal minors (issue #110): the Bareiss-mod-p update folds the
  division by the previous pivot into its two multipliers and uses the new
  `PrimeField64::mul_sub_mul` (a*b - c*d with one reduction), so each entry costs one
  Barrett reduction instead of three; identical minors (existing oracle tests, plus
  exhaustive and seeded differential tests of the primitive). Release `bench interlacing`
  on Eulerian, index 38: 72 ms -> 44 ms; index 58: 1.73 s -> 1.58 s.
- Faster big JSON output (issue #109): digit-only strings skip per-character escaping,
  `json_bigint_vec` and the polynomial display write straight into one buffer, and short
  integer coefficients parse through `i64`; byte-identical output. Release,
  `sequence hermite 600 --json` (52 MB) 0.376 s -> 0.292 s; `coefficient-tests --json` on
  400 Hermite rows 0.126 s -> 0.095 s. The remainder is num-bigint decimal conversion.
- Inline-small exact rationals (issue #79, phase 1): new
  `exact_algebra::rational::Rational`, a reduced fraction stored inline as
  `i64`/`u64` when it fits (24 bytes, no heap memory) and as a boxed
  `BigRational` otherwise, with canonical demotion (valid `Eq`/`Hash`/`Ord`),
  `i128`/`u128` word-size kernels with native binary gcds, overflow promotion
  instead of wrapping, exact `BigRational`/`BigInt` conversions and
  `Display`/`Debug`/`FromStr` identical to `BigRational`. `gcd_bigint` replaces
  num-bigint's binary gcd with word-size, mixed-size (reduce modulo the word
  operand) and Lehmer routes; `add_big_rationals`, `subtract_big_rationals` and
  `multiply_big_rationals` return `BigRational` results identical to the
  operators; `clear_denominators_with_scale` mirrors the `vec_poly` version.
  `Rational` implements `CoeffRing` and `FieldRing`, and the `CoeffRing` hooks of
  `Ratio<BigInt>` now use the word-size kernels. Internal adoption (public
  signatures unchanged, previous code kept as test oracles): annihilator-system
  pivot equations, hypergeometric row-relation fitting, rectangular vector-map
  evaluation and identity checks, integer sign tests for root multiplicities, and
  `gcd_bigint` in rational polynomial products, row content and catalog
  fingerprints. Outputs and discovery fingerprints are unchanged. Release,
  `recurrence-prove`: A108263 3.03 s -> 0.98 s, A039692 1.88 s -> 0.53 s,
  A060923 1.89 s -> 0.41 s, A101842 1.60 s -> 0.32 s; `bench recurrence-fixtures`
  unchanged (15.2 s).
- Multimodular Sturm--Habicht real-root counting (issue #87): from degree 16,
  `count_real_roots_prs_bigint_coeffs`, `squarefree_degree_bigint_coeffs`,
  `is_real_rooted_prs_bigint_coeffs` and the one-signed fast path read the
  distinct-root count off the signs of the principal subresultant coefficients
  of (P, P'), computed modulo word-size primes and reconstructed exactly by CRT
  up to the smaller of a Hadamard and a root-separation bound (only primes
  dividing lc(P) are skipped). The Collins--Brown PRS runs first while its
  extrapolated cost stays below the modular estimate, and remains the fallback
  and test oracle; positive-root counts keep the PRS. Identical counts on
  seeded differential tests. Release, distinct real-root count: dense degree
  100 with 64-bit coefficients 183 ms -> 6.7 ms, 256-bit 1.48 s -> 33 ms;
  Eulerian A_101 2.6 s -> 90 ms; `bench kernels` products of 100 linear
  factors (64-bit grid row) 0.78 s -> 0.10 s.
- `RealRootIsolation::refine` bisects with integer endpoints over a common power-of-two
  denominator and exact homogeneous integer Horner sign evaluation instead of
  `Ratio<BigInt>` midpoints (issue #107, part); identical enclosures. Release:
  `recurrence-prove` on A039692 4.07 s -> 2.80 s. The rational version remains as a test oracle.
- Integer row generation (issue #106): a recurrence step (`evaluate_next_rational`,
  `RecurrenceRowIterator`, `generate_rows_rational`) clears the coefficient
  denominators once, keeps rows as integer numerators over one denominator, sums
  the terms in the integers (fast products, terms sharing a row and derivative
  combined), divides by the left-hand factor with a fraction-free integer long
  division and reduces each output coefficient once; `exp-rows` insertion rows do
  the same with cleared block weights and incremental binomials. Rows, errors and
  certificates are unchanged (the rational code is the test oracle). Release:
  `oeis generate A008292 --count 400` 22.6 s -> 0.31 s, `exp-rows` (sizes 1,2 /
  tail 3, rows 0..=150) 3.4 s -> 16 ms, `recurrence-prove` on catalog entries
  23-43% less wall time.
- Add `exact_algebra::dense_modular::modular_determinant_bigint`, a multimodular
  determinant (pivoting elimination modulo primes just below 2^62, Hadamard-bounded
  CRT, exact by construction). `linalg::determinant` uses it from a measured size
  threshold on (n >= 20, or n >= 16 with entries of at most 32 bits); results are
  unchanged. `bareiss_determinant_bigint` uses it only after a pivot-free modular
  check certifies that no non-final pivot vanishes, so its `None` contract is kept.
- Division with remainder over Q (issue #78, part): `Polynomial::div_rem` for
  `BigRational` coefficients dispatches through the new provided method
  `FieldRing::polynomial_div_rem` to
  `exact_algebra::integer_polynomial::rational_division_with_remainder`
  (denominators cleared once, integer `pseudo_division`, one reduction per
  coefficient); long division stays available as `Polynomial::long_division`
  and is the test oracle. Identical results; release: degree 100 by 50 with
  256-bit coefficients 0.89 s -> 22 ms (19-40x).
- The exact solvers (`solve_linear_system_with_rank`, `solve_linear_system`,
  `solve_full_rank_square_linear_system`, `solve_integer_fit_system`) and
  `rational_kernel_with_certificate` first try an output-sensitive multimodular
  route (issue #74): elimination modulo word-size primes with rank-profile
  selection, CRT and rational reconstruction with early termination, and exact
  verification over Z of every kernel vector and solution (inconsistency by a
  verified left null vector or a certified profile). Nothing is decided by primes
  alone; the fraction-free elimination remains the fallback, kernels take the
  route only when their limits provably suffice, and results, budgets and errors
  are unchanged (differential tests; `ForcedFractionFreeRoute` test hook). The
  OEIS recurrence-fixture benchmark drops from 100 s to 17 s (A176204: 93 s to
  17 s) with identical recurrences.
- Add `bench kernels`: deterministic seeded micro-benchmarks of the exact arithmetic
  kernels (multiplication, division and gcd over Q, resultant, discriminant, real-root
  counting, determinants, minors over Z[t], rational kernels) with per-case result digests,
  `--emit-cases`/`--check-results` for cross-checking against external tools, and a
  documented neutral JSON case format.
- Add `exact_algebra::modular_arithmetic::PrimeField64`, a word-size prime-field
  context with precomputed Barrett constants (safe Rust, no `u128` division
  outside construction): reduction of `u64`/`u128`/`i64`/`BigInt`, `add`, `sub`,
  `neg`, `mul`, `pow`, `inverse` and a delayed-reduction `dot`. Dense and sparse
  modular elimination, the nonnegative matrix product and finite-field
  polynomial factorization use it internally; public signatures and results are
  unchanged.
- Bareiss elimination in `linalg::determinants` now updates the working copy in
  place (no `(i, j, value)` buffer, one `div_rem` per entry, no division at the
  first step); values and `None` conditions are unchanged. A Hadamard-bounded
  multimodular determinant remains a follow-up.
- New module `exact_algebra::integer_polynomial` (issue #71): content,
  primitive part, pseudo-remainder, exact division over Z, the subresultant
  resultant, and the gcd in `Z[x]` by the small-prime modular algorithm
  (word-size primes, CRT, acceptance only after exact division of both
  inputs) with the primitive remainder sequence as fallback and test oracle.
- New `exact_algebra::integer_polynomial::rational_gcd` (issue #73), the monic
  gcd over `Q[x]` via the modular integer gcd. `Polynomial::gcd` over
  `Ratio<BigInt>` (new provided hook `FieldRing::polynomial_gcd`; the Euclidean
  default stays available as `Polynomial::euclidean_gcd`), the Sturm, weak
  interlacing, factorization, Riordan-transport and Ore-algebra rational gcds
  now use it. Results and zero conventions are unchanged (differential tests
  against the previous Euclidean implementations).
- `resultant`, `resultant_bigint_coeffs`, `discriminant` and
  `discriminant_bigint_coeffs` use the subresultant algorithm (Collins,
  Brown--Traub) instead of a Bareiss determinant of the Sylvester matrix
  (issue #72). Results are identical (differential tests against the
  determinant on 3,000 resultant and 1,500 discriminant cases); measured
  release speed-ups 30-100x at degrees 25-100 (degree 100: 0.018 s instead of
  1.95 s). `sylvester_matrix` is unchanged.
- Faster exact polynomial products (issue #77): `vec_poly::mul` (and so
  `Polynomial` multiplication) dispatches through the new provided method
  `CoeffRing::polynomial_product`. `BigInt` coefficients use an
  allocation-free `i128` accumulator when every coefficient fits in `i64`
  and the products cannot overflow, and Kronecker substitution for longer
  factors; `BigRational` coefficients are put over one common denominator per
  factor, so each product coefficient is reduced once. Results are identical
  to the schoolbook product (differential tests); measured release speed-ups:
  about 5x for word-size integer products, 2-8x for long integer products,
  and 6-120x for rational products.
- Add `index_real_rootedness::decide_index_polynomial_real_rootedness`: an
  exact decision, for every integer index of a range, that a polynomial with
  index-dependent coefficients is real-rooted (optionally with every root
  `<= 0`), by Hermite's criterion on Newton power sums with replayable sign
  certificates (`IndexRealRootednessReport::verify`). Preserver-image
  multipliers `f(n, theta)` and `phi(n, D)` of degree `>= 3` with
  index-dependent coefficients now get this side condition instead of staying
  open, and implicit diagonal transports with an index-dependent product
  weight get the Pólya--Schur multiplier-sequence adapter applied at each `n`
  (issue #68). The iterated-preserver parent route shares this side
  condition, so it now also proves rules such as
  `P_(n+1) = (n + x)(n + 2x)(n + 3x) P_n` and, by the cascade policy,
  replaces the earlier product-recurrence proof there.
- Upgrade `exp-rows` rational-ODE substitution, powers `B^(2^k)` and nonnegative
  even-quartic substitution `a*B^2+c*B^4` to theorem-backed closure routes,
  with exact declarations and public permalinks pinned to RealRooted commit
  `b09ae7ff6`. Transfer directed weak interlacing only with the cited theorem
  and a suitable seed; retain paper evidence for paper-dependent premises.
  The separate full non-PF quartic substitution remains paper-only, without
  interlacing claims; general PF polynomial substitutions are covered above.
- Add a curated sequence-family catalog over the existing OEIS generators, with
  strict JSON sidecars, public commit-pinned Lean attestations, exact row replay
  and two conjectural complete-graph packing families.
- Add `families list|show|generate|export-oeis|validate` and corresponding MCP
  discovery/generation/export tools, conservative OEIS data blocks, bounded
  b-files and oeis-contributions TOML skeletons.
- Build a filterable family overview and per-family submission/proof pages in
  the documentation site, with exact rows generated by Polytool at build time.
- Add `power_series::{TruncatedSeries, SeriesExpression, SeriesExpressionLimits,
  SeriesError}` for exact rational truncated arithmetic, exp/log/inverse,
  composition, differentiation, polynomial truncation, and a bounded parser.
  `exp-rows` and MCP accept `series_expression` block specs and ordinary or
  exponential inline coefficient lists. Full symbolic identities recognize
  existing seed/substitution routes; optional `coefficient_signs` diagnostics
  distinguish structural nonnegativity, negative witnesses, and unknown signs.
  Generation and finite root checks continue to allow negative coefficients.
- Add exact exponential-family block-weight generators with dense streaming,
  sparse extraction and single-marked-size closed forms; CLI `exp-rows` and
  bounded MCP `generate_exponential_rows` expose in-process roots/interlacing,
  first-failure certificates and exact replay.
- Add symbolic nonnegative seed/ODE-substitution routes, paper divisibility
  obstruction filters (k=8 explicitly under review), explicitly unreviewed
  paper routes for general PF polynomial substitution,
  and exact per-rank
  multiplier-symbol and one-free-factor pencil evidence. Finite certificates
  make no all-rank claim. See [the guide](doc/cli-exp-rows.md).

### Removed

- Removed unused `ItemOutcome` accessors, `CharacteristicPolynomial::specialize_at_rational`
  (use `dominance::bivariate::specialize` with `t_coefficients()`) and
  `SparseIntegerPolynomial::rename_variables`. Rational representation tests,
  dominance and SMT compiler helpers, and the Ore pullback bounds conversion
  now use internal APIs.

Paths in this table are relative to the `polytool` crate.

| Removed name | Replacement |
| --- | --- |
| `sparse_modular_linear_system_consistent` | `is_sparse_modular_linear_system_consistent` |
| `BrentiError` | `BrentiCertificateError` |
| `cyclic_sieving_check_orbit_sizes` | `check_cyclic_sieving_orbit_sizes` (returns a typed error) |
| `check_lace_sequence_total_nonnegative_i64` | `check_lace_sequence_totally_nonnegative_by_minors_i64` (returns a typed error) |
| `is_lace_totally_nonnegative_i64` | `is_lace_totally_nonnegative_by_minors_i64` |
| `is_lace_sequence_totally_nonnegative_i64` | `is_lace_sequence_totally_nonnegative_by_minors_i64` |
| `check_lace_tnn_neville_i64` | `check_lace_totally_nonnegative_neville_i64` |
| `left_production::ProductionTnnFailure` | `left_production::ProductionTotallyNonnegativeFailure` |
| `left_production::check_production_tnn` | `left_production::check_production_totally_nonnegative` |
| `CanonicalTnnProof` | `CanonicalTotallyNonnegativeProof` |
| `check_lower_unitriangular_tnn` | `check_lower_unitriangular_totally_nonnegative` |
| `reconstruct_canonical_tnn_network` | `reconstruct_canonical_totally_nonnegative_network` |
| `build_tnn_certificate_from_monic_polynomials` | `build_totally_nonnegative_certificate_from_monic_polynomials` |
| `ChainPolynomialReport::is_tnn` | `ChainPolynomialReport::is_totally_nonnegative` |
| `SymmetricDecompositionAnalysisBigInt` | `SymmetricDecompositionAnalysis<BigInt>` |
| `is_tnn` | `is_totally_nonnegative_neville` |
| `ehrhart_to_hstar_with_denom` | `ehrhart_to_hstar_with_denominator` |
| `real_rootedness::isolate_real_roots_exact` | `real_rootedness::isolate_real_roots_rational_coeffs` |
| `recurrence::SharedDenominatorVectorRecurrenceOptions` | `recurrence::VectorRecurrenceDenominatorOptions` |
| `recurrence::VectorRecurrenceWithDenominator` | `recurrence::SharedDenominatorVectorRecurrence` |
| `recurrence::VectorRecurrenceWithDenominatorFit` | `recurrence::SharedDenominatorVectorRecurrenceFit` |
| `sequences::deco::polynomials_bigint` | `sequences::deco::deco_polynomials_bigint` |
| `sequences::deco::polynomials` | `sequences::deco::deco_polynomials` |
| `oeis::OeisRecurrencePresentation::displayed_recurrence` | No direct replacement. Use `oeis::OeisRecurrencePresentation::oeis_text` for rendered text. |
| `recurrence::LeadingCoefficientCertificate::degree_steps_from` | No direct replacement. Use `degree_at` and `sign_at` for individual indices. |

## 0.9.0 — 2026-11-24

First release after 0.7.0. The development version 0.8.0 was never tagged; its changes are listed here.

### Catalog

- Add `theorem_proved` real-rootedness attestations for A035469, A049029,
  A089503, A143494 and A143495, using all-index rook-board and Poisson-offset
  identifications with cited theorems. Audit strings record the identities,
  index shifts and theorem sources; these flags do not assert Lean proofs of
  the identifications. Structural regressions compare exact rows through degree
  40. Recurrences and row fingerprints are unchanged.
- `OeisRealRootednessStatus::TheoremProved` serializes as `theorem_proved`.
  Existing catalog records and status meanings remain supported; exhaustive
  Rust matches and strict older JSON readers need to accept the added value.

### Breaking changes

- `RealRootednessTheorem`, `VeroneseParentProofRoute` and `RouteCertificate`
  gained route/payload variants; `OeisCatalogError` gained row-length errors.
  These enums are now `#[non_exhaustive]`; downstream matches need a wildcard arm. This source change requires a new minor release before 1.0.
- `OeisSequenceDefinition::row_lengths` added a required field for Rust struct
  literals. Optional `audit` evidence is now exposed by catalog attestation
  structs; older JSON remains readable, but Rust literals need the field.
- Strict older report readers using `deny_unknown_fields` reject newer optional
  certificate fields (including lift interlacing transfers); update the reader
  or regenerate reports with a matching version.
- Effective-BKW certificates without `domination_cutoff` no longer replay;
  regenerate from the embedded request with current checks.
- The JSON h*-inequality family label `Hibi / tail-sum` is now
  `Stapledon / tail-sum`; Hibi's inequality has its own family entry.

- MCP `stability_univariate` caps degree at 32 and numerator/denominator bits
  at 256. Cooperative time checks run within a single item. Summary mode
  constructs no full JSON report and returns no stored report handle;
  request `detail:full` to store and retrieve evidence.

- MCP proof discovery now returns a compact library summary by default;
  `detail: "full"` restores the unchanged complete report. Configure a report
  directory to retain deterministic handles, inspect evidence with `read_report`
  and replay with `verify_recurrence_proofs {report_id}`. Discovery accepts
  `oeis_id` directly; exact BKW refutation remains opt-in with `refute: true`.
- MCP catalog listings are paged (50 entries by default) and support query,
  status, layout and field filters. Follow `next_offset` for later pages;
  `fields: ["*"]` returns all metadata fields.
- MCP `find_recurrence` and `get_oeis_sequence` omit generated code by default;
  `include_code: true` restores it. `get_oeis_sequence` always includes the
  complete `recurrence_json` record. CLI output and existing report schemas
  are unchanged.

### Review corrections

- Catalog attestations for the eleven additions record the later external build
  and standard-axiom audit. Optional evidence preserves older JSON records.
- Refinement replay checks stored transitions without fitting; degree conditions
  are explicit verdict obligations. Effective-BKW replay directly checks stored
  spectral/sign/finite data; endpoint phase, domination and Newton closure still
  regenerate current suppliers (see `doc/effective-bkw.md`).
- Citation snapshots are checked against an independent declaration inventory
  pinned to an upstream revision, with an offline gate. Catalog tests recompute
  recorded term digests and validation rows; discovery fixtures retain verdicts
  and proving routes beside report hashes.
- MCP limits and descriptions agree, the README covers all registered tools,
  and installed-build checks compare Polytool subtree commits. CLI-only effective
  BKW and stability replay scope is documented in the MCP reference.
- Compact pair certification separates chart, collision-phase and domination
  steps; rational and symbolic affine pencils share one discriminant formula.

### Added

- MCP initialization now provides a compact capability map covering every
  registered tool, with a regression against `tools/list`.
- MCP `--version` and `serverInfo.version` include the build commit.
  `mcp/check-installed.sh` compares an installed binary with the checkout
  and reports stale builds without installing anything. Source archives
  without Git metadata remain buildable (`git unknown`).
- Effective BKW proof discovery and exact replay: dominant-pair sign-grid
  certificates, Newton degree laws, leading-coefficient generating functions,
  prefix shifts, pointwise cofactor bounds, quartic rays and cubic triple edges.
- Seeded half-step window proofs and interlacing-refinement discovery with
  exact intertwining, preservation pencils, sharp scale intervals and replay.
- Exact circular-region stability CLI/MCP tools and replayable Gaussian-rational
  certificates; the `exact-stability` crate shares exact-algebra kernels.
- Padded OEIS rows for A266178/A266298 and nine validated stretch families,
  bringing the bundled catalog to 930 entries.

- Seeded half-step lag theorem recognition and replay (`half_step_lag`), including
  the associated Bell rows A059022/A059023 and the lag-two specializations.
- Exact interlacing refinement discovery, supplied-coordinate checks, bounded
  polynomial/Weyl synthesis, uniform affine pencils, sharp scale intervals,
  rejection witnesses and replay. CLI `interlacing-refine`, MCP
  `discover_interlacing_refinements`; see `doc/interlacing-refinements.md`.

- Nine stretch OEIS families: A056940, A140982, A142470, A155497, A155516,
  A155537, A202750, A278880 and A370232. Their supplied recurrences match
  every available local OEIS term and have exact all-index definition
  bridges with externally build- and axiom-audited Lean attestations. The catalog now
  has 930 entries; the additions notes distinguish the 19 non-D-finite
  families and the remaining implicit-only A175124 relation.

- Effective BKW: exact pointwise quadratic-cofactor bounds with independent domination
  cutoffs, fractional quartic Newton rays and generic cubic triple edges;
  degree-zero rows require no phase samples. Exact binomial-face obstructions
  at infinity and zero diagnose impossible global domination. Compact uniform
  bounds remain available as a fallback.

- Effective-BKW Newton degree laws and rational leading-coefficient GFs,
  residue-class phase/exterior closure, fractional quadratic/cubic ray limits,
  replay-bound finite prefix shifts, and automatic compact pair construction
  through order eight using exact factorization and pair-product subresultants.
  New optional certificate fields preserve decoding of earlier v1 reports.

- Exact `bkw::effective` certificates and `polytool bkw effective`: rational
  generating functions, no-remainder quadratic pairs, cubic single remainders
  on negative rays (including a checked edge at infinity), compact quartic
  bounds with an exact rational-grid search, and supplied polynomial pair
  factorizations through order eight.
  Replay checks resultants, Sturm counts, off-branch boxes, phase limits,
  degree/exterior signs and every row below the cutoff. The `effective_bkw`
  theorem route participates in recurrence proof discovery and replay;
  certified open root rays also feed the existing parent-prover cascade.

- `polytool stability` and MCP `stability_univariate`: shared exact Gaussian
  parsing, circular-region counts, compact summaries, canonical replayable
  `polytool.stability.v1` reports, certificate files and `stability verify`.
  CLI degree/part-bit caps are 2000/1000000; MCP caps are 32/256.
  MCP returns stored report handles for `detail:full` when configured; it opts into
  certificates, and `tool_help` documents syntax, conventions and limits.

- New crate `exact-stability` and the `polytool::stability` facade: exact
  Gaussian-rational univariate root counts in half-planes, disks, exteriors and
  Möbius images. Reports distinguish roots inside, on and outside the region,
  with multiplicities, under explicit avoidance or all-inside conventions.
  `exact-algebra` gains exact symmetric inertia with pivoted block LDLᵀ
  certificates. The existing Hurwitz and real-rootedness APIs are unchanged.
- `RecurrenceProofDiscoveryReport::summary()` and the
  `polytool.recurrence-proof-summary.v1` view preserve proof status, route,
  first index, zero residue classes and conditional-attestation scope.
- Shared `digest::sha256_hex` for provenance and content-addressed reports.

- Extend `parity_product` with independent products for the two parity
  sections when the shared-factor Casoratian identity fails. Exact divisor
  allocations, rational relative seed scalars, stride-two and symmetric-square
  identities, and four existing factor proofs give replayable all-index
  real-rootedness certificates. The additive `independent_sections` payload
  records both identities. Independent sections make no consecutive
  interlacing or simplicity claim; shared-factor output is unchanged. Fully
  scalar rules with scalar seeds remain with the existing routes.
- Preserver-image, Hadamard-factor, basis-map, family-product, catalog and structural-closure lifts keep
  consecutive interlacing when the matching theorem's hypotheses hold for every index (fixed preservers,
  positive multiplier sequences, cross-rank and shifted-binomial diagonal operators, PF Hadamard pairs,
  scaled reverse-Hermite); justifications carry an optional `transfer` record and replay checks it.
- `recurrence-prove` route `matrix_orbit` and command `polytool matrix-orbit`: rows that are projections of a
  constant transfer-matrix orbit are real-rooted when the matrix maps interlacing sequences with nonnegative
  coefficients to such sequences (Brändén, *Unimodality, log-concavity, real-rootedness and beyond*,
  Thm 8.5), decided exactly for affine entries; automatic state realization (companion, threshold and
  separated-characteristic shapes, orderings, small triangular bases); certificate `certificate.matrix_orbit`
  with replay; MCP tool `matrix_orbit`. Claims real-rootedness of the projected rows only.
- `exact-algebra::groebner`: budgeted reduced lex bases (`reduced_lexicographic_groebner_basis_with_budget`,
  `GroebnerBudget`, `GroebnerError`), now used by the symmetric-companion lift, and certified modular bases
  (`certified_modular_groebner_basis`, `check_rational_groebner_basis`): two agreeing primes, CRT and rational
  reconstruction, an unused verification prime, and exact S-pair and ideal-containment checks.
- `exact-algebra::groebner`: a generic commutative Gröbner engine (monomial orders, scalar/cached/matrix
  division, Buchberger with product and chain criteria, reduced bases, statistics) over exact fields.
- `exact-algebra::nonnegative_matrix_product`: exact integer matrix products by division-free modular
  arithmetic, reconstruction from proved inclusive column bounds, and verification with an unused prime.
- `exact-algebra`: sparse prime-field elimination (moved from `polytool::linalg`, paths unchanged),
  `dense_modular::reduced_row_echelon_modulo_prime`, `linear_systems::invert_rational_matrix` and
  `multimodular::ProfiledChineseRemainder`; recurrence fitting, finite-field factorization and the
  Ore kernel share its residues, primality checks, row reduction and CRT.
  No CLI, JSON, catalog or certificate changes.
- `sequences::literature`: the big-descent polynomials of 132- and 321-avoiding
  permutations (arXiv:2408.15111) with their order-five holonomic recurrences.
- `recurrence-prove` can certify stationary cubic families by the new
  `parity_product` route: exact characteristic factorization, bounded gcd
  divisor allocation, seed/Casoratian identities and two existing factor
  proofs. JSON adds `certificate.parity_product`; weak adjacent interlacing
  is claimed only when both factors certify it, with no simplicity claim.
  Rust exports `check_parity_product_theorem`, `ParityProductCertificate`
  and the divisor/depth bounds. Unknown certificate diagnostics include the
  new tag. No Lean replay is asserted (#55).
- `certify_constant_coefficient_index_subsequence` and its replayable
  `ConstantCoefficientIndexSubsequenceCertificate` construct exact index
  subsequences through the shared Newton-sum/Cayley--Hamilton kernel.
  This library operation asserts an all-index identity, not real-rootedness.

### Fixed

- Standalone locked dependency builds (#64) and MCP family `parse_errors`
  output (#65). Lift replay checks parent proofs independently; effective-BKW
  replay, arithmetic overflow guards and stability parsing have been hardened.

- Refresh the standalone lockfile for the exact arithmetic dependencies and
  check its full dependency graph before CI cache actions, then build-check
  the library/CLI with `--locked` before unlocked CI commands.
- Always emit MCP family `parse_errors`, including empty coefficient-list results.

- OEIS tables can declare coordinate row lengths to retain positional
  trailing zeros. A266178 and A266298 now generate their padded `2n+1`
  rows, with supplied recurrences validated against 10,000 terms each.
- Effective-BKW uniform certificates retain their supplier mode for exact
  replay. Failed prefix shifts return source-bound `not_proved` reports;
  phase periods and index arithmetic reject overflow, and order-two requests
  reject unused uniform constants. Supplied-pair ray discriminant labels and
  command help now describe the checks performed. Stored legacy and pointwise
  reports guard replay, including rejection of changed evidence.
- Higher-order algebraic pair proofs reuse exact denominator resultant norms
  and use real-root barriers for constant numerators when
  available. Full resultants and all critical-root exclusions are retained;
  legacy certificates now require regeneration before replay.

- Standalone Hadamard-factor and preserver-image replay always checks the
  recorded parent proof. Hadamard-factor replay derives its multiplier
  justification from the factor. Forged claims are rejected even without an
  interlacing transfer.
- Stability parsing rejects lowercase `i`/`j` with a hint to use `I`. Stability
  replay uses the schema contract independently of the producer package version.
  Named regions are mapped exhaustively, and `exact-stability` participates in
  public CI and the MSRV matrix.
- `Polynomial<BigRational>::has_simple_roots` clears denominators and uses the
  integer subresultant kernel; other fields retain their gcd backend.

- Effective-BKW ray angles use complete cyclotomic divisibility tests on
  rational squared trigonometric inputs. Binomial edge dilations use general
  Bezout exponents; quotient denominators and local GF units are checked
  explicitly, and identically zero cofactor coefficients admit zero Cauchy weights.

- Keep legacy open basis-map parent requirements replayable when a new
  parent route selects a stronger root bound; identities, transfers and
  hypotheses are still recomputed exactly.

- `family-check` and the simple-root helpers (`has_simple_roots`,
  `has_simple_roots_bigint_coeffs`) use the integer subresultant square-free
  degree instead of a rational Euclidean gcd, whose coefficients grow
  exponentially: 40 rows of degree up to 40 drop from 70 s to 0.2 s, and
  degree-60 families finish in seconds instead of timing out.
- Correct four renamed RealRooted declarations used by basis-map routes and
  guard cited declaration spellings with a standalone source inventory.
- Attribute the Hessenberg Toeplitz circle criterion to Per Alexandersson and
  sqrt-of-2, building on Shapiro–Štampach (arXiv:1702.00741).

- Fix replay of negative parity-product reports with zero seeds by checking
  the intrinsic Casoratian identity before skipping a zero seed window.
- `hstar-inequalities` no longer rejects valid h*-vectors such as `[1,6,1]` of the square
  `[-1,1]^2`: the tail-sum inequality `h*_{d-1}+...+h*_{d-i} <= h*_2+...+h*_{i+1}` (Stapledon 2009,
  eq. (6)) now uses its range `1 <= i <= floor(d/2)-1`, so it is empty for `d <= 3`. Hibi's inequality
  `h*_d+...+h*_{d-i} <= h*_0+...+h*_{i+1}` (Hibi 1990) is checked as a separate family entry, and the
  Hibi, Stanley and Stapledon references cite the original sources.

### Changed

- Align the library/CLI, MCP, Python and web package versions at 0.8.0.
- Exact simple-root checks over integers and rationals use the subresultant
  square-free kernel to avoid rational gcd coefficient growth.

- The expensive BKW sparse-cubic, quartic-boundary and CLI replay regressions run with `full-tests`;
  the MCP crate has its own `full-tests` feature. Small verdict, replay and stale-report checks stay in
  the default tier.
- Web bundles and MCP installer build output default to an external cache (`CARGO_TARGET_DIR`,
  `POLYTOOL_WASM_DIR` or the installer's `--build-dir` choose another); the web script finds
  `wasm-pack` on `PATH` or uses `WASM_PACK`.

## 0.7.0

### Added

- `hypergeometric_row` recognizes terminating 3F2 rows after its existing
  multiplier matcher. Exact rational parameters, both upper-parameter parity
  assignments, argument scaling and degree reversal are checked. The weak
  parameter range gives real roots and consecutive weak interlacing; strict
  parameters give simplicity and strict interlacing when monomial factors
  permit them. New proofs carry a replayable `hypergeometric_row` certificate
  and references to the general three-over-two theorems (#55). Unknown
  certificate-tag errors also list the new `hypergeometric_row` tag.

- The in-tree `exact-algebra` crate provides validated word-size primes,
  modular arithmetic, batched BigInt CRT with certified signed/nonnegative
  reconstruction, bounded rational reconstruction and row denominator clearing.
  Dense exact solving and modular leading principal minors share this core;
  existing `polytool::linalg` paths and output contracts are preserved.
  The optional `test-hooks` feature exposes `linalg::ForcedFallback`.

- `oeis rows` accepts a nonregular initial prefix when the later row-length
  rule holds throughout a suffix spanning two periods and longer than the
  prefix; JSON adds `prefix_lengths`. Later numeric examples must obey the
  rule even when they extend beyond the available term prefix (#56).
- `oeis entries --data DIR [--keyword tabl,tabf] [--json]` lists local A-numbers
  using the shared `%K` reader; library helpers `list_local_oeis_entries` and
  `parse_oeis_keywords` expose listing and keyword parsing (#61).
- LaTeX definitions are parsed back and checked symbolically against the
  normalized recurrence, initial conditions and range before output;
  `latex_checked: true` accompanies attached LaTeX. Public
  `verify_latex_recurrence_output` also checks supplied writer-subset text (#59).
- Product classification in `recurrence-theorems` reuses proof discovery's
  tail and residue-class handling for zero initial rows. JSON and text report
  `real_rooted_from_index` or `real_rooted_outside_zero_residue_classes` with
  the flag; `classify_product_recurrence` exposes the proved range (#60).
- Lean output wraps overlong parenthesized factors at internal `+`, `-` and `/`
  operators with deeper indentation, retaining exact read-back checks (#58).
- Final example rows marked with `...` or `…` and lacking a following numeric
  row no longer count as complete row-length evidence; dropping one can leave
  insufficient evidence and change a previously accepted entry to a refusal (#57).

- The `ma_wang_interval` route also proves first-order derivative recurrences
  on `(-inf,U]` with linear derivative multiplier `K_n(x-U)`. Exact degree,
  leading-sign and endpoint-multiplicity checks implement Ma--Wang Theorem 2,
  including endpoint zeros of unbounded multiplicity. The optional
  `MaWangEndpointCertificate` replays through the route registry.
- Forward gamma discovery (`forward_gamma` in `closure_lifts`): certify
  all-index palindromicity and gamma recurrence transport, prove the gamma
  family through the existing registry or a bounded structural chain, then
  expand back to the input. Certificates include the gamma proof, nonzero
  and positivity evidence, and any removed common power of x. A cheap seed
  palindromicity screen precedes transport; zero lift budget disables it.

- `bkw::certified` and `polytool bkw certify`: exact sparse BKW pencils,
  reduced seed-dependent generating functions, separate first failing rows,
  standard quadratic product proofs and Hessenberg Toeplitz circle proofs.
  The circle route gives `proved`, with simplicity and strict interlacing,
  citing "circle criterion for Hessenberg Toeplitz symbols due to Per Alexandersson and sqrt-of-2, building on Shapiro–Štampach (arXiv:1702.00741)"
  in its provenance. Public quadratic proofs take priority.
  Certificates contain rational witnesses and root counts and support replay.
  General-order limit sets remain inconclusive; numerical scouting is evidence.
  `recurrence-prove` tries an exact refutation after every proof route fails,
  recording an optional `bkw_refutation` and the new `refuted` status.
  Proof-only library discovery retains its existing behavior and offers
  `RecurrenceProofDiscoveryReport::refute_if_possible` as an explicit last stage.
- MCP `bkw_certify` exposes the same exact library certificate.
- `bkw::certified::certify_toeplitz_regions` evaluates versioned exact
  Schmidt-Spitzer regions for rational Hessenberg tails of bandwidth at most
  three, with normalization, polynomial-sign evidence and input/output hashes.
  A certified real limit spectrum alone is inconclusive for the all-row claim.

### Removed

- The conditional verdict under the real limit spectrum hypothesis; a real limit
  spectrum alone is inconclusive. `conditional_on` remains reserved and always
  empty. Replay rejects stale conditional reports; proof and refutation routes
  are unchanged. The `LIMIT_SPECTRUM_HYPOTHESIS` constant is removed.

### Changed

- Toeplitz circle certificates record their formal references in
  `circle.lean_declarations`:
  `RealRooted.Toeplitz.Circle.strictInterl_of_circleNonneg` and
  `RealRooted.Toeplitz.Circle.roots_card_of_circleNonneg`.
  The mathematical source remains "circle criterion for Hessenberg Toeplitz
  symbols due to Per Alexandersson and sqrt-of-2, building on Shapiro–Štampach
  (arXiv:1702.00741)"; no Lean replay is claimed.

- `oeis rows --bfile-dir DIR` reads a separate local b-file cache before the
  OEIS checkout's `files` directory, with unchanged term validation. The
  library exposes the same lookup as `oeis::read_oeis_bfile`.

- The theorem report uses a private typed wire format and borrowed
  serialization. Its JSON bytes and structural parsing rules are unchanged;
  theorem/certificate agreement is still checked during verification.

- The theorem route table generates identities, public exports and parent
  mappings, with explicit discovery phases and recorded-route replay policy.
  Route metadata includes base references, summaries and matched Lean
  declarations. Discovery/cascade order, menus and serialized reports are
  unchanged.

- Degree-law reversal now runs after direct routes and lifts, tries only the
  minimal admissible slope (guarded by 3), and skips identical records and
  invariant shape failures. All-seed Riordan GF checks avoid start retries
  and reuse their constructed GF. Replay errors name the failing chain step.

- Recurrence JSON includes `lean` or `lean_reason` only on request:
  `--lean-name NAME` in the CLI, or `lean_name` in MCP and Python search.
  Without a name, neither field is present. Python `find_recurrence` now
  returns the same checked presentation, normalized identity and minimal or
  extended initial-row prefix as the CLI, preserving supplied coefficient
  padding (including zero rows); `to_json(indent=2)` matches it
  byte for byte, including requested Lean output or refusal reasons.
- Recurrence presentation (#49, #50): the seed count and stated range now
  follow exact replay on all supplied rows and include every row through the
  last nonnegative integer zero of the left-hand factor. Missing seeds are
  reported explicitly without a defining range. Text, LaTeX, JSON and generated
  Python/Mathematica/Sage/PARI programs use the same checked seed prefix;
  this can remove unnecessary seeds or add seeds before a singularity.
- Recurrence text now includes initial rows and an explicit range (or a missing
  seed reason). An extra left-hand zero line is printed only for a nonempty
  zero set, as unquoted integers; LaTeX likewise includes a zero comment only
  for a nonempty set. Plain-text formulas and MCP `recurrence` strings retain
  fitted scaling. Scalar factors are printed without parentheses.
- Recurrence LaTeX (#48) clears rational denominators, removes the content of
  the entire identity and chooses a positive leading left-hand coefficient.
  MCP search/family `latex` now contains the complete normalized presentation,
  including initial rows and range, instead of only a bare formula. Recurrence
  help and frozen search outputs change accordingly.


### Added

- Shared finite-family requirement selection in `family_check`, with typed
  failures and adapter-specific presentation. Public `oeis::source` exposes
  the existing typed parsers and a text-preserving internal-terms parser
  for indexes; CLI and MCP output conventions are unchanged.

- Final structural closure discovery after the earlier routes fail: exact
  weight quotients, row factors, inverse gamma expansions, and inverses of
  fixed differential/Euler preservers. Computed parents use the theorem
  registry with attestations disabled and closure depth two. All-index Ore
  identities, parent proofs, named theorem chains and nonzero certificates
  replay through the additive `closure_lifts` JSON field.

- Public `recurrence::generating_function` module: exact rational row
  generating functions from an index-free homogeneous rule without derivatives
  and every prescribed seed, reduced by a bivariate gcd, with `D(x,0)=1`.
  `rational_generating_function`, `riordan_decomposition`, stable rational-string
  JSON (`polytool.generating-function.v1`), and text display support future
  output adapters and catalog indexing.
- All-index `rational_pf_riordan` theorem route (Chen--Fu--Ruan Theorems 3(3)
  and 4): `F=d/(1-x z d K)` with nonzero rational PF `d,K` and `d(0)>0`.
  Exact Edrei decisions, real algebraic factors, repeated roots, `K(0)=0`,
  parent menus and affine marker shifts are supported. Certificates separately
  replay the full generating-function identity, Riordan form, each rational
  PF criterion, the TNN product and the named row theorem. Text output shows
  this chain and its closure steps. Zero rows are described exactly; roots are nonpositive,
  with no simplicity or interlacing claim.
- Shared degree-law reversal closure (`degree_law_reversal`): exact inductive
  degree bounds, rule and seed reversal, and root-region transport use the
  same `DegreeLawTransform` and replay as index-section lifts. Discovery tries
  only the minimal slope, guarded by 3, and the nonrecursive theorem menu; the closure
  theorem has no slope limit. No simplicity or interlacing is transferred.
- Recurrence JSON metadata (#49, #50): `presentation` carries the replay
  boundary, exact leader zero strings, status, reason and starting index.
  `normalized_recurrence` (#48) adds the primitive integral identity while
  `recurrence` preserves the original fitted scaling. Catalog data and stored
  proof certificates are unchanged.
- Checked Lean recurrence definitions (#51): `--format lean`, `--lean-name`,
  opt-in JSON `lean`/`lean_reason`, zero-based rows, shifted coefficients and signs,
  scalar real division, derivatives, forcing terms and expanded examples.
  Plain numerals, subtraction, omitted unit coefficients and divisions,
  structural references and atom-preserving line breaks keep output readable.
  An independent parser checks every supplied row and example under Lean
  arithmetic, restricts recursive references to `NAME n` or `NAME (n + j)`
  with literal `0 < j < B`, and rejects reserved or conflicting definition
  names. Unsupported leaders and read-back disagreement give a reason.
  Lean representation menus retain successful candidates alongside refusal
  comments and fail only when none can be rendered. A renderable incomplete
  menu exits successfully with a budget comment. MCP mirrors the checked
  presentations and accepts `lean_name`; compact responses omit code.
- Add `oeis rows` for local triangle data (#53), including explicit refusal reasons.
- Add `trivially_real_rooted_if_rule_holds` to recurrence proof discovery and
  theorem report JSON (#47); the existing flag is unchanged. Text reports show
  a differing conditional classification.
- `oeis rows` recognizes more example labels and punctuation, reports typed
  refusal and b-file rejection reasons, and includes structured row-length rules.

- Factored steps in `iterated_preserver`: bounded exact second-order Ore
  right factorization over `Q(n)[x]`, with each first-order factor certified
  by the existing preserver menu or shared Liu--Wang conditions. Closed-ray
  root preservation and every intermediate degree are checked for all
  indices. `IteratedPreserverCertificate::factors` records application order
  and replays the full operator identity. Proves the Jacobi--Stirling
  insertion product of Ma--Wang (arXiv:2610.03111); no composite interlacing
  or simplicity claim. Existing successful proofs retain their certificates.
- Binomial-perturbed Euler-orbit proof route
  (`binomial_perturbed_euler_orbit`,
  `check_binomial_perturbed_euler_orbit_theorem`, RealRooted issue #2513):
  exact theta operators, rational parameters `s>=1`, `kappa>=s+4`, canonical
  seeds, integer degree shifts, nonzero scalar denominators and exact
  Eulerian Mobius transport. Proves simple roots in `(-1,0)` or `(-inf,0)`
  and strict adjacent interlacing for A141689, A141690, A141696, A141697
  and A147565. `BinomialPerturbedEulerOrbitCertificate::verify` replays the
  full transport and seed identities. Recorded only for matching operators,
  after existing routes. Lean: `RealRooted.strictInterl_of_orbitPerturbation_recurrence`
  (plus `RealRooted.strictInterl_cayleyTransform_succ_of_roots_mem_Icc` for
  the Eulerian coordinate).
- Affine-coordinate stage of proof discovery (`recurrence-prove`,
  `discover_recurrence_proofs`, MCP `discover_recurrence_proofs`, Python
  `prove_real_rooted`), run last on records no other stage proves with a
  polytool proof: the theorem routes run on the record in exact coordinates
  `x = alpha u + beta`, `Q_n(u) = P_n(alpha u + beta)` (every coefficient
  substituted, `alpha^(-d)` on a derivative term of order `d`, the seeds
  mapped; also the tail record), depth one. The menu comes from the rule:
  the nonzero rational roots of the `n`-free factors of the coefficients
  (`alpha = 1`, then `alpha = -1`), then the reflection `x = -u`;
  `--max-affine-coordinates N` (default 8, 0 disables; MCP
  `max_affine_coordinates`, Python `max_affine_coordinates`,
  `AffineCoordinateOptions`). A proof maps back: the same rows nonzero and
  real-rooted, root region `alpha R + beta` (ends swapped for `alpha < 0`),
  interlacing `preserved` for `alpha > 0` and `mirrored` for `alpha < 0`
  (`AffineInterlacingOrientation`). Reports gain the optional field
  `affine_coordinates` (`AffineCoordinateSearch`: the coordinates, the
  transformed records and their attempts, the conclusion), replayed by
  `verify` (menu, transformed records and attempts recomputed). New
  `discover_recurrence_proofs_with_stage_options` with
  `RecurrenceProofStageOptions`; the parents of catalog lifts are proved
  without the stage. The iterated-preserver translations share its root
  helper (unchanged results). Python `ProofReport.route` is
  `"affine_coordinate:<theorem>"` and `ProofReport.affine_coordinate` the
  conclusion. Catalog sweep (`recurrence-prove`, 60 s per entry, one shard):
  758 -> 764 of 919 proved, none lost: A118424 and A118884 (fixed-delay
  window in `u = x - 1`, roots in `(-inf, 1)`), A049061 and A185411
  (iterated preserver in `u = x - 1`, roots in `(-inf, 1]`), A059340
  (Liu--Wang in `u = x + 1`, roots in `(-inf, -1)`) and A104558 (iterated
  preserver in `x = 2 - u`). The stage runs on the 160 records left
  unproved and costs a median 0.4 s (at most 2.5 s) each; total sweep time
  395 s -> 487 s. `--max-affine-coordinates 0` restores the earlier
  reports. Discovery fingerprints re-blessed for exactly the 160 entries
  whose report gains the stage (the six above newly proved, the rest
  `not_proved` or `conditional_on_attestation` with the stage recorded); no
  parent fingerprint changed and no proved report changed.
- Even-derivative basis maps (`BasisMap::even_derivative`, theorem shape
  `even_derivative`), with exact rational-ratio or finite-support coefficients,
  hypergeometric row certificates, all-index PF hypotheses and replay.
  Implements `RealRooted.EvenDerivative.isPFPolynomial_tfae`; finite supports use
  exact real-rootedness of the signed symbol and Hermite--Poulain. Bounded
  triangular coefficient recovery adds candidates to backward catalog lifts.
  An exponential Riordan transport certifies the Touchard image for
  `c_k=a^k/k!`, including A143395 from A048993. Scalar basis-map identities
  can also call the existing invariant-module recurrence-equality engine
  after division fails (identity status `recurrence_equality`).
  Serial catalog sweep (919 entries, 60 s per entry): 759 -> 760 proved,
  newly A143395; all 759 earlier proved reports unchanged, no timeouts.
  Total measured per-entry wall time: 383.7 -> 418.0 seconds (+8.9%).
  Discovery fingerprints change only for A095801, A143395, A257142,
  A261318 and A318397 (new recovered attempts, and the A143395 proof);
  parent fingerprints are unchanged. A257142's displayed-family proof is
  unchanged; its internal-record fingerprint adds an unsupported attempt.

- All-index recurrence equality by an invariant module
  (`certify_recurrence_equality`, schema `polytool.recurrence-equality.v1`
  unchanged): when neither rule right-divides the other, the remainder of
  one rule modulo the other is closed under the shift in the module of
  operators of shift below the target's order over `Q(n, x)<D>`, kept in
  an echelon (Hermite) form, and the generators (derivatives allowed on
  every row, including the leading one) are proved to kill the rows by
  induction from exact identities `W_i (S o G_i) = Y_i o L + sum_l Z_(i,l)
  o G_l`, `W E = Y o L + sum_l Z_l o G_l` and exact row checks at a start
  base and at the bases where a multiplier vanishes. The module is seeded
  with a first-order rule and a row annihilator fitted exactly to the rows
  (new `ore_algebra::fit_rows_annihilator`), proved with the rest; the
  search has deterministic size and work budgets. Left-hand factors that
  depend on `x` are now accepted when they are not the zero polynomial at
  a computed row. The certificate gains the optional field
  `invariant_module` (the generators and the start base; omitted for a
  division proof), and not-certified reports list the invariant-module
  attempts after the division attempts. `certify_normalized_recurrence_equality`,
  the alternative-representation and catalog-lift stages of proof
  discovery and the basis-map equality checks use it automatically.
  Certifies the definition of A394446 against its catalog rule and the rules
  derived from the hypergeometric terms of A110205, A110319, A134434 and
  A174148 against theirs; A177040 and A259454 stay beyond the budgets.
  Catalog sweep (`recurrence-prove`, 60 s per entry): 758 -> 759 of 919
  proved, none lost; newly proved A122765 (its constant-coefficient lag-4
  rule is certified equal to a fitted first-order derivative rule, which
  then proves it). Alternative representations of 20 more entries are now
  certified (the theorems still fail on them), A271704 certifies its second
  alternative directly against the family, and total sweep time grows by
  about 8%.
  Discovery fingerprints re-blessed for exactly these 22 entries (A067613,
  A082649, A100898, A109954, A114123, A118424, A122765, A143858, A156308,
  A158454, A158909, A184366, A190088, A190152, A208513, A210039, A216182,
  A245963, A271704, A277513, A304429, A334009); no parent fingerprint
  changed.

- Positive lag-two Euler proof route (`lag_two_euler`,
  `check_lag_two_euler_theorem`): exact theta-operator recognition,
  infinite-range rational sign certificates, positive constant/linear seeds
  and exact nonnegative seed-step decompositions. Reports prove simple
  negative roots and strict adjacent/auxiliary interlacing, name the
  RealRooted lag-two recurrence declarations, and carry a replayable
  `LagTwoEulerCertificate`. Discovery records matching rules only; parent
  proofs preserve earlier route priority. Covers A157147–A157151 and
  A157637 and excludes negative lag corrections A157152–A157156.

### Breaking

- Proof discovery (`recurrence-prove`, `discover_recurrence_proofs`, MCP
  `discover_recurrence_proofs`, Python `prove_real_rooted`) has a fourth
  stage, catalog lifts (below), run by default on records the other stages
  leave unproved. Its reports gain the field `catalog_lifts`, and `status`
  has a new value `conditional_on_attestation` (a lift that rests only on a
  catalog `lean_proved` flag; exit status 1, `real_rooted_from_index`
  omitted). Consumers that match the three earlier statuses must handle it;
  `--max-lift-candidates 0` (`max_lift_candidates=0`,
  `CatalogLiftOptions::disabled()`) restores the earlier reports. Python
  `ProofReport.is_proved` is now `status == "proved"` (so also true for a
  lift), and `route` is `"catalog_lift:<route>"` for a lift.

- Real-rootedness theorem reports carry one route certificate:
  `RealRootednessTheoremReport`'s five optional fields `iterated_preserver`,
  `variable_delay`, `residue_classes`, `index_section` and `factor_gauge` are
  replaced by `certificate: Option<RouteCertificate>` (new enum
  `recurrence::RouteCertificate` with the variants `IteratedPreserver`,
  `VariableDelay`, `ResidueClassSubsequences`, `IndexSectionLift` and
  `FactorGauge`, named after their theorems, and `RouteCertificate::theorem`)
  and the accessors `iterated_preserver_certificate`,
  `variable_delay_certificate`, `residue_class_certificate`,
  `index_section_certificate` and `factor_gauge_certificate`. In JSON the
  certificate is `"certificate": {"<theorem>": {...}}` (for example
  `{"index_section_lift": {...}}`) instead of a top-level key; the schema tag
  is unchanged, saved reports with a certificate no longer parse, and their
  hashes change. Recompute them.
- `RecurrenceProofDiscoveryReport::verify` now requires the recorded attempts
  to be of exactly the theorems the current search records, in order (each
  attempt still equal to its recomputation, replaying on its own, or
  superseded). Reports of the first schema version (six attempts and the
  original statement) and saved attempt lists without a newer theorem's
  attempt no longer replay; dropping any attempt is now detected.
- Removed `recurrence::DISCOVERY_THEOREMS` and `recurrence::ROW_ROUTE_THEOREMS`:
  the discovery search tries `RealRootednessTheorem::ALL` in order and always
  records the first eight; the others are recorded where the rule has their
  form.

### Added and changed

- Certified row recurrences of hypergeometric triangles
  (`recurrence::derive_hypergeometric_row_recurrence`,
  `certify_hypergeometric_row_operator`,
  `certify_hypergeometric_row_record`; types `HypergeometricTriangle`,
  `HypergeometricTermDefinition`, `EulerOperatorTerm`,
  `HypergeometricRowRecurrenceCertificate`,
  `HypergeometricRecordCertificate`): from the two shift ratios of `T(n, k)`
  (linear factors, optionally by residue class of `n`), its support and a
  first value, optionally times a polynomial, an annihilating operator in
  `S`, `t` and `theta = t d/dt` is found by exact elimination and proved for
  every index, boundary strips included, with replayable certificates
  (schemas `polytool.hypergeometric-row-recurrence.v1` and
  `polytool.hypergeometric-record.v1`).

- Catalog lifts in proof discovery: when no theorem proves a record
  (directly, on its tail or on a certified alternative representation), it
  is connected to a family of the bundled OEIS catalog by an identity
  certified for every index, and the family's statement is transferred.
  Two lifts: a normalized identification
  `T_n = c(n) x^(alpha n + beta) S_(n + s)` (candidates from a fingerprint
  index of the catalog rows built once per process, then
  `certify_normalized_recurrence_equality`, a depth-one discovery of the
  catalog family and `transfer_real_rootedness_along_normalization`), and a
  backward basis-map lift (`find_basis_map_lifts` with the catalog library,
  built once per process; a coefficient family that the parent provers
  leave open may be identified with a catalog family). Nonzero rows come
  from the identity or from the record's leading-coefficient certificate.
  A parent proved by polytool gives `proved`; a parent known only from the
  catalog's `lean_proved` flag gives `conditional_on_attestation`, never
  `proved`. Bounded by `--max-lift-candidates N` (default 6, 0 disables;
  MCP `max_lift_candidates`, Python `max_lift_candidates`); every
  certificate is replayed by `verify`. New public API:
  `discover_recurrence_proofs_with_stages`, `CatalogLiftOptions`,
  `CatalogLiftSearch`, `CatalogIdentification`,
  `CatalogCoefficientIdentification`, `CatalogBasisMapStage`,
  `CatalogLiftConclusion`, `CatalogLiftRoute`, `CatalogParentProofKind`;
  `BasisMap` and the basis-map certification and search reports now
  implement `Eq`. On the bundled catalog the stage proves 8 more
  families (A123125, A266326, A288874 and A340556 by identification with
  A008292, A133080, A112007 and A008517; A046802, A067613, A162303 and
  A257142 by the Eulerian transformation, the Hermite map of A060821 and the
  Narayana transformation `N_(k,1)`) and gives 2 conditional results
  (A008303 and A263789, each identified with the other, whose `lean_proved`
  flag it rests on); no earlier report changes. The discovery fingerprints of
  the 174 unproved entries change (their reports gain the stage); the parent
  fingerprints are unchanged.
- `BasisMapLiftSearchOptions::max_certifications` (default `None`) bounds
  the candidates `find_basis_map_lifts` certifies; reaching it sets
  `exhausted_budget` (a new public field: struct literals need
  `..Default::default()`).
- `BasisMapLibrary::build` keeps the first rows of each admitted map for the
  duplicate test instead of regenerating them for every candidate:
  `BasisMapLibrary::oeis_catalog()` takes about 0.1 s instead of 1.8 s
  (same entries and aliases).
- `RecurrenceProofDiscoveryReport::verify` recomputes the theorem attempts
  on the record directly instead of rerunning the whole search (the same
  reference attempts, without the cost of the later stages).

- Added 59 recurrence-backed OEIS families, with exact local OEIS term checks,
  held-out recurrence checks and 50 dated Lean proof flags (upstream proof
  files without `sorry`; entries whose rows differ from the upstream
  definition stay unflagged). The catalog now contains 919 entries; existing
  definitions and discovery fingerprints are unchanged, and eleven parent-proof
  fingerprints change only in the diagnostic text of a failed attestation.
  See [the source and validation notes](doc/oeis-catalog-additions-2026-11.md).

- Route registry for the real-rootedness theorems: every theorem route is
  declared once (its check, start policy, discovery policy, menu membership
  and parent-cascade policy) and the dispatch, the discovery search, the
  residue-class and index-section menus and the parent cascade iterate it
  (`doc/development.md`, "Adding a real-rootedness theorem route"). The
  proofs, attempts and parent records of every catalog family are unchanged
  apart from the certificate's JSON form. New public API:
  `RealRootednessTheorem::ALL` (every theorem, in the order of the parent
  cascade and of the discovery attempts), `RealRootednessTheorem::as_str`,
  `VeroneseParentProofRoute::as_str`, `VeroneseParentProofRoute::theorem`
  (the theorem a parent route runs) and
  `recurrence::check_real_rootedness_theorem` (any theorem by name; the
  twelve `check_*_theorem` functions are its wrappers). Every theorem route
  of the parent provers now proves the parent only when its certified region
  lies in `(-inf, 0]` (before, only seven routes checked this; the others
  always certified such a region, so no record changes).
- Normalized all-index equality. New
  `certify_normalized_recurrence_equality(source, target, options)` proves
  `T_n = c(n) x^(alpha n + beta) S_(n + s)` for every `n` from the target's
  first index plus `d` dropped leading rows, searching a small menu (index
  shift `|s| <= 4`, `d <= 3`, affine exponent, hypergeometric scalar with
  `c(n) / c(n - 1) = p(n) / q(n)` of degree at most 2) and certifying the
  first match: the normalized source rule is computed exactly (shift,
  Leibniz expansion of `D^d (x^m V)`, scalar products), `c(n) != 0` for every
  index is decided by `integer_range_sign`, and `certify_recurrence_equality`
  proves the normalized source equal to the target's tail. A left-hand factor
  `a(n) h(x)` whose `h` divides every coefficient is cancelled first. New
  types `NormalizedRecurrenceEqualityCertificate`
  (`polytool.recurrence-normalized-equality.v1`, replayed by recomputation),
  `RecurrenceNormalization`, `NormalizedEqualityOptions`, and
  `certify_recurrence_normalization` for a given normalization.
  `transfer_real_rootedness_along_normalization` carries a proved root region
  along a certified normalization in either direction (the hull with `0`
  when a power of `x` is involved; uncovered rows checked exactly), as a
  replayable `NormalizedRealRootednessTransfer`
  (`polytool.normalized-real-rootedness-transfer.v1`). Identifies OEIS
  A263789 (`n x` times the peak polynomials, shifted), A348576 (a shifted
  Möbius image) and A257142 (a shifted forward Narayana image). No existing
  serialization changes.

- Certified rowwise products of two rule-defined polynomial families:
  `recurrence::{certify_polynomial_family_product, apply_polynomial_family_product}`
  support ordinary, coefficientwise, factorial-weighted and inverse-factorial
  products, with explicit parent index shifts. The new independent
  `PolynomialFamilyProductCertificate` schema records both parent proofs,
  exact annihilator closure, support and coefficient-anchor checks, and
  certified equality with the target recurrence. PF sign hypotheses are
  proved for all indices; ordinary products and Schur's factorial product
  also admit the appropriate whole-line parent proofs. Replay rejects
  altered certificates. Existing lift schemas and discovery routes are unchanged.
- Published basis maps with index-dependent rules. New
  `BasisMap::narayana_transformation(m)` (Mao--Wang, arXiv:2607.01572,
  Theorem 1: PF to PF; RealRooted `narayanaTransformPreservesPF`),
  `BasisMap::eulerian_transformation()` (Athanasiadis' `A°`,
  arXiv:2302.00754, Theorem 1; RealRooted
  `EulerianTransform.transform_magicExpansion_isPF`) and
  `BasisMap::derangement_transformation()` (Brändén--Solus, Corollary 3.7;
  forward only, `d_1 = 0`). `check_basis_map_preserves_pf` recognises them
  for every index by a recurrence-equality certificate with the RealRooted
  rule (new `BasisMapShape` variants `narayana`, `eulerian_transformation`,
  `derangement_transformation`); the magic-cone hypothesis is decided as
  "every root in `[-1, 0]`" (source `[-1, 0]`), never as nonpositive roots
  (Brenti's conjecture, refuted by Brändén--Jochemko). Lifts through these
  maps are certified by a new index-side transport when the coefficient
  family is Riordan (`g(z)/(1 - u f(z))`): `BasisMapDivisionCertificate`
  recomputes it on replay (format unchanged). `BasisMapLibrary::oeis_catalog`
  appends the Narayana maps `m = 0, 1, 2` and `A°` (new option
  `BasisMapLibraryOptions::include_published_maps`; catalog entries keep the
  companion-form admission and order). Proves OEIS A046802 (`A°((1 + u)^n)`),
  A162303 (`N_1` of A026729) and A257142 (`N_1` of A078812) by forward and
  backward lifts. A318397, A367177 and A095801 have coefficient families
  with index-dependent rules (not Riordan) and stay open.
- Row-factor lifts with exceptional leading rows and a division route.
  `find_row_factor_lifts` retries from `n0 + p`
  (`RowFactorLiftOptions::max_exceptional_prefix_rows`, default 2) when the
  rule does not hold from the first index or gives no lift there, and decides
  the leading rows exactly (`RowFactorLift::exceptional_prefix`, optional,
  `RowFactorExceptionalPrefix`; summary hypothesis `exceptional_prefix_rows`).
  When the substituted rule has an `x`-dependent leader, a fitted cofactor
  rule certifies the identity by division
  (`RowFactorIdentityStatus::CertifiedByDivision`,
  `RowFactorDivisionCertificate`). Proves A008518. Existing certificates and
  reports serialize unchanged.

- Behaviour-preserving refactoring (no output changes). New public API:
  `vec_poly::clear_denominators` and `vec_poly::clear_denominators_with_scale`
  (integer coefficients of `lcm(denominators) * p`, with the scale), replacing
  about a dozen private copies; `oeis::parse_oeis_internal_format` and
  `oeis::parse_bfile` (with `OeisSourceRecord`, `OeisTermsSource`,
  `ParsedBFile` and the typed `OeisSourceError`), promoted from the CLI, which
  keeps its messages. Deprecated, as unused: `OeisRecurrencePresentation::displayed_recurrence`
  and `LeadingCoefficientCertificate::degree_steps_from`. New evidence gate
  `tests/integration/discovery_fingerprints.rs` (fingerprints of the discovery report and
  the parent proof of every bundled catalog family; the full sweep is
  `#[ignore]`d) and shared integration-test helpers in `tests/common/`.
- Factor gauge with a bounded residual (RealRooted row routes `powerForm`,
  `closedForm` and `factorPower`). New theorem
  `recurrence::check_factor_gauge_theorem` (theorem `factor_gauge`,
  certificate `recurrence::FactorGaugeCertificate` with
  `FactorGaugeResidualShape` and `FactorGaugeDominantRoot`): for a rule
  `f(n) P_n = sum_j kappa_j(n) q(x)^j P_(n-j)` of order at least two with one
  fixed monic `q`, `P_n = q^(n-e) g S_n` with `S_n` in the fixed span of the
  gauged seed rows; `S_n` is shown real-rooted for every index by its degree
  (at most one), the discriminant (degree two), the formal cubic discriminant
  (degree three) or the palindromic-quartic criterion in `u = x + 1/x`, each
  a sign of a polynomial in `n` decided exactly when the coefficients of
  `S_n` are polynomials in `n` (proved by an identity; otherwise
  `not_applicable`), and nonzero by a coefficient polynomial, a dominant
  rational characteristic root or the leading-coefficient certificate.
  Proves OEIS A110200, A124376, A128541, A133109, A141611, A157169 and
  A157171 (catalog sweep 688 -> 695 proved, none lost).
  `RealRootednessTheoremReport` gains the optional field `factor_gauge`.
  `recurrence-prove` / MCP `discover_recurrence_proofs` record the attempt
  only when the rule has the theorem's form (other reports are unchanged,
  and saved tail or alternative attempt lists without it still replay); new
  parent route 8f (`VeroneseParentProofRoute::FactorGauge`) runs only for a
  parent left open and is recorded only when the rule has the form.
- Soundness fix: residue-class proofs with zero classes.
  `check_residue_class_subsequence_theorem` admits classes whose seed rows
  are all zero (infinitely many zero rows, as for OEIS A003982, A132918 and
  A286100), but its conclusion's `first_index` read as "every row from here
  on is nonzero and real-rooted", and `recurrence-prove` reported
  `real_rooted_from_index` for such families. The conclusion now records
  the zero classes in the new optional field
  `RealRootednessTheoremConclusion::zero_residue_classes`
  (`ZeroResidueClasses { period, residues }`, residues of the index `n`;
  helpers `has_zero_residue_classes` and
  `proves_row_nonzero_and_real_rooted`), and the discovery report omits
  `real_rooted_from_index` for a proof with zero classes and sets the new
  `real_rooted_outside_zero_residue_classes` (`from_index` and the classes;
  Python `ProofReport.real_rooted_outside_zero_residue_classes`, CLI text
  line); the status stays `proved`. Both fields are omitted otherwise, so
  every other report keeps its exact JSON; saved reports of the three
  families above no longer replay. A rule whose classes are all zero is not
  applicable. The parent provers keep route 8d for such parents, whose
  statement already allows zero rows.
- `recurrence-prove`, `recurrence-degree`, `recurrence-theorems` and
  `recurrence-generate` read the record from standard input (or
  `--input FILE`) when `--recurrence` is omitted, as
  `recurrence-veronese-lifts` already did; the `recurrence-prove` help lists
  the RealRooted row routes.
- Index-section lift (RealRooted row route `pathPower`, the inverse of
  `subseq`). New theorem `recurrence::check_index_section_lift_theorem`
  (theorem `index_section_lift`, certificate
  `recurrence::IndexSectionCertificate` with `IndexSectionTransform`,
  constant `MAX_INDEX_SECTION_PERIOD`): for a rule with multipliers depending
  on `x` only, the rows (possibly reversed, after an exceptional prefix row)
  are every `p`-th row (`p <= 5`) of a constant-coefficient parent found by
  factoring `chi_T(w^p)`, with `Res_w(psi(w), z - w^p) = chi_T(z)` and
  polynomial parent seeds; the identity holds for every index by an
  equal-order recurrence argument, and the parent is proved by the other
  theorems. Proves OEIS A109955, A109960, A116088, A116089, A127893, A193636
  and A206294; A114123, A184883 and A216182 are reported with an open
  parent. `RealRootednessTheoremReport` gains the optional field
  `index_section`. `recurrence-prove` / MCP `discover_recurrence_proofs`
  record the attempt only when a section identity is found (other reports
  are unchanged, and saved tail or alternative attempt lists without it
  still replay); new parent route 8e
  (`VeroneseParentProofRoute::IndexSectionLift`) runs only for a parent left
  open and is recorded only when a section identity is found.
- Proof discovery (issues #42, #45, #46 step 1). `recurrence-prove`
  (`discover_recurrence_proofs`, MCP `discover_recurrence_proofs`, Python
  `prove_real_rooted`) runs the iterated-preserver and hypergeometric-row
  criteria after the six earlier ones, in the order of the parent cascade
  (`DISCOVERY_THEOREMS`). When no criterion proves the record it tries the
  tail after rows that are zero or not real-rooted (`tail`,
  `real_rooted_from_index`) and alternative representations from the
  recurrence finder (`alternative_representations`), each used only after an
  all-index equality certificate (new `certify_recurrence_equality`,
  `RecurrenceEqualityCertificate`, schema `polytool.recurrence-equality.v1`).
  New flag `--max-representation-candidates` (MCP
  `max_representation_candidates`), new
  `discover_recurrence_proofs_with_options` and
  `AlternativeRepresentationOptions`. Inhomogeneous rules get the status
  `not_applicable` with `not_applicable_reason`. All report fields are
  additive. `RecurrenceProofDiscoveryReport::verify` now checks a saved
  report's claims instead of byte equality: the recorded attempts must be a
  subsequence of the recomputed ones, each equal or replaying on its own, and
  the summary must follow from them, so reports saved before a criterion was
  added keep replaying.
- `check_liu_wang_three_term_theorem` proves the degenerate case of
  proportional rows (`A_n = a_n g`, `B_n = b_n g^2`, rows `c_n g^k P_(N-2)`)
  by a positive scalar sequence or a hypergeometric closed form for `c_n`
  (which allows an isolated zero of `a_n`), tried only when nothing else
  proves the rule.
- Veronese-section lifts: supplied rows that do not follow the recurrence are
  dropped and the search runs on the tail (`tail_first_index`) instead of
  failing; an open parent is passed to the shared parent provers, with the
  new status `proved_parent_route` (`VeroneseSectionLiftStatus::ProvedParentRoute`).
- RealRooted row routes `variableDelay` and `subseq` (issue #46, first
  step).  New theorems `recurrence::check_variable_delay_theorem` (theorem
  `variable_delay`, certificate `recurrence::VariableDelayCertificate`):
  fixed-delay rules `f(n) P_n = A(n) P_(n-1) + B(n) x P_(n-L)`, `L >= 2`,
  with `A/f > 0` and `B/f >= 0` for every index, a constant first row and
  the seed rows as exact window steps, proving nonnegative coefficients,
  every root in `(-inf, 0)` and `P_A << P_B` for `A <= B <= A + L`
  (RealRooted `strictInterl_of_scaled_fixedDelay_recurrence`); and
  `recurrence::check_residue_class_subsequence_theorem` (theorem
  `residue_class_subsequences`, certificate
  `recurrence::ResidueClassCertificate`): rules whose lags are all multiples
  of `p >= 2` are proved one residue class at a time by the other theorems,
  each class report replayed, zero classes allowed.  `RealRootednessTheoremReport`
  gains the optional fields `variable_delay` and `residue_classes` (omitted
  from the JSON otherwise).  `recurrence-prove` / MCP
  `discover_recurrence_proofs` record the two attempts only when the rule
  has their form (other reports are unchanged); parent routes 8c and 8d
  (`VeroneseParentProofRoute::VariableDelay`, `ResidueClassSubsequences`)
  run only for a parent the earlier routes leave open and are recorded only
  where they apply.  Catalog sweep (`recurrence-prove`, 60 s per entry):
  519 -> 540 of 787 proved, no regressions; newly proved A003982, A099605,
  A102547, A109446, A109447, A118394, A118931, A118933, A132918, A137374,
  A171608, A201013, A211956, A223168, A286100, A305540, A317496, A317497,
  A318772, A318773, A321434.  **Breaking:** `RealRootednessTheorem` and
  `VeroneseParentProofRoute` gain two variants each; exhaustive matches need
  arms.  Discovery reports of rules with lags of gcd `>= 2` or of the
  fixed-delay form now carry one more attempt, so such reports written
  before this change still replay (see the discovery verification
  entry above).

- CLI usability (issue #41, phases 0-3). The command line is parsed by `clap`
  from one declarative specification (the CLI's `cli/spec.rs`,
  `commands/`) that also drives every help page, `polytool help --json`, shell
  completion and the deprecated-spelling tables.
  - Help: `polytool help <command> [<subcommand>]` at any depth (each `oeis`
    and `bench` subcommand has its own page), topic pages (`polytool help
    getting-started|input|coefficient-order|indexing|output-formats|
    json-schemas|exit-codes|budgets|recurrence-json|compatibility`), examples
    and exit statuses on every page, a grouped overview with a "Start here"
    block, and `polytool help --json` with flags, defaults, choices,
    positionals, subcommands, examples, exit codes and topics (additive keys
    in `polytool.commands.v1`). `polytool` without arguments prints the
    overview to stderr (exit status 1, as before).
  - Usage errors suggest the nearest flag, command or topic and end with
    ``Run `polytool help <command>` for usage.`` (stderr, exit status 2).
    Usage-error messages now come from clap and their wording changed.
  - `polytool completions bash|zsh|fish` completes subcommands, flags, flag
    values and help topics, not only command names.
  - Uniform options: `--flag=value` everywhere; `--format <...>` and `--json`
    on every command with structured output (`--format json` on JSON-only
    commands); `--input <file|->` on every command that reads input.
  - **Renamed flags (breaking-change notes).** Abbreviated and inconsistent
    flag names have spelled-out canonical names; the old spellings still work
    unchanged on stdout, but each use prints a deprecation warning on stderr
    (`POLYTOOL_DEPRECATION_WARNINGS=0` silences it). Scripts that require an
    empty stderr must switch to the new names or set the variable. The full
    table is in `doc/cli.md` and `polytool help compatibility`: the recurrence
    search flags (`--max-rec-len` -> `--max-recurrence-length`, `--max-var-deg`
    -> `--max-variable-degree`, `--max-idx-deg` -> `--max-index-degree`,
    `--max-diff-deg` -> `--max-derivative-order`, `--inhomogeneous` ->
    `--try-inhomogeneous`, `--denominator` -> `--try-denominator`,
    `--min-margin` -> `--min-equation-margin`, `--no-verify` ->
    `--no-held-out-rows`, ...); `--rows` -> `--count`; `--additional` ->
    `--additional-count`; `--first-row K`/`--start-row K` -> `--from-index K`
    (output selection) and `--first-row <0|1>` -> `--first-index <0|1>`
    (labelling the first input row); `--offset` -> `--first-term-index`;
    `--reversed` -> `--descending`; `--leading-desc` ->
    `--leading-coefficients-descending`; `family-check --recurrence` ->
    `--find-recurrence`; `--offsets` -> `--order-offsets`; the network
    budgets `--max-integer-nodes`/`--max-span`/`--max-length` ->
    `--max-integer-search-nodes`/`--max-target-span`/`--max-step-length`;
    the `bkw-scout` flags `--max-iter`/`--tol`/`--min-imag`/`--grid-re`/
    `--grid-im` -> `--max-iterations`/`--tolerance`/`--min-imaginary-part`/
    `--real-grid-points`/`--imaginary-grid-points`; `bench interlacing
    --max-n` -> `--max-index`. Hand-written per-command help functions and
    the old `help` module were removed.
  - Additive JSON keys: `first_index` next to `first_row` (`oeis generate
    --json`, OEIS catalog JSON) and next to `first_row_index`
    (`brenti-recognize`, `pf-network`, `left-production`).
  - MCP: request fields renamed to the same spelled-out words, with the old
    names accepted as serde aliases (`min_rec_len` -> `min_recurrence_length`
    and the rest of the search-option family, `first_row_index` ->
    `first_index`, `generate_oeis_rows` `rows`/`first_row` ->
    `count`/`from_index`, `generate_recurrence_rows` `rows`/`additional` ->
    `count`/`additional_count`, `maximum_start_delay` -> `max_start_delay`,
    `offsets` -> `order_offsets`); the published tool schemas show the new
    names. Responses add `first_index` next to `first_row` and
    `first_row_index`.
  - Tests: golden snapshots of every help page and topic
    (`tests/snapshots/cli/help`, re-bless with `POLYTOOL_BLESS_CLI_HELP=1`),
    frozen external invocations whose stdout and exit status must not change
    (`tests/integration/cli_compatibility.rs`), and an old-versus-new spelling table,
    universal-option and flag-coverage tests (`tests/integration/cli_help_and_aliases.rs`).
  - Dependencies: `clap` and `clap_complete` 4.5 (MSRV 1.74, compatible with
    the crate's 1.82).

- Python bindings (issue #40): the new crate `python/` (PyO3 0.30 and
  maturin, one `abi3` wheel for CPython 3.10 and newer, Rust 1.85) builds the
  package `polytool`, a thin adapter over the library.  Coefficients are exact
  Python `int` and `fractions.Fraction` values in ascending degree order;
  floats are refused.  The first surface: the `Polynomial` class (arithmetic,
  polynomial division over Q, evaluation, composition, shift, dilation,
  reversal, Bernstein, magic and arbitrary basis coordinates);
  `is_real_rooted`, `count_real_roots`, `isolate_real_roots` (exact
  enclosures with multiplicities), `interlaces` (directed, `None` when the
  degrees do not admit the test), `interlaces_either_order`, the coefficient
  predicates, `gamma_coefficients`, `discriminant`, `resultant` and
  `properties` (an item of `polytool properties --json`);
  `find_recurrence(rows, **options)` with the CLI search options under
  spelled-out names, returning a `Recurrence` (`generate`, lazy `iterate`,
  `latex`, `to_json`/`from_json`, `reindexed`, `match_theorems`) whose
  `to_json(indent=2)` equals `polytool recurrence --json`;
  `prove_real_rooted` (`ProofReport` with `status`, `route`, `certificate`,
  `attempts` and an exact `verify()` replay, the report of `recurrence-prove`)
  and `certify_leading_coefficient` (the certificate of `recurrence-degree`);
  and `polytool.oeis` (`ids`, `info`, `generate`, `recurrence`).  Reports
  convert to `dict` through their existing JSON schemas; notebooks get
  `_repr_latex_`.  A pytest suite checks big integers, fractions, round trips,
  the docstring and tutorial examples, and parity with the CLI JSON; the
  workflow `.github/workflows/python.yml` builds wheels on Linux, macOS and
  Windows and runs the suite.  Publishing to PyPI stays disabled until the
  owner enables it.  Guide: `doc/python.md`.

- New module `recurrence::leading_coefficient` (issue #37):
  `certify_leading_coefficient` decides a degree law `deg P_n = D(n)`,
  periodic by residue class (`RecurrenceDegreeLaw`: affine laws, half growth,
  Veronese sections, two-step products), and the sign of every leading
  coefficient of a recurrence family for all `n`, exactly.  The law is read
  off computed rows; the rows before the induction start are recorded
  exactly and every later index is covered by a route of the RealRooted
  tactic `rr_row_leadingCoeff_pos` (`cone`, `recurrence` with a rational
  growth-ratio invariant, `subseq`, `twoStep`, first-order `cancel`
  (optionally with the coefficient-ratio invariant `[x^(D-1)] P_n >= rho
  lead P_n`, which proves A101343), and
  `coefficients` with an affine degree envelope), each all-`n` condition
  decided by `decide_index_rational_function_sign` on the residue classes.
  The replayable `LeadingCoefficientCertificate`
  (`polytool.recurrence-leading-coefficient.v1`) names the route and its
  RealRooted declarations, reports a constant leading coefficient (monic
  rows) when the top-coefficient recurrence holds and fixes it (never on a
  class where the `cancel` route's top terms cancel), and a not-proved
  certificate lists its attempts (not a disproof).  `verify` replays the
  recorded route and refuses laws outside the searched range.  On the 860
  catalog entries it proves 784 laws (653 `cone`, 97 `recurrence`, 14
  `twoStep`, 12 `cancel`, 8 `subseq`), 390 of them with a constant leading
  coefficient.  New command `polytool recurrence-degree` (with `--verify`).
  The derivative-lag check takes its degree law from the module where its
  one-signed degree steps fail or an x-degree exceeds its bounds; the
  Liu--Wang check admits higher x-degrees when the module proves growth one;
  the Liu--Wang three-term check uses it in the identity coordinates where
  its degree-step state machine is unresolved (hypothesis `degree_law` in
  each); the hypergeometric-row check proves its first coefficient with it
  (the scalar recurrence of `U_0` as a family of constant rows) where the
  hypergeometric fit and the positive-coefficient test fail.  Newly proved
  theorem checks: derivative-lag for A046716, A054142, A082985, A084534,
  A104684, A121314, A126216, A172431, A209414, A360282 (a negative lag
  multiplier with a ratio invariant) and hypergeometric-row for A134346;
  A367270 (Liu--Wang three-term) is proved at the supplied seeds instead of
  one row later.  The parent cascade proves the same 585 catalog parents as
  before; A121314, A209414 and A360282 are now reached by the derivative-lag
  route (strict interlacing) before the Liu--Wang three-term route.  Every
  other proved report is unchanged; not-proved derivative-lag reports whose
  degree hypotheses failed now carry the shared hypothesis.  All earlier
  proved theorem reports and parent proofs replay
  (`check_recorded_parent_proof`).

- `polytool recurrence --max-work N`: a deterministic work budget for the
  adaptive search (`AdaptiveSearchBudget::max_work`, `with_max_work`).  Work
  units are computed from the dimensions of the exact and modular solves and
  checks, never from the clock, so the same input and `N` give the same output
  on any machine; the search stops with `budget_exhausted` (exit status 3).
  JSON reports `work_units` and `max_work` (and `search.work_units` for a found
  record); `AdaptiveSearchDiagnostics::work_units`.  Combines with
  `--max-candidates`; rejected with `--representations`.

- "Trivially real-rooted" proof classification:
  `recurrence::is_trivially_real_rooted(rule, first_index, seeds)` is true when
  the defining recurrence is `B(n) P_n = A(x,n) P_(n-k)` and the product theorem
  proves it.  New `trivially_real_rooted` field in
  `RealRootednessTheoremReport`, `RecurrenceProofDiscoveryReport`
  (`recurrence-prove`) and `RecurrenceTheoremReport` (`recurrence-theorems`,
  supplied records only; absent for fitted ones).  `real-rooted` sees only
  polynomials and has no such flag.

- `polytool recurrence --latex` (and the `latex` field of the JSON records, also
  with `--representations` and `--theorem-matches`) now factors every
  coefficient over `Q`: `(n + 2) P_{n} = (2n + 1)(1 + t) P_{n-1} - (n - 1)(1 - t)^{2}
  P_{n-2}`.  New `BivarPoly::irreducible_factorization` /
  `irreducible_factorization_with_budget` (univariate and monic fast paths,
  otherwise the shear `t = v + c n` onto the monic bivariate factorization;
  factors are primitive integer polynomials with a canonical sign; the product is
  re-expanded and compared exactly) returning `BivarFactorization` or a
  `BivarFactorizationError` (an exhausted budget is `Incomplete`, never a partial
  result); `Recurrence::to_latex_factored{,_with_budget}`.  A coefficient whose
  factorization does not finish stays expanded and is noted by a `%` comment
  line.  **Behaviour change:** `RecurrenceJson::to_latex` and `with_latex` now
  factor; `RecurrenceJson::to_latex_expanded` keeps the previous expanded text.
  `Recurrence::to_latex` is unchanged.

- New theorem `recurrence::check_hypergeometric_row_theorem` and parent route
  8b (`VeroneseParentProofRoute::HypergeometricRow`, tried after the iterated
  preserver, recorded only when the rule has a row relation of hypergeometric
  shape): rows whose coefficient ratio `[x^k] P_n / [x^(k-1)] P_n` factors
  into terms linear in `k` and affine in `n`.  The row relation
  `p(n, k) [x^k] P_n + q(n, k) [x^(k-1)] P_n = 0` is fitted exactly and
  proved for every `n` by an invariant row-annihilator system of the rule
  (the Hadamard-factor certificate); in the identity coordinates (valuation
  `v(n)` affine) or after the reversal at the degree, the ratio is matched
  with the image of `(1 + x)^M(n)` under a product of nonnegative multiplier
  sequences (complements `M'!/(M' - k)!` by Pólya--Schur, Theorem 7.1 of
  Brändén, arXiv:1410.6601; polynomials with roots `<= 0` by Laguerre's
  theorem; `1/(alpha)_k`, `alpha > 0`; a positive scale), every condition
  decided for all `n` by the sign checker, with the support of the rows from
  valuation and degree bounds and the first coefficient from its scalar
  recurrence.  It proves every row nonzero and real-rooted with every root
  in `(-inf, 0)` (`(-inf, 0]` with a valuation).  Of the 860 catalog
  entries, 28 parents are newly proved: A056939, A089503, A094305, A106246,
  A108426, A110608, A119308, A120986, A123160, A124848, A124860, A124932,
  A125092, A128540, A132812, A135065, A145596, A181543, A197208, A253283,
  A286785, A330798, A347056, A352880, A357613, A359363, A376827, A391045.
  Every other parent proof is unchanged (the route runs only when the earlier
  routes fail) and recorded proofs replay.  **Breaking:**
  `RealRootednessTheorem` and `VeroneseParentProofRoute` gain the variant
  `HypergeometricRow`; exhaustive matches need an arm.  The general proof
  discovery (`recurrence-prove`, MCP `discover_recurrence_proofs`) is
  unchanged.

- The iterated-preserver theorem (`recurrence::check_iterated_preserver_theorem`,
  parent route 8) recognizes Brändén's Weyl step `S_n = A + B D + C D^2`
  (P. Brändén, Trans. Amer. Math. Soc. 358 (2006), Corollary 3.5): the
  discriminant `B^2 - 4AC >= 0` on the line, `A` strictly interlacing or
  strictly alternating left of `B` with leading coefficients of the same
  sign, and `S_n(x^k)` of degree `deg A + k` with leading coefficients of one
  sign for every `k >= 0`, decided exactly for fixed operators and by the
  sign checker for index-dependent ones; coefficients of one sign keep every
  root in `(-inf, 0]`.  It is tried after the other menu operators, so the
  half-line Euler step still proves its rows (A036969).  A step free of `n`
  with checked alternating start rows also gives weak interlacing
  (Corollary 2.5).  The new `recurrence::check_weyl_step_preserver` decides a
  fixed operator, or refutes it as a global preserver at a rational point
  with a negative discriminant (Borcea--Brändén 2010, Theorem 1.3).  The
  theorem also accepts single-lag rules `P_n = T_n(P_(n-L))` (induction in
  each residue class, degree step decided class by class) and runs, after the
  identity, in the coordinates `recurrence::IteratedPreserverCoordinates`
  (power gauge `P_n / x^e`, translation `P_n(x + r)`, reversal at the nominal
  degree), each an exact Ore-algebra identity replayed by
  `IteratedPreserverCertificate::verify_operator_identity`.  A proof in the
  identity coordinates at a later induction start is preferred, so every
  report proved before is unchanged.  Of the 860 catalog entries, 31 parents
  are newly proved (most were settled before only by a `lean_proved`
  catalog flag): A008957, A048854, A079621, A086915, A088729, A102537,
  A104978, A105278, A130850, A133081, A137597, A143497, A151775, A176230,
  A191935, A241171, A243662, A269945, A286724, A290596, A290598, A292219,
  A304330, A304334, A305540, A321434, A331333, A345013, A370258, A371080,
  A397048.  The parent of A026386, proved by the product induction before, is
  now settled by route 8; its recorded proofs replay by their own route.

- `recurrence-prove` and MCP `discover_recurrence_proofs` try six general
  recurrence criteria with replayable exact certificates and explicit
  obligations; no named-sequence lookup or external attestation is used.
  `--verify` / `verify_recurrence_proofs` replays the complete report.
- General product induction supports index-dependent linear/quadratic and
  separable multipliers, plus bounded factorization of higher-degree
  multipliers with constant leading coefficient. It is also available to
  parent transfers when the required negative-root domain is proved.
  Rust proof certificates remain distinct from Lean replay.

- Recurrence alternatives have an aligned text comparison table, stable
  candidate numbers, verification counts and explicit checked singularities.
  The unsupported `--representations --theorem-matches` combination now fails
  before reading input and gives the existing per-candidate theorem command.
  Search results and JSON/LaTeX formats are unchanged.
- Polynomial input errors include physical line numbers; rational-list errors
  also identify the coefficient. Rational inputs reuse the library parser.
  Report row indices and accepted input syntax are unchanged.
- Invalid benchmark/PF-pencil arguments consistently exit with status 2.
  Usage hints go to stderr, keeping stdout clear on argument errors; explicit
  help/version requests reject extra arguments. Bash completion handles
  `help oeis` and stops suggesting commands in unrelated argument positions.
- `root-enclosures --verify` replays saved reports through a shared exact
  library verifier, also used by the browser. JSON-only enclosure, transform,
  implicit and representation-search commands accept explicit `--json`.
- Veronese lift searches accept theorem wrappers and representation menus
  through the same reader as recurrence generation and theorem matching.
- BKW scout validates formats and finite numerical options before searching.
  `--json --mathematica` emits one JSON document with a formula string, and
  non-finite numerical results fail before writing JSON.
- CLI help groups commands by task; `help --json` exports their names, aliases
  and summaries. OEIS maintenance subcommands now reach their detailed help.
  `completions bash|zsh|fish` emits command-name shell completion scripts.
- `sequence --format rows` supplies coefficient lists for pipelines;
  `recurrence-generate --format rows` names its existing default format.
  Recurrence generation and theorem matching accept theorem wrappers and
  representation menus, with explicit zero-based `--candidate` selection
  required for menus containing multiple entries.
- Invalid CLI options and input no longer silently succeed in the affected
  checking, recurrence, BKW and sieving commands. `resultant` requires exactly
  two polynomials. Resultants and discriminants support exact decimal-string
  `--json` output; unsupported options are rejected.
- Interlacing reports reuse successful strict tests for the weak result.
  Shared-root, same-degree, failed and incompatible cases retain their checks.
- A static documentation builder combines task recipes, an executable-derived
  CLI reference and searchable rustdoc. Its GitHub workflow builds artifacts
  and supports separately requested manual Pages publication.

- Square elimination delays scaling rows whose pivot-column entry is zero,
  using the same exact row-level invariant as the general solver. Sparse
  systems avoid unnecessary updates; pivot choice and exact results are unchanged.

- Square solves return immediately when exact elimination proves singularity,
  instead of repeating the solve with rational arithmetic. Non-exact division
  still requests the existing fallback.

- Exact recurrence fitting builds integer matrices directly when source rows
  and derivatives are integral. Fractional inputs retain the rational path;
  fitted coefficients may still be rational, and exact verification is unchanged.

- Rational square systems clear denominators once per equation, including the
  right-hand side, and use the existing fraction-free integer solver. Integral
  inputs retain their direct conversion path; exact results are unchanged.

- Exact linear solves stop as soon as a contradictory row proves inconsistency;
  consistent solves and complete kernel/certificate reductions retain their
  existing rank and budget contracts.
- Integer elimination combines delayed row scaling with its update and skips
  the products that cancel in the pivot column. Integer square solves also use
  integer back substitution, avoiding rational reductions in each dot product.
  Exact outputs and certificate budgets are unchanged.

This release is `polytool` 0.6.0, `exact-real-roots` 0.2.0 and the new
`ore-algebra` 0.1.0.  Existing CLI
commands and flags, MCP tool names and the web export names are unchanged; new
commands and tools are listed under Additions.  Some MCP responses now give
coefficients as decimal strings (see Breaking changes).

Breaking changes:

- `RecurrenceJson` has a new optional `latex` presentation field; Rust struct
  literals must add `latex: None`. Older JSON records remain readable. The
  recurrence generator ignores this field, and `reindexed` refreshes it when
  present. `Recurrence::to_latex` now uses subscripts and cleaner signs, while
  plain-text output keeps `P(n)`.

- `AdaptiveSearchResult`, `RecurrenceJsonSearch` and `RecurrenceRepresentation`
  have a new `verification_equations` field; Rust struct literals must add it.
  Older serialized records without this field remain readable (default 0).
- `LiftOperation::BasisMap::basis_family` is boxed to keep the enum compact
  as recurrence metadata grows. Its serialized JSON is unchanged.

- `recurrence::IteratedPreserverCertificate` has the new public fields `lag`
  (default 1) and `coordinates` (`IteratedPreserverCoordinates`, default the
  identity), both omitted from the JSON at their defaults, so existing
  certificates load and serialize unchanged; struct literals must add them.
  The certificate's `preserver` may now be a
  `PreserverOperator::WeylOperator` (Brändén's Weyl step).
- `recurrence::RealRootednessTheorem` and
  `recurrence::VeroneseParentProofRoute` have the new variant
  `LiuWangThreeTerm`; exhaustive matches must add it.
- `recurrence::RealRootednessTheorem` has the new variant
  `IteratedPreserver`, `recurrence::VeroneseParentProofRoute` the new variant
  `IteratedPreserver`, and `recurrence::RealRootednessTheoremReport` the new
  public field `iterated_preserver` (`Option<IteratedPreserverCertificate>`,
  omitted from the JSON when absent, so existing reports load and serialize
  unchanged); exhaustive matches and struct literals must add them.  The
  parent provers run the new theorem as route 8 (after Ma--Wang) and record
  its attempt only for rules of its form, so the recorded parent proofs of
  other rules are unchanged; the attestation and catalog-flag routes are now
  numbered 9 and 10 (route 7b, Liu--Wang three-term, runs before route 8).
  A first-order parent that only an attestation or a catalog flag settled
  before (without the root-domain route) is now proved; records made before
  keep replaying through the new `is_supported_by` checks (Additions).
- `recurrence::RootEndpoint` has the new public field `exact`
  (`Option<ExactQuadraticEndpoint>`); struct literals must add it (or use the
  new `RootEndpoint::rational`).  Serialized endpoints without the field still
  load, and an endpoint without an exact form serializes byte-identically.
  Request intervals (`RootDomainRequest` candidate intervals and assumptions,
  `RootEnclosureRequest::interval`) reject exact forms.
- The basis-map lift summaries (`root_transfer.input_root_region`, from
  `AlgebraicInterval::to_root_interval`) record an irrational endpoint's
  exact value next to its rational outer bound, and an open irrational end
  stays open (it was closed before; the outer bound lies strictly outside it,
  so both are correct).
- The real-rooted atlas engine (the `polytool::atlas` module and the
  `polytool atlas` command, added during this development cycle and never
  released) is removed again: polytool provides the transforms, lifts,
  certificates and the OEIS catalog, and the atlas is a separate application
  built on the public API (see Additions for the pieces made public).
- `recurrence::RecurrenceOptions` has the new public field `leader_x_power`
  (default 0) and `recurrence::AdaptiveSearchOptions` the new fields
  `try_laurent` (default false in the library, true in `polytool recurrence`
  and the MCP recurrence tools) and `max_laurent_x_power` (default 2); struct
  literals without `..Default::default()` must add them.  Serialized
  `AdaptiveSearchOptions` without the new fields still load; a found rule
  keeps `x^e` in its denominator, so `polytool.recurrence.v1` is unchanged.
- MCP: no tool limits polynomial input to 64-bit integers any more.  The
  `polynomials` items of `parse_polynomials`, `real_roots`,
  `analyze_decomposition`, `check_polynomial_family`, `find_recurrence` and
  `find_recurrence_representations` take integers or exact decimal strings
  (the `PolynomialInput` and `PolynomialBatchInput` schemas, and the
  `polytool-mcp` re-exports `PolynomialInput`, `PolynomialBatchInput` and
  `NormalizedPolynomial`, are gone); their `expressions` and `text` forms are
  parsed exactly, and bare JSON integers up to `u64::MAX` in the rational
  `coefficients` rows are read exactly.  Response coefficients are decimal
  strings: `items[].coefficients` of `parse_polynomials`,
  `items[].polynomial.coefficients` of `real_roots`, every coefficient vector of
  `analyze_decomposition`, and `items[].coefficients`,
  `items[].gamma_coefficients` and `lace.matrix` of `check_polynomial_family`.
  `check_polynomial_family` with `sequence` no longer rejects rows beyond
  64 bits, and `find_recurrence_representations` names the rows that failed to
  parse.
- `cyclic_sieving::cyclic_sieving_sequence_reports_bigint` returns
  `Result<Vec<CyclicSievingSequenceItem>, CyclicSievingError>` (it panicked or
  silently skipped candidates); `CyclicSievingError` gains the variants
  `OrderTooLarge` and `SequenceIndexOverflow`, and
  `RecurrenceError` gains `Context`.
- `tnn_network::CanonicalTotallyNonnegativeProof::evaluated_path_matrix` returns
  `Option<Vec<Vec<BigRational>>>` (`None` for a malformed network).
- `sequences::literature::hoggatt_polynomials_bigint` now follows the
  `rows[n] = H_n` rule of the other `sequences` generators: it returns
  `max_n + 1` rows for `n = 0..=max_n`, and `rows[0]` is the zero polynomial
  `[0]` (it returned `max_n` rows with `rows[i] = H_{i+1}`, and no rows for
  `max_n = 0`).  Use `hoggatt_polynomials_bigint(n, m, q)[1..]` for the old
  result.  The `literature_sequence_rows hoggatt` example prints the extra row.
- Typed errors replace `String` errors; each `Display` text is the former
  message (checked by tests), and each type implements `std::error::Error`:
  - `parse::parse_polynomial`, `parse_polynomial_bigint`, `parse_polynomials`
    and `parse_polynomials_bigint` return `ParsePolynomialError` (new,
    re-exported at the crate root);
  - the `cyclic_sieving` functions that returned `Result<_, String>` return
    `CyclicSievingError` (new, re-exported at the crate root);
  - `linalg::check_tnn_neville` and `check_tnn_neville_bigint` return the
    existing `TotalPositivityError`, which gains the variants
    `InconsistentRowLengths`, `NegativeEntry`, `PositiveEntryBelowZeroPivot`
    and `NegativeEliminationEntry` for the Neville failures;
  - the `interlacing_matrix::check_lace_*` functions return
    `InterlacingMatrixError`, which gains the variants
    `NotTotallyNonnegative(TotalPositivityError)` and `SizeOverflow`;
  - `oeis::OeisCatalogRecord::{parse_jsonl, validate, validate_all}` return
    `oeis::OeisCatalogError` (new, one variant per rejected condition);
  - `renewal::{WeightedRenewal::new, recognize_weighted_renewal,
    recognize_fixed_delay_predecessor}`,
    `VariablePredecessorRecurrence::{certify, certify_all_indices,
    verify_certificate, rows}` and `RecurrenceTheoremReport::for_supplied`
    return `renewal::RenewalError` (new);
  - `recurrence::parse_rational_coeff` returns `recurrence::ParseRationalError`
    (new), and every other public `recurrence` function that returned
    `Result<_, String>` returns `recurrence::RecurrenceError` (new): the
    `Display` text is the former message, and the variant says whether the input
    is invalid (`InvalidInput`), unsupported, over a service ceiling
    (`LimitExceeded`), out of computation budget (`BudgetExhausted`, the search
    is incomplete rather than invalid), or a failed certificate replay
    (`VerificationFailed`); `Transform`, `Oeis` and `Rational` wrap
    `TransformError`, `OeisSequenceError` and `ParseRationalError`.  The
    functions are `RecurrenceJson::to_recurrence_parts`,
    `find_recurrence_representations{,_rational}`, `find_recurrence_spaces`,
    `verify_recurrence_spaces`, `RecurrenceCoefficientRescaling::{validate,
    rescale_coefficients, unscale_coefficients}`,
    `ConstantLagSource::{generate_rows, from_recurrence_json}`,
    `IndexedLagSource::generate_rows`, `RecurrenceSpaceLimits::check_ceiling`,
    `RecurrenceSpaceRepresentative::to_recurrence`,
    `RecurrenceLeaderCoverage::to_recurrence`,
    `GammaTransport::relation_system`,
    `TransformVectorRecurrenceJson::{text, to_recurrence}`,
    `TransformLimits::check_ceiling`, `transform_recurrence`,
    `verify_recurrence_transform`, `RepresentationSearchLimits::check_ceiling`,
    `search_representations`, `verify_representation_search`,
    `lossy_reconstruction`, `ImplicitRelation::{from_recurrence, from_json}`,
    `CoefficientCondition::from_json`, `assess_generating_description`,
    `ReconstructionCertificate::{verify_identity, replay_on_rows}`,
    `implicit_transform_recurrence{,_with_root_domain}`,
    `parse_implicit_transform_input`, `verify_recurrence_implicit`,
    `ImplicitSearchSupport::monomials`, `search_implicit_relations`,
    `verify_implicit_relation_search`, `RootInterval::at`,
    `RootDomainRequest::validate`, `root_implication`, `root_enclosures`,
    `jensen_fixed_cap_check` and `analyze_implicit_root_domain`.  The
    `String` fields of the serialized report structs, and so every JSON schema,
    are unchanged.
  Code that only prints the error, uses `?` or calls `.to_string()` is
  unaffected; code that compares the `String` or calls `str` methods on it must
  call `.to_string()` first.  The deprecated aliases that keep a `String` error
  are listed below.
- Spelled-out `tnn` names: public fields and enum variants cannot keep an alias,
  so `ChainPolynomialReport::tnn` is now `totally_nonnegative_verdict` (a
  `Result<(), NetworkError>`), `LeftProductionReport::tnn` is
  `totally_nonnegative`, and the variants `NetworkError::NotTnn` and
  `LeftProductionError::NotTnn` are `NotTotallyNonnegative`.  The methods and
  functions in the table below keep deprecated aliases.  CLI commands and flags
  (`tnn-network`), MCP tool names (`check_tnn_network`), JSON field names
  (`tnn`, `not_tnn`) and the `tnn_network` module path are unchanged.  In
  `polytool-mcp` the request, response and item types are now
  `TotallyNonnegativeNetworkRequest`, `TotallyNonnegativeNetworkResponse` and
  `TotallyNonnegativeFailureItem` (deprecated aliases keep the old names; the
  schema name `TnnFailureItem` and every JSON field are unchanged), and the fields named `tnn` are
  `totally_nonnegative` in Rust (still `tnn` in JSON).
- `decomposition::SymmetricDecompositionAnalysis` is generic over the
  coefficient type, `SymmetricDecompositionAnalysis<C = i64>`.  The unparameterized
  name is unchanged, and `SymmetricDecompositionAnalysisBigInt` is now a
  deprecated alias of `SymmetricDecompositionAnalysis<BigInt>`.
- `BigRational` is one definition, `pub use num_rational::BigRational` at the
  crate root; `basis`, `decomposition`, `recurrence` and `tnn_network` re-export
  it, so every existing path keeps working (they were four identical type
  aliases, and `polytool::BigRational` came from `tnn_network`).  Public
  signatures that used a private `Q` alias now name `BigRational`.
- `exact-real-roots` 0.2.0 and `polytool` 0.6.0 (lockstep with `polytool-mcp`
  and `polytool-web`); `polytool` requires `exact-real-roots` 0.2.

Renamed (deprecated aliases kept for one release):

Every old name still compiles and forwards to the new one with a
`#[deprecated]` warning; the aliases will be removed in the next release.

| Old name | New name |
|---|---|
| `exact_real_roots::satisfies_kurtz_condition_bigint` (also `polytool::` and `polytool::root_count::`) | `satisfies_kurtz_condition_bigint_coeffs` |
| `exact_real_roots::satisfies_newton_inequalities_bigint` (same re-exports) | `satisfies_newton_inequalities_bigint_coeffs` |
| `real_rootedness::isolate_real_roots_exact` | `isolate_real_roots_rational_coeffs` |
| `real_rootedness::real_roots` (also `polytool::real_roots`) | `approximate_real_roots` (returns interval midpoints, not exact roots) |
| `linalg::sparse_modular_linear_system_consistent` | `is_sparse_modular_linear_system_consistent` |
| `linalg::is_tnn` | `is_totally_nonnegative_neville` |
| `linalg::check_tnn_neville` (also `polytool::`) | `check_totally_nonnegative_neville` |
| `linalg::check_tnn_neville_bigint` (also `polytool::`) | `check_totally_nonnegative_neville_bigint` |
| `interlacing_matrix::check_lace_tnn_neville_i64` (also `polytool::`) | `check_lace_totally_nonnegative_neville_i64` |
| `interlacing_matrix::check_lace_tnn_neville_bigint` (also `polytool::`) | `check_lace_totally_nonnegative_neville_bigint` |
| `tnn_network::check_lower_unitriangular_tnn` (also `polytool::`) | `check_lower_unitriangular_totally_nonnegative` |
| `tnn_network::reconstruct_canonical_tnn_network` (also `polytool::`) | `reconstruct_canonical_totally_nonnegative_network` |
| `tnn_network::build_tnn_certificate_from_monic_polynomials` (also `polytool::`) | `build_totally_nonnegative_certificate_from_monic_polynomials` |
| `tnn_network::CanonicalTnnProof` (also `polytool::`) | `CanonicalTotallyNonnegativeProof` |
| `tnn_network::ChainPolynomialReport::is_tnn` | `ChainPolynomialReport::is_totally_nonnegative` |
| `left_production::check_production_tnn` | `check_production_totally_nonnegative` |
| `left_production::ProductionTnnFailure` | `ProductionTotallyNonnegativeFailure` |
| `linalg::is_totally_nonnegative` | `is_totally_nonnegative_by_minors` |
| `interlacing_matrix::check_lace_total_nonnegative_i64` | `check_lace_totally_nonnegative_by_minors_i64` |
| `interlacing_matrix::check_lace_sequence_total_nonnegative_i64` | `check_lace_sequence_totally_nonnegative_by_minors_i64` |
| `interlacing_matrix::is_lace_totally_nonnegative_i64` | `is_lace_totally_nonnegative_by_minors_i64` |
| `interlacing_matrix::is_lace_sequence_totally_nonnegative_i64` | `is_lace_sequence_totally_nonnegative_by_minors_i64` |
| `sequences::deco::polynomials` | `sequences::deco::deco_polynomials` |
| `sequences::deco::polynomials_bigint` | `sequences::deco::deco_polynomials_bigint` |
| `real_rootedness::ehrhart_to_hstar_with_denom` | `ehrhart_to_hstar_with_denominator` |
| `cyclic_sieving::cyclic_sieving_check_orbit_sizes` | `check_cyclic_sieving_orbit_sizes` |
| `decomposition::SymmetricDecompositionAnalysisBigInt` | `SymmetricDecompositionAnalysis<BigInt>` |
| `recurrence::SharedDenominatorVectorRecurrenceOptions` | `VectorRecurrenceDenominatorOptions` (unused alias, deprecated for removal) |
| `recurrence::VectorRecurrenceWithDenominator` | `SharedDenominatorVectorRecurrence` (unused alias, deprecated for removal) |
| `recurrence::VectorRecurrenceWithDenominatorFit` | `SharedDenominatorVectorRecurrenceFit` (unused alias, deprecated for removal) |

The deprecated `interlacing_matrix::check_lace_total_nonnegative_i64`,
`check_lace_sequence_total_nonnegative_i64` and
`cyclic_sieving::cyclic_sieving_check_orbit_sizes` keep their former `String`
error type (they are the only public functions that do); the new names return
the typed errors above.  `exact-real-roots` has no `Result<_, String>` API.

Fixes:

- The Euler step of the preserver menu no longer attributes its theorem to
  Brändén's Corollary 3.5 (Trans. Amer. Math. Soc. 358 (2006)), whose
  hypothesis (i) fails for these steps; the theorem text now names the
  half-line RealRooted theorem `IsPFPolynomial.generalStep_of_natDegree_le`
  as what is applied.
- Exported adaptive-search rules (`polytool recurrence --json`,
  `recurrence-theorems`, `oeis add`, MCP `find_recurrence`) keep every row
  before the search window as an initial row.  A rule found with a window
  longer than its own lag (vanishing top coefficients) was exported with
  only `max_offset()` initial rows, so `recurrence-generate` produced wrong
  early rows.  New `AdaptiveSearchResult::export_initial_count`.

- `find_preserver_image_lifts` no longer aborts when one candidate's
  certificate fails its self-check (for example A061896 and A199478 stopped
  with "the pseudo-division identity does not hold"): such a candidate is
  rejected with a note in `PreserverImageReport::notes`, and an assembled
  identity or certificate that does not replay leaves the identity
  supported by rows only.  The cause was a missing factor: after a division
  remainder was removed by row annihilators, the index content `c(n)` of
  the annihilation multiplier entered the recorded multiplier `w(n)` but
  not the recorded quotients.  The Euler-step candidates of these entries
  are now certified identities (their side conditions fail, so nothing new
  is proved).

- `check_three_term_recurrence_theorem` and `check_liu_wang_theorem` normalize
  seed rows (trailing zero coefficients removed) before building the report,
  so reports from padded seeds, such as some catalog records, replay with
  `verify()`; previously such reports were rejected as differing from their
  recomputation (the verdicts were unaffected).

- Gamma coefficients beyond 64 bits: `polynomial_properties`,
  `check_polynomial_family` and the CLI `properties` / `family-check`
  reported no gamma coefficients (and `gamma_positive = false`) for a
  palindromic row whose gamma coefficients do not fit in `i64`; they now use
  the exact `BigInt` routine.
- CLI `family-check --recurrence` accepts coefficients of any size (it used the
  `i64` recurrence search).
- `hstar_inequality_report_bigint` no longer panics (debug) or wraps
  (release) when the supplied dimension is more than one below the degree of
  `h*`; the report has `codegree: None` and a failing `dimension bound` check.
- `tnn_network::verify_path_matrix_certificate` (and
  `CanonicalTotallyNonnegativeProof::verify`) returns `false` for a malformed
  network (a row `lambda[n]` without `n + 1` entries) instead of panicking.
- `interlacing_matrix::lace_matrix*` return `InterlacingMatrixError::SizeOverflow`
  for truncations whose size overflows, instead of panicking.  The size check
  now counts the outer vector of rows as well as the entries (so `block_cols = 0`
  no longer admits any `block_rows`, which panicked with a capacity overflow or
  aborted), rejects more than the new `MAX_LACE_DIMENSION` (`u32::MAX`) rows or
  columns, and the block loops no longer iterate over rows beyond `block_cols`.
  The MCP `check_polynomial_family` `lace` check bounds the rows and the block
  columns each by 16384 (the request fields' descriptions say so) and no longer
  overflows when `block_rows` is `usize::MAX` and `block_cols` is omitted.
- `cyclic_sieving_sequence_reports_bigint` no longer panics when
  `first_index + row` overflows `isize` and no longer allocates a report for
  a huge candidate order: it returns `CyclicSievingError::SequenceIndexOverflow`
  or `CyclicSievingError::OrderTooLarge` (new variants), and
  `cyclic_sieving_report_bigint` rejects an order above the new
  `CYCLIC_SIEVING_MAX_ORDER` (1000000) before allocating.  Candidate orders that
  overflow `isize` were skipped before; they are now `OrderTooLarge`.  The MCP
  `cyclic_sieving_sequence` tool and the CLI report these as errors; the MCP tool
  also requires every positive candidate order to be at most 10000, like
  `cyclic_sieving` (the `offsets` field's description says so).
- `hstar_inequality_report_bigint` no longer overflows `dimension + 1` or
  allocates a vector of the requested length for an absurd `dimension`: a
  dimension above the new `HSTAR_INEQUALITIES_MAX_DIMENSION` (4096), also when
  inferred from a longer input, gives a report with the single failing
  `dimension limit` check.  The MCP `hstar_inequalities` tool (`dimension`) and
  `polytool hstar-inequalities --dimension` reject larger values.
- `recurrence`: budget exhaustion while replaying a certificate
  (`verify_implicit_relation_search`, `verify_representation_search`) is
  `RecurrenceError::BudgetExhausted` instead of `VerificationFailed`;
  `check_kernel_certificate` failures of a tampered certificate (null vector,
  basis witness, rank minor inverse, kernel dimensions) and the replay checks of
  vector descriptions are `VerificationFailed` instead of `InvalidInput`;
  exceeding `max_space_shapes` is `LimitExceeded` and an unknown recurrence
  `sign` is `InvalidInput`.  `Display` texts are unchanged.
- `recurrence`: a `ParseRationalError` or `TransformError` raised while
  mapping or parsing is no longer flattened into an `InvalidInput` string:
  `RecurrenceError::with_context` wraps it in the new
  `RecurrenceError::Context { context, source }` variant, with the same
  `Display` text, and `Error::source` returns the original typed error.
- `tnn_network::CanonicalTotallyNonnegativeProof::evaluated_path_matrix` no
  longer panics on a hand-built network with a malformed `lambda`; it returns
  `None` (see Breaking changes).
- `recurrence_holds_rational` and `recurrence_holds_from_rational` accept
  `rec_len = usize::MAX`.
- Rustdoc: every public function that panics on caller-reachable invalid input
  (zero divisors, non-square matrices, a non-monic or inexact division, an
  `i64` convenience wrapper whose result does not fit) documents it under a
  `# Panics` section.

Maintenance:

- The coordinate maps of the transform registry (`multiply_power`,
  `divide_power`, `affine`, `reversal`, `f_polynomial`, `mobius`) transport
  scalar rules through the forward rules of `ore_algebra::Substitution`
  instead of a separate chain-rule implementation; the transported rules are
  identical (checked against the former implementation on every rule of the
  bundled catalog).  The preserver-image coordinate maps (affine, reversal,
  Möbius) use the same substitutions for their row action and their
  dividend (`ore_algebra::pull_back_substitution`).

- The recurrence implementation is grouped into private submodules by
  concern; all `polytool::recurrence` paths are unchanged.
- Lints are configured in each package's `[lints]` table (`missing_docs`,
  `rust_2018_idioms`, `forbid(unsafe_code)`).
- The README is a landing page; the CLI, library, MCP, web and algorithm
  references moved to `doc/`, and release notes to this file.
- The web page is split into `index.html`, `app.css` and `js/*.js`; serve the
  whole `web/` directory. All web tests live in `web/tests/`
  (`node --test web/tests/*.test.cjs`).
- The `generate_recurrence_benchmarks` example takes an output directory and
  no longer writes into `fixtures/recurrence-benchmarks/`, whose manifest it
  would have truncated to the synthetic fixtures.
- Examples: `bench_bezout_vs_sturm` no longer overflows and passes the
  interlacing arguments in the documented order.
- The MCP server uses `rmcp` 3.8 (was 0.16) and needs Rust 1.89. Tool names,
  descriptions and results are unchanged; input/output schemas encode
  optional fields as `"type": [..., "null"]` instead of `nullable: true` and
  drop the root `title`/`description`; arguments that fail to deserialize are
  reported in-band (`isError: true`) instead of as JSON-RPC errors.

- The lift modules use the spelled-out `ore-algebra` API; the crate's hidden
  short method names (`mul`, `sub`, `eval_n`, `dy`, `x_valuation`, ...) are
  removed.  The lifts' own copies of the modular kernel, the operator
  pseudo-division and the gauge, affine and reversal conjugations are
  replaced by `exact_kernel_vectors_by_group`, `right_pseudo_division`
  (`right_pseudo_division_of_row` for systems), `pull_back` and
  `push_forward`.  Certificates change accordingly: pseudo-division
  multipliers carry the shifted parent leader of every level (possibly more
  exceptional bases, checked exactly), and a preserver dividend is divided
  by its common power of `x` (for a reversal `y^N` uses `N = b + h R`).

Performance:

- `ore-algebra`: integer operands skip the gcd reductions of the rational
  type (sums and products of integers are formed directly), polynomial
  translates use the binomial expansion, compositions translate each
  coefficient once per shift, operators are updated in place, the fits of
  `find_annihilator_system` and the ansatz equations are built without
  rational products, and the modular kernel caches its primes, reduces
  residues from the machine digits and eliminates only over the support of
  each pivot row.  Every result is unchanged (the new
  `tests/integration/ore_algebra_workloads.rs` compares fingerprints of the complete
  outputs of a fixed workload set with recorded ones).  Release timings on
  that set (fastest of five runs): image recurrences of the preserver menu
  shapes 16 to 29 times faster on Eulerian, Narayana and Delannoy rows
  (Eulerian `1 + D` 1.21 s to 0.049 s, Narayana `theta (theta + 1)` 0.38 s
  to 0.020 s) and 4 to 7 times on binomial rows (`1/k!` 27 ms to 3.7 ms),
  annihilator systems 4 to 23 times, difference image annihilators
  (Touchard `Delta`) 5 to 8 times, right pseudo-division of large dividends
  26 to 33 times; the whole set 16.6 s to 2.7 s.
- `linalg`: the exact linear systems and kernels
  (`solve_linear_system`, `solve_linear_system_with_rank`,
  `rational_kernel_with_certificate`) eliminate on integer rows, with the
  fraction-free update `(v * row - t * pivot_row) / previous_pivot` (exact
  division), instead of `Ratio<BigInt>` entries that were reduced by a gcd
  after every operation.  Solving uses forward elimination with the smallest
  pivot row and back substitution on integers (the solution, rank, nullity
  and consistency do not depend on the pivot rows); the kernel keeps the
  Gauss-Jordan pivot order, so the basis, `independent_rows`, the inverse
  minor and the point at which a `RationalKernelLimits` budget is exceeded
  (operation count and coefficient bits, checked on the reduced rational
  values) are exactly those of the rational elimination.  The recurrence fit
  builds its equations without rational products for integer entries.
  Every result is unchanged (the new `tests/integration/linalg_workloads.rs` compares
  fingerprints of the complete outputs of 24 workloads with recorded ones
  from the previous implementation, and unit tests compare against the
  rational reference).  Release timings on that set (best of two runs of
  three, 28.0 s to 1.6 s in all): `solve_linear_system_with_rank` on
  integer, sparse and rational matrices 49 to 67 times faster, kernels 11 to
  28 times, adaptive searches 4 to 38 times (Narayana with the default
  options 14.4 s to 0.38 s, shifted Legendre with `try_laurent` 4.7 s to
  0.28 s), the Hadamard lifts of the 321- and 123-avoiding families 2.7 and
  5.2 times (1.09 s to 0.41 s, 0.95 s to 0.18 s; the rest is the lift's own
  annihilator-system search).
- The default exact real-rootedness test no longer switches large
  one-signed palindromic inputs to the Uspensky path and counts real roots
  directly (signs at infinity only); degree-79 Eulerian, type-B Eulerian and
  Touchard checks are about 10, 15 and 26 times faster (6.9 s to 0.72 s,
  14.5 s to 0.94 s, 4.9 s to 0.19 s).

Additions:

- `polytool recurrence --latex` (alias `--format latex`) prints initial rows
  and the recurrence's starting index, one formula per line. Search JSON
  includes the same presentation in `latex`; coefficients remain expanded.
  `--representations --latex` prints the candidate menu as LaTeX definitions.
  `RecurrenceJson::{to_latex, with_latex}` expose the complete renderer in Rust.
- LaTeX output groups polynomial coefficients, omits unit multipliers, puts
  negative signs outside rational fractions, and handles zero right sides,
  forcing terms and derivatives with subscripted row indices.

- `polytool real-rooted --json` returns only the exact real-rootedness result,
  zero-based input index and degree for each polynomial; the zero polynomial
  has degree `null`. Plain-text output is unchanged.
- Recurrence search reports `verification_equations`, the dense coefficient
  slots checked on held-out rows before cancellation, not an independence count.
- `polytool recurrence --first-index N` uses the requested numbering in every
  output, with skipped input rows still counted. `recurrence-generate` accepts
  the same flag to relabel a record while preserving its generated rows.
  `RecurrenceJson::reindexed` exposes this exact index substitution in Rust.
  `RecurrenceRepresentations::reindexed` also updates complexity and the frontier.

- `recurrence::check_liu_wang_three_term_theorem`: Liu and Wang's Theorem 2.1
  and Corollary 2.4 (Adv. Appl. Math. 38 (2007) 542-560) for lag rules
  `P_n = A_n(x) P_(n-1) [+ V_n(x) P'_(n-1)] + B_n(x) P_(n-2)` with
  `x`-dependent coefficients, every hypothesis decided for all indices:
  degree steps `0` or `1` (half growth), `B_n <= 0` on the real line, on
  `(-inf, 0]` with an exact root-location induction, or on a root window,
  in the identity, divided-by-`x^m`, reversed and gauged coordinates; weak
  interlacing and the certified root region in a
  `RealRootednessTheoremReport` (`theorem: "liu_wang_three_term"`) with
  `verify()`.  It is route 7b of `prove_parent_real_rootedness`
  (`VeroneseParentProofRoute::LiuWangThreeTerm`, lift-summary route
  `liu_wang_three_term`), which settles the parent when the region lies in
  `(-inf, 0]`.
- Iterated real-rootedness preservers: `recurrence::check_iterated_preserver_theorem`
  (theorem `iterated_preserver`, with `recurrence::IteratedPreserverCertificate`
  in the report) proves a first-order rule `P_n = T_n(P_(n-1))` real-rooted
  from the last seed row on when its step is recognized exactly, as an
  identity of Ore operators, as `T_n = a_n(x) S_n` with `S_n` the identity or
  an operator of the preserver menu (`phi(n, D)`, `f(n, theta)`, the Euler
  step, `x^m D^j`, `D^j x^m`) and the multiplier `a_n` real-rooted (fixed
  factors exactly, index-dependent factors of degree `<= 2` by the sign
  checker), with every root in `(-inf, 0]`, `[0, inf)` or on the line, an
  exact degree step, and every earlier seed row checked exactly (zero seed
  rows allowed; the conclusion starts after the last one).  Rows that do not
  follow the rule, as in the 3-Pascal triangle `P_n = (1 + x) P_(n-1)` after
  `P_2 = 1 + 3x + x^2` (OEIS A028262), are covered this way, without a
  special product rule.  A linear multiplier also gives weak interlacing of
  consecutive rows.  An Euler step is applied in its degree-local form
  (`u(n) + v(n) k > 0` for `k <= deg P_(n-1)` instead of `v >= 0`).
  `verify()` replays the operator identity; the parent
  provers use the theorem as route 8 (region `(-inf, 0]`).  Of the 389
  first-order catalog rules, 202 are proved by it.
- Recorded certifications stay valid when the parent provers grow stronger:
  `VeroneseParentProof::is_supported_by` and
  `recurrence::check_recorded_parent_proof` accept a recorded parent proof that
  claims nothing beyond today's result (`not_proved`, or conditional on an
  attestation where the statement is now proved outright; a proved record
  needs the same route, statement and interlacing; attempts may differ), and
  reject one that claims more; `VeroneseSectionCertification::check_against_recomputation`
  and `LiftSummary::is_supported_by` (used by `BasisMapLiftCertification::verify`)
  apply the same rule to whole certifications.  A record proved by a route
  that the current cascade no longer reaches first (for example the paper
  theorem or the root domain, now preceded by the product induction) is
  replayed by that route alone and accepted only when the replay proves the
  parent with the recorded statement and interlacing (also for the
  coefficient family of a basis-map lift).  Recorded Veronese and basis-map
  certificates are kept as regression fixtures
  (`tests/integration/recorded_certifications.rs`).
- Exact quadratic endpoints of root regions: `recurrence::ExactQuadraticEndpoint`
  (`a + b sqrt(d)` as rational strings, with `to_quadratic_number`,
  `from_quadratic_number` and the plain-ASCII `to_plain_text`, e.g.
  `-3-2*sqrt(2)`), the optional `RootEndpoint::exact` field (its rational
  `value` is a strict outer bound, `closed` refers to the exact end), checked
  by `RootInterval::check_exact_endpoints`, with `has_exact_endpoints`,
  `without_exact_endpoints`, `agrees_with_recomputed` (a record without exact
  forms agrees with an exact recomputation), `RootEndpoint::to_exact_text` and
  `format_root_interval_exact` (`[-3-2*sqrt(2), -3+2*sqrt(2)]`; the `Display`
  of `RootInterval` keeps the rational form).  The A008288 (Delannoy) basis-map
  lifts now record `[-3 - 2 sqrt(2), -3 + 2 sqrt(2)]` exactly, and
  `BasisMapLiftCertification::verify` accepts certificates written with or
  without the exact form and rejects a wrong one.  Exact affine images of
  index-dependent intervals keep the exact form; other interval transports
  work on the rational outer interval and drop it.
- OEIS-ready text from any recurrence: `oeis::OeisRecurrencePresentation`
  re-indexes a recurrence (or a `polytool.recurrence.v1` record) to the row
  numbers of an OEIS triangle, read as `oeis::OeisTriangleReading` says (first
  row number, ascending or descending powers, zero trimming, regular-triangle
  padding), and formats the `%e` "Triangle begins:" block
  (`oeis::format_triangle_example`), the `%F` recurrence sentence in plain
  ASCII, and `%t` Mathematica and `%o` PARI/GP programs that list the same
  rows (`OeisText`, schema `polytool.oeis-text.v1`; errors `OeisTextError`).
  Golden tests cover four recurrence shapes; an opt-in test
  (`POLYTOOL_TEST_WOLFRAMSCRIPT=1`) evaluates the Mathematica programs with
  `wolframscript`.  The PARI/GP programs are covered by golden tests only.
  `polytool recurrence-generate` gains `--format
  oeis-example|oeis-formula|mathematica|pari|oeis-json`, and `--first-row` and
  `--regular-triangle` (for these formats and `--format bfile`).  The web
  interface exports `oeis_text_for_recurrence(request)` and
  `generate_oeis_rows(request)` (OEIS-aligned rows and their b-file text,
  `polytool.oeis-rows.v1`, at most 1000 rows or 200000 terms).

- B-files from any recurrence: `oeis::flatten_rows_to_bfile` (with
  `oeis::BFileOptions`, `BFileRowOrientation`, `BFileZeroPolicy`,
  `BFileStoppingRule`, `BFileText`, `BFileError` and `oeis::bfile_row_terms`)
  flattens integer coefficient rows into b-file text with an offset, an optional
  reversed row orientation, a zero-trimming policy and a term cap that never
  splits a row (at most the cap, or the whole row nearest to it).
  `polytool recurrence-generate` gains `--format text|json|bfile` with
  `--offset`, `--max-terms` (rows are generated until the cap is reached when
  neither `--rows` nor `--additional` is given), `--nearest-row`, `--reversed`
  and `--trim-zeros`.  `polytool oeis generate --format bfile` now uses the same
  library function; its output is unchanged.

- Public building blocks of the lifts, for applications that chain lifts
  over their own parent records (previously crate-internal):
  `recurrence::prepare_lift_rule` with `recurrence::PreparedLiftRule`
  (a validated rule with its identifying seeds),
  `recurrence::prove_parent_real_rootedness` with
  `recurrence::ParentRecurrenceRecord` (the parent provers),
  `recurrence::find_bounded_root_region_report` (a replayable theorem report
  for a bounded root interval) and
  `PreserverParentLibrary::add_parent_record` (one named parent record).

- Computed gamma and Veronese image rules:
  `recurrence::GammaLiftParent::gamma_polynomial_recurrence` gives a runnable
  rule with seeds for the gamma polynomials of a palindromic parent, from the
  gamma transport of its rule (`transport_gamma`), and
  `recurrence::VeroneseSectionCandidate::section_recurrence` (options
  `VeroneseSectionRecurrenceOptions`) one for `lambda(n) V_(r,j)(P_(n+s))`,
  from the transported section system and
  `ore_algebra::find_component_annihilator`, or
  `RecurrenceError::BudgetExhausted`.  Both are normalized like the image
  rules: rows at bases where the relation is not proved (below the parent's
  identifying rows, roots of the division multiplier or of the content) are
  checked exactly and kept as seeds where the relation fails there.
  Callers that previously fitted rules to the lifted rows can use them
  instead; on known gamma and Veronese lifts the computed rules give the
  same rows, and most Veronese sections that timed out with fitted rules now
  finish in well under a second.

- OEIS catalog: 43 more entries (860 in all), each a supplied recurrence
  validated term by term against the OEIS data. Among them are 10 entries
  whose recurrences the adaptive search now finds only through its
  left-hand-side variation, with a left-hand factor in `n` alone (`n`,
  `n ± 2n^2`) and zero constant term: A085880, A088617, A101919, A102537,
  A120986, A243662, A280580, A281000, A390725, A391045.

- OEIS catalog real-rootedness flags: a record may carry
  `"real_rootedness": {"status": ..., "as_of": "YYYY-MM-DD"}` (schema
  `oeis::OeisCatalogRealRootedness`, `OeisRealRootednessStatus::{LeanProved,
  KnownNotRealRooted}`; absent means unknown), read with
  `OeisSequenceDefinition::real_rootedness()` and listed by
  `oeis::entries_with_real_rootedness_flag()`; `oeis info` and `oeis list
  --json` report it.  `lean_proved` records that every row is zero or
  real-rooted by a machine-checked Lean proof made outside polytool, for a
  definition whose rows were shown equal to the catalog rows for every index
  (same recurrence normal form after the aligning index shift, nonvanishing
  leaders, exact agreement of the initial rows).  The bundled catalog flags 753
  entries `lean_proved` and A122431 `known_not_real_rooted` (its row
  `3 + 3x + x^2`).  The flag is never reported as a polytool proof.
- OEIS catalog evidence records: a record may carry, after `real_rootedness`,
  `"evidence": {"strongest": ..., "rows_checked": N, "first_failure": {...},
  "as_of": "YYYY-MM-DD"}` (schema `oeis::OeisCatalogEvidence`,
  `OeisEvidenceProperty::{RealRooted, UltraLogConcave, LogConcave, Unimodal,
  NoProperty}`, `OeisEvidenceFirstFailures`): the strongest property that holds
  on every one of the first `rows_checked` rows (exact, none skipped) and the
  first failing row of each stronger property.  Read with
  `OeisSequenceDefinition::evidence()` (`oeis::OeisEvidence`), computed with
  `OeisSequenceDefinition::compute_evidence`, `oeis::OeisEvidenceAccumulator`
  and `oeis::row_has_evidence_property`; `oeis info` and `oeis list --json`
  report it.  New CLI `polytool oeis evidence [A-number...|--all] --rows N
  [--write] [--per-entry-timeout-seconds S]` computes and records it.  It is
  evidence about finitely many rows, not a proof, and separate from the
  `real_rootedness` flag.  `OeisCatalogRecord` has the new field `evidence` and
  `OeisCatalogError` the variants `InvalidEvidenceDate` and
  `InconsistentEvidence`.  The bundled data file holds no evidence records yet.
- Parent provers: a Veronese, Hadamard-factor, row-factor or gamma lift parent
  whose rule, first index and initial rows equal a `lean_proved` catalog entry
  exactly gets the verdict `conditional_on_attestation` with the label
  `oeis_catalog:<A-number>:lean_proved` (the caller-attestation mechanism),
  provided polytool proves that every parent row has coefficients of one sign
  (nonnegative seeds, positive `x`-free leader, and nonnegative combined
  coefficient weights under an inductive degree bound, shown exactly in a
  falling-factorial basis).  Used directly as parents, 138 flagged entries
  that no polytool route proves become conditional.
- `polytool oeis add --recurrence-json FILE [--prefix-rows P]` records a
  supplied `polytool.recurrence.v1` recurrence without a search, after
  checking every OEIS term exactly through the catalog's row generator; new
  provenance source `supplied_recurrence` (status `validated`, with
  `checked_terms`, `terms_source` and the last compared row).  The catalog
  gains 43 such families (817 entries).  `OeisCatalogError` gains
  `InvalidSuppliedProvenance` and `InvalidRealRootednessDate`, and
  `OeisProvenanceSource` gains `SuppliedRecurrence`.
- Hadamard-factor lifts: `recurrence::find_hadamard_factor_lifts` writes the
  input rows as `Q_n = lambda(n) sum_k u(n, k) p(n, k) x^k` with `u` from a
  menu (`binom(n + a, k + b)`, `k!`, `1/k!`, `(n - k)!`, `1/(n - k)!`,
  `(alpha)_k`, `1/(alpha)_k`, optionally products of two) and a parent with a
  smaller rule, certifies the identity for every index by conjugating the
  input relation and dividing it by the parent relation
  (`HadamardFactorCertificate`, replayable), transfers real-rootedness by the
  Pólya--Schur characterization of multiplier sequences and runs the parent
  provers; report `polytool.recurrence-hadamard-factor-lifts.v1` with a
  `lift_summary` per lift (new `LiftOperation::HadamardFactor`).  The Narayana
  and type-B Narayana triangles are proved end to end.
- Gamma lifts: `recurrence::find_gamma_lifts` and `certify_gamma_lift`
  recognise `Q_n = lambda(n) Gamma_(n+s)(c z)` with `Gamma_m` the gamma
  polynomial of a palindromic parent (menu `GammaLiftParent::standard_menu`:
  Eulerian, type-B Eulerian, Narayana; also
  `GammaLiftParent::one_over_k_eulerian_symmetric_part`), certify the parent
  symmetry for every row by the reversal induction and the identity by
  pseudo-division of the input relation by the transported gamma rule
  (`GammaLiftCertificate`, replayable), and transfer real-rootedness with
  roots `<= 0` by the gamma criterion; reports
  `polytool.recurrence-gamma-lift.v1` and `polytool.recurrence-gamma-lifts.v1`
  (new `LiftOperation::GammaPolynomial`).  The peak (and valley) polynomials
  A008303 are proved from the Eulerian polynomials.
- Adaptive recurrence search: left-hand side variation.  After the two
  historical passes (whose results and candidate counts are unchanged), a
  third complexity-ordered stage tries left-hand factors `x^e f(n, t)`
  (`RecurrenceOptions::leader_x_power`, `e <= max_laurent_x_power`) and
  normalizations of `f` on a coefficient other than its constant term, so
  factors such as `n` (shifted Legendre) are reached without
  `try_denominator`.  `AdaptiveSearchOptions::with_laurent` toggles it; the
  CLI has `--no-laurent` and `--max-laurent-x-power`, the MCP recurrence
  tools `try_laurent` and `max_laurent_x_power`.
- Left-hand factors `x^e f(n)` in the theorem checks and lifts: a rule whose
  left-hand factor is `x^e f(n)` (`e >= 1`, `f` free of `x`, as the adaptive
  search stores it) and whose `x^e` divides every right-hand coefficient is
  normalized exactly to `f(n) P_n = sum (c / x^e) D^d P_(n-r)` (the same rows)
  before the three-term, Liu--Wang, derivative-lag and Ma--Wang checks, the
  parent provers of the lifts, the shared lift rule preparation (Hadamard,
  row-factor, basis-map, gamma and preserver-image lifts), the Veronese-section
  preparation and the Rolle root-domain matcher.  The new record
  `recurrence::LeftHandFactorNormalization` (`x_power`, `original_rule`,
  `normalized_rule`, `statement`; `from_recurrence`, `normalized_recurrence`,
  `verify`) appears in the new optional fields
  `RealRootednessTheoremReport::left_hand_factor_normalization` and
  `VeroneseParentProof::left_hand_factor_normalization` (omitted from the JSON
  when no normalization was applied, so existing reports are unchanged);
  `verify()` re-derives it.  When `x^e` does not divide the right-hand side
  the division happens only on the rows, and the checks report
  `not_applicable` (the lifts `Unsupported`) with that reason.
- Preserver-image lifts: `recurrence::find_preserver_image_lifts` and
  `certify_preserver_image_lift` recognise `Q_n = lambda(n) T_n(P_(n+s))` for
  a proved parent `P` (`PreserverParentLibrary`: named families, optionally
  OEIS catalog entries) and an operator `T_n` of a menu (`PreserverOperator`:
  `f(n, theta)`, `phi(n, D)`, `D^j o x^m`, `x^m D^j`, affine, reversal,
  Möbius, hypergeometric multipliers, general Weyl operators without a
  theorem); the identity is certified by pseudo-division of the gauged input
  relation composed with (or conjugated through) the operator by the shifted
  parent relation, with row annihilators for a remainder, or by the Hadamard
  conjugation (`PreserverImageCertificate`, replayed from the recorded rules
  and seeds); side conditions are decided exactly for every `n`; reports
  `polytool.recurrence-preserver-image.v1` and
  `polytool.recurrence-preserver-image-lifts.v1` (new
  `LiftOperation::PreserverImage`), with the Lean route and RealRooted
  declarations of each theorem and an interlacing claim
  (`PreserverInterlacingClaim`, Hermite--Kakeya--Obreschkoff transfer of the
  parent's proved interlacing for operators independent of `n`).
- Ma--Wang interval theorem: `recurrence::check_ma_wang_interval_theorem`
  (theorem `ma_wang_interval`, report
  `polytool.recurrence-real-rootedness-theorem.v1`) for first-order rules
  `f(n) P_n = c_0(n, x) P_(n-1) + gamma(n) (x - L)(x - U) P'_(n-1)`,
  `deg_x c_0 <= 1`, `L < U` rational: every row real-rooted with every root in
  `[L, U]` and weak interlacing of consecutive rows, by the exact two-endpoint
  criterion of Ma and Wang (EJC 15 (2008) R17) in the closed form of RealRooted
  (`affineEndpointStep_closed`), with the endpoint multiplicities tracked
  exactly through the induction (sign checker between endpoint hits, and the
  lattice argument for affine thresholds with an infinite hit sequence); a
  failing threshold names the row that leaves the interval.  It is a new parent
  route (`VeroneseParentProofRoute::MaWangInterval`, lift-summary route
  `ma_wang_interval`) when `U <= 0`, run after the derivative-lag theorem.
- Preserver-image lifts with interval parents: `PreserverParentRegion::Interval`
  and `PreserverParent::interval_proof` (the Ma--Wang interval theorem, or the
  three-term theorem with a root region), and the certification field
  `PreserverImageCertification::interval_parent_proof` (replayed by
  `verify()`).  Affine, reversal and Möbius maps and the Rolle operators give
  the exact image of the parent interval (lift-summary routes
  `ma_wang_interval` and `three_term_interval`); multipliers and `phi(D)` use
  their ray theorems only.  The named Chebyshev and shifted Legendre parents
  are now interval parents.
- Preserver-image operator `PreserverOperator::EulerStep` and shape
  `PreserverOperatorShape::EulerStep`: the Euler step
  `kappa (theta + a)(theta + b) + x (u + v theta)` with the side conditions of
  RealRooted `IsPFPolynomial.generalStep_of_natDegree_le` (`kappa, a, b > 0`,
  `u > 0`, `v >= 0`, negative comparison defect), decided exactly for every
  `n`; region `(-inf, 0]`, no interlacing claim.
- New standalone crate `ore-algebra` (`crates/ore-algebra`, dependencies
  `num-*` only): the exact Ore algebra of shifts and derivatives
  (`BivariatePolynomial`, `OreOperator`, the Euler form), moved out of
  `recurrence::implicit` with unchanged behaviour, plus right
  pseudo-division, maps between sequences with the transport of annihilators
  (`RowMapStep`, `pull_back`, `push_forward`: Weyl operators, gauges, affine
  maps, reversals, coefficient multipliers), jointly invariant systems of
  additional annihilators of recurrence-defined rows
  (`find_annihilator_system`), and runnable image annihilators found by
  push-forward or as common left multiples from an increasing ansatz with an
  exact modular kernel (`find_image_annihilator`), each with an identity
  certificate that replays on its own.
- `ore-algebra`: the variable shift `E f(x) = f(x + 1)`
  (`DifferentialDifferenceOperator`, pseudo-division by a recurrence and in
  `E`), the falling-factorial basis change with its conjugation
  `x -> x (1 + D)`, `E -> 1 + D` and Euler form, maps with `E` and certified
  image annihilators (`DifferenceRowMapStep`, `pull_back_difference`,
  `find_difference_image_annihilator`), Laurent coefficients in `x`
  (`LaurentOreOperator`: clearing, reversal, power gauge and dilation as
  conjugations), and substitutions as first-class operations
  (`Substitution`: affine, reversal, weighted Möbius, `f`-polynomial, power
  gauge, with row maps, inverses, pullbacks and forward rules).
  certificate that replays on its own; right pseudo-division of a row of
  operators by a square system with leader `g(n) S^k I`
  (`right_pseudo_division_of_row`, `system_index_only_leader`) and runnable
  scalar annihilators of one component of such a system
  (`find_component_annihilator`, `ComponentAnnihilatorCertificate`, the
  identity `w(n) (M e_c) = sum_b H_b o Phi_b`).
- Image recurrences: `recurrence::image_recurrence_of_operator` computes a
  runnable rule (top shift free of derivatives, leader decided nonzero after
  the seeds) for `Q_n = lambda(n) T_n(P_(n+s))` from a runnable parent rule,
  for a Weyl operator, an affine, reversal or Möbius map, or a coefficient
  multiplier `x^k -> u(k) x^k` (`ImageOperatorSpecification`, `ImageRowMap`,
  `ImageGauge`), with seeds computed as `T_n(P_n)` and an
  `ImageRecurrenceCertificate` (the identity `w E = H o L + Z o A`, the
  invariance of auxiliary annihilators, exceptional bases checked on rows,
  replay) that `verify()` recomputes; schema
  `polytool.image_recurrence.v1`.  When no runnable rule is found within the
  budget the result is `RecurrenceError::BudgetExhausted`.  For example
  `A_n + A_n'` (Eulerian) gets an order-2 rule, `theta (theta + 1) N_n`
  (Narayana) and the `1/k!` image of the binomial rows (Laguerre) order-1
  rules.  Preserver-image candidates convert to image specifications
  (`ImageRowMap::try_from(&PreserverOperator)`, every operator except the
  multipliers that depend on `n`;
  `PreserverImageCandidate::image_operator_specification` and
  `image_recurrence`), and with `PreserverImageOptions::image_rule` a
  certified preserver image carries its computed rule
  (`PreserverImageCertification::image_rule`, replayed by `verify()`).
- Basis maps and basis-map lifts: `recurrence::BasisMap` (the map
  `T_P(u^k) = P_(i0 + k)` of a recurrence-defined family as a serializable
  value, with `apply`, the exact triangular inverse `expand`, `tail` and the
  intertwining relation with multiplication by `u`,
  `BasisMapIntertwining`); `check_basis_map_preserves_pf` decides exactly the
  hypotheses of the basis-map theorems (geometric, eventually geometric,
  constant- and affine-current order-two, ray and interval differential,
  Hermite-type and index-dependent scalar families) and reports source and
  target intervals with exact quadratic endpoints (`QuadraticNumber`,
  `AlgebraicInterval`; for example `[-1 - sqrt(2), 0]` for A035607), exact
  counterexamples for maps that do not preserve, and RealRooted declarations
  (schema `polytool.recurrence-basis-map-theorem.v1`);
  `certify_basis_map_lift` certifies `Q_n = T_P(R_n)` for all `n` by
  transporting the coefficient rule through the companion form of `T_P` and
  pseudo-dividing the input rule (`BasisMapDivisionCertificate`, replayed by
  `verify()`), and proves the coefficient roots in the source with the
  parent provers on affinely transported families
  (`polytool.recurrence-basis-map-lift.v1`, new `LiftOperation::BasisMap`);
  `find_basis_map_lifts` searches a `BasisMapLibrary` (by default the admitted
  maps of the OEIS catalog; `polytool.recurrence-basis-map-lifts.v1`), and
  `apply_basis_map_to_family` builds and certifies the rule of an image
  `T_P(R)` (`polytool.recurrence-basis-map-image.v1`): transported for a map
  of order one, computed from the transported system for higher order
  (`BasisMapImageConstruction::Eliminated`), fitted only when that finds
  nothing within its budget.
- `sequences::literature::peak_polynomials_bigint` and
  `peak_polynomials_iter` (permutations by peaks, A008303), and library
  recurrences returned as `(Recurrence, seeds, first_index)`
  (`literature::RecurrenceWithSeeds`): `peak_polynomials_recurrence`,
  `one_over_k_eulerian_symmetric_part_a_recurrence` and
  `one_over_k_eulerian_symmetric_part_b_recurrence` (second-order rules of the
  symmetric decompositions of the `1/k`-Eulerian polynomials, derived in the
  rustdoc).  With the `a_n` rule the symmetric-companion lift proves the
  symmetric parts real-rooted for `k = 2, 3`.
- Row-factor lifts: `recurrence::find_row_factor_lifts` detects
  `Q_n = F(x)^(alpha n + beta) S_n` from exact row factorizations, certifies it
  by substituting into the input relation (`RowFactorCertificate`, replayable),
  checks `F` once and proves the cofactors with the parent provers; report
  `polytool.recurrence-row-factor-lifts.v1` (new `LiftOperation::RowFactor`).
- Exact sign decisions for an integer index (`integer_range_sign`,
  re-exported at the crate root): `decide_index_polynomial_sign`,
  `decide_index_rational_function_sign` and `..._with_budget` decide
  `f(n) > 0`, `>= 0`, `< 0`, `<= 0`, `!= 0` or `= 0` for every integer `n` of
  an `IntegerRange` (`[first, last]` or `[first, +inf)`), `f = p / q` with
  exact rational coefficients.  The result (`IndexSignDecision`) is `holds`
  with a replayable `IndexSignCertificate` (Taylor-shift coefficients of one
  sign, or exact signs at sample indices between Sturm-isolated integer root
  windows; `verify()` replays it), `fails_at` with the smallest failing index
  and the exact value (`null` where the denominator vanishes), or `undecided`
  only over the `IndexSignBudget` (degree 64, 100000 bisection steps by
  default).  Huge roots are located by bisection, never by enumeration.
  Serialized with exact integer and rational strings.
- Common lift summary: `recurrence::LiftSummary` (operation and parameters,
  parent rule and seeds with gauge and index shift, identity status, root
  transfer with the parent and input root regions as `RootInterval`s, the
  transfer hypotheses with their exact sign decisions, parent proof status and
  route, the verdict of the shared `lift_verdict` (`proved`,
  `conditional_on_attestation`, `open`, or `route_failed`, which says nothing
  against the input), and `lean_replay`).  It is
  an additive field `lift_summary` of each lift in
  `polytool.recurrence-veronese-lifts.v1` (computed by
  `VeroneseSectionLift::lift_summary`), of
  `polytool.recurrence-veronese-certificate.v1`
  (`VeroneseSectionCertification::lift_summary`, an `Option` so that older
  records still deserialize; `verify()` checks it against
  `recompute_lift_summary`) and of each lift in
  `polytool.recurrence-symmetric-companion.v1`
  (`SymmetricCompanionLift::lift_summary`, likewise optional).  No existing
  field is renamed or removed, so the schema tags are unchanged; the new
  public field makes struct literals of `VeroneseSectionCertification` and
  `SymmetricCompanionLift` need `lift_summary`.
- Interlacing as a proved lift property: `LiftSummary::input_interlacing`
  (`LiftInterlacingClaim`: `proved` with a `LiftInterlacing` of kind, an
  `InterlacingOrientation`, `from_index` and a
  `LiftInterlacingJustification` with the theorem and its premises, or
  `not_proved` with the reason), set with
  `LiftSummary::with_input_interlacing`; the verdict does not depend on it.
  The parent provers record the interlacing their route concludes in the new
  field `VeroneseParentProof::interlacing` (window theorems, three-term,
  Liu--Wang, derivative-lag and Ma--Wang checks, all `P_(m-1) << P_m`).
  Transfer rules: the Hermite--Kakeya--Obreschkoff rule for operations free
  of `n` that preserve real-rootedness on the whole line (preserver images,
  Hadamard multiplier sequences such as `1/k!`, basis maps with a whole-line
  map theorem; weak, `unordered`); Athanasiadis--Wagner (arXiv:2404.12989,
  Corollary 5.6(b)) for the Veronese certifications (weak, directed); a
  common real-rooted factor for row factors with a constant exponent.
  `n`-dependent operators, gamma lifts and symmetric companions claim
  nothing.  The `lift_summary` JSON gains the required field
  `input_interlacing`, so summaries serialized before this change no longer
  deserialize (`lift_summary` itself is new in this release).
- The sign hypotheses of the lifts use the exact checker: the
  symmetric-companion hypotheses `a_n >= 0`, `0 <= delta_n <= c_n` (formerly
  unresolved for degree above one unless the Taylor shift had one-signed
  coefficients) and the coupling `epsilon_n != 0` are decided for every
  degree, a failure naming the smallest failing index; the Veronese gauge
  check and the root-domain helpers behind the Rolle and gamma certificates
  (index-polynomial signs, nonvanishing leaders, now via the gcd of the
  leader's coefficients) decide signs at every integer index instead of using
  a sufficient Taylor-shift test.
- `recurrence::certify_veronese_section_lift` certifies one candidate
  Veronese-section lift `Q_n = lambda(n) V_(r,j)(P_(n+s))` for inputs with
  index-dependent coefficients and derivatives: the parent rule is transported
  to the section matrices (`x -> X`, `D -> DD`, an algebra homomorphism), the
  input relation is pseudo-divided by it, and a zero remainder with exact
  checks at the finitely many exceptional bases proves the identity for every
  `n` (`VeroneseForwardDivisionCertificate`, replayed by `verify()`).  The
  parent is then proved by the periodic-product rule, a canonical paper
  theorem, an unconditional root-domain claim (e.g. Eulerian through the
  `f`-polynomial), or conditionally by a caller-supplied attestation.  Verdicts
  keep the identity, the parent proof and Lean replay (`not_attempted`) apart;
  schema `polytool.recurrence-veronese-certificate.v1`; MCP tool
  `certify_veronese_section_lift`.  Example: the even sections of the Eulerian
  polynomials are proved real-rooted this way.
- Real-rootedness theorems for recurrences with every hypothesis checked
  exactly (`recurrence::check_three_term_recurrence_theorem`,
  `recurrence::check_liu_wang_theorem`, report
  `RealRootednessTheoremReport`, schema
  `polytool.recurrence-real-rootedness-theorem.v1`, replayed by `verify()`).
  The three-term theorem covers `P_n = (a_n x + b_n) P_(n-1) - c_n P_(n-2)`
  (orthogonal-polynomial recurrences: simple real roots and strict
  interlacing when `a_n != 0` and `c_n / (a_n a_(n-1)) > 0`, with interlacing
  seeds), also after the coordinate change `y = 1/(x + v_0)` when the last
  coefficient is `c_n (x + v_0)^2`, and certifies an optional root region by
  a positive-ratio (chain-sequence) induction.  The Liu--Wang theorem (Adv.
  Appl. Math. 2007, Theorem 2.1 with `g = f'`) covers
  `P_n = a_n(x) P_(n-1) + b_n(x) P'_(n-1)` with every root kept in
  `(-inf, 0)`.  Hypotheses on rational functions of `n` go through the index
  sign checker; a failing hypothesis names the smallest failing index.  Both
  are new parent routes of `certify_veronese_section_lift`
  (`VeroneseParentProofRoute::{ThreeTermRecurrence, LiuWang}`, lift-summary
  routes `three_term_recurrence` and `liu_wang`), run after the root-domain
  route: the even sections of the Narayana polynomials (A001263, order-two
  parent, through `y = 1/(x - 1)`) and of the type-B Eulerian polynomials
  (A060187) are now proved real-rooted, and the Eulerian parent is proved by
  Liu--Wang when the root-domain route is switched off.
- The three-term and Liu--Wang checks move their induction start up to
  `RealRootednessTheoremOptions::maximum_start_delay` (default 3) rows past
  the supplied seeds when the theorem fails at the seeds; the skipped rows
  enter as seed rows checked exactly, the report records the delay in the new
  field `start_delay` (omitted from the JSON when zero) and `verify()`
  replays it.  The parent provers' root-domain route moves the parent's first
  index the same way.  The Eulerian and 1/k-Eulerian rules from `A_0 = 1`
  (where `A_1 = A_0`) are now proved without shifting the start by hand.
- Liu--Wang derivative-lag theorem:
  `recurrence::check_liu_wang_derivative_lag_theorem` (theorem
  `liu_wang_derivative_lag`) for second-order rules
  `f(n) P_n = c_0 P_(n-1) + c_1 P'_(n-1) + c_2 P_(n-2)`: strict interlacing of
  consecutive rows and every root `< 0` when the derivative and lag
  multipliers vanish at `0`, are nonpositive left of `0` (one of them
  negative there), `A_n(0) > 0`, the degree grows by one, and the two seed
  rows of the induction strictly interlace, each decided exactly for all
  `n`.  It mirrors the RealRooted row routes `halfGrowth`
  (`derivLag_strictInterl_of_nonnegCoeffs`) and `sign` (three-term rules),
  with nonnegative coefficients replaced by the root-location induction.
  When `x^e` divides the two seed rows it proves the rows divided by `x^e`
  (roots in `(-inf, 0]`, weak interlacing).  Proved: Delannoy A008288, deco
  A144438 (and the deco rows with `w = 2`), A046739 and derangement
  excedances A271697 (start moved two rows, gauge `x`); binomial Eulerian A046802 fails the lag sign at `n = 2`.  New
  report fields `lean_route` and `lean_declarations` (omitted when empty)
  record the mirrored RealRooted route; new parent route
  `VeroneseParentProofRoute::LiuWangDerivativeLag` (lift-summary route
  `liu_wang_derivative_lag`), run after Liu--Wang.  A theorem conclusion no
  longer extends the interlacing claim back over a zero seed row.
- Hadamard-factor lifts remove a division remainder with an invariant row
  annihilator of any first-order parent (an operator `A(n)` with an exact
  identity `nu A(n + 1) T(n) = B A(n)` under the parent step and exact row
  checks; new optional certificate fields `row_annihilator_step_multiplier`,
  `row_annihilator_step_quotient`, `row_annihilator_start_base`,
  `row_annihilator_restart_bases`), not only of product parents.  The Baxter
  triangle A056939 (Hoggatt rows with `m = 3`) is now proved end to end:
  factor `binom(n + 2, k + 1)`, hypergeometric parent proved by Liu--Wang.
- Hadamard-factor lifts also remove a division remainder for parents of order
  two or more, `g(n) P_(n+k) = sum_(i < k) T_i(n) P_(n+i)`, with an invariant
  row-annihilator system on the windows `(P_n, ..., P_(n+k-1))`: generators
  `A^(l)` of shift below `k` with exact identities
  `nu_l N(A^(l)) = sum_j B_(l,j) A^(j)` under the companion step
  `N(A) = g S A - A_(k-1)(n + 1) L`, exact base and restart row checks, and
  `mu r = sum_l Z_l A^(l)`.  New optional certificate field
  `row_annihilator_system` (types `HadamardAnnihilatorSystem`,
  `HadamardAnnihilatorGenerator`); the schema stays v1 and the first-order
  path is unchanged.  The generators are guessed from the parent rows by
  modular kernel computations and checked exactly.  This certifies the
  `binom(n + 1, k)` identities of the descent polynomials of 321-avoiding
  permutations and the peak polynomials of 123-avoiding permutations, and the
  Baxter triangle is now also proved through its second-order (Jacobi)
  parent.
- Symmetric-companion lifts: `recurrence::find_symmetric_companion_lifts`
  takes a palindromic sequence `A_n` (scalar recurrence, derivatives allowed,
  with seeds and a symmetry schedule `d_n = d_0 + n - n_0`, supplied or
  inferred) and searches parameters `a_n, b_n, c_n` (degree at most 1 in `n`)
  such that the reconstructed companion `B_n = [A_(n+1) - U_n A_n]/(epsilon_n x)`
  makes `P_n = A_n + x B_n` satisfy `P_(n+1) = (a_n + b_n x) P_n + c_n x (1-x) P_n'`.
  Certificates (`SymmetricCompanionCertificate`, replayed by
  `verify_symmetric_companion_certificate`) prove the identity for every `n`
  by exact operator identities; the interlacing-preservation route
  (Brändén--Solus) is reported separately with its sign and seed hypotheses
  (`a_n >= 0`, `0 <= delta_n <= c_n`, nonnegative interlacing seed pair).
  Schema `polytool.recurrence-symmetric-companion.v1`.
- `sequences::literature::one_over_k_eulerian_polynomials_rational` and
  `one_over_k_eulerian_symmetric_parts_rational`: the `1/k`-Eulerian
  polynomials (`A_(n+1) = (1 + k n x) A_n + k x (1-x) A_n'`, exact rational
  `k`) and their symmetric decompositions.
- `approximate_real_roots_bigint_coeffs` (the `i64` `approximate_real_roots`
  now calls it) and `linalg::check_total_positivity_bigint` (bounded-minor
  total positivity with `BigInt` entries, sharing one kernel with the `i64`
  version); both are re-exported at the crate root.
- `factorization`: exact irreducible factorization over Q.
  `irreducible_factorization_bigint_coeffs` / `_rational_coeffs`
  (`_with_budget`) return a `RationalPolynomialFactorization` (constant and
  primitive integer factors with multiplicities; Yun squarefree decomposition,
  Berlekamp modulo a small prime, Hensel lifting, Zassenhaus recombination);
  `irreducible_factorization_monic_bivariate` (`_with_budget`) factors a
  polynomial monic in its first variable, with multiplicities (interpolated
  squarefree decomposition, a squarefree specialization and Hensel lifting).
  Errors are `PolynomialFactorizationError`.
- Veronese-section lifts: `recurrence::find_veronese_section_lifts` takes a
  constant-coefficient, derivative-free recurrence for `Q_n(y)` with its
  initial rows and returns parent recurrences `P_n(x)` with an exact identity
  `Q_n = V_(r,j)(P_n)` (the coefficients of `x^(rk+j)`), found by factoring
  `chi(L, x^r)` for the input characteristic polynomial `chi` and solving for
  the parent seeds exactly.  If every parent row is real-rooted with
  coefficients of one sign, every `Q_n` is zero or real-rooted; each lift
  reports exact checks of its first parent rows, and parents
  `P_(n+k) = c(x) P_n` (including every order-one parent) with real-rooted,
  one-sign `c` and seeds are proved outright.  Report types
  `VeroneseSectionLiftReport`, `VeroneseSectionLift`,
  `VeroneseSectionLiftStatus`, `VeroneseSectionLiftRejection` (JSON schema
  `polytool.recurrence-veronese-lifts.v1`); CLI `recurrence-veronese-lifts`;
  MCP tool `find_veronese_section_lifts`.
- Lazy row iterators.  `recurrence::RecurrenceRowIterator` (made with
  `Recurrence::generate_rows_rational_iter(initial_rows, first_index)`) yields the seed
  rows and then one exactly evaluated row per `next`, with
  `Item = Result<Vec<BigRational>, RecurrenceEvaluationError>`.  It evaluates
  nothing until a row is requested, keeps only the last `max_offset()` rows
  (plus unyielded seeds), can be paused and continued (`by_ref().take(k)`),
  yields a step error once and then ends (`FusedIterator`), and exposes
  `first_index`, `next_index`, `rows_yielded`, `steps_evaluated`,
  `history_limit` and `retained_row_count`.
  `Recurrence::generate_rows_rational` now collects a prefix of it (same rows,
  same errors).
- `oeis::OeisSequenceDefinition::{generate_rows_iter, generate_rows_from_iter}` and
  `oeis::OeisRowIterator` (`Item = Result<Vec<BigInt>, OeisSequenceError>`):
  lazy catalog rows over the shared kernel, with the authoritative prefix,
  displayed row indices, typed nonintegral errors and triangle padding of
  `generate_rows`, which now collects from it (`generate_rows_from` and
  `flattened_offset_for_row` no longer hold the skipped rows).  An error is
  reported when its row is reached, so with several failures the earliest row
  wins (the batch form used to report a step failure before an earlier
  nonintegral row).
- Lazy named families over the same kernel, yielding member `n` as the `n`-th
  item: `sequences::{eulerian_polynomials_iter, type_b_eulerian_polynomials_iter,
  chebyshev_polynomials_t_iter, chebyshev_polynomials_u_iter,
  hermite_polynomials_iter}` and
  `sequences::literature::{delannoy_polynomials_iter,
  delannoy_square_polynomials_iter}` (`sequences::PolynomialFamilyRowIterator`).
  The batch generators are unchanged.
- Example `lazy_rows`, and the integration tests in `tests/integration/lazy_rows.rs`.

- `Display` and `std::error::Error` for `linalg::RationalKernelError`.
- New error types `ParsePolynomialError` and `CyclicSievingError` (see above).
- New module `pf_network`: height-shift-invariant planar networks
  (`HeightInvariantNetwork`, `PfStep`, `PfStepType`) with an exact planarity
  test, `build_pf_rows_certificate` / `PfRowsCertificate` (rows plus
  explicitly rebuilt Toeplitz windows), and `recognize_pf_network`, an exact
  column-by-column search over minimal planar supports with step-length,
  rise and budget bounds.  A certificate proves that every matched row is a
  Pólya frequency sequence (Brenti 1995): real-rooted with nonpositive zeros.
  CLI `pf-network`, MCP tool `recognize_pf_network`.
- New module `left_production` (Chen--Fu--Ruan, arXiv:2512.08369):
  `left_production_matrix`, `triangle_from_left_production_matrix`,
  `unified_network_toeplitz_window`, `check_production_tnn`,
  `LeftProductionCertificate::verify` and `check_left_production_matrix`.  A
  TNN left production matrix certifies PF rows and a TNN triangle and
  reversal for the supplied prefix; the report includes a negative-minor
  witness on failure and an explicit planar network on success.  CLI
  `left-production`, MCP tool `check_left_production_matrix`.

- New module `real_rooted_enumeration`:
  `enumerate_real_rooted_integer_polynomials_bigint` enumerates all
  real-rooted integer polynomials of fixed degree with at least three
  prescribed leading coefficients (Greaves--Syatriadi `AllRealRooted`, with
  certified exact endpoints instead of floating point), with node, result and
  coefficient-bit budgets; the kernel
  `real_rooted_antiderivative_integer_constants_bigint` (and
  `..._constant_multiples_bigint`) returns the integer shifts making an
  antiderivative real-rooted.  CLI command `enumerate-real-rooted`.

- `recurrence::find_recurrence_representations_rational`: bounded menus of
  candidate recurrence representations (lags, derivatives, polynomial
  coefficients).
- `recurrence::{find_recurrence_spaces, verify_recurrence_spaces,
  ConstantLagSource, IndexedLagSource}`: complete bounded recurrence spaces
  with exact certificates and replay, automatic right-hand-side degree
  bounds, collective leaders and polynomial-index propagation.
- CLI `--space` / `--verify-space`, matching MCP tools, and a guided
  full-search mode in the web app.
- Recurrence spaces: optional request field `coefficient_rescaling`
  (`recurrence::RecurrenceCoefficientRescaling`, kind `factorial_power`)
  certifies complete spaces for `Q[n] = T_m(P[n])`, `T_m(X^k) = X^k/(k!)^m`,
  from `r(U+m(A+J)+1)` residuals of a constant-index source; results carry a
  replayable `rescaling_bound` (`RecurrenceRescalingBound`).
- `recurrence::{RecurrenceTransformation, DegreeSchedule, transform_recurrence,
  verify_recurrence_transform}`: exact coordinate changes (`x^r`
  multiplication/removal, reversal, affine and Möbius maps, `f`-polynomial,
  gamma coordinates, symmetric decomposition) with inverses, image conditions
  and affine degree schedules on explicit index domains; exact transport of
  derivative recurrences (a vector system for the symmetric decomposition);
  replayable `polytool.recurrence-transform.v1` reports keeping the
  transported rule and an independent fit separately.  CLI
  `recurrence-transform` and MCP tools `transform_recurrence` /
  `verify_recurrence_transform`.  `decomposition::f_polynomial` now uses a
  homogeneous Horner scheme (same results and degree-bound semantics).
- Optional root-domain information for transformed results: request field
  `root_domain` (`recurrence::RootDomainRequest`) adds a `root_domain` report
  section (`RootDomainReport`) with theorem adapters (`root_implication`:
  monomial factors, real affine/Möbius maps, nonnegative-coefficient window,
  gamma quarter bound, Hermite--Kakeya--Obreschkoff symmetric pairs) recording
  direction, hypotheses, degree/sign/endpoint/zero conventions and failing
  converses; evidence-labelled claims; a Rolle recurrence match
  `Q_m = s(m) D^j(g Q_(m-1))` closing inductions (canonical Eulerian rows on
  `[-1, 0]`); and exact root observations.  Replayed by
  `verify_recurrence_transform`; reports without the field are unchanged.
- `real_rootedness::{isolate_real_roots_exact, RealInterval,
  RealRootIsolation, RealRootEnclosure}`: exact rational root enclosures with
  multiplicities, degree and valuation, and exact interval/ray tests;
  `recurrence::root_enclosures` with CLI `root-enclosures` and MCP tool
  `exact_root_enclosures`.  `recurrence::jensen_fixed_cap_check`: fixed-cap
  Jensen-polynomial test of diagonal multipliers (`fixed_cap` evidence).
- Implicit differential relations: `recurrence::{ImplicitRelation,
  CoefficientCondition, GeneratingDescription, assess_generating_description,
  DiagonalWeight, find_reconstruction_certificate, ReconstructionCertificate,
  implicit_transform_recurrence, verify_recurrence_implicit}` and
  `RecurrenceTransformation::{transport_implicit, reconstruction_operator}`.
  New registry maps `diagonal` (`T_n(x^k) = lambda(n,k) x^k`: factorial,
  `W_m`, inverse `W_m`, products of polynomial factors) and
  `derivative_antecedent` (`P_n = D^m(g Q_n)/m!`, exact back substitution).
  Diagonal transport uses one common clearing multiplier with certified
  exceptional-index conditions; uncertified sets stay visible. Generating
  descriptions record seeds, exceptional-index and boundary conditions, and a
  uniqueness argument separate from annihilation. Reconstruction certificates
  `L o T = sum H_nu S^nu M` record their differentiations and are replayed.
  `polytool.recurrence-implicit.v1` reports; CLI `recurrence-implicit`
  (`--verify`, `--assess`); MCP tools `transform_recurrence_implicit`,
  `verify_recurrence_implicit`, `assess_generating_description`.
- Bounded search over equivalent representations:
  `recurrence::{search_representations, verify_representation_search,
  RepresentationSearchRequest, RepresentationSearchLimits,
  RepresentationSearchReport, representation_label}`. A breadth-first queue
  applies a request-specified set of registry maps, deduplicates maps by
  certified equality of normal forms (never by matching rows), reconstructs
  the source exactly, transports certified relations through embedded
  replayable transform/implicit steps, certifies complete spaces after
  factorial maps, fits the new coordinates and feeds certified relations to
  later steps. Descriptions are labelled `finite_fit`,
  `certified_annihilating_relation` or `equivalent_generating_description`
  and ranked; limits produce explicit budget events. New evidence label
  `certified_complete_space` (`CERTIFIED_COMPLETE_SPACE_EVIDENCE`).
  `polytool.recurrence-representation-search.v1` reports; CLI
  `recurrence-search-representations` (`--verify`); MCP tools
  `search_recurrence_representations`,
  `verify_recurrence_representation_search`. Existing commands and defaults
  are unchanged.
- Direct search for implicit relations:
  `recurrence::{search_implicit_relations, verify_implicit_relation_search,
  ImplicitRelationSearchRequest, ImplicitSearchSupport,
  ImplicitRelationSearchReport}` fit `sum c(n,x) D^j Q[n+i] = 0` with
  derivatives on every row (roles `successor`, `implicit_successor`,
  `row_equation`) as one exact kernel per support with a rank certificate,
  reusing the complete-space columns. A constant-index monic pure-lag source
  under the identity, `factorial_power` or `derivative` map certifies the
  complete space (`certified_complete_space`); other fits are `finite_fit` or
  `certified_by_division` (new evidence `CERTIFIED_BY_DIVISION_EVIDENCE`,
  `M o T = sum H_nu S^nu L`). Coefficient conditions for exceptional indices
  are searched with a truncation theorem, and every representative carries a
  generating description and assessment.
  `polytool.recurrence-implicit-search.v1` reports; CLI
  `recurrence-implicit --search` / `--verify-search`; MCP tools
  `search_implicit_relations`, `verify_implicit_relation_search`.
- Lossy registry map `derivative` (`Q_n = D^m P_n`):
  `RecurrenceTransformation::{is_lossy, lost_data,
  inverse_row_with_lost_data}` (`inverse_row` rejects it), implicit transport
  `M = D^(m+r) L D^(-m)` with a recorded identity, pullbacks
  (`pull_back_relation_through_derivative`,
  `pull_back_condition_through_derivative`,
  `push_condition_through_derivative`, `relation_coefficient_condition`) and
  `lossy_reconstruction` / `LossyReconstruction`, which assesses the
  description of the source through `Q` with and without the lost data.
- Representation search: certified implicit-only relations of a parent are
  transported through diagonal maps, derivative antecedents and the
  `derivative` map as `implicit_relation` steps (`ImplicitRelationStep`) with
  carried coefficient conditions; lossy chains record `lost_data`
  (`LostDataRecord`) and are inverted with it. Replay re-transports every
  such step and recomputes the lost data. Reports without these maps are
  unchanged apart from one added convention line.
- `vec_poly::{exact_div_by_t, exact_div_by_t_minus_one, exact_div_by_t_minus,
  sum, prefix_sums, mul_linear, mul_linear_pow, has_nonnegative_coefficients,
  evaluate_homogeneous, evaluate_at_ratio}`: exact division by `t` and
  `t - a` (`None` on a nonzero remainder), sums and exclusive prefix sums,
  products with powers of `a + b t`, a coefficient sign test, and
  division-free evaluation at fractions.
- New module `hurwitz` with `hurwitz_matrix_bigint`,
  `hurwitz_leading_minors_bigint` and `is_hurwitz_stable_bigint` (exact
  Routh--Hurwitz criterion).
- `bezoutian_bigint_coeffs`: Bézoutian for arbitrary degree pairs; agrees
  with `bezout_matrix_bigint_coeffs` when `deg f = deg g + 1`.
- `sequences::shifted_legendre_polynomials_bigint`: shifted Legendre
  polynomials on `[0, 1]` with `P~_n(1) = 1`.
- The `check_weak_interlacing` documentation now spells out the idiom for
  treating a zero polynomial as vacuously interlacing.
- CLI `tnn-network`: TNN verdict for the coefficient triangle of monic rows
  (or, with `--matrix`, of a lower-triangular matrix), with the failing shape
  condition, negative entry or negative-minor witness; canonical network
  weights `lambda` and a reconstruct → evaluate → compare certificate;
  `--chain` adds the Brändén--Saud Maia Leite chain polynomials with exact
  real-rootedness, `[-1, 0]` and interlacing checks.  TNN of the triangle is
  reported separately from, and does not imply, real-rootedness of the rows.
- CLI `brenti-recognize`: exact planar strip-digraph search with
  `--first-row`, `--max-span`, `--weights`, `--max-search-nodes` and
  `--max-integer-nodes`; verdict `certified` (exit 0),
  `impossible_within_bounds` (exit 1) or `inconclusive` (exit 3).  A
  certificate proves TNN of the coefficient matrix, not real-rooted or PF rows.
- MCP tools `check_tnn_network` and `recognize_brenti_strip_digraph` with the
  same structured results (at most 128 rows for `check_tnn_network`; at most
  64 rows of degree at most 64 and bounded search budgets for
  `recognize_brenti_strip_digraph`).
- CLI `bench real-rootedness`: deterministic, verdict-checked regression suite
  (real-rootedness, strict interlacing, distinct-real-root counts and h\*
  conversion round trips) on Eulerian, Narayana, type B Eulerian, h\*-vector
  and positive-coefficient counterexample families of degree 20--80, with a
  `--quick` mode run by `cargo test`, TSV/JSON output and `--baseline`
  comparison.
- Internal: `linalg::sparse_modular` is split into the row type, a private
  `solver` submodule and a `tests` submodule; public paths are unchanged.
- `renewal::{VariablePredecessorRecurrence, PredecessorRule,
  PredecessorWeight, VariablePredecessorCertificate,
  recognize_fixed_delay_predecessor}`: symbolic variable-predecessor
  recurrences `Q_n = Q_(n-1) + w(n) t Q_(p(n))` with exact, replayable
  hypotheses certificates (fixed delay; polynomial weights proven nonnegative
  on all integers `n >= 1` by a Taylor-shift certificate, periodic weights by
  residue) and a canonical row generator; finite lists certify only a prefix.
- `renewal::{match_recurrence_theorems, RecurrenceTheoremReport}`: explicit
  conditional theorem matches (`weighted_renewal_window`,
  `fixed_delay_predecessor_window`) for found or supplied recurrences, schema
  `polytool.recurrence-theorems.v1`, kept separate from finite fit evidence.
- CLI `recurrence --theorem-matches` and `recurrence-theorems --recurrence
  <file|->`; default `recurrence` output is unchanged apart from a stderr note.
  MCP: additive `theorem_matches` field of `find_recurrence` (and the
  `check_polynomial_family` recurrence) and the tool `recurrence_theorems`.
- Web app: a **Transform** tab for coordinate transformations (with optional
  root location), implicit relations, exact root enclosures and conditional
  theorem matches. Every result carries a visually distinct evidence label
  (finite fit, checked on supplied rows, transported identity, certified for
  all indices, conditional theorem match). Reports can be copied, downloaded,
  imported and replayed exactly. New WASM exports `transform_recurrence`,
  `verify_recurrence_transform`, `transform_recurrence_implicit`,
  `verify_recurrence_implicit`, `root_enclosures`, `verify_root_enclosures`,
  `recurrence_theorems`, `verify_recurrence_theorems`, `verify_report`,
  `recurrence_latex` and `oeis_catalog_index`. The guided full search can
  rescale coefficients by `(k!)^m`.
- `recurrence::transport_gamma` and gamma transport in
  `RecurrenceTransformation::transport`: derivative rules are transported into
  gamma coordinates by clearing powers of `1 + x` and splitting the identity
  into its symmetric and antisymmetric parts; proportional parts give the
  scalar gamma rule (Eulerian, Narayana and type B Eulerian are covered by
  tests that regenerate the gamma rows), independent parts are reported with
  both relations. The gamma symmetry condition is also certified for rules
  with a left factor that is provably nonzero at every target.
- Root domain: the Rolle induction accepts factors `g(x)(c(m) + l(m) x)`
  (new optional field `index_linear_factor`) and index-dependent candidate
  intervals, checked symbolically (`I_(m-1) ⊆ I_m`, Taylor-shift sign
  certificates); index-dependent intervals map exactly through affine maps
  and through their index-domain hull otherwise; gamma inductions transfer
  to `P_n` only inside `(-inf, 1/4]`. New hypothesis status `violated`.
- Implicit reports: optional `root_domain` (`ImplicitRootDomainReport`,
  `analyze_implicit_root_domain`, `implicit_transform_recurrence_with_root_domain`,
  `parse_implicit_transform_input`) with multiplier-sequence and
  Rolle-antecedent adapters, Rolle inductions on the defining rule and on a
  certified fit, assumptions and a fixed-cap Jensen test; accepted by CLI
  `recurrence-implicit` and MCP `transform_recurrence_implicit`, replayed by
  `--verify` / `verify_recurrence_implicit`.
- Representation search: vector representations (after
  `symmetric_decomposition`) are transformed further. Scalar bijective maps
  act componentwise (`RecurrenceTransformation::{map_state, inverse_state,
  with_degree_offset, component_degree_offsets, is_mobius_class}`; a schedule
  acts on `b_n` at `d_n - 1`), map normal forms keep per-component suffixes,
  certified vector systems are transported exactly through Möbius-class maps
  (`transport_vector_componentwise`, steps `vector_transport` /
  `VectorTransportStep`, degree conditions certified from a certified
  decomposition), states get first-order vector fits (`vector_fit`), and
  vector systems carry `vector_assessment` (`VectorSystemAssessment`:
  uniqueness from a left-factor coefficient without integer roots), so a
  certified vector system can be an equivalent generating description and
  equal vector representations are detected. New optional report fields
  `RepresentationDescription::vector_assessment`,
  `RepresentationStep::vector_transport` and
  `RepresentationNode::implicit_spaces`; `TransformVectorRecurrenceJson::text`.
- Rank-two gamma transport: `GammaTransport::relation_system`
  (`GammaRelationSystem`) states the even part and its odd companion as
  implicit relations; `polytool.recurrence-transform.v1` reports carry them
  as `transported.system` (`GammaRelationSystemJson`) instead of a transport
  error, and the representation search lists them as
  `transported_gamma_system`, certified only with a certified symmetry
  condition (from the same or another step of the edge).
- Complete spaces after further maps: `search_implicit_relations` certifies
  complete spaces after Möbius-class maps (`multiply_power`, `divide_power`,
  `affine`, and `reversal` / `mobius` / `f_polynomial` with an unbounded
  schedule; transported-source theorem, `k (max(u+s)+1)` residuals) and
  diagonal maps with polynomial weights times `(k!)^(-m)` (`binomial`,
  `product` with positive exponents; weight theorem,
  `k (max(u+s)+w+1)` or `k (U+m(A+J)+w+1)` residuals), with coefficient
  conditions where their truncation theorem applies. The representation
  search embeds these as `implicit_spaces` (default menu or `space_shapes`).
  `ImplicitRelation::to_successor_rule` converts a successor relation back to
  a rule.

Real-rootedness contracts (found by a differential review; no default
real-rootedness or interlacing verdict changed):

- `satisfies_newton_inequalities_bigint_coeffs` now checks Newton's
  inequalities for coefficients of any sign, so it is a true necessary
  condition (it returned `false` for real-rooted polynomials with a negative
  coefficient, e.g. `(t - 1)(t - 2)`).
- `check_interlacing_sturm(0, g)` now returns `Some(true)` for real-rooted `g`,
  the documented convention of `check_interlacing`; both docs state it.
- `approximate_real_roots` docs: only a root `0` and the root of a linear
  input are exact.
- `tests/integration/real_rootedness_differential.rs` compares every exact method against
  ground truth on about 84,000 cases (ignored by default; run with
  `--ignored`).

## 0.6.0 (historical note)

No separate 0.6.0 release section was recorded in this changelog. Earlier
sources and documentation refer to that version; no release date or shipped
change set is inferred here.


## 0.5.0

Breaking changes:

- `tnn_network::NetworkError::NotTnn` carries an optional explicit negative
  minor (`witness: Option<NegativeMinor>`), and `NetworkError` has the new
  variants `NotSquare` and `NonzeroAboveDiagonal`.
- The `brenti_sequence` documentation no longer claims that a valid strip
  digraph makes its row polynomials real-rooted.  Its transitions depend on the
  height (the digraph is invariant in `x`), so by Lindström--Gessel--Viennot it
  certifies that the coefficient matrix is totally nonnegative; heights
  `0 -> {0, 1}`, `1 -> {2}` give the row `1 + t + t^2`.

Additions:

- `tnn_network::{check_lower_unitriangular_tnn, NegativeMinor,
  lower_triangular_rows_from_square, chain_polynomials_bigint,
  chain_polynomials_rational, check_chain_polynomials_bigint}`: TNN diagnostics
  with explicit failing minors, and the chain polynomials of a
  lower-unitriangular matrix (real-rooted in `[-1, 0]` and interlacing when the
  matrix is TNN; Brändén--Saud Maia Leite, Theorem 3.7).
- `brenti_recognition::recognize_brenti_strip_digraph`: exact search for a
  planar strip digraph reproducing a finite prefix of rows (certificate,
  impossibility within the stated bounds, or inconclusive).
- `BrentiStripDigraph::{from_weight_matrix, weight_matrix}`.
- `exact-real-roots` 0.1.1: `isolate_real_roots_bigint_coeffs` with exact
  dyadic isolating intervals.

## 0.4.0

Breaking changes:

- `sequences::eulerian_polynomials(_bigint)` and
  `sequences::narayana_polynomials(_bigint)` now follow the module-wide
  `rows[n]` convention, include the row `n = 0` (`A_0 = N_0 = [1]`) and return
  `max_n + 1` rows; previously they returned `max_n` rows with
  `rows[i] = A_{i+1}` (resp. `N_{i+1}`).  Migrate with `eulerian_polynomials(n)[1..]`
  to get the old rows.  The CLI `sequence` command and the MCP `generate_sequence`
  inputs still list `A_1..A_n` and `N_1..N_n`.

Additions:

- `sequences::{derangement_descent_polynomials_bigint,
  fixed_point_descent_polynomials_bigint, binomial_eulerian_polynomials_bigint,
  refined_eulerian_polynomials_bigint, s_eulerian_polynomial_bigint}` and an
  "Indexing conventions" section in the `sequences` module documentation.
- `linalg::{characteristic_polynomial_bigint, closed_walk_counts_bigint}`.
- `numeric::{q_integer, q_factorial, q_binomial, q_catalan, q_narayana}`.
- `is_ultra_log_concave_infinite` / `_bigint_coeffs` (ULC(∞)).

## 0.3.0

Breaking changes:

- `vec_poly` is generic over `CoeffRing` instead of fixed to `i64`.
  Scalars are now passed by reference (`scale(&p, &c)`, `evaluate(&p, &x)`),
  every arithmetic result is trimmed (`neg` and `shift` included), and calls
  whose arguments are only integer literals need a type annotation such as
  `&[1i64, 1]`.
- `i64` (and the new `i128`) coefficient arithmetic in `vec_poly` and in
  `Polynomial` arithmetic panics on overflow instead of wrapping in release
  builds; the same holds for `Ratio<i64>`.
- `CoeffRing` gains borrowing arithmetic hooks (`add_ref`, `mul_ref`,
  `add_mul_assign`, ...) with default implementations; a `CoeffRing` impl for
  `i128` is added, which makes integer-literal type inference ambiguous where
  it previously defaulted to `i64`.

Additions:

- `vec_poly::{derivative, reverse, reciprocal, compose, pow, wronskian,
  shift_by, strip_trailing_zeros}` and `Polynomial::pow`.
- `numeric`: `binomial_bigint`, `factorial_bigint`, `falling_factorial_bigint`,
  `multinomial_bigint`, `binomial_u128`.
- `interlaces_either_order` / `interlaces_either_order_bigint_coeffs`
  (undirected, zero-tolerant weak interlacing) and
  `is_ultra_log_concave_of_degree` / `_bigint_coeffs` (ULC at a prescribed
  nominal degree).
- Expanded documentation of the directed and same-degree semantics of
  `check_weak_interlacing`.
