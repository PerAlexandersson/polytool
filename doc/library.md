# Library usage

See [exponential-family rows](cli-exp-rows.md) for the exact labelled-block
generator, CLI/MCP syntax, symbolic routes and finite-rank certificates.

Add to your `Cargo.toml`:

```toml
[dependencies]
polytool = { path = "../polytool" }
```

See the [README](../README.md#using-as-a-crate) for a short quick start.  This page
collects the longer library examples; the command-line interface is described in
[cli.md](cli.md).

## Crate layers

`polytool` is a facade over six library crates in `crates/`; every public
path (`polytool::recurrence::...`, `polytool::oeis::...`, the root functions)
is a re-export, so depending on `polytool` is all most tools need:

| Crate | Contents | Depends on |
| --- | --- | --- |
| `polytool-core` | polynomials, real-rootedness, interlacing, root counting, factorization, linear algebra, sequences, power series, exact encodings, the recurrence model | the exact kernels |
| `polytool-oeis` | the bundled OEIS catalog, family sidecars, row documents, row checks | core |
| `polytool-recurrence` | recurrence searches: fitting, transforms, implicit relations, closed forms, generating functions, root domains, refinements, representations | oeis |
| `polytool-theorems` | the real-rootedness theorem checks and their registry, BKW, and the exact lift algebra they share | recurrence |
| `polytool-proofs` | proof discovery: parent lifts, the parent cascade, catalog lifts, renewal | theorems |
| `polytool-combinatorics` | TNN and planar networks, Brenti strip digraphs, cyclic sieving, h*-inequalities | core |

The command-line program, the MCP server and the web application also depend on
`polytool-json`, which is not re-exported: it implements `ToJson` and `FromJson`
for the reports and requests they read and write, so that the serde code of
each report is compiled once instead of in every front end. The command-line
program is its own package, `crates/polytool-cli` (binary `polytool`), so the
facade does not depend on clap or `polytool-json`, and a new Git commit, which
changes the version stamp of the CLI and the MCP server (`crates/polytool-version`),
rebuilds only those front ends, not the library.

The split keeps each compiler invocation small (a change to a lift
recompiles only `polytool-proofs` and the facade, a change to a theorem
check also `polytool-theorems`) and lets a tool that needs only the
general methods depend on `polytool-core` alone. The `polytool`
crate's only default feature is `parallel`; a library user that wants a
single-threaded build turns default features off, and the in-repository front
ends keep `parallel` explicitly:

```toml
[dependencies]
polytool = { path = "../polytool", default-features = false, features = ["parallel"] }
```

## Using polytool from another Rust tool

Everything the CLI and the MCP server compute is reachable as typed library
calls, so a tool that links polytool (a sequence recognizer, an atlas engine,
another MCP server) never needs to spawn `polytool` or round-trip through
decimal JSON.  The adapters are thin; these are the entry points they use:

| Task | In-process entry point |
| --- | --- |
| Rows of a bundled OEIS family | `oeis::by_id(id)` then `generate_rows_from(first_row, count)`, or the lazy `generate_rows_from_iter(first_row)` |
| The catalog recurrence as a `polytool.recurrence.v1` record | `OeisSequenceDefinition::recurrence_json()` (the record `discover_recurrence_proofs {oeis_id}` proves) |
| Rows of a recurrence record | `serde_json::from_str::<recurrence::RecurrenceJson>(text)`, `to_recurrence_parts()`, then `Recurrence::generate_rows_rational(_iter)` |
| The CLI's rows documents, as JSON or exact binary | `rows_document::write_oeis_rows_document`, `rows_document::write_recurrence_rows_document` (streaming; same bytes as `families generate --format rows-json\|cbor` / `recurrence generate --format json\|cbor`) |
| Proof discovery with a report | `recurrence::discover_recurrence_proofs_with_stage_options(&record, &options, &stages)` returns the `RecurrenceProofDiscoveryReport`; `summary()`, `verify()` and `refute_if_possible()` are methods |
| Real-rootedness and interlacing of many rows | `row_checks::real_rootedness_of_bigint_rows`, `polynomial_property_verdicts_bigint_rows`, `check_consecutive_interlacing_bigint_rows`, `interlacing_profile_bigint_rows` (exact; parallel when enabled, results independent of the thread count) |
| JSON documents and containers | `exact_binary::json_document_to_exact_binary`, `write_exact_binary_as_json`, `ExactRowReader` |
| Threads | `parallel::set_thread_count` (one setting for every parallel region) |

The MCP server stores a proof report as the compact `serde_json::to_vec`
bytes of the report value; its `report_id` is `r-` followed by the first 32
hexadecimal digits of their SHA-256 (`digest::sha256_hex`), so a tool that
ran the discovery in process can name the same report.

The example generates Narayana rows as an exact binary container, reads them
back without any decimal conversion, checks them, and proves real-rootedness
for every row from the catalog recurrence:

```rust
use num_bigint::BigInt;
use polytool::exact_binary::{ExactBinaryLimits, ExactRowReader, RowStreamFormat, OEIS_ROWS_SCHEMA};
use polytool::recurrence::{discover_recurrence_proofs, RealRootednessTheoremOptions};
use polytool::row_checks::{check_consecutive_interlacing_bigint_rows, real_rootedness_of_bigint_rows};
use polytool::rows_document::{write_oeis_rows_document, RowsDocumentFormat};

let entry = polytool::oeis::by_id("A001263").expect("bundled Narayana triangle");
let (bytes, written) = write_oeis_rows_document(
    Vec::new(),
    entry,
    entry.first_row,
    20,
    RowsDocumentFormat::ExactBinary,
)?;
let reader = ExactRowReader::<BigInt, _>::new(
    bytes.as_slice(),
    RowStreamFormat::Cbor,
    ExactBinaryLimits::default(),
)?;
assert_eq!(reader.header().map(|h| h.schema.as_str()), Some(OEIS_ROWS_SCHEMA));
let rows: Vec<Vec<BigInt>> = reader.collect::<Result<_, _>>()?; // trailer digest verified
assert_eq!(rows.len() as u64, written);

// Finite evidence on the rows ...
assert!(real_rootedness_of_bigint_rows(&rows).iter().all(|&real_rooted| real_rooted));
let pairs = check_consecutive_interlacing_bigint_rows(&rows);
assert!(pairs.iter().all(|pair| pair.check.status.interlaces()));

// ... and a proof for all rows from the catalog recurrence.
let record = entry.recurrence_json()?;
let report = discover_recurrence_proofs(&record, &RealRootednessTheoremOptions::default())?;
assert_eq!(report.status, "proved");
report.verify()?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Exact integer encodings and binary containers

`exact_encoding` converts single integers and rationals to canonical decimal,
hexadecimal (`-0xff`, linear time) or sign-magnitude bytes, with strict parsers
and a bit limit. `exact_binary` writes and reads exact values, polynomials and
rows as a deterministic CBOR container (header, records, count and SHA-256
trailer), streaming in both directions; the format is specified in
[binary-format.md](binary-format.md).

```rust
use num_bigint::BigInt;
use polytool::exact_binary::{
    write_rows, ExactBinaryHeader, ExactBinaryLimits, ExactRowReader, ExactValueKind,
    RowStreamFormat,
};
use polytool::exact_encoding::{format_integer, parse_integer, IntegerEncoding};

let big = BigInt::from(1) << 200u32;
let hex = format_integer(&big, IntegerEncoding::Hex);
assert_eq!(parse_integer(&hex, IntegerEncoding::Hex, 256).unwrap(), big);

let rows = (0..3u32).map(|n| Ok::<_, std::convert::Infallible>(vec![BigInt::from(1) << (100 * n)]));
let header = ExactBinaryHeader::new("example.rows.v1", ExactValueKind::Rows);
let (bytes, count) = write_rows(Vec::new(), RowStreamFormat::Cbor, &header, rows).unwrap();
let read: Vec<Vec<BigInt>> =
    ExactRowReader::new(bytes.as_slice(), RowStreamFormat::Cbor, ExactBinaryLimits::default())
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
assert_eq!((count, read[2][0].bits()), (3, 201));
```

## Exact rational power series

`power_series::{TruncatedSeries, SeriesExpression, SeriesExpressionLimits,
SeriesError}` supplies precision-aware rational arithmetic and a reusable parser.
`TruncatedSeries::new` takes ordinary ascending coefficients including the
constant term. `order()` is the known coefficient count: length 5 means modulo
`z^5`, even if trailing coefficients are zero. Binary operations use the smaller
order; `truncate` never extends precision; `derivative` loses one coefficient.
Methods include `add`, `subtract`, `multiply`, `scale`, `power`, `inverse`,
`exponential`, `logarithm`, and zero-inner-constant `compose`.

```rust
use polytool::power_series::SeriesExpression;
let series = SeriesExpression::parse("exp(z)-1-z")?.evaluate(6)?;
assert_eq!(series.order(), 7);
assert_eq!(series.coefficients()[2].to_string(), "1/2");
# Ok::<(), polytool::power_series::SeriesError>(())
```

`SeriesExpression::evaluate(n)` returns ordinary coefficients through degree n
inclusive, with exact derivative lookahead. `parse_with_limits` and
`evaluate_with_limits` enforce caller-supplied limits. See the
[expression grammar](cli-exp-rows.md#exact-series-expressions) for functions,
normalizations, domain restrictions, and default bounds. To use a series as a
block generator, construct `exponential_rows::BlockWeightSpec::SeriesExpression
{ expression: "exp(z)-1".into() }`; the row library converts ordinary
coefficients into factorial-normalized weights exactly.

## Interlacing refinement discovery

`recurrence::{discover_interlacing_refinements, verify_interlacing_refinements}`
check supplied coordinates before bounded synthesis. Exact Ore intertwining,
scalar target recovery, initial PF order and uniform preservation are separate
obligations. `check_half_step_lag_theorem` supplies the seeded window route.
See [interlacing refinements](interlacing-refinements.md) for schemas,
limits, quantified pencil certificates and the sharp scale example. The
[checked example](../examples/interlacing_refinements.rs) discovers scale 2
and replays its certificate.

## Stationary interlacing-matrix orbits

For stationary state systems, `recurrence::{check_matrix_orbit,
verify_matrix_orbit}` use `MatrixOrbitRequest` with a defining recurrence and
optional `MatrixOrbitStateSystem`. Successful `MatrixOrbitReport` values
contain exact basis, identity, universal affine-pencil and nonvanishing
certificates. `check_matrix_orbit_theorem` is the automatic scalar-recognition
entry point used by the recurrence theorem registry. Errors use the shared
`RecurrenceError` type. See [matrix orbits](matrix-orbits.md) for coefficient
conventions, bounds, the exact decision procedure and the conclusion.
The checked [matrix-orbit example](../examples/matrix_orbit.rs) supplies a
two-coordinate system and replays its certificate.

## Finite family requirements and OEIS source text

`family_check::first_family_failure` selects a typed `FamilyFailure` from
already computed `FamilyPolynomialProperties`, consecutive interlacing
verdicts, and optional finite Lace and recurrence results.
`FamilyRequirements` defaults to no required properties. Members are checked
in input order, then pairs, Lace, and recurrence; adapters choose their own
defaults and format failures to suit their existing reports.

`oeis::source` exposes the typed, filesystem-independent OEIS parsers,
also re-exported from `oeis`. `parse_bfile` requires consecutive indices.
`parse_oeis_internal_format` requires a title and offset, converts terms
to exact integers and skips malformed term tokens.
`parse_oeis_internal_terms` serves text-preserving indexes: it keeps term
spelling, rejects malformed terms (including a leading plus), requires no
title, defaults missing or invalid offsets to zero, and keeps the last
keyword line. These are distinct parsing policies.

## Standalone exact root counting

The low-level integer root-counting engine is the independent
`exact-real-roots` crate under `crates/exact-real-roots`. Polytool depends on
it and preserves the existing `polytool::root_count` module and crate-root
re-exports. Projects that only need exact root counts or coefficient-slice
real-rootedness can depend directly on the smaller crate:

```toml
[dependencies]
exact-real-roots = { path = "path/to/polytool/crates/exact-real-roots" }
```

Both crates use ascending-degree coefficient order and arbitrary-precision
integer arithmetic. Repeated roots are handled through the square-free part.

## Exact stability in circular regions

`stability::parse` supplies the bounded Gaussian/univariate parser shared by
the CLI and MCP. `stability::wire` supplies compact summaries, canonical
`polytool.stability.v1` evidence and bounded exact `verify_report` replay.
Use `polytool stability` or MCP `stability_univariate` for these adapters.

`polytool::stability` re-exports the standalone `exact-stability` crate.
`check_univariate_stability(&coefficients, &region)` accepts ascending
`GaussianRational` coefficients and returns exact root counts with
multiplicity: inside the open region, on its boundary, and outside.
Regions include upper/lower and left/right half-planes, the unit disk and
its exterior, rational-radius disks with Gaussian-rational centers, and
arbitrary nonsingular Gaussian-rational Möbius images of the upper half-plane.
`stability::dominance` decides nonreal dominance queries for parametric
characteristic polynomials. `stability::parametric` holds its Schur–Cohn
formula compiler. See [dominance-queries.md](dominance-queries.md).

Upper/lower verdicts mean avoidance; left/right and disk/exterior verdicts
mean all roots strictly inside. Use
`check_univariate_stability_with_convention` to select either meaning.
The zero polynomial has `degree: None`, `counts: None`, passes avoidance
by convention and fails all-inside. Nonzero constants pass both.
`StabilityReport::verify` replays the exact calculation, including its
Möbius degree drop, Sturm multiplicities and block LDLᵀ certificate.
See [stability.md](stability.md) for the algorithm, API and examples.

## Shared exact arithmetic

The standalone [exact-algebra crate](../crates/exact-algebra/README.md) owns
word-size primality validation and modular arithmetic, BigInt Chinese
remaindering, bounded rational reconstruction, row denominator clearing,
fraction-free rational solving and modular leading principal minors.
Its `inertia::{symmetric_ldlt, symmetric_inertia}` functions handle exact
symmetric rational matrices, including singular matrices and zero diagonals.
`SymmetricLdlt::verify` checks the pivot permutation and block factorization.
It requires Rust 1.82 and depends only on `num-*` crates, plus rayon with its
optional `parallel` feature.

The existing `polytool::linalg` solving and kernel paths re-export these
implementations with the same signatures. CRT reconstruction accepts explicit
bounds: signed values require `modulus > 2 * bound`, and inclusive nonnegative
bounds require `modulus > bound`. These certify uniqueness under the supplied
bound and modular congruences. Callers must justify those mathematical premises.
The rational reconstruction API checks its bounds, coprimality and congruence.

`exact_algebra::integer_elimination::ForcedFallback` is a thread-local guard for
exercising rational fallback paths in consumer tests.

## Deterministic parallelism

`polytool::parallel` (the `exact_algebra::parallel` facade) is the only entry
point for thread-level parallelism. Its two primitives return exactly the result
of the sequential loop for every thread count, including which item succeeds
first and which panic propagates:

- `ordered_map(items, estimate, f)` maps a slice and returns the results in input
  order;
- `ordered_first_success(items, window, estimate, f)` evaluates an iterator
  speculatively, `window` items at a time (`0`: four per thread), and returns the
  records up to and including the first `ItemOutcome::Success` in input order.
  Items after a known success see `Cancellation::is_cancelled` and may stop early;
  their records and panics are discarded.

```rust
use polytool::parallel::{ordered_map, WorkEstimate};

let squares = ordered_map(&[1u64, 2, 3], WorkEstimate::per_item_microseconds(500), |x| x * x);
assert_eq!(squares, vec![1, 4, 9]);
```

The runtime default is one thread, so every region is a plain loop. The thread
count comes from `set_thread_count(ThreadCount)` (the CLI's global
`--threads N|auto`), else from `POLYTOOL_THREADS=N|auto` (read once), else one.
Regions run on one dedicated, lazily built rayon pool (never rayon's global
pool); once it exists its size is fixed and `set_thread_count` refuses another
size. Set the thread count before the first parallel region; a forked child
(for example under Python `multiprocessing`) must not use a pool built before
the fork. A region runs inline below `INLINE_WORK_THRESHOLD_MICROSECONDS` of
estimated work (200 µs), with fewer than two items, inside `sequential(|| ...)`,
while a thread-local arithmetic test hook such as `ForcedFallback` is engaged
(thread-local state does not reach workers), without the `parallel` feature
(default in polytool, off in exact-algebra; the web crate disables it) and always
on wasm32. Closures must not read clocks, thread identifiers or completion
order; budgets and counters belong in the returned record and are committed in
input order by the caller.

`region_thread_count()` tells a caller how many threads a region entered on its
thread may use (one whenever regions would run inline), so that it can keep its
sequential loop at one thread and size speculative windows.

The adaptive recurrence search (`find_recurrence_adaptive*`, including its
denominator escalation and left-hand variation passes) and the representation
search (`find_recurrence_representations*`) are the first parallel consumers.
With more than one thread they evaluate candidates speculatively, four per
thread at a time, each with a private work meter (limited to the budget left
when its window starts) and private counters, and commit them in candidate
order: the candidate limit is checked, the candidate's work is added to the
search's meter and its counters merged. A candidate whose work no longer fits
is replayed on the search's meter, which stops exactly where the one-thread
search stops; once a candidate is known to end the search, later candidates of
its window stop at their next charge and are discarded. The outcome variant,
the recurrence, every counter, `candidates_tried` and `work_units` are therefore
identical for every thread count; only the `*_ms` timing fields differ (they
sum the committed candidates' times). Verbose searches, searches with candidate
profiling (`set_candidate_profiling`) on, and one-thread runs use the
sequential loop. Speculation costs extra work after the winning candidate (at
most one window), and memory grows with the number of concurrent exact solves.

`exact_algebra::parallel::test_hooks` provides scoped
thread counts (`with_thread_count`, one cached pool per size) and a seeded
stress schedule (`with_stress_schedule`, or the variable
`POLYTOOL_TEST_PARALLEL_STRESS_SEED`) that delays tasks to
force out-of-order completion. See the determinism gate in
[development.md](development.md#determinism-gate).

### Inline-small rationals

`exact_algebra::rational::Rational` is an exact rational with the same values
and text as `BigRational`, tuned for the many small coefficients of recurrence
searches and certificates. A reduced fraction whose numerator fits in `i64` and
whose denominator fits in `u64` is stored inline (24 bytes, no heap memory);
any other value is a boxed `BigRational`. Every result is reduced and demoted to
the inline form when it fits, so the representation of a value is unique and
`Eq`, `Hash` and `Ord` are those of the value. Word-size operations use
`i128`/`u128` intermediates and a native binary gcd; an overflowing sum is redone
with big integers, so arithmetic never wraps or panics on overflow (division by
zero panics, as for `BigRational`). Larger operands use Henrici's formulas with
`gcd_bigint`, which reduces modulo a word-size operand when one fits and uses
Lehmer's algorithm otherwise.

Conversions to and from `BigRational`/`BigInt` are exact, and `Display`,
`Debug` and `FromStr` match `BigRational` character for character, so a module
can compute with `Rational` and convert at its boundary without changing any
output. Polytool re-exports `CoeffRing` and `FieldRing` from
`exact_algebra::coefficient_ring`. `Rational` implements both, so `vec_poly` and
`Polynomial<Rational>` work with it (polynomial gcd and division go through the
`BigRational` integer kernels). `clear_denominators_with_scale` returns the
same scale and integers as `vec_poly::clear_denominators_with_scale`.

```rust
use exact_algebra::rational::{clear_denominators, Rational};
use num_bigint::BigInt;
use num_rational::BigRational;

let x = Rational::from_i64_fraction(3, 4);
let y: Rational = "-5/6".parse().unwrap();
assert_eq!((&x + &y).to_string(), "-1/12");
assert_eq!(BigRational::from(&x * &y), BigRational::new((-5).into(), 8.into()));
assert_eq!(clear_denominators(&[x, y]), vec![BigInt::from(9), BigInt::from(-10)]);
```

`add_big_rationals`, `subtract_big_rationals` and `multiply_big_rationals`
apply the same kernels to `BigRational` operands and return exactly the
operators' results (any input, also an unreduced `new_raw` value); the
`CoeffRing` hooks of `Ratio<BigInt>` use them, so generic `vec_poly` arithmetic
on `BigRational` coefficients benefits as well.

Public polytool signatures keep `BigRational`; the type is used internally in
the hottest recurrence paths (annihilator-system and row-relation equations,
rectangular vector-map checks).

## Rational row generating functions

`recurrence::generating_function::rational_generating_function(rule,
first_index, seeds)` builds the exact rational function
`sum_(m>=0) P_(first_index+m)(x) z^m` for a homogeneous recurrence free of
index dependence, derivatives and alternating signs. We include every seed
correction, even when the numerator degree exceeds the recurrence order,
cancel the bivariate gcd and normalize the denominator to `D(x,0)=1`.
A reduced nonconstant left factor at `z=0` cannot have this polynomial
normalization and gives a typed `RecurrenceError::Unsupported`.

`RationalGeneratingFunction` has stable fields `schema`, `first_index`,
`numerator`, `denominator`; the schema is `polytool.generating-function.v1`.
The ragged arrays use `[z_power][x_power]`, ascending rational strings,
with `[]` for zero. `Display` prints the rational expression.
`riordan_decomposition(&gf)` returns reduced exact univariate series
`d`, `h`, `k` when `F=d/(1-x h)` and `h=z d K`; their fields are ascending
`numerator` and `denominator` rational strings, denominator constant one.
This does not require an invertible Riordan array.

```rust
use polytool::oeis;
use polytool::recurrence::generating_function::{
    rational_generating_function, riordan_decomposition,
};
let entry = oeis::by_id("A216182").unwrap();
let (rule, seeds) = entry.recurrence_parts().unwrap();
let gf = rational_generating_function(&rule, entry.recurrence_first_index, &seeds).unwrap();
let riordan = riordan_decomposition(&gf).unwrap();
assert_eq!(riordan.k.numerator, ["1", "1"]);
```

`recurrence::check_rational_polya_frequency` decides the rational PF
criterion using exact root signs and isolation. The all-index theorem
`check_rational_pf_riordan_theorem` combines the generating function and PF
evidence as six named, separately replayed proof steps. The shared
`check_degree_law_reversal_theorem` closure tries any nonrecursive theorem
route behind `DegreeLawTransform`, also used by index-section lifts. Its
discovery uses only the minimal admissible slope (including zero), guarded
by 3, after direct routes and lifts; the exact degree-bound
closure has no slope limit. See
[proof discovery](proof-discovery.md#rational-pf-riordan-arrays) for its hypotheses
and replayable certificate. CLI/MCP generating-function output and stored
catalog generating functions are later phases of [issue #54](https://github.com/PerAlexandersson/polytool/issues/54).

## Degree plateaus and the f-polynomial transform

`recurrence::check_degree_pattern_theorem` proves first-order derivative rules
whose degree grows by 0 or 1 in a periodic pattern. Its
`DegreePatternCertificate` holds the all-index leading-coefficient certificate.
See [proof discovery](proof-discovery.md#degree-plateaus) for the hypotheses.

`recurrence::check_f_polynomial_transform_theorem` proves a family through
`P_n(x) = (1+x)^(d_n) Q_n(x/(1+x))`. Its `FPolynomialTransformCertificate`
holds the degree schedule and the report on `Q_n`. See
[the f-polynomial transform](proof-discovery.md#the-f-polynomial-transform).

## Product representations by residue class

`recurrence::check_product_representation_theorem` proves a family stored with
a general rule without derivatives whose rows are products. Exact rows propose
ratio relations `D_r(n, x) P_n = N_r(n, x) P_(n-1)` on the residue classes
`r = n mod m`, `m <= 2`; one identity in `Q[n, x]` per class shows that the
defining rule propagates them, so they hold for every index, and the lag-`k`
product rule `B_r(n) P_n = A_r(n, x) P_(n-k)`, `k <= 2`, follows. The product
theorem then proves the product family or each of its two classes.
`ProductRepresentationCertificate` keeps the polynomials and the product
reports; see [product representations](proof-discovery.md#product-representations).

## Recurrence presentation and Lean export

`Recurrence::presentation_for_rows` replays all available identities and
classifies every nonnegative integer zero of the left-hand factor.
`Recurrence::normalized_presentation` returns a primitive integral identity
with positive leading left-hand coefficient, retaining its polynomial factors.
LaTeX uses this normalization; plain-text formulas retain fitted scaling.
To export a fitted rule, call `RecurrenceJson::with_checked_presentation` with
all supplied rows before rendering. It minimizes `initial_polynomials`, adds
`presentation` and `normalized_recurrence`, and preserves the original fitted
coefficients. Missing rows through a future singularity get an explicit reason.

`RecurrenceJson::to_lean(name, rows)` renders a definition with zero-based rows
and examples, and `with_lean` attaches its result or refusal reason to JSON.
`verify_lean_recurrence_output` independently parses and evaluates the actual
emitted text against every row and example using Lean's arithmetic conventions.
It is a finite semantic safeguard, not a Lean elaborator or a proof.
See [the CLI reference](cli-recurrence.md) for indexing, refusal cases and the
accepted output subset. A record reindexed after rendering needs Lean output
refreshed with all original supplied rows.

## Ore algebra and image recurrences

The exact Ore algebra of shifts `S` and derivatives `D` acting on sequences of
polynomials (`S n = (n + 1) S`, `D x = x D + 1`) is the independent
`ore-algebra` crate under `crates/ore-algebra` (dependencies `num-*` only).
Besides the arithmetic it computes runnable annihilators of image sequences
with identity certificates.  Polytool wraps it in
`recurrence::image_recurrence_of_operator`, which turns a runnable rule of
`P` into a runnable rule, with seeds and a replayable certificate, for
`Q_n = lambda(n) T_n(P_(n+s))`:

```rust
use polytool::recurrence::{
    image_recurrence_of_operator, BivarPolyJson, ImageOperatorSpecification,
    ImageRecurrenceOptions, ImageRowMap, OperatorTermJson, PreserverParentLibrary,
};

let (_, eulerian) = PreserverParentLibrary::named_family_records()
    .into_iter()
    .find(|(name, _)| name == "eulerian")
    .unwrap();
let term = |deriv_order: usize| OperatorTermJson {
    deriv_order,
    coeff: BivarPolyJson { coeffs: vec![vec!["1".into()]] },
};
// T = 1 + D: A_n + A_n'.
let specification = ImageOperatorSpecification::new(ImageRowMap::WeylOperator {
    terms: vec![term(0), term(1)],
    denominator: vec!["1".into()],
});
let image = image_recurrence_of_operator(
    &eulerian,
    eulerian.first_index,
    &specification,
    &ImageRecurrenceOptions::default(),
)
.unwrap();
assert_eq!(image.order, 2);
image.verify().unwrap();
```

## Row recurrences of hypergeometric triangles

`recurrence::derive_hypergeometric_row_recurrence` turns a closed form into a
certified recurrence record.  A term `T(n, k)` is given by its shift ratios
`T(n, k+1) / T(n, k)` and `T(n+1, k) / T(n, k)` (products of powers of linear
forms in `n` and `k`, written as text; one pair per residue class of `n` for
parity-dependent forms), its support `ceil(lower(n)) <= k <= floor(upper(n))`,
a first index and its first value, optionally times a polynomial `M(n, k)`;
a `HypergeometricTriangle` is a finite sum of terms.  The search finds an
operator `sum c_(i,j,l)(n) t^j theta^l S^i` (`theta = t d/dt`, which acts as
`k` on coefficients) with a leader `c(n) S^I` that annihilates the rows
`P_n(t) = sum_k T(n, k) t^k` for every `n`, by exact linear elimination.
The proof checks the consistency of the ratios, that every ratio factor is
nonzero on the support, an exact identity in `(n, k)` for the interior,
exact identities in `n` for the finitely many boundary strips near
`lower(n)` and `upper(n)` (boundary terms are never assumed to vanish; an
operator whose strips fail is rejected), and the rows before the strips
separate.  The certificate replays (`verify`).

```rust
use polytool::recurrence::{
    derive_hypergeometric_row_recurrence, HypergeometricRowRecurrenceLimits,
    HypergeometricTermDefinition, HypergeometricTriangle,
};

// T(n, k) = C(n, k)^2 C(2(n - k), n - k), 0 <= k <= n.
let triangle = HypergeometricTriangle::single(HypergeometricTermDefinition::new(
    0,
    "(n-k)^3/(2*(k+1)^2*(2n-2k-1))",
    "2*(n+1)^2*(2n-2k+1)/(n+1-k)^3",
    "0",
    "n",
    "1",
));
let certificate = derive_hypergeometric_row_recurrence(
    &triangle,
    &HypergeometricRowRecurrenceLimits::default(),
)
.unwrap();
certificate.verify().unwrap();
// A first-order rule with theta^2; `certificate.record` is a runnable
// `RecurrenceJson` with the seed rows.
assert_eq!(certificate.record.first_index, 0);
```

`certify_hypergeometric_row_operator` certifies a given operator, and
`certify_hypergeometric_row_record` proves that an arbitrary recurrence
record (for example a fitted catalog rule) generates the triangle's rows for
every index: its rule times `t^J` is checked with the same argument, its
seeds are compared exactly and its left-hand factor must not vanish at a
computed row.  This also certifies records whose operator is not a left
multiple of the derived one.  `certify_recurrence_equality` handles such
pairs too: when neither rule divides the other it closes the remainder
under the shift in an invariant module over `Q(n, x)<D>` (seeded with
relations fitted to the rows and proved with them by induction), which
certifies, for example, the rules derived for A110205, A110319, A134434 and
A174148 against their catalog rules.

## Real-rootedness and interlacing

```rust
use polytool::*;

// Coefficients in ascending degree order: coeffs[i] = coeff of t^i
let eulerian_4 = [1, 11, 11, 1];

// Default exact PRS/root-counting method
assert!(is_real_rooted(&eulerian_4));

// Sturm chain method (slower, gives root locations)
assert!(is_real_rooted_sturm(&eulerian_4));

// Strict interlacing q ≪ p: the smaller-degree polynomial comes first
let p = [-15, 23, -9, 1];  // (t-1)(t-3)(t-5)
let q = [8, -6, 1];         // (t-2)(t-4)
assert_eq!(check_interlacing(&q, &p), Some(true));
assert_eq!(check_interlacing(&p, &q), None); // wrong order for these degrees

// Weak interlacing g ≪ f (allows shared roots)
let f = [2, -3, 1];   // (t-1)(t-2)
let g = [-1, 1];       // (t-1)
assert_eq!(check_weak_interlacing(&g, &f), Some(true));

// Same-degree interlacing: roots alternate on the real line
// (t-1)(t-3) roots {1,3} and (t-2)(t-4) roots {2,4}: 1 < 2 < 3 < 4
assert_eq!(check_weak_interlacing(&[3, -4, 1], &[8, -6, 1]), Some(true));

// Nested roots do NOT interlace: (t-1)(t-4) vs (t-2)(t-3)
assert_eq!(check_weak_interlacing(&[4, -5, 1], &[6, -5, 1]), Some(false));

// Undirected check: true iff the pair interlaces in some order allowed by
// the degrees; the zero polynomial interlaces every real-rooted polynomial.
assert!(interlaces_either_order(&g, &f));
assert!(interlaces_either_order(&f, &g));
assert!(interlaces_either_order(&[0], &f));
assert!(!interlaces_either_order(&[4, -5, 1], &[6, -5, 1]));
```

For large exact coefficients, use the `BigInt` APIs:

```rust
use num_bigint::BigInt;
use polytool::check_interlacing_bigint_coeffs;

let center = BigInt::from(10).pow(20);
let f = vec![-&center, BigInt::from(1)]; // t - center
let g = vec![
    (&center - 1u32) * (&center + 1u32),
    -BigInt::from(2) * &center,
    BigInt::from(1),
];

assert_eq!(check_interlacing_bigint_coeffs(&f, &g), Some(true));
```

Root-location helpers are named for what they return.  `approximate_real_roots`
(formerly `real_roots`) returns interval midpoints, rational approximations
accurate to below `1e-6`, and `None` when the polynomial is not real-rooted;
`real_rootedness::isolate_real_roots_rational_coeffs` (formerly
`isolate_real_roots_exact`) returns certified enclosures with multiplicities for
rational coefficients.
`real_rootedness::polynomial_has_all_real_roots_in(&coefficients, &interval)`
tests a rational polynomial against a `RealInterval` without isolating its
roots, respecting each finite end's open or closed flag. It excludes the
zero polynomial; a nonzero constant passes vacuously.
`RealInterval::is_subset_of` compares intervals and includes an empty interval
in every interval. Total nonnegativity is tested by
`linalg::is_totally_nonnegative_neville` (all minors, Neville elimination) and
`linalg::is_totally_nonnegative_by_minors` (brute force up to a minor size).
Failures of the diagnostic `check_*`, parsing and report functions are typed
errors that implement `Display` and `std::error::Error`: `TotalPositivityError`,
`InterlacingMatrixError`, `CyclicSievingError`, `ParsePolynomialError`,
`NetworkError`, `oeis::OeisCatalogError`, `renewal::RenewalError`, and, for the
recurrence reports, searches and certificate replays, `recurrence::RecurrenceError`
(with `recurrence::ParseRationalError` for coefficient strings).  Public
functions never return `Result<_, String>`; the `Display` text is the
human-readable message.  Functions that cannot fail on well-formed input but
reject a precondition by panicking (zero divisors, non-square matrices, `i64`
overflow of a convenience wrapper) say so in a `# Panics` rustdoc section.

## Athanasiadis--Wagner interlacing matrices

```rust
use polytool::*;

// A column vector of polynomials P, Q, R in ascending coefficient order.
let polys = vec![
    vec![2, 1],       // 2 + t
    vec![8, 6, 1],    // (2+t)(4+t)
    vec![3, 4, 1],    // (1+t)(3+t)
];

// One finite truncation of the infinite Lace(A) matrix.
let lace = lace_matrix_sequence_i64(&polys, 1, 3).unwrap();
assert_eq!(lace, vec![vec![2, 1, 0], vec![8, 6, 1], vec![3, 4, 1]]);

// This is Athanasiadis--Wagner's pairwise-but-not-fully-interlacing example:
// the 3 x 3 determinant is negative.
assert!(check_lace_sequence_totally_nonnegative_by_minors_i64(&polys, 1, 3, 3).is_err());
```

For a `p x q` polynomial matrix `A`, `lace_matrix_i64(A, r, c)` returns the
`p r` by `q c` truncation whose `(p rb+i, q cb+j)` entry is the coefficient
of `x^(cb-rb)` in `A_ij(x)`.  This follows Definition 3.5 of
Athanasiadis--Wagner, *Veronese sections and interlacing matrices of formal
power series*.  A finite TNN check is computational evidence for the infinite
matrix, not a proof of full interlacing unless a separate finite criterion
applies. See [`doc/athanasiadis-wagner-lace.md`](athanasiadis-wagner-lace.md)
for further notes on the construction.

## Planar networks, chain polynomials and strip-digraph recognition

```rust
use num_bigint::BigInt;
use polytool::*;

let to_rows = |rows: Vec<Vec<i64>>| -> Vec<Vec<BigInt>> {
    rows.into_iter()
        .map(|r| r.into_iter().map(BigInt::from).collect())
        .collect()
};

// TNN check with a structured diagnosis: rows {1,2}, columns {0,1} give -2.
let bad = to_rows(vec![vec![1], vec![1, 1], vec![2, 0, 1]]);
match check_lower_unitriangular_totally_nonnegative(&bad) {
    Err(NetworkError::NotTotallyNonnegative { witness: Some(minor), .. }) => {
        assert_eq!(minor.value, BigInt::from(-2));
    }
    other => panic!("{:?}", other),
}

// Chain polynomials p_0 = 1, p_n = t * sum_{k<n} r_{n,k} p_k.
let ones = to_rows(vec![vec![1], vec![1, 1], vec![1, 1, 1]]);
let report = check_chain_polynomials_bigint(&ones).unwrap();
assert!(report.is_totally_nonnegative() && report.chain_conclusion_holds());

// Search for a planar strip digraph reproducing the rows (1+t)^n.
let rows: Vec<Polynomial<BigInt>> = (1..=4)
    .map(|n| Polynomial::new((0..=n).map(|k| numeric::binomial_bigint(n, k)).collect()))
    .collect();
let result = recognize_brenti_strip_digraph(&rows, &BrentiRecognitionOptions::default()).unwrap();
assert!(result.is_certified());
```

- `tnn_network::check_lower_unitriangular_totally_nonnegative` decides total nonnegativity
  of a lower-unitriangular matrix exactly; on failure `NetworkError` names the
  bad entry or shape problem, or gives a `NegativeMinor` (rows, columns, exact
  value).  `lower_triangular_rows_from_square` converts a square matrix with
  diagnostics.
- `chain_polynomials_bigint`, `chain_polynomials_rational`, and
  `check_chain_polynomials_bigint` implement the chain polynomials of
  Brändén--Saud Maia Leite (arXiv:2412.06595, Theorem 3.7): for a TNN
  lower-unitriangular `R` they are real-rooted in `[-1, 0]` and interlace.
  The report keeps the TNN verdict separate from the polynomial checks.  The
  theorem is about chain polynomials, not rows: `[[1,0,0],[1,1,0],[1,1,1]]` is
  TNN but has the row `1 + t + t^2`.
- `brenti_recognition::recognize_brenti_strip_digraph` searches exactly for a
  `BrentiStripDigraph` (height-dependent transitions, monotone targets) whose
  rows from `(0,0)` are the given polynomials, with rational or integer
  weights and an optional bound on the target span.  It returns a verified
  certificate, an exact proof of impossibility within the bounds, or
  "inconclusive" when a budget runs out.  A certificate covers only the
  supplied prefix and proves that the coefficient matrix is TNN (by
  Lindström--Gessel--Viennot); it does not prove that the rows are
  real-rooted (`[1 + t, 1 + t + t^2]` is recognized).
- `pf_network::recognize_pf_network` searches exactly for a
  `HeightInvariantNetwork` (steps `(length, rise, weight)` per column, the
  same at every height) whose rows are the given polynomials.  Such a network
  certifies that **each row is a PF sequence** (real-rooted, nonpositive
  zeros): its planarity makes the Toeplitz matrix of every row a path matrix
  with fully compatible sources and sinks (Brenti 1995).
  `build_pf_rows_certificate` and `PfRowsCertificate::verify_against_bigint_polynomials`
  re-check a given network (exact planarity test, rows, explicitly rebuilt
  Toeplitz windows); `toeplitz_path_matrix` and `toeplitz_window` expose the
  two sides of that comparison.
- `left_production::check_left_production_matrix` computes the left
  production matrix `Q_N` of a triangle with nonzero diagonal and decides
  whether it is TNN; if so (Chen--Fu--Ruan, arXiv:2512.08369), the rows are
  PF and the triangle and its reversal are TNN.  `LeftProductionCertificate::verify`
  re-checks a claimed certificate, `unified_network_toeplitz_window` evaluates
  the paper's Theorem 4 window, and the report includes an explicit planar
  network for `Q_N`.  Failure of TNN proves nothing about the rows.

```rust
use num_bigint::BigInt;
use polytool::*;

// PF certificates for the rows (1+t)^n.
let rows: Vec<Polynomial<BigInt>> = (1..=4)
    .map(|n| Polynomial::new((0..=n).map(|k| numeric::binomial_bigint(n, k)).collect()))
    .collect();
assert!(recognize_pf_network(&rows, &PfNetworkOptions::default()).unwrap().is_certified());
assert!(check_left_production_matrix(&rows, 1).unwrap().rows_certified_pf());

// 1 + t + t^2 is never certified.
let bad = vec![Polynomial::from_i64_coeffs(&[1, 1]), Polynomial::from_i64_coeffs(&[1, 1, 1])];
assert!(!recognize_pf_network(&bad, &PfNetworkOptions::default()).unwrap().is_certified());
assert!(!check_left_production_matrix(&bad, 1).unwrap().rows_certified_pf());
```

## Polynomial arithmetic

```rust
use polytool::Polynomial;

let p = Polynomial::<i64>::from_i64_coeffs(&[1, 1]);  // 1 + t
let q = p.clone() * p.clone();                         // 1 + 2t + t^2
assert_eq!(q.evaluate(&3), 16);
assert!(q.is_palindromic());
assert_eq!(q.derivative(), Polynomial::from_i64_coeffs(&[2, 2]));
```

For plain coefficient vectors, `polytool::vec_poly` provides the same
operations on `&[C]` for any `CoeffRing` (`i64`, `i128`, `BigInt`,
`BigRational`, ...). Results are trimmed, and zero is returned as `[0]`.
Fixed-width coefficient types panic on overflow instead of wrapping.

```rust
use num_bigint::BigInt;
use polytool::vec_poly;

let p = [1i64, 1];                                   // 1 + t
assert_eq!(vec_poly::pow(&p, 3), vec![1, 3, 3, 1]);
assert_eq!(vec_poly::compose(&[0, 0, 1], &p), vec![1, 2, 1]); // (1 + t)^2
assert_eq!(vec_poly::reverse(&[1, 2], 3), Some(vec![0, 0, 2, 1])); // t^3 p(1/t)
assert_eq!(vec_poly::wronskian(&[0, 1], &[-1, 0, 1]), vec![-1, 0, -1]);

let big: Vec<BigInt> = vec![BigInt::from(2), BigInt::from(0), BigInt::from(1)];
assert_eq!(vec_poly::derivative(&big), vec![BigInt::from(0), BigInt::from(2)]);
```

The module also covers the small helpers that research code otherwise
re-implements: exact division by `t` and by `t - a`
(`exact_div_by_t`, `exact_div_by_t_minus_one`, `exact_div_by_t_minus`; these
return `None` rather than dropping a nonzero remainder), `sum` and
`prefix_sums` of many polynomials, multiplication by a linear factor
`a + b t` and its powers (`mul_linear`, `mul_linear_pow`),
`has_nonnegative_coefficients`, and division-free evaluation at fractions
(`evaluate_homogeneous` gives `den^n p(num/den)`; `evaluate_at_ratio`
evaluates an integer polynomial at a `BigRational` point).

```rust
use polytool::vec_poly;

assert_eq!(vec_poly::exact_div_by_t_minus_one(&[1i64, 0, 0, -1]), Some(vec![-1, -1, -1]));
assert_eq!(vec_poly::exact_div_by_t(&[1i64, 2]), None);
let rows = vec![vec![1i64], vec![0, 1], vec![0, 0, 1]];
let prefix = vec_poly::prefix_sums(&rows); // prefix[k] = rows[0] + ... + rows[k-1]
assert_eq!(vec_poly::sub(&prefix[3], &prefix[1]), vec_poly::sum(&rows[1..]));
assert_eq!(vec_poly::mul_linear_pow(&[1i64], &1, &-1, 2), vec![1, -2, 1]); // (1 - t)^2
assert!(vec_poly::has_nonnegative_coefficients(&[1i64, 0, 3]));
```

Exact binomials and factorials live in `polytool::numeric`:
`binomial_bigint`, `factorial_bigint`, `falling_factorial_bigint`,
`multinomial_bigint`, and the checked `binomial_u128`.  Its q-analogues return
ascending `Vec<BigInt>` polynomials in `q`: `q_integer(n)`, `q_factorial(n)`,
`q_binomial(n, k)` (Gaussian binomial), `q_catalan(n)` (MacMahon's maj/inv
`[2n choose n]_q / [n+1]_q`) and `q_narayana(n, k)`
(`q^(k(k-1)) [n,k]_q [n,k-1]_q / [n]_q`).

## Standard sequences and indexing

`sequences::schur::rectangular_elementary_substitution_polynomials_bigint`
evaluates rectangular dual Jacobi–Trudi determinants with one elementary
coordinate varied, using exact polynomial Bareiss elimination. Its positive
integer alphabet, height, and moving elementary index determine the family;
rows start at width zero with `[1]`. The moving index may exceed alphabet size:
substitution precedes specialization. The sign is `(-1)^(moving-height)`.
See `examples/rectangular_schur_substitution.rs` for an interior-height example.


`polytool::sequences` generators take `max_n` and return `rows[n]` for
`n = 0..=max_n` (the n-th member of the family, with `rows[0]` the `n = 0`
member), so Eulerian rows are `A_0 = 1, A_1 = 1, A_2 = 1 + t, ...`.  The
OEIS triangles A008292 and A001263 start at `n = 1`, i.e. `rows[1..]`; the
same holds for `literature::hoggatt_polynomials_bigint`, whose `rows[0]` is the
zero polynomial.  The one exception follows its source's normalization and
says so in its rustdoc: the `deco` histogram layers take `max_size` and return
`rows[N - 1]` for size `N`.  Besides the classical
families the module provides permutation-statistic generators over `BigInt`:
`derangement_descent_polynomials_bigint` (derangements of `[n]` by descents
in one-line notation, OEIS A219836; this is not the excedance triangle
A046739), `fixed_point_descent_polynomials_bigint` (the bivariate
fixed-point/descent array `rows[n][j][k]`),
`binomial_eulerian_polynomials_bigint`, `refined_eulerian_polynomials_bigint`
(descents by first letter) and `s_eulerian_polynomial_bigint`.
`shifted_legendre_polynomials_bigint` gives the shifted Legendre polynomials
`P~_n(x) = P_n(2x - 1) = sum_k (-1)^(n+k) C(n,k) C(n+k,k) x^k` on `[0, 1]`
(`P~_n(1) = 1`, coefficients up to sign in OEIS A063007).
`literature::one_over_k_eulerian_polynomials_rational(max_n, &k)` gives the
`1/k`-Eulerian polynomials (Savage--Viswanathan) for an exact rational `k`
(`A_0 = 1`, `A_(n+1) = (1 + k n x) A_n + k x (1 - x) A_n'`, `k = 1` the
Eulerian rows), and `one_over_k_eulerian_symmetric_parts_rational` their
symmetric decompositions `(a_n, b_n)` with respect to `d_n = n - 1`.
`literature::peak_polynomials_bigint` gives the peak polynomials
`W_n(z) = sum z^(pk(sigma))` over the permutations of `[n]` (OEIS A008303 from
`n = 1`; by complementation also the valley polynomials), with
`peak_polynomials_iter`.

Families with a recurrence from the literature expose it next to the
generator as `(Recurrence, seeds, first_index)` (`literature::RecurrenceWithSeeds`):
`peak_polynomials_recurrence`
(`W_n = (2 + (n - 2) z) W_(n-1) + 2z (1 - z) W'_(n-1)` from `W_1 = 1`, the
generator's own rule), and `one_over_k_eulerian_symmetric_part_a_recurrence(&k)`
and `one_over_k_eulerian_symmetric_part_b_recurrence(&k)` (second-order rules
with second derivatives from `n = 1`, eliminated from the coupled step of the
decomposition; the derivation is in the rustdoc).  The recurrences feed the
real-rootedness routes directly instead of a fitted rule: the peak polynomials
are proved by a gamma lift from the Eulerian polynomials, and the symmetric
parts `a_n` (`k = 2, 3`, from `n = 2`) by the symmetric-companion lift.

### Eulerian rows with negative lag

For the [negative lag recurrence](negative-euler-lag.md) take an exact
rational parameter `m = N/D` with reduced denominator `D > 0`.
`sequences::negative_lag_euler_recurrence(&m)` gives the differential
rule for the original rows, with first index zero and seeds
`[1]`, `[1, 1]`. The two integer generators clear denominators.
`negative_lag_euler_scaled_rows(&m, max_n)` returns the coefficients
of $D^n P_n$ through `max_n` inclusive. The iterator keeps half of
each of the two preceding rows by symmetry.

```rust
use polytool::{BigRational, sequences::negative_lag_euler_scaled_rows_iter};
use polytool::is_real_rooted_bigint_coeffs;

let m = BigRational::new(4.into(), 3.into());
let row = negative_lag_euler_scaled_rows_iter(&m).nth(14).unwrap();
assert!(!is_real_rooted_bigint_coeffs(&row));
```

The positive scaling preserves the zeros. Use the unscaled rule
and seeds together for theorem discovery.

For `m >= 1`, `sequences::negative_lag_euler_interlacing_bound(&m, n)`
uses the integer coefficients of row `n` to certify a number of
simple negative roots at **each end** of all rows from that degree on.
These zeros strictly interlace between consecutive rows.
The [proof](negative-euler-finite.md) bounds all subsequent changes
in the ratios. A zero bound is inconclusive. The function returns
`None` if `m < 1` or the row length overflows.

```rust
use polytool::{BigRational, sequences::negative_lag_euler_interlacing_bound};

let m = BigRational::from_integer(2.into());
assert_eq!(negative_lag_euler_interlacing_bound(&m, 460), Some(16));
```

## Lazy rows

Recurrence-based generation can be consumed one polynomial at a time, without
choosing a final index and without recomputing earlier rows.
`Recurrence::generate_rows_rational_iter(&initial_rows, first_index)` returns a
`recurrence::RecurrenceRowIterator`: the seed rows come first (as
`P_{first_index}, ...`), then one exactly evaluated row per `next()`, each
item a `Result<Vec<BigRational>, RecurrenceEvaluationError>`.  Nothing is
evaluated until a row is requested, only the last `max_offset()` rows are kept
(the polynomials themselves may grow), and a failing step yields its error once
and ends the iterator (it is fused), so an earlier valid prefix stays
consumable.  `generate_rows_rational` collects a prefix of this iterator.

The same holds for the OEIS catalog:
`OeisSequenceDefinition::generate_rows_iter()` and `generate_rows_from_iter(first_row)` yield
`Result<Vec<BigInt>, OeisSequenceError>` over the authoritative prefix, the
recurrence's initial rows and the computed rows, with displayed row indices,
checked integer conversion and triangle padding exactly as in `generate_rows`
and `generate_rows_from`, which collect from them.  A new iterator still has to
traverse the rows before its start (there is no random access); continuing an
iterator you keep does not.  Named recurrence families have endless lazy
counterparts that yield member `n` as the `n`-th item:
`sequences::eulerian_polynomials_iter`, `type_b_eulerian_polynomials_iter`,
`chebyshev_polynomials_t_iter`, `chebyshev_polynomials_u_iter`,
`hermite_polynomials_iter`, and in `sequences::literature`
`delannoy_polynomials_iter` and `delannoy_square_polynomials_iter`.  Closed-form
families (Narayana, shifted Legendre, Hoggatt) and the matrix- or
array-valued recurrences keep their batch generators.

```rust
use polytool::oeis::by_id;

let sequence = by_id("A008292").unwrap();
let mut rows = sequence.generate_rows_iter().unwrap();
let first_three: Vec<_> = rows.by_ref().take(3).collect::<Result<_, _>>().unwrap();
let fourth = rows.next().unwrap().unwrap(); // continues; rows 1-3 are not recomputed
assert_eq!(fourth, [1, 11, 11, 1].map(num_bigint::BigInt::from).to_vec());
assert_eq!(first_three.len(), 3);
```

See `examples/lazy_rows.rs`.

### OEIS real-rootedness flags

A catalog record may carry a real-rootedness flag (`OeisCatalogRealRootedness`
in the data file, documented with the CLI in `doc/cli-oeis.md`).
`OeisSequenceDefinition::real_rootedness()` returns it as an
`OeisRealRootedness { status, as_of }` (`None`: unknown), and
`oeis::entries_with_real_rootedness_flag()` lists every flagged entry.
`OeisRealRootednessStatus::LeanProved` means that every row is zero or
real-rooted by a machine-checked Lean proof made outside polytool, for a
definition whose rows were shown equal to the catalog rows for every index;
`KnownNotRealRooted` means that an exact check found a row with a non-real
root.  The flag is never reported as a polytool proof.

```rust
use polytool::oeis::{self, OeisRealRootednessStatus};

let flag = oeis::by_id("A001263").unwrap().real_rootedness().unwrap();
assert_eq!(flag.status, OeisRealRootednessStatus::LeanProved);
assert!(oeis::by_id("A157153").unwrap().real_rootedness().is_none());
```

The Veronese parent provers (next sections) use a `LeanProved` entry as an
attestation: a parent whose rule, first index and initial rows equal the
catalog entry's `recurrence_parts()` at `recurrence_first_index` exactly gets
the verdict `ConditionalOnAttestation` with the label
`oeis_catalog:<A-number>:lean_proved`, provided polytool also proves that every
row has coefficients of one sign (the flag gives real-rootedness only); a
parent that differs in one coefficient or seed does not match.

### OEIS evidence records

A catalog record may also carry finite evidence about its rows
(`OeisCatalogEvidence` in the data file; the definitions and the CLI are in
`doc/cli-oeis.md`).  `OeisSequenceDefinition::evidence()` returns it as an
`OeisEvidence { strongest, rows_checked, first_failure, as_of }`: the strongest
`OeisEvidenceProperty` (real-rooted, ultra-log-concave, log-concave, unimodal,
or `NoProperty`) that holds on every one of the first `rows_checked` rows, and
the first failing displayed row of each stronger property.  This is evidence
about a finite segment, not a proof, and it is independent of the
real-rootedness flag.  `compute_evidence(rows, as_of)` recomputes the record
exactly from the entry's own rows; `OeisEvidenceAccumulator` builds it row by
row, and `row_has_evidence_property` evaluates one row.

```rust
use polytool::oeis::{self, OeisEvidenceProperty};

// The Eulerian triangle: every checked row is real-rooted.
let eulerian = oeis::by_id("A008292").unwrap();
let evidence = eulerian.compute_evidence(30, "2026-11-02").unwrap().unwrap();
assert_eq!(evidence.strongest, OeisEvidenceProperty::RealRooted);

// Row 2 of A122431 is 3 + 3t + t^2: not real-rooted, still log-concave.
let other = oeis::by_id("A122431").unwrap();
let evidence = other.compute_evidence(30, "2026-11-02").unwrap().unwrap();
assert_eq!(evidence.strongest, OeisEvidenceProperty::LogConcave);
assert_eq!(evidence.first_failure.real_rooted, Some(2));
// `other.evidence()` returns the record stored in the data file, if any.
```

### B-files from any rows

`oeis::flatten_rows_to_bfile` turns coefficient rows (from a catalog entry or any
recurrence) into OEIS b-file text.  `BFileOptions` sets the first index (the
OEIS offset), the row orientation, a policy for zeros at the ends of each row
and a term cap that never splits a row; `BFileStoppingRule` chooses between the
longest prefix with at most the cap many terms (the default) and the whole row
nearest to the cap.

```rust
use polytool::oeis::{self, BFileOptions};

let rows = oeis::by_id("A008292").unwrap().generate_rows(4).unwrap();
let options = BFileOptions { first_index: 1, max_terms: Some(8), ..Default::default() };
let file = oeis::flatten_rows_to_bfile(&rows, &options).unwrap();
assert_eq!(file.text, "1 1\n2 1\n3 1\n4 1\n5 4\n6 1\n");
assert_eq!(file.rows_included, 3);
```

### OEIS text from any recurrence

`oeis::OeisRecurrencePresentation` re-indexes a recurrence to the rows of an
OEIS triangle (`OeisTriangleReading`: the OEIS row number of the first row,
ascending or descending powers, zero trimming, regular-triangle padding) and
formats the `%e` block, the `%F` sentence and Mathematica and PARI/GP programs
that list the same rows; the recurrence index `n` in the text is the OEIS row
number.

```rust
use polytool::oeis::{BFileRowOrientation, OeisRecurrencePresentation, OeisTriangleReading};
use polytool::recurrence::RecurrenceJson;

let record: RecurrenceJson = serde_json::from_str(r#"{
  "schema": "polytool.recurrence.v1", "first_index": 0, "initial_polynomials": [["1"]],
  "recurrence": {"terms": [
    {"offset": 1, "deriv_order": 0, "sign": "none", "coeff": {"coeffs": [["1", "-2"], ["0", "2"]]}},
    {"offset": 1, "deriv_order": 1, "sign": "none", "coeff": {"coeffs": [["0", "2", "-2"]]}}]}
}"#).unwrap();
let reading = OeisTriangleReading {
    first_row_index: 0,
    orientation: BFileRowOrientation::Reversed,
    regular_triangle: true,
    ..OeisTriangleReading::default()
};
// A156919 is this triangle reversed from the row n = 1 on.
let presentation =
    OeisRecurrencePresentation::from_recurrence_json(&record, Some(1), reading).unwrap();
let text = presentation.oeis_text(3).unwrap();
assert_eq!(text.triangle_example, "Triangle begins:\n  0: 1;\n  1: 2,  1;\n  2: 4, 10, 1;\n");
assert!(text.recurrence_sentence.contains("P(n,x) = (1+2*n*x)*P(n-1,x)"));
```

## Characteristic polynomials and closed walks

```rust
use num_bigint::BigInt;
use polytool::linalg::{characteristic_polynomial_bigint, closed_walk_counts_bigint};

// Path on three vertices: det(tI - A) = t^3 - 2t.
let a: Vec<Vec<BigInt>> = [[0, 1, 0], [1, 0, 1], [0, 1, 0]]
    .iter()
    .map(|r| r.iter().map(|&x| BigInt::from(x)).collect())
    .collect();
let chi = characteristic_polynomial_bigint(&a); // ascending: [0, -2, 0, 1]
let walks = closed_walk_counts_bigint(&a, 4); // tr(A^k), k = 0..=4: [3, 0, 4, 0, 8]
# let _ = (chi, walks);
```

`characteristic_polynomial_bigint` uses the Faddeev--LeVerrier recurrence over
the integers (exact divisions only).  `is_ultra_log_concave_infinite` tests
ULC(∞) (`k a_k^2 >= (k+1) a_(k-1) a_(k+1)`), the weakest member of the
degree-based ULC(n) family tested by `is_ultra_log_concave_of_degree`.

## Recurrence search

```rust
use polytool::recurrence::*;

// Eulerian polynomials A_1, A_2, ..., A_10
let polys: Vec<Vec<i64>> = vec![
    vec![1],
    vec![1, 1],
    vec![1, 4, 1],
    vec![1, 11, 11, 1],
    vec![1, 26, 66, 26, 1],
    vec![1, 57, 302, 302, 57, 1],
    vec![1, 120, 1191, 2416, 1191, 120, 1],
    vec![1, 247, 4293, 15619, 15619, 4293, 247, 1],
    // ...
];

// Adaptive search: tries small parameter spaces first
let result = find_recurrence_adaptive(&polys, &AdaptiveSearchOptions::default());
if let Some(res) = result {
    println!("{}", res.recurrence);
}

// Deterministic candidate budget with an exact termination reason.
let outcome = find_recurrence_adaptive_with_budget(
    &polys,
    &AdaptiveSearchOptions::default(),
    AdaptiveSearchLimits::limited(100),
);
match outcome {
    AdaptiveSearchOutcome::Found(result) => println!("{}", result.recurrence),
    AdaptiveSearchOutcome::NoRecurrence(_) => println!("search space exhausted"),
    AdaptiveSearchOutcome::BudgetExhausted(summary) => println!(
        "budget exhausted after {} candidates",
        summary.diagnostics.considered_candidates
    ),
}

// Or search with specific parameters
let opts = RecurrenceOptions {
    rec_len: 2,
    var_deg: 1,
    idx_deg: 1,
    diff_deg: 1,
    ..Default::default()
}.with_alternating_sign(true);
if let Some(rec) = find_polynomial_recurrence(&polys, &opts) {
    println!("{}", rec);
}
```

**Left-hand side variation.**  With `AdaptiveSearchOptions::try_laurent`
(builder `with_laurent`; off by default in the library so that internal
callers such as the lift searches keep their outcomes, on by default in
`polytool recurrence` and the MCP recurrence tools) the adaptive search adds a
third stage after its two
historical passes: the same shapes with a left-hand monomial `x^e`
(`e <= max_laurent_x_power`, default 2; `RecurrenceOptions::leader_x_power`,
so the rule reads `x^e f(n, t) P(n) = ...`) and with the left-hand factor
normalized on a coefficient other than its constant term (`x^j` or `n^i`
fixed to 1).  This reaches factors whose constant term is zero, for example
`n P(n) = (2n - 1)(2t - 1) P(n-1) - (n - 1) P(n-2)` for the shifted Legendre
polynomials.  Results the historical passes find are unchanged; the stage
runs only when they find nothing.  The rule keeps the whole left-hand factor
as its `denominator`, rows are exact quotients (a non-divisible row is
`RecurrenceEvaluationError::NonPolynomialQuotient`), and the JSON record of
the rule carries `x^e` in its denominator.

## Veronese-section lifts

`recurrence::find_veronese_section_lifts` looks for parents `P_n(x)` whose
coefficient section `V_(r,j)(P_n)(y) = sum_k [x^(r k + j)] P_n(x) y^k` is a
given recurrence-defined sequence `Q_n(y)`.  A real-rooted parent with
coefficients of one sign transfers real-rootedness to its sections, so a lift
with status `ProvedProductParent` proves that every `Q_n` is zero or
real-rooted with nonpositive roots.  The input recurrence must have
derivative-free, non-alternating terms with coefficients independent of `n`,
a constant (or no) denominator and no inhomogeneous term.

```rust
use polytool::recurrence::*;

let q = |n: i64| BigRational::from_integer(n.into());
// Q_(n+2) = 2 Q_(n+1) + (y - 1) Q_n, Q_0 = Q_1 = 1.
let recurrence = Recurrence {
    terms: vec![
        RecurrenceTerm::new(1, 0, BivarPoly { coeffs: vec![vec![q(2)]] }),
        RecurrenceTerm::new(2, 0, BivarPoly { coeffs: vec![vec![q(-1), q(1)]] }),
    ],
    denominator: None,
    inhomogeneous: None,
};
let rows = vec![vec![q(1)], vec![q(1)]];
let report = find_veronese_section_lifts(
    &recurrence,
    &rows,
    0,
    &VeroneseSectionLiftOptions::default(), // max_modulus 4, 12 parent rows, 256 candidates
)?;
let best = &report.lifts[0]; // proved lifts first
assert_eq!((best.modulus, best.residue), (2, 0));
assert_eq!(
    format_characteristic_polynomial(&best.parent_characteristic_polynomial, "x"),
    "L - 1 - x"
); // P_n = (1 + x) P_(n-1), P_0 = 1
assert_eq!(best.status, VeroneseSectionLiftStatus::ProvedProductParent);
// The parent as a polytool.recurrence.v1 record for the other recurrence tools.
let parent_json = best.parent_recurrence_json();
# let _ = parent_json;
# Ok::<(), RecurrenceError>(())
```

The report lists the input characteristic polynomial `chi(L, y)`, the lifts
(modulus, residue, parent characteristic polynomial `G(L, x)`, section
characteristic polynomial `N(L, y)`, cofactor `chi / N`, parent recurrence and
seeds, exact parent-row checks and status), the rejected candidates with a
reason, moduli whose factorization failed, and whether the candidate budget
was exhausted.  The report types implement `Serialize`
(`polytool.recurrence-veronese-lifts.v1`, exact rationals as strings).  The
algorithm and the argument that `d` identifying rows prove the identity for
all `n` are in [algorithms.md](algorithms.md#veronese-section-lifts).

### Certifying one candidate (index-dependent and differential inputs)

`recurrence::certify_veronese_section_lift` checks one candidate
`Q_n = lambda(n) V_(r,j)(P_(n+s))` for an input whose rule may have
index-dependent coefficients, derivatives on earlier rows and a denominator
`f(n, y)`.  The candidate (`VeroneseSectionCandidate`) gives the modulus
(2 to 4), the residue, the parent as a `polytool.recurrence.v1` record whose
denominator is free of `x`, an index shift `|s| <= 4` and a gauge
(`VeroneseSectionGauge::{None, Ratio, Closed}`).  The result
(`VeroneseSectionCertification`, `polytool.recurrence-veronese-certificate.v1`)
records the identity status (`Certified` with a replayable
`VeroneseForwardDivisionCertificate`, `SupportedByRows`, `Refuted`), the
parent proof (periodic product, paper theorem, root-domain claim, the
three-term, Liu--Wang, Liu--Wang derivative-lag or Ma--Wang interval theorem
below, a caller-supplied
`VeroneseParentAttestation`, or a `lean_proved` OEIS catalog flag, both of which
only give a conditional verdict) and the verdict.  `verify()` replays the certificate.

```rust
use polytool::recurrence::*;

let q = |n: i64| BigRational::from_integer(n.into());
// m (m - 1) Q_m = 2 (m - 1) Q_(m-1) + (y - 1) Q_(m-2), Q_0 = Q_1 = 1:
// the even sections of (1 + x)^m divided by m!.
let input = Recurrence {
    terms: vec![
        RecurrenceTerm::new(1, 0, BivarPoly { coeffs: vec![vec![q(-2)], vec![q(2)]] }),
        RecurrenceTerm::new(2, 0, BivarPoly { coeffs: vec![vec![q(-1), q(1)]] }),
    ],
    denominator: Some(BivarPoly { coeffs: vec![vec![q(0)], vec![q(-1)], vec![q(1)]] }),
    inhomogeneous: None,
};
let parent = Recurrence {
    terms: vec![RecurrenceTerm::new(1, 0, BivarPoly { coeffs: vec![vec![q(1), q(1)]] })],
    denominator: None,
    inhomogeneous: None,
};
let candidate = VeroneseSectionCandidate {
    modulus: 2,
    residue: 0,
    parent: RecurrenceJson::from_recurrence_rational(&parent, 0, &[vec![q(1)]], None),
    index_shift: 0,
    // lambda(n) / lambda(n - 1) = 1 / n, lambda(0) = 1.
    gauge: VeroneseSectionGauge::Ratio {
        numerator: vec!["1".into()],
        denominator: vec!["0".into(), "1".into()],
        initial_value: "1".into(),
    },
};
let result = certify_veronese_section_lift(
    &input,
    &[vec![q(1)], vec![q(1)]],
    0,
    &candidate,
    &VeroneseSectionCertifyOptions::default(),
)?;
assert_eq!(result.verdict, VeroneseSectionVerdict::Proved);
result.verify()?;
# Ok::<(), RecurrenceError>(())
```

The transport conventions, the pseudo-division and the soundness argument are
in [algorithms.md](algorithms.md#certifying-one-candidate-v2).

### Real-rootedness theorems for recurrences

`recurrence::check_three_term_recurrence_theorem`,
`recurrence::check_liu_wang_theorem`,
`recurrence::check_liu_wang_derivative_lag_theorem`,
`recurrence::check_liu_wang_three_term_theorem`,
`recurrence::check_ma_wang_interval_theorem`,
`recurrence::check_iterated_preserver_theorem`,
`recurrence::check_hypergeometric_row_theorem`,
`recurrence::check_variable_delay_theorem`,
`recurrence::check_residue_class_subsequence_theorem`,
`recurrence::check_index_section_lift_theorem`,
`recurrence::check_factor_gauge_theorem`,
`recurrence::check_lag_two_euler_theorem` and
`recurrence::check_binomial_perturbed_euler_orbit_theorem` apply a theorem to a
family given by a rule, a first index and seed rows (the rule applies from
`first_index + seeds.len()` on), and check every hypothesis exactly for all
indices.  The result (`RealRootednessTheoremReport`,
`polytool.recurrence-real-rootedness-theorem.v1`) gives the theorem and its
reference, the matched normal form with its coefficients as rational
functions of `n`, the hypotheses as `LiftHypothesis` entries (verified, failed
with the smallest failing index, or unresolved, with the sign checker's
replayable decision where one applies), the status (`proved`,
`hypothesis_failed`, `unresolved`, `not_applicable`) and, when proved, the
conclusion (first index, interlacing of consecutive rows, simple roots, root
region).  `verify()` replays it.

- Three-term: `f(n) P_n = c_1(n, x) P_(n-1) + c_2(n, x) P_(n-2)` with
  `deg_x c_1 <= 1` and `c_2 = gamma(n) w(x)`, `w` constant (Hermite, Laguerre,
  Chebyshev, Legendre) or `kappa (x + v_0)^2` (then `Q_n(y) =
  y^(d_n) P_n(1/y - v_0)` is the three-term family; Narayana).  With
  `RealRootednessTheoremOptions::root_region` it also certifies that every root
  lies in an open interval.
- Liu--Wang: `f(n) P_n = c_0(n, x) P_(n-1) + c_1(n, x) P'_(n-1)` with
  `deg_x c_0 <= 1`, `deg_x c_1 <= 2`; it proves every root `< 0` (Eulerian,
  type-B Eulerian).
- Liu--Wang derivative lag: `f(n) P_n = c_0 P_(n-1) + c_1 P'_(n-1) +
  c_2 P_(n-2)` with `deg_x c_0 <= 1`, `deg_x c_1, deg_x c_2 <= 2`,
  `V_n = c_1 / f` and `W_n = c_2 / f` nonpositive left of `0` (one of them
  negative there), vanishing at `0`, and growth one of the degrees; it proves
  strict interlacing of consecutive rows and every root `< 0` (Delannoy,
  deco, OEIS A046739).  When a power `x^e` divides the two seed rows of the
  induction it proves the rows divided by `x^e` and concludes every root in
  `(-inf, 0]` (derangement excedances, OEIS A271697, where `P_2 = 0`); zero
  seed rows are allowed and named in the conclusion.  The report records the
  mirrored row route of the Lean library
  [RealRooted](https://github.com/PerAlexandersson/RealRooted) in
  `lean_route` (`halfGrowth`, `sign` for three-term rules, or `LiuWang`) and
  its declarations in `lean_declarations` (both omitted from the JSON for the
  other checks). This test refuses the binomial Eulerian rule (OEIS A046802)
  because its lag coefficient `(1 - n) x` is positive left of `0` at `n = 2`.
  The residue bound below proves it directly.
- Liu--Wang three-term (L. L. Liu and Y. Wang, Adv. Appl. Math. 38 (2007)
  542-560, Theorem 2.1 and Corollary 2.4): `f(n) P_n = c_1(n, x) P_(n-1) +
  c_2(n, x) P_(n-2)`, optionally with a derivative term `c_d(n, x)
  P'_(n-1)` (Theorem 2.3), `deg_x c_1 <= 1`, `deg_x c_d, deg_x c_2 <= 2`.
  The degree may grow by `0` or `1` at each step (half growth such as the
  Lucas rows OEIS A034807 is allowed); it proves real-rootedness and weak
  interlacing of consecutive rows when `B_n = c_2 / f` (and `V_n = c_d / f`)
  is `<= 0` on the real line, or on `(-inf, 0]` with every root of every
  row kept there (a root-sign induction with `P_n(0) > 0`, or nonnegative
  coefficients), or on a root window `[L, U]`, `(-inf, U]` or `[L, +inf)`
  with the containment conditions of RealRooted's
  `threeTerm_interlaces_of_roots_mem_Icc`.  It also runs on `P_n / x^m`,
  on the reversal `x^(d_n) P_n(1/x)` and on a gauge `P_n / (x + v)^n`
  (real-rootedness, no interlacing of the original rows), and moves the
  induction start to certify a root region.  A039692 (`B_n` positive at
  the common root `-1`) is not claimed.
- Ma--Wang interval: `f(n) P_n = c_0(n, x) P_(n-1) + gamma(n) (x - L)(x - U)
  P'_(n-1)` with `deg_x c_0 <= 1` and rational `L < U` read off the rule; it
  proves every root in the closed interval `[L, U]` (an end open when no row
  has a root there) and weak interlacing of consecutive rows, by the exact
  two-endpoint criterion of Ma and Wang (EJC 15 (2008) R17, Theorem 2 and
  Corollary 3; RealRooted `affineEndpointStep_closed`): with
  `a_n = [x^1] c_0 / gamma > 0`, the thresholds
  `c_0(n, U) / ((U - L) gamma) + m_U(n) >= 0` and
  `-c_0(n, L) / ((U - L) gamma) + m_L(n) >= 0`, where the endpoint
  multiplicities `m` of the previous row are tracked exactly (each grows by
  one after an index where its threshold vanishes).  Ordered set partitions
  `k! S(n, k)` (OEIS A019538, A131689), the Ward numbers (A134991, A269939)
  and the Stirling--Frobenius rows (A225472, A225473, A225476) are proved
  this way; a failing threshold names the row that leaves the interval.
  `lean_declarations` lists the RealRooted step theorems (no row route).
  The same route supports a linear derivative multiplier on a half-line:
  `P_n=(A_n(x-U)+B_n)P_(n-1)+K_n(x-U)P'_(n-1)`, with fixed rational `U`,
  `K_n>0`, nonzero real-rooted seeds with roots `<=U`, and either `A_n>0`
  (degree increases by one) or `A_n=0` and
  `B_n+K_n deg(P_last_seed)>0` (degree stays fixed). These are exact
  all-index checks, including nonvanishing denominators. The counter proves
  `B_n/K_n+m(n)>=0`; it raises the endpoint multiplicity after equality.
  We apply Ma--Wang, Theorem 2, including (b), (c) and (A)
  ([arXiv:math/0611826v2](https://arxiv.org/abs/math/0611826v2)).
  In `y=x-U` the coefficient recurrence has diagonal `B_n+K_n k>=0`
  for `k>=m(n)` and subdiagonal `A_n>=0`, so nonnegative coefficients
  are preserved after choosing positive leading sign. The result includes
  weak adjacent interlacing and permits endpoint zeros of unbounded
  multiplicity. `MaWangEndpointCertificate` records the endpoint, initial
  multiplicity, degree step and counter bounds; replay rechecks the symbolic
  induction. The counter follows at most 64 hits and searches at most
  100000 indices per hit, with an exact affine lattice shortcut for periodic
  hits. An unclosed half-line attempt leaves the previous route result intact.
- Iterated preserver: a first-order rule `f(n) P_n = sum_d c_d(n, x) D^d
  P_(n-1)` whose step is recognized exactly (an identity of Ore operators,
  replayed by `IteratedPreserverCertificate::verify_operator_identity`) as
  `T_n = a_n(x) S_n`, with `S_n` the identity or an operator of the
  preserver menu (`phi(n, D)`, `f(n, theta)`, the Euler step, `x^m D^j`,
  `D^j x^m`, with the menu's theorems and side conditions) and `a_n =
  g(x) h(n, x)` (the gcd `g` free of `n` checked exactly, `h` of degree
  `<= 2` by the sign checker).  For a closed region `R` among `(-inf, 0]`,
  `[0, inf)` (through `x -> -x`) and the line it proves every row nonzero
  and real-rooted with every root in `R`, from the last seed row on, with an
  exact degree step `Lambda(n, deg P_(n-1)) != 0`; earlier seed rows, which
  need not follow the rule (OEIS A028262, A029635, A024462), are checked
  exactly, and zero seed rows are allowed (the conclusion starts after the
  last one).  For an Euler step the raising condition is degree-local:
  `u(n) > 0` and `u(n) + v(n) deg P_(n-1) > 0` (so `u + v k > 0` for every
  `k <= deg P_(n-1)`, RealRooted `IsPFPolynomial.generalStep_of_natDegree_le`
  with `d = deg P_(n-1)`) replace the menu's `v >= 0` (OEIS A166960,
  A166961, A166962, A166972).  The menu ends with Brändén's Weyl step
  `S_n = A + B D + C D^2` (P. Brändén, Trans. Amer. Math. Soc. 358 (2006),
  Corollary 3.5): `B^2 - 4AC >= 0` on the line, `A` strictly interlacing or
  strictly alternating left of `B` with leading coefficients of the same
  sign, and `S_n(x^k)` of degree `deg A + k` with leading coefficients of
  one sign for every `k >= 0` (exact for fixed operators, the sign checker
  for index-dependent ones; `(-inf, 0]` when every coefficient has one
  sign); OEIS A048854, A143497, A151775, A397048 are proved this way, while
  the half-line Euler step of A036969, whose discriminant is negative for
  `x > 5/4`, is not a global preserver (`check_weyl_step_preserver` returns
  the point, by Borcea--Brändén 2010, Theorem 1.3).  A single-lag rule
  `P_n = T_n(P_(n-L))` runs in each residue class (A305540, A321434), and
  after the identity the induction may run on `P_n / x^e` (A269945), on
  `P_n(x + r)` or on the reversal at the nominal degree (A008957, A191935);
  `IteratedPreserverCertificate::coordinates` records which.  A linear
  multiplier gives weak interlacing of consecutive rows, as does a Weyl step
  free of `n` once the first pair of rows it generates is checked to
  interlace (Corollary 2.5: a real-rootedness preserver keeps the
  alternation of two polynomials); otherwise none is claimed.
  When the existing checks do not prove a lag-one rule of derivative order
  two, the same route searches for a product of two first-order operators
  over `Q(n)[x]`, after a real-rooted multiplier obtained from the common
  coefficient gcd over `Q(n)[x]` (fixed factors are kept separately). The certificate's
  optional `factors` records `a(n,x)+b(n,x)D` in application order; the
  full Ore identity is replayed after clearing all index denominators.
  Each factor uses the existing preserver menu or the shared Liu–Wang
  conditions: degree grows by one with positive leading ratio,
  `b(n,0)=0`, `b(n,x)<=0` on `x<0`, and `a(n,0)>0` for every rule index.
  A constant sign change is allowed; reflection handles `[0,inf)`.
  The extension to the closed ray follows by continuity at fixed input
  degree. All intermediate degrees and leading coefficients are checked
  exactly; no intermediate image vanishes. The composite's degree law is
  checked independently, and no simplicity or interlacing is claimed.
  This proves the insertion product `D_(3n-2) D_(3n-3)` defining
  `A_(n,0)` in [Ma–Wang, arXiv:2610.03111](https://arxiv.org/abs/2610.03111),
  where `D_L=(1+Lx)+x(1-x)D`.
  The deterministic search enumerates at most 64 monic divisors of the
  leading x-polynomial up to index scalars, with derivative coefficients
  of x-degree at most two, and seeks multiplication coefficients of
  x-degree at most two. Descending coefficient equations of the exact
  Riccati remainder are solved over `Q(n)` by bivariate factorization
  (recombination budget 256); an unconstrained coefficient is set to zero,
  and systems requiring coupled lower coefficients remain unsearched.
  Bounds: input x/index degrees 8/4 (x-degree at most 4 after removing
  the common multiplier), rational search-coefficient numerator/denominator
  degrees 24 and coefficient sizes 512 bits (before clearing index
  denominators for Ore identities), 64 coefficient nodes
  per divisor and degree bound, 128 returned products. Exhausting a bound
  or finding no candidate is incomplete recognition, never a disproof of
  real-rootedness or of factorability.
- Hypergeometric rows: rows whose coefficient ratio `[x^k] P_n /
  [x^(k-1)] P_n` is a product of factors linear in `k` and affine in `n`.
  A row relation `p(n, k) [x^k] P_n + q(n, k) [x^(k-1)] P_n = 0` (total
  degree at most 4) is fitted exactly and proved for every `n` by an
  invariant row-annihilator system of the rule, the certificate of the
  Hadamard-factor lifts (`H(n) = p(n, theta) + x q(n, theta + 1)` is in the
  module of an invariant system).  In the coordinates `U_j = [x^(j +
  v(n))] P_n` (valuation `v(n)` affine) or `U_j = [x^(d(n) - j)] P_n`
  (reversal at the degree), the ratio `C(n) prod (j + a) / prod (j + b)` is
  matched with multiplier sequences applied to `(1 + x)^M(n)`: the base
  `j - M - 1` over `j`, complements `j - M' - 1` (`k -> M'!/(M' - k)!`,
  Pólya--Schur, Theorem 7.1 of P. Brändén, arXiv:1410.6601, with
  exponential generating function `(1 + x)^M'`), pairs `(j + a)/(j + b)`
  with `a - b` a nonnegative integer and `b > -1` (the polynomial
  `(k + b + 1) ... (k + a)`, Laguerre's theorem), reciprocals `1/(b + 1)_k`
  with `b > -1`, and the scale `C_eff > 0`; every condition is decided for
  all `n` by the sign checker.  The support (`[x^k] P_n = 0` outside
  `[v(n), d(n)]`) comes from valuation and degree bounds of the rule or from
  the relation, and the first coefficient `U_0(n) != 0` from its scalar
  recurrence (a hypergeometric solution with positive ratio, or positive lag
  coefficients).  It proves every row nonzero and real-rooted with every root
  in `(-inf, 0)` (`(-inf, 0]` with a valuation), no interlacing: OEIS
  A330798 (`sum_k binom(n, k) (2n + 1)_k / (n + 2)_k x^k`), A124848,
  A110608, A119308, A123160, A124860, A128540, A253283, A286785, A357613,
  A359363, A376827.  When no such matching exists and the three-over-two
  branch below does not apply, a bilateral matching also admits
  co-reciprocals: numerator factors `j - M - 1 - b` with `b > -1`, giving
  `k -> 1/(b + 1)_(M - k)`.  The rows are then `sum_k binom(M, k) alpha_k
  beta_(M - k) y^k` for nonnegative multiplier sequences `alpha`, `beta`:
  the image of `(1 + y)^M` under `alpha`, reversed at degree `M`, mapped by
  `beta` and reversed again (the reversal of a real-rooted polynomial with
  nonnegative coefficients is again one, RealRooted
  `IsPFPolynomial.reverse`).  This covers the normalized Jensen rows of
  `k -> 1/((a_1)_k ... (a_r)_k)` (OEIS A111910); its hypotheses are
  `co_reciprocal_<i>`, and the same conclusion is claimed.  The factor `j - n - 1/2` in the
  denominator for A318397 has no multiplier match. A separate exact
  ratio check within the same theorem now handles [triangle squares
  and reversals](triangle-powers.md) and [odd binomial sections with
  Euler factors](recurrence-proof-candidates.md). It uses the all-index
  row relation, a nonzero constant coefficient and absence of poles
  at positive integer indices. In each case a fixed positive scaling
  of the variable is allowed.
  For [quartic ratios](jacobi-products.md) the checker tests whether
  the proposed operator generates an invariant system, possibly with an
  adjacent-row relation. It checks support independently. Jacobi products
  can give strict interlacing and simple negative roots.
  A [direct binomial power check](jacobi-products.md#recovering-higher-binomial-powers-from-the-operator)
  uses the operator to identify powers beyond the degree-four fit.
  The same theorem can [recover two polynomial factors](jacobi-products.md#recovering-two-polynomial-factors)
  of an adjacent coefficient ratio from both ends of each row, then
  prove the relation by exact substitution into rules of lag at most
  three. The report records the factors in `normal_form` and the checks
  in `diagonal_identity` and `diagonal_multipliers`.
  The row-hypergeometric theorem also recognizes terminating three-over-two rows
  in the exact weak parameter range of arXiv:2208.03539v2, Theorem 8.4, with
  coefficientwise closure at the boundary. The typed
  `recurrence::HypergeometricThreeFTwoCertificate` is available through
  `RealRootednessTheoremReport::hypergeometric_three_f_two_certificate` and the
  `RouteCertificate::HypergeometricRow` variant. Report verification recomputes
  both parity identities, the invariant row-annihilator proof, support and the
  nonzero boundary coefficient. See the
  [CLI ratio and normalization conventions](cli-recurrence.md#terminating-three-over-two-row-proofs)
  for parameter ordering, scaling, reversal and the precise strictness claims.
- Fixed-delay window (RealRooted row route `variableDelay`,
  `RealRooted/Interlacing/VariableDelay.lean`, after Fisk, Example 16.10):
  `f(n) P_n = A(n) P_(n-1) + B(n) x P_(n-L)`, `L >= 2`, with `a = A / f > 0`
  and `b = B / f >= 0` for every `n >= N` (sign checker), a nonzero constant
  first row, and every later seed row an exact window step `a_m P_(m-1) +
  b_m x P_(max(m-L, first))` with rational `a_m > 0`, `b_m >= 0` (recorded in
  `RealRootednessTheoremReport::variable_delay_certificate()` and replayed by
  `VariableDelayCertificate::verify_seed_steps`).  It proves every row
  nonzero with nonnegative coefficients (up to the sign of the first row) and
  every root in `(-inf, 0)`, and `P_A << P_B` (weak interlacing, RealRooted
  `StrictInterl`) for `A <= B <= A + L`.  `lean_declarations` names
  `strictInterl_of_scaled_fixedDelay_recurrence` (or
  `strictInterl_of_fixedDelay_recurrence` when every `a = 1`) and
  `hasNonnegCoeffs_of_scaled_fixedDelay_recurrence`.  OEIS A201013
  (`P_n = (n + 2) P_(n-1) + binom(n + 2, 2) x P_(n-3)`) is proved this way;
  the paper-theorem route `fixed_delay_predecessor_window` covers `a = 1`
  with canonical seeds only.
- [Auxiliary sequences](auxiliary-interlacing.md) (`auxiliary_interlacing`).
  `recurrence::check_auxiliary_interlacing_theorem` recovers a primitive,
  a rational or quadratic generating function, a shifted Hermite square,
  a gamma polynomial, a signed binomial sum, a four-state matching
  recurrence or a real part of a complex power. The report accessor
  `auxiliary_interlacing_certificate()` returns the exact reconstructed
  parameters. Check the conclusion for the root region, simplicity and
  interlacing available in each case.
- [Residue bounds](residue-cone.md) (`residue_cone`).
  `recurrence::check_residue_cone_theorem` checks the startup and the
  differential operator, including the derivative terms at earlier lags.
  `residue_cone_certificate()` records the method and its evidence.
  `Growing` counts positive roots of one polynomial. `Split` checks
  two simultaneous inequalities using Sturm–Tarski queries.
  `Alternating` records a common power of x and a possible older zero seed.
  Its index sign certificates appear in the report hypotheses.
  `SignedResidues` gives the parameters of [two coupled recurrences](signed-residues.md)
  and a rational witness for the total variation bound.
  `AuxiliarySystem` records the [recovered matrix and signed weights](auxiliary-systems.md).
  `AuxiliaryHankel` (tag `auxiliary_hankel`) records the prefix, `d`, `c`, `s`
  and the reduced transfer `numerator`/`denominator` (ascending in `z`,
  denominator constant `"1"`) for the [two-Hankel test](auxiliary-systems.md#two-hankel-matrices-of-the-reduced-transfer)
  ([proof](ellipsoidal-residues.md#two-hankel-matrices-as-a-certificate)):
  replay recomputes the moments, `H` and `2sH-H_2` and their exact inertia.
  It is tried only when no tested matrix satisfies the `AuxiliarySystem` bound.
  `EulerianResidual` and `EulerianLevel` identify [Eulerian differences and binomial Eulerian levels](eulerian-residual.md).
  `EulerianGeometric` identifies [Eulerian rows with a geometric sum removed](eulerian-geometric.md)
  and proves simplicity and negativity without an interlacing claim.
  The [table of auxiliary families](auxiliary-interlacing.md) lists the
  conclusions for `SchroederNarayana`, `NarayanaDifference`, `DiagonalStirling`,
  `Rna`, `ParityEuler`, `PeriodicChebyshev`, `PerturbedCosine`, `BinomialCube`
  and `FiniteSymbol`. The last variant distinguishes a differential operator
  on monomials from constant rows with an excluded zero in the prefix.
- Positive lag-two Euler (`lag_two_euler`): with `theta = x D` and
  `m = n - first_index`, the normalized operators are
  `[(a+b theta)+x(a+b(m-1)-b theta)] P_(n-1)` and
  `c x(theta+1)(m-1-theta) P_(n-2)`. Recognition converts
  `x^d D^d` to falling factorials in `theta` and checks the complete operator
  identity. The original scalar denominator is nonzero, `a > 0`,
  `b-a >= 0`, `c >= 0` on every integer of the rule range, decided by the
  exact rational-function sign checker. The first two rows are `w` and
  `u+v x`, `w,u,v > 0`; every additional seed, including moved-start rows,
  must be an exact step with these scalar inequalities. Their scalars are
  solved exactly (a two-variable nonnegative linear system after fixing
  `a` from the constant terms), allowing arbitrary positive seed steps
  before the rule starts. Every row has `n-first_index` simple negative
  roots, adjacent strict interlacing and auxiliary interlacing
  `(theta+1)(m-theta)P_(n-1) StrictInterl P_n`.
  `lag_two_euler_certificate()` returns a `LagTwoEulerCertificate` with
  normalized rational functions, the positive seeds and every later seed
  step. Its `verify_operator_identity` and `verify_seed_steps` replay those
  identities independently; report replay also verifies all sign certificates.
  `lean_declarations` names `RealRooted.lagTwoEuler_recurrence_certificate`
  and `RealRooted.lagTwoEuler_recurrence_simpleNegRooted` from
  `RealRooted/EulerianTriangles/LagTwoRecurrence.lean`. The triangle
  specialization `a=1`, `b=m`, `c=m lambda_n` covers A157147–A157151 and
  A157637. Negative lag corrections (A157152–A157156) fail `c >= 0`;
  A157152 already has a non-real-rooted row at index 8, while the other
  negative-sign families remain open. For matching negative-lag seeds the
  failed sign check may also explain a [parameter obstruction](negative-euler-threshold.md),
  [strict ultra-log-concavity](negative-euler-edge.md#ratios-on-the-coefficient-lattice)
  or [strict gamma positivity](negative-euler-gamma.md).
  Discovery records this route only
  when its operator form matches; it follows the existing routes to retain
  their proof priority and is offered in both parent menus.
- Binomial-perturbed Euler orbit (`binomial_perturbed_euler_orbit`): the exact
  lag-two theta recurrence of
  [RealRooted issue #2513](https://github.com/PerAlexandersson/RealRooted/issues/2513),
  with `s>=1`, `kappa>=s+4`, `Q_0=1`, `Q_1=1+2u`,
  `Q_2=1+kappa*u+kappa*u^2`. We recover the integer degree shift from the
  lag-one coefficient `2+1/(m-2)` and `s` from its theta coefficient,
  compare every operator coefficient as a rational function of the index,
  and check every seed against the canonical family. The rule starts at
  `m>=3`; nonvanishing of its original scalar denominator is decided for
  every later integer, retaining singularities of common factors. The
  Eulerian Mobius coordinate is also supported:
  `Q_m(u)=(1+u)^m P_n(u/(1+u))`, `m=n+offset`, with the exact transported
  recurrence and an inductive degree cap. The conclusion gives `m` simple
  roots in `(-1,0)` (Q) or `(-inf,0)` (P), and strict adjacent interlacing
  with its direction preserved by the increasing coordinate map.
  `binomial_perturbed_euler_orbit_certificate()` returns a
  `BinomialPerturbedEulerOrbitCertificate`; its `verify(rule,first,seeds)`
  independently recomputes transport, operator matching, parameters,
  seeds, start range and denominator hypotheses. The reduction
  `q_m(x)=r*p_m(x)+(1-r)*x^m`, `x=2u+1`,
  `p_(m+1)=(x+(s/2)(x^2-1)D)p_m`, `r=(kappa-4)/(2s)` is checked exactly
  in tests. Discovery records matching rules only; the parent cascade
  tries it while unproved. `lean_declarations` names
  `RealRooted.strictInterl_of_orbitPerturbation_recurrence` (plus
  `RealRooted.strictInterl_cayleyTransform_succ_of_roots_mem_Icc` after the
  Mobius transport); Lean replay `not_attempted`.
- Residue classes (RealRooted row route `subseq`): when every lag of the
  rule is a multiple of `p >= 2` (the gcd), each class `P_(first + j + p m)`,
  `m >= 0`, is an exactly derived family in `m` (the rule at
  `n = first + j + p m`, lags divided by `p`, the class seed rows),
  proved by the first theorem of the class menu (the checks above and the
  fixed-delay window) that proves it, its report kept in
  `RealRootednessTheoremReport::residue_class_certificate()` and replayed; a class of
  zero seed rows is identically zero (homogeneous rule, `f` nonzero on the
  class, decided exactly).  It proves every row zero (named in the
  conclusion) or real-rooted, with the hull of the class regions; no
  interlacing of consecutive rows.  Zero classes give infinitely many zero
  rows: the conclusion then records them in
  `RealRootednessTheoremConclusion::zero_residue_classes`
  (`ZeroResidueClasses { period, residues }`, residues of the index `n`),
  its `first_index` bounds only the rows outside them
  (`proves_row_nonzero_and_real_rooted(n)`, `has_zero_residue_classes()`),
  and the discovery report replaces `real_rooted_from_index` by
  `real_rooted_outside_zero_residue_classes`.  The field is omitted for
  every other conclusion.  OEIS A099605, A132918, A137374, A171608,
  A211956, A223168 and A286100 (lags `2` and `4`) are proved this way;
  A132918 and A286100 (even rows) and A003982 (odd rows) have a zero
  class.
- Index-section lift (RealRooted row route `pathPower`, the inverse of
  `subseq`): for a rule `P_n = sum_k a_k(x) P_(n-k)` of order `r` whose
  multipliers depend on `x` only, the rows (after `s` exceptional prefix
  rows, `s` the seeds beyond the order or one more) are shown to be every
  `p`-th row of a parent family, `P_(first + s + m) = T(Q_(p m))` for every
  `m >= 0`, with `T` the identity or the reversal
  `S_m(x) = x^(d m + e) P_(first + s + m)(1/x)` (`d` the degree slope of the
  rule, `e` the smallest offset making the seeds polynomial).  The search
  factors `chi_T(w^p)` over `Q[x]` for `p = 2, ..., 5`
  (`MAX_INDEX_SECTION_PERIOD`), takes the monic divisors `psi(w)` of degree
  `r` with `Res_w(psi(w), z - w^p) = chi_T(z)` (exact, from the power sums of
  the roots of `psi`), and solves the `r x r` seed system over `Q(x)` for
  polynomial parent seeds; at most 64 divisors are examined and 6 parents
  sent to the parent menu (deterministic counts).  The identity holds for
  every index by an equal-order recurrence argument: the characteristic
  polynomial of the `p`-th power of the companion matrix of `psi` is the
  resultant, so by Cayley--Hamilton `m -> Q_(p m)` follows the transformed
  rule, and it agrees with `S` on the `r` seeds.  The parent is proved by
  the theorems above (the parent menu); its report and the section data are
  kept in `RealRootednessTheoremReport::index_section_certificate()`
  (`IndexSectionCertificate`, recomputed by `IndexSectionCertificate::verify`:
  transform, resultant, divisibility, seed agreement and the parent proof's
  replay).  The exceptional rows and the section rows before the parent's
  first proved index are checked exactly.  It proves every row nonzero and
  real-rooted; the root region is the parent's (identity) or its reciprocal
  image closed at `0` (reversal: a degree drop of the reversed row is a root
  of `P_n` at `0`, as for A116088); no interlacing.  OEIS A109955, A109960,
  A116088, A116089, A127893, A193636 and A206294 (parents
  `Q_n = Q_(n-1) + x Q_(n-L)`, proved by the fixed-delay window) are proved
  this way; A114123, A184883 and A216182 have a section identity whose
  parent `1/(1 - t - x t^2 - x t^3)` stays open (status
  `hypothesis_failed`, "parent open").  `lean_declarations` names
  `LinearRecurrence.ofMatrix_pow_isSolution_subsequence` and, as used,
  `RealRooted.Tactic.reflectedRecurrence_isSolution` and
  `RealRooted.Tactic.prependedRecurrence_isSolution`; RealRooted's route
  fixes the parent (path-power clique polynomials), polytool takes any
  parent proved here.  The lift is also parent route 8e of the Veronese
  parent provers (`VeroneseParentProofRoute::IndexSectionLift`), for a
  parent the earlier routes leave open.
- Factor gauge with a bounded residual (RealRooted row routes `powerForm`,
  `closedForm` and `factorPower`): for a rule
  `f(n) P_n = sum_j kappa_j(n) q(x)^j P_(n-j)` of order `L >= 2` (no
  derivative), with one monic `q` (the exact `j_0`-th root of the lag-`j_0`
  multiplier, checked against every lag; a constant `q` is allowed), put
  `e = N - 1` (the last seed row), `g` the gcd of the gauged window
  `q^(e-m) P_m`, `m = e - L + 1, ..., e`, and `T_m = q^(e-m) P_m / g`.  Then
  `P_n = q^(n-e) g S_n` for every `n >= e`, where `S_n = T_n` on the window
  and `f(n) S_n = sum_j kappa_j(n) S_(n-j)` after it (multiply out: the
  powers of `q` match), so `S_n` stays in the span `W` of the window and
  its coefficients are scalar sequences with that scalar recurrence.  The
  real-rootedness of `S_n` for every `n >= N` is decided from the shape of
  `W` (`FactorGaugeResidualShape`): degree at most one (always); degree two,
  `B^2 - 4AC >= 0`; degree three, the formal discriminant
  `18abcd - 4b^3 d + b^2 c^2 - 4ac^3 - 27a^2 d^2 >= 0` (it is
  `b^2 (c^2 - 4bd)` when `a = 0`, so it also covers degree drops);
  palindromic quartics `a x^4 + b x^3 + c x^2 + b x + a` with `a` of one
  strict sign, through `u = x + 1/x` and `h(u) = a u^2 + b u + (c - 2a)`:
  both roots of `h` at most `-2` (`b >= 4a`, `h(-2) >= 0`, discriminant
  `>= 0`, RealRooted `splits_palindromic_quartic`), both at least `2` (the
  mirror), or `h(2) <= 0` and `h(-2) <= 0`.  For degree two and more the
  coefficients of `S_n` must be polynomials `pi_k(n)`: the interpolant
  through computed values is accepted only when it satisfies the scalar
  recurrence identically and agrees with the window (an identity for every
  index; for constant multipliers this is the case of characteristic roots
  all `1`), and the conditions are signs of polynomials in `n` decided by
  `decide_index_rational_function_sign`; otherwise the theorem is
  `not_applicable`.  `S_n != 0` for every `n >= N` comes from the top
  coefficient polynomial, from a coefficient `sum_i c_i lambda_i^n` of a
  constant scalar recurrence with distinct rational characteristic roots
  whose first root strictly dominates from an index `n*` on (exact
  threshold, the values before it checked; `FactorGaugeDominantRoot`), or
  from the shared leading-coefficient certificate.  `q`, `g` and every seed
  row are checked exactly.  It proves every row nonzero and real-rooted;
  the region `(-inf, 0)` (or `(-inf, 0]`) is claimed only when `q`, `g`,
  the seeds and every coefficient of `S_n` (decided signs) have one sign,
  and weak interlacing of consecutive rows only for a constant residual and
  a linear `q` (`P_n = (s(n)/s(n-1)) q P_(n-1)`).  The data are kept in
  `RealRootednessTheoremReport::factor_gauge_certificate()` (`FactorGaugeCertificate`;
  `FactorGaugeCertificate::verify` replays the rule factorization, the
  window identities, the shape, the coefficient identities and the
  dominant-root inequality).  OEIS A124376, A157169 and A157171
  (palindromic quartic residual after `(1+x)^(n-4)`), A110200 (linear
  residual, nonzero by the dominant root `4`), A133109 (monomial rows
  `c_n x^(n-1)`), A141611 and A128541 are proved this way, as are A106246,
  A124932, A125092, A128540, A127647 and the tail of A332496.  The gauge is
  also parent route 8f (`VeroneseParentProofRoute::FactorGauge`), for a
  parent the earlier routes leave open.

When a theorem fails at the supplied seeds, the checks retry with the
induction start moved up to `RealRootednessTheoremOptions::maximum_start_delay`
rows later (default 3): the skipped rows are generated by the rule and enter
as seed rows, checked exactly, so the conclusion still covers every
`n >= first_index`.  The report records the delay in `start_delay` (omitted
from the JSON when zero) and `verify()` replays it.  The Eulerian rule from
`A_0 = 1` (where `A_1 = A_0` does not raise the degree) is proved this way
with `start_delay = 1`.

A rule with a left-hand factor `x^e f(n)` (`e >= 1`, `f` free of `x`), as the
adaptive search returns it with `try_laurent`, is checked through the exactly
equivalent rule `f(n) P_n = sum (c / x^e) D^d P_(n-r)` when `x^e` divides every
right-hand coefficient (terms with the same lag, derivative order and sign are
added first): both rules give the same rows, because `x^e` cancels in `Q[x]` at
every index with `f(n) != 0` and both keep a row with `f(n) = 0` as a seed.  The
report keeps the supplied rule in `recurrence` and records the original and the
normalized rule in `left_hand_factor_normalization`
(`LeftHandFactorNormalization`); the normal form, hypotheses and conclusion are
those of the normalized rule, and `verify()` re-derives the normalization.
When `x^e` does not divide the right-hand side, the division by `x^e` is exact
on the rows only and not an identity of the rule, and the check reports
`not_applicable` with that reason.  The parent provers of the lifts, the lift
rule preparation and the Rolle root-domain matcher normalize the same way.

```rust
use polytool::recurrence::*;
use polytool::real_rootedness::RealInterval;

let q = |n: i64| BigRational::from_integer(n.into());
// Legendre: n P_n = (2n - 1) x P_(n-1) - (n - 1) P_(n-2), P_0 = 1, P_1 = x.
let legendre = Recurrence {
    terms: vec![
        RecurrenceTerm::new(1, 0, BivarPoly { coeffs: vec![vec![q(0), q(-1)], vec![q(0), q(2)]] }),
        RecurrenceTerm::new(2, 0, BivarPoly { coeffs: vec![vec![q(1)], vec![q(-1)]] }),
    ],
    denominator: Some(BivarPoly { coeffs: vec![vec![q(0)], vec![q(1)]] }),
    inhomogeneous: None,
};
let options = RealRootednessTheoremOptions {
    root_region: Some(RealInterval::closed(q(-1), q(1))),
    ..Default::default()
};
let report =
    check_three_term_recurrence_theorem(&legendre, 0, &[vec![q(1)], vec![q(0), q(1)]], &options)?;
assert!(report.is_proved());
let conclusion = report.conclusion.as_ref().unwrap();
assert_eq!(conclusion.interlacing, Some(RowInterlacing::Strict));
assert_eq!(conclusion.root_region.as_ref().unwrap().to_string(), "(-1, 1)");
report.verify()?;
# Ok::<(), RecurrenceError>(())
```

The parent provers of `certify_veronese_section_lift` try both theorems with
the region `(-inf, 0)` after the root-domain route.  The theorem statements,
the coordinate change and the root-region certificate are in
[algorithms.md](algorithms.md#real-rootedness-theorems-for-recurrences).

### The common lift summary

Every lift report carries a `lift_summary` (`recurrence::LiftSummary`): the
operation (`veronese_section` with modulus and residue, `symmetric_companion`
with `d_(n0)`, `hadamard_factor` with the factor, `row_factor` with `F` and
the exponent schedule, `gamma_polynomial` with the symmetry schedule and the
scale), the parent record, the identity status (`certified` with its
method, `supported_by_rows`, `unsupported`, `refuted`), the root transfer
(theorem, the parent root region and the input root region as
`RootInterval`s; the Veronese route needs parent roots in `(-inf, 0]`, the
symmetric-companion route an interlacing pair instead), the hypotheses with
their exact sign decisions, the parent proof (`proved` with a route, `open`,
`failed`, `attested`) and the verdict of `lift_verdict`: `proved` exactly when
the identity is certified, the parent is proved and every hypothesis is
verified, `route_failed` when the identity is refuted, the parent fails or a
hypothesis fails (which says nothing against the input).
`VeroneseSectionLift::lift_summary`,
`VeroneseSectionCertification::recompute_lift_summary` and
`SymmetricCompanionLift::recompute_lift_summary` compute it from the detailed
report, which stays authoritative.

The summary also records `input_interlacing` (`LiftInterlacingClaim`):
`proved` with a `LiftInterlacing` (kind `strict` or `weak`, orientation
`previous_interlaces_next` for `Q_(n-1) << Q_n`, `next_interlaces_previous`
or `unordered`, the first index `from_index`, and the theorem with its
premises), or `not_proved` with the reason.  It is an extra proved property:
the verdict does not depend on it.  The claim is transferred from the
interlacing that the parent's proving route concludes, which the parent
provers now record in `VeroneseParentProof::interlacing` (the window theorems
of route 2 and the three-term, Liu--Wang, derivative-lag and Ma--Wang
checks, all `P_(m-1) << P_m`), by one cited theorem per operation, and only
when the identity is certified and every transfer hypothesis is verified:

- operations independent of `n` that preserve real-rootedness on the whole
  line (the preserver-image claim, Hadamard multiplier sequences such as
  `1/k!` and `1/(alpha)_k`, basis maps whose theorem covers the whole line):
  the Hermite--Kakeya--Obreschkoff theorem, weak and `unordered`; exact
  nonzero successor image degrees strengthen the orientation to
  `previous_interlaces_next` (`PreservesRealRootedOrZero.interlaces`);
- Veronese sections (`VeroneseSectionCertification`): Athanasiadis and
  Wagner, arXiv:2404.12989, Corollary 5.6(b), weak, in the parent's
  orientation;
- row factors with a constant exponent: a common real-rooted factor keeps
  the cofactor's interlacing and orientation;
- a fixed positive multiplier preserves successor-degree interlacing
  (`Interlaces.diagonalOperator_of_pos`);
- cross-rank weights `gamma(k) delta(d-k)` preserve successor-degree
  interlacing of PF parents with nonzero constant terms. The supported
  factors are positive reciprocal factorial/rising-factorial sequences,
  reciprocal complement factorials, and shifted binomials whose two
  factorial shifts are nonnegative. An exact affine degree law aligns
  the factor's row index with the parent's degree. The scalar recurrence
  obtained by evaluation at zero must prove every constant term nonzero;
- scaled reverse-Hermite basis maps with `c_k=t^k/k!`, `t>0`, use
  `Interl.reverseHermiteTransform` on PF parents and preserve weak order;
- general index-dependent operators, variable row-factor powers, gamma
  lifts and symmetric companions retain their previous conclusions.

Stronger claims append `justification.transfer` (`LiftInterlacingTransfer`):
`lean_declarations`, exact `degree_certificates`, an optional
`constant_coefficient_certificate`, and the all-index `hypotheses`.
These are recomputed by the enclosing certificate verifier. Lean replay
remains `not_attempted`. Failed or unresolved hypotheses retain the existing
claim. Catalog and structural closure conclusions append `interlacing`
only when the recorded parent and transfer prove it; proof routes and
real-rootedness verdicts are unchanged.

### Parent provers and prepared rules

The building blocks the lifts share are public for applications that chain
lifts over their own parent records:

- `recurrence::prepare_lift_rule` validates a scalar rule with its supplied
  rows (positive offsets, homogeneous, rows reproduced, leader decided
  nonzero at every later index) and returns a `PreparedLiftRule` with the
  normalized rule, the first index and the identifying seeds;
- `recurrence::prove_parent_real_rootedness` runs the parent provers on a
  `ParentRecurrenceRecord` (rule, seeds, first index) and returns the
  `VeroneseParentProof`: every row zero or real-rooted with coefficients of
  one sign, for every `n`, with the route, or `not_proved` / `refuted`;
- `recurrence::find_bounded_root_region_report` returns a replayable
  `RealRootednessTheoremReport` proving every row real-rooted in a bounded
  interval (the Ma--Wang interval check, then the three-term theorem with a
  chosen bounded region), or `None`;
- `PreserverParentLibrary::add_parent_record` adds one named parent record
  to a preserver-image parent library, with its proved root region.

## Symmetric-companion lifts

`recurrence::find_symmetric_companion_lifts` recognizes a palindromic sequence
`A_n`, given by a scalar recurrence and seeds, as the symmetric part of a
parent `P_n = A_n + x B_n` with a first-order rule
`P_(n+1) = (a_n + b_n x) P_n + c_n x (1 - x) D P_n`, and certifies the
reconstruction for every index.  The parameters are searched as exact
rational polynomials of degree at most one in `n`; the symmetry schedule
`d_n = d_(n0) + (n - n0)` is supplied or inferred.  The input recurrence may
have derivatives; its left factor must be free of `x`, with no `(-1)^n`
factors and no inhomogeneous term.

```rust
use polytool::recurrence::*;

let q = |n: i64| BigRational::from_integer(n.into());
let term = |offset, derivative, rows: &[&[i64]]| {
    RecurrenceTerm::new(
        offset,
        derivative,
        BivarPoly::from_coefficients_normalized(
            rows.iter().map(|r| r.iter().map(|&c| q(c)).collect()).collect(),
        ),
    )
};
// The symmetric parts of the 1/2-Eulerian polynomials (target index m):
// A_m = [1 + (4m - 7) x] A_(m-1) + 4x(1 - x) A'_(m-1)
//       - [(6m - 15) x + (4m^2 - 22m + 30) x^2] A_(m-2)
//       - x(1 - x)[6 + (8m - 26) x] A'_(m-2) - 4x^2 (1 - x)^2 A''_(m-2).
let recurrence = Recurrence {
    terms: vec![
        term(1, 0, &[&[1, -7], &[0, 4]]),
        term(1, 1, &[&[0, 4, -4]]),
        term(2, 0, &[&[0, 15, -30], &[0, -6, 22], &[0, 0, -4]]),
        term(2, 1, &[&[0, -6, 32, -26], &[0, 0, -8, 8]]),
        term(2, 2, &[&[0, 0, -4, 8, -4]]),
    ],
    denominator: None,
    inhomogeneous: None,
};
let seeds = vec![vec![q(1), q(1)], vec![q(1), q(7), q(1)]]; // A_2, A_3
let report = find_symmetric_companion_lifts(
    &recurrence,
    &seeds,
    2,
    &SymmetricCompanionLiftOptions::default(),
)?;
let lift = report.proving_lift().expect("certified, theorem applies");
// P_(n+1) = (1 + 2n x) P_n + 2x(1 - x) P_n', P_2 = 1 + 2x, B_2 = 1.
assert_eq!(lift.certificate.companion_seed, vec!["1".to_string()]);
let replay = verify_symmetric_companion_certificate(&lift.certificate, 10)?;
assert!(replay.is_certified() && replay.theorem_applies());
# Ok::<(), RecurrenceError>(())
```

Each lift carries a replayable `SymmetricCompanionCertificate` (source and
seeds, schedule, the parameter witnesses `a, b, c, delta, epsilon` as
polynomials in `n`, the eliminated operator with its derivation from the
source rule, the companion seed and the parent as a `polytool.recurrence.v1`
record) and the verifier's statuses, kept apart: the identity (`certified`,
`candidate`, `unsupported` for a vanishing coupling, `rejected`), the
real-rootedness route through the preservation theorem (`theorem_applies`
only when `a_n >= 0`, `0 <= delta_n <= c_n`, `d_n >= 1` and the initial pair is
nonnegative with `B <= A`), and the Lean replay (`not_attempted`).  A failed
hypothesis means only that this route fails.  The report serializes as
`polytool.recurrence-symmetric-companion.v1` (exact rationals as strings).
The algorithm and the soundness argument are in
[algorithms.md](algorithms.md#symmetric-companion-lifts).
The bounded rational solver uses the shared `exact-algebra` sparse engine,
including ordered input reduction and lex-lcm pair scheduling. One shared
step budget counts divisor subtractions across recursive substitutions;
coefficient-bit and basis-size limits retain their existing diagnostics.
The report schema and rational-point traversal order are unchanged.


## Hadamard-factor lifts

`recurrence::find_hadamard_factor_lifts` writes the rows
`Q_n = sum_k q(n, k) x^k` of a recurrence-defined sequence as
`Q_n = lambda(n) sum_k u(n, k) p(n, k) x^k` with a known factor `u` and a
parent `P_n = sum_k p(n, k) x^k` whose rule is smaller than the input's (lower
order, or the same order with smaller degrees).  The menu
(`HadamardFactorLiftOptions`) has `binom(n + a, k + b)` with `|a|, |b| <= 2`,
`k!`, `1/k!`, `(n - k)!`, `1/(n - k)!`, `(alpha)_k` and `1/(alpha)_k` for the
listed `alpha`, and optionally products of two (`HadamardFactor`,
`HadamardFactorTerm`).  Undetermined quotient coefficients (where `u = 0`) are
set to zero or continued by a fitted hypergeometric ratio, and the rows may be
normalised by their leading coefficients `lambda(n)` (a
`VeroneseSectionGauge::Ratio`).

```rust
use polytool::oeis;
use polytool::recurrence::{find_hadamard_factor_lifts, HadamardFactorLiftOptions};

// Narayana (A001263, rows sum_k N(n+1, k+1) x^k): u = binom(n+1, k+1),
// P_n = (1 + x)^(n+1) / (n + 1), proved end to end.
let narayana = oeis::by_id("A001263").unwrap();
let (rule, rows) = narayana.recurrence_parts().unwrap();
let report = find_hadamard_factor_lifts(
    &rule,
    &rows,
    narayana.recurrence_first_index,
    &HadamardFactorLiftOptions::default(),
)?;
let lift = report.proved_lifts().next().unwrap();
assert_eq!(lift.factor_text, "binom(n+1, k+1)");
report.verify()?;
```

A lift (`HadamardFactorLift`) records the factor, gauge, parent
(`polytool.recurrence.v1`), the identity status
(`HadamardFactorIdentityStatus::{Certified, SupportedByRows, Refuted}`, the
certificate `HadamardFactorCertificate` replayable by `verify`), the
multiplier-sequence justification of the factor (`None` when no transfer
theorem is recorded, as for `k!` or `(alpha)_k`), the parent provers' record
and the `lift_summary`.  Rejected factors (`HadamardFactorRejection`: invalid
for the domain, vanishing on the support, no smaller parent, parent budget)
are listed as near misses.  The report is
`polytool.recurrence-hadamard-factor-lifts.v1`.  When the division by the
parent leaves a remainder, it is removed by a row annihilator of the parent:
that of a product parent, or, for any first-order parent, an operator `A(n)`
certified by an exact invariance identity under the parent step (fields
`row_annihilator_step_multiplier`, `row_annihilator_step_quotient`,
`row_annihilator_start_base`, `row_annihilator_restart_bases` of the
certificate), or, for a parent of order two or more, an invariant annihilator
system on the row windows `(P_n, ..., P_(n+k-1))` (field
`row_annihilator_system`: generators `A^(l) = sum_(i < k) A^(l)_i(n) S^i` with
their invariance identities under the companion step, the quotients `Z_l`, a
multiplier `mu_2(n, x)`, the start and restart bases).  This proves the Baxter
triangle A056939 (factor `binom(n+2, k+1)`, hypergeometric parent proved by
Liu--Wang, or the second-order Jacobi parent proved by the three-term theorem)
and certifies the `binom(n+1, k)` identities of the descent polynomials of
321-avoiding permutations and the peak polynomials of 123-avoiding
permutations, whose parents are second-order rules with derivative terms.  The
certificate, its boundary conditions and the transfer theorem are in
[algorithms.md](algorithms.md#hadamard-factor-lifts).

## Products of two rule-defined families

`recurrence::certify_polynomial_family_product(target, candidate, options)`
certifies a target as a rowwise product of two defining recurrence records.
`apply_polynomial_family_product(candidate, first_index, options)` constructs
the forward image, including its certified defining rule. A
`PolynomialFamilyProductCandidate` records both parents and explicit integer
shifts: row `n` uses `left[n + left_index_shift]` and
`right[n + right_index_shift]`. Shifts are bounded by 64 and never silently
change the target's indexing. Exceptional source prefixes remain part of the
original definitions; the requested tail must admit a runnable recurrence.

The operations and sufficient root hypotheses are:

| Operation | Coefficient or row formula | All-index parent hypotheses |
| --- | --- | --- |
| `Hadamard` | `q(n,k) = a(n,k) b(n,k)` | Both PF (Maló; Garloff–Wagner, Theorem 4(a)) |
| `FactorialHadamard` | `q(n,k) = k! a(n,k) b(n,k)` | One real-rooted and the other PF (Schur); either order |
| `InverseFactorialHadamard` | `q(n,k) = a(n,k) b(n,k) / k!` | Both PF, followed by PF-preserving division by factorials |
| `Ordinary` | `Q_n(x) = A_n(x) B_n(x)` | Both real-rooted, on the whole real line |

PF includes coefficient nonnegativity. The current checker combines the
shared all-index nonpositive-root parent proof with a fixed positive constant
coefficient proved by induction on the rule. A finite prefix of positive
coefficients is insufficient. Whole-line parents are checked by the
three-term theorem when the nonpositive-root parent proof does not apply.
The output conclusion is `pf` or `zero_or_real_rooted`. An optional
`interlacing` field records weak consecutive interlacing for ordinary PF
Hadamard products (also followed by division by `k!`) when both aligned
factor pairs have the same proved directed order. Garloff--Wagner supplies
the simultaneous pair theorem; a single interlacing factor is insufficient.
No interlacing is inferred for ordinary row multiplication or factorial
Hadamard products. No strictness follows from this interface. Missing hypotheses make the lift
unsupported, rather than conditional on an attestation.

For Hadamard closure, invariant row-annihilator systems prove coefficient
relations `p(n,k) a(n,k) + r(n,k) a(n,k-1) = 0` for the parents. Multiplying
these relations gives the image relation; the factorial weights contribute
an extra `k` on the appropriate side. The proposed image rule must satisfy
that relation by an invariant annihilator certificate. Its constant
coefficient and inductive degree envelope `deg P_n <= n+c` identify every
row uniquely: the coefficient leader is proved nonzero for
`1 <= k <= n+c` by an exact polynomial coefficient-cone test. Start, restart
and exceptional indices are checked exactly. A second closure route
identifies one rule-defined source with a binomial multiplier or a product
of two binomial multipliers, by its certified coefficient relation, support,
anchor and a symbolic ratio identity; it then uses the existing Hadamard
conjugation certificate. Binomial-rule equality also handles inputs such as
Eulerian polynomials that have no supported coefficient relation.

Ordinary products use a tensor product of the parents' shift-only companion
systems (size at most nine). Ore component elimination certifies the image
rule, with every zero of the clearing multiplier checked on the actual
product rows. Both constructions end with a replayable recurrence-equality
certificate against the requested target. A recurrence fit proposes a
forward image rule; the algebraic closure must independently certify it.
These are bounded sufficient algorithms: unsupported differential ordinary
products, singular coefficient leaders, variable coefficient anchors or
larger annihilator systems are not inferred from sampled rows.
For example, a fixed Eulerian polynomial multiplied coefficientwise by
binomial rows has a certified forward construction. The growing pair
`A_n` and `(1+x)^n` currently returns `Unsupported` when the bounded search
does not find a runnable image rule; PF closure alone does not certify a
fitted recurrence for that image.

Checked forward constructions and target-rule equality cover A174148 from
Narayana (A001263) and A350512, and A092879 from consecutive Fibonacci
polynomials (A011973). In the catalog's recurrence coordinates, A174148
starts at index 1 and uses both parent indices `n+1`; its excluded prefix
rows `1` and `1+x` are separately PF. A092879 starts at index 0 and uses
parent indices `n` and `n+1`.

```rust
use polytool::recurrence::{
    apply_polynomial_family_product, PolynomialFamilyProductCandidate,
    PolynomialFamilyProductOperation, PreserverParentLibrary,
};
let binomial = PreserverParentLibrary::named_family_records()
    .into_iter().find(|(name, _)| name == "binomial").unwrap().1;
let candidate = PolynomialFamilyProductCandidate {
    left: binomial.clone(), right: binomial,
    left_index_shift: 0, right_index_shift: 0,
    operation: PolynomialFamilyProductOperation::Hadamard,
};
let proof = apply_polynomial_family_product(&candidate, 0, &Default::default())?;
assert_eq!(proof.conclusion, "pf");
proof.verify()?;
# Ok::<(), polytool::recurrence::RecurrenceError>(())
```

The schema `polytool.polynomial-family-product.v1` is independent of existing
single-parent lift schemas. `verify()` recomputes the closure, both parent
proofs, sign hypotheses, identifying rows and recurrence equality. Its
`lean_declarations` name the source-inspected counterparts
`RealRooted.IsPFPolynomial.hadamardProduct`,
`RealRooted.Tactic.hadamardProduct_sequence_pf`,
`RealRooted.factorialHadamardProduct_eq_zero_or_splits_of_isPFPolynomial`
and `Polynomial.Splits.mul` (the step used by
`RealRooted.productSequence_splits`). `lean_replay` is `not_attempted`.

## Row-factor lifts

`recurrence::find_row_factor_lifts` finds a fixed polynomial `F` and a
schedule `e(n) = alpha n + beta` with `Q_n = F^(e(n)) S_n` (common irreducible
factors of the first rows, exact multiplicities), derives the cofactor rule
by substitution, and proves the cofactors with the parent provers.  A lift
(`RowFactorLift`, report `polytool.recurrence-row-factor-lifts.v1`) records
`F`, `e`, whether `F` is real-rooted (with roots `<= 0`), the cofactor rule and
seeds, the identity (`RowFactorCertificate`, replayable), the cofactor proof
and the `lift_summary`; schedules that fail (a row not divisible by
`F^(e(n))`, a cofactor rule with an `x`-dependent leader) are listed in
`rejected`.  When the substitution leaves an `x`-dependent leader, a cofactor
rule is fitted and the identity is certified by division instead
(`RowFactorIdentityStatus::CertifiedByDivision`,
`RowFactorDivisionCertificate`).  When the rule does not hold from the first
index or gives no lift there, the search restarts from `n0 + p`
(`RowFactorLiftOptions::max_exceptional_prefix_rows`, default 2) and decides
the leading rows exactly (`RowFactorLift::exceptional_prefix`,
`RowFactorExceptionalPrefix`; summary hypothesis `exceptional_prefix_rows`).
A008518 (`(1 + x)` times the Eulerian polynomials, row 0 exceptional) is
proved this way.  See [algorithms.md](algorithms.md#row-factor-lifts).

## Gamma lifts

`recurrence::find_gamma_lifts` recognises the rows as rescaled gamma
polynomials of a palindromic parent, `Q_n = lambda(n) Gamma_(n+s)(c z)` with
`P_m = sum_j Gamma_(m,j) x^j (1 + x)^(d_m - 2j)`.  Parents come from a menu
(`GammaLiftParent::standard_menu`: Eulerian, type-B Eulerian, Narayana; add
`GammaLiftParent::one_over_k_eulerian_symmetric_part(&k)` or your own rule
with its symmetry schedule); detection reads `c` and `lambda` (constant or of
constant ratio) from the rows, and every match is certified by
`certify_gamma_lift`, which callers can also run on a candidate of their own.

```rust
use polytool::recurrence::*;
use polytool::sequences::literature::peak_polynomials_recurrence;

// Peak polynomials: W_n = 2^(n-1) Gamma(A_n)(z/4).
let (rule, seeds, first_index) = peak_polynomials_recurrence();
let report = find_gamma_lifts(&rule, &seeds, first_index, &GammaLiftSearchOptions::default())?;
let lift = report.proved_lifts().next().unwrap();
assert_eq!(lift.candidate.parent.name, "eulerian");
assert_eq!(lift.lift_summary.root_transfer.input_root_region.to_string(), "(-inf, 0]");
# Ok::<(), RecurrenceError>(())
```

A certification (`GammaLiftCertification`, schema
`polytool.recurrence-gamma-lift.v1`; the search report is
`polytool.recurrence-gamma-lifts.v1`) records the parent symmetry status (the
reversal induction), the transported gamma rule, the identity
(`GammaLiftCertificate`, replayable by `verify()`), the parent proof and the
`lift_summary` (new `LiftOperation::GammaPolynomial`).  The transfer is the
gamma criterion: a palindromic `P` is real-rooted with roots `<= 0` if and only
if its gamma polynomial is, so the input roots lie in `(-inf, 0]` for `c > 0`.
See [algorithms.md](algorithms.md#gamma-lifts).

## Preserver-image lifts

`recurrence::find_preserver_image_lifts` recognises the rows as images
`Q_n = lambda(n) T_n(P_(n+s))` of a proved parent `P` under a
real-rootedness preserver `T_n` from a fixed menu (`PreserverOperator`):
Euler-operator polynomials `f(n, theta)` (multiplier sequences `k -> f(n, k)`),
Laguerre--Pólya operators `phi(n, D)` such as `P + c(n) P'`, `D^j o x^m` and
`x^m D^j`, affine substitutions `P(a x + b)`, reversals `x^(d_n) P(1/x)`, Möbius
maps such as the `f`-polynomial, and hypergeometric multipliers (`1/k!`,
`1/(alpha)_k`, `binom(n + a, k + b)`, ...).  Parents come from a
`PreserverParentLibrary` (the named families of `sequences` with their
defining recurrences, optionally the OEIS catalog entries the parent provers
prove; the proofs are computed once per library, so share one library across
calls).  The menu also has the Euler step
`kappa (theta + a)(theta + b) + x (u + v theta)` (RealRooted
`IsPFPolynomial.generalStep_of_natDegree_le`, a half-line theorem: Brändén's
Corollary 3.5 of 2006 does not apply, since its hypothesis (i), real
symbols for every real argument, fails for these steps; it maps polynomials with
nonnegative coefficients and real roots to such polynomials when
`kappa, a, b, u > 0`, `v >= 0` and the comparison defect is negative on
`s <= 0`), fitted from five linear coefficients.  A parent may also be proved
real-rooted in a bounded interval `[L, U]` (`PreserverParentRegion::Interval`,
`PreserverParent::interval_proof`): by the Ma--Wang interval check, or by the
three-term theorem with a root region.  Affine, reversal and Möbius maps and
the Rolle operators then give the exact image of `[L, U]` as the input region
(for example `T_n(2x - 1)` for the Chebyshev polynomials `T_n` is rooted in
`(0, 1)`), and the interval report is recorded in the certification
(`interval_parent_proof`) and replayed by `verify()`.  Detection fits the operator parameters exactly from a few rows (row
by row linear algebra, then rational functions of `n`); every match is
certified by `certify_preserver_image_lift`, which callers can also run on a
candidate of their own.

```rust
use polytool::recurrence::*;
use std::sync::Arc;

let library = Arc::new(PreserverParentLibrary::named_families()?);
let options = PreserverImageSearchOptions { library: Some(library), ..Default::default() };
// `rule`, `rows` (rows[0] is Q_(first_index)) and `first_index`: the input.
let report = find_preserver_image_lifts(&rule, &rows, first_index, &options)?;
for lift in report.proved_lifts() {
    println!("{} from {}", lift.candidate.operator.text(), lift.candidate.parent_name);
}
# Ok::<(), RecurrenceError>(())
```

A certification (`PreserverImageCertification`, schema
`polytool.recurrence-preserver-image.v1`; the search report is
`polytool.recurrence-preserver-image-lifts.v1`) records the identity (a
`PreserverImageCertificate`: pseudo-division of the gauged input relation
composed with, or conjugated through, the operator by the shifted parent
relation, with row annihilators for a remainder, or the Hadamard conjugation
for a hypergeometric multiplier; `verify()` regenerates the input and parent
rows from the recorded rules and seeds and re-checks the identifying rows and
exceptional bases), the parent proof (roots `<= 0`, a bounded interval, or
real-rootedness on the whole line by the three-term theorem), the Lean route and RealRooted
declarations of the operator's theorem, and the `lift_summary` (new
`LiftOperation::PreserverImage`) whose hypotheses are the side conditions of
the theorem, decided exactly for every `n` (fixed polynomials exactly,
index-dependent coefficients of degree `<= 2` by the sign checker, and of
higher degree by Hermite's criterion in `index_real_rootedness`: the leading
principal minors of the Hermite matrix of Newton power sums, polynomials in
`n`, are positive for every `n` by exact sign decisions; a repeated root
leaves the condition open).  It also records a `PreserverInterlacingClaim`: consecutive
input rows inherit weak interlacing from a replayed parent pair theorem.
A fixed global preserver gives an unordered pair, strengthened to
`previous_interlaces_next` when certified successor image degrees fix the
order. Positive fixed multipliers and eligible cross-rank factors also use
the dedicated transfers described in the common lift summary above;
other operators retain their previous claim.  See [algorithms.md](algorithms.md#preserver-image-lifts).

A candidate is also an image specification of `image_recurrence_of_operator`
(`PreserverImageCandidate::image_operator_specification`; operators convert
with `ImageRowMap::try_from`, every operator except the multipliers that
depend on `n`), and `PreserverImageCandidate::image_recurrence` computes the
runnable rule of its image from the parent rule.  With
`PreserverImageOptions::image_rule` set, a certified identity also carries
that rule (`PreserverImageCertification::image_rule`), which `verify()`
replays and compares with the input rows.

## Basis maps and basis-map lifts

A `BasisMap` is the linear map `T_P(sum p_k u^k) = sum p_k P_(i0 + k)(t)` of a
family given by a rule, its first index `i0` and seed rows (serialized as
`{ "name", "family": polytool.recurrence.v1 }`).  `apply` evaluates it,
`expand` inverts it exactly on triangular rows (strictly increasing degrees),
`tail(s)` shifts the first index, and `intertwining_relation()` gives the
identity `sum t^i D^d T(phi(theta) u^m p) = 0` derived from the rule (for a
rule free of `n`, `T(u^R p) = sum_j A_j T(u^j p)`).

`check_basis_map_preserves_pf` recognises the family's shape and decides the
hypotheses of the matching theorem exactly; each proved `BasisMapConclusion`
says that every nonzero polynomial with all roots in `input_interval` is sent
to zero or to a real-rooted polynomial with all roots in `output_interval`,
in every degree.  Interval ends are exact `QuadraticNumber`s `a + b sqrt(d)`.

```rust
use polytool::recurrence::*;

let map = BasisMap::from_oeis("A035607")?;
let report = check_basis_map_preserves_pf(&map, &BasisMapTheoremOptions::default())?;
let pf = report.pf_conclusion().unwrap();
assert_eq!(pf.input_interval.to_string(), "[-1 - sqrt(2), 0]");
// T((u + 4)^3) = 125 + 150 t + 32 t^2 + 2 t^3 is not real-rooted: -4 is outside.
# Ok::<(), RecurrenceError>(())
```

Published transformations with index-dependent rules are recognised for
every index (an all-index recurrence-equality certificate with the RealRooted
recurrence): `BasisMap::narayana_transformation(m)` (`u^k -> N_(k,m)`, Mao and
Wang, PF to PF, shape `narayana`), `BasisMap::eulerian_transformation()`
(`A°`: `1, t A_1, t A_2, ...`, Athanasiadis) and
`BasisMap::derangement_transformation()` (`u^k -> d_k`, Brändén and Solus; not
injective, forward only).  The two magic-cone theorems are applied with the
source `[-1, 0]` (an input with roots there has nonnegative magic
coordinates), never to inputs that merely have nonpositive roots.  Their lifts
are certified by the index-side transport, which needs a Riordan coefficient
family (a rule free of `n` with coefficients of degree at most one in `u`, for
example `(1 + u)^n`, A026729 or A078812); other coefficient families get the
identity status `unsupported`.

```rust
use polytool::recurrence::*;

// A°((1 + u)^n) is A046802 (binomial Eulerian polynomials).
let binomial = RecurrenceJson::from_recurrence_rational(
    &Recurrence {
        terms: vec![RecurrenceTerm::new(1, 0, BivarPoly {
            coeffs: vec![vec![BigRational::from_integer(1.into()); 2]],
        })],
        denominator: None,
        inhomogeneous: None,
    },
    0,
    &[vec![BigRational::from_integer(1.into())]],
    None,
);
let image = apply_basis_map_to_family(
    &BasisMap::eulerian_transformation(),
    &binomial,
    &BasisMapImageOptions::default(),
)?;
assert!(image.is_proved());
# Ok::<(), RecurrenceError>(())
```

`BasisMap::even_derivative(&coefficients)` constructs
`T_c f = sum_k c_k x^k f^(2k)`, with basis
`H_N = sum_k c_k (N)_(2k) x^(N-k)`. `EvenDerivativeCoefficients` accepts an
exact rational ratio `c_(k+1)/c_k` (ascending numerator and denominator
coefficients, `c_0=1`), or a finite list followed by zeros (at most eight
entries, `c_0=1`). The theorem shape is `even_derivative`.

The rational-ratio route decides strict positivity on every integer `k>=0`
with the integer-range sign checker. Terminating ratios can be supplied as
finite lists. The current triangle adapter requires rational linear factors
and a recurrence within its bounded search. It certifies the coefficient
triangle `T(N,j)=c_(N-j) N!/(2j-N)!`, `ceil(N/2)<=j<=N`, from `N=1`;
`H_0=1` is supplied separately. Proof discovery, with catalog lifts and alternative-representation fitting disabled,
must prove every `H_N` real-rooted, including the prefix. If that recurrence
does not close the proof, two separately certified sections
`J_m(x)=sum_k c_k (2m+epsilon)_(2k) x^k`, `epsilon=0,1`, are proved by the
same machinery; `H_(2m+epsilon)(x)=x^(2m+epsilon) J_m(1/x)` then transfers
real-rootedness to every basis row. Nonnegative
coefficients and the monic leading term then imply PF. Failure to find that
proof gives no preserver conclusion.

For finite support every listed coefficient must be nonnegative, checked
exactly. This is necessary because `[x^k] H_(2k) = c_k (2k)!`. The fixed polynomial `C(-w^2)=sum_k (-1)^k c_k w^(2k)`
must be real-rooted, decided by exact root isolation. Hermite--Poulain then
proves every test polynomial real-rooted. Conversely, reversals of the test
polynomials, scaled by `N`, converge coefficientwise in a fixed finite degree
to the signed symbol. Real-rootedness is closed under this limit, so a symbol
that is not real-rooted disproves all-degree preservation even without a small
monomial witness. The finite basis recurrence follows
from `(S-x)^(2M+1) H=0`, where `M` is the last supported index. An all-index
equality certificate identifies any supplied basis record with the canonical
record. `EvenDerivativeCertificate` records these hypotheses inside the shape;
the theorem report's `verify()` recomputes them. This implements
[`RealRooted.EvenDerivative.isPFPolynomial_tfae`](https://github.com/PerAlexandersson/RealRooted/blob/main/RealRooted/EvenDerivative/Preserver.lean):
PF inputs map to PF outputs in every degree. Lean replay is `not_attempted`.
Optional monomial witness searches stop at degree 16. Unproved rational
families remain unresolved when no witness is found. The example
`c=(1,1,1)` fails first at degree five:
`H_5=x^3(x^2+20x+120)` is not real-rooted.

```rust
use polytool::recurrence::*;

let coefficients = EvenDerivativeCoefficients::RationalRatio {
    numerator: vec!["1".into()],
    denominator: vec!["1".into(), "1".into()], // c_k = 1/k!
};
let map = BasisMap::even_derivative(&coefficients)?;
let theorem = check_basis_map_preserves_pf(&map, &BasisMapTheoremOptions::default())?;
assert!(theorem.pf_conclusion().is_some());
theorem.verify()?;
# Ok::<(), RecurrenceError>(())
```

The backward search also recovers even-derivative candidates from catalog
parent rows after the existing library search. It checks six rows first and
generates the full sixteen-row window only for consistent prefixes. It solves `c_k` triangularly,
checks the full rows, and fits numerator and denominator degrees at most two
with at least two extra equations. Recovery uses at most sixteen candidate
certifications and the remaining map/certification budgets. These finite fits
only propose maps and parents; the map theorem, parent proof and all-index
image identity are required before any conclusion. Explicit proved maps can
also be admitted to `BasisMapLibrary`. Catalog libraries recover new coefficient
families; explicitly selected libraries keep recovery within their admitted
even-derivative maps.

For `c_k=a^k/k!`, an exponential Riordan transport handles the Touchard
coefficient family, after certifying its recurrence equality. Its generating
function is `exp(x*(f+a*f^2))`, `f=exp(z)-1`; with `b=2a-1` and
`K=S-x-2xD`, the image satisfies
`[a K^2+(b x+a)K-b^2 x^2 D-a b x]H=0`.
At `a=1` this is the catalog recurrence of A143395, the image of A048993.
The ordinary Riordan transport remains available for its existing parent
class. Other parent/map pairs report `unsupported` when neither transport
applies. In particular, the map theorems for `c_k=1/k!^2` and
`c_k=1/(k!(k+1)!)` are proved, while the A318397/A104684 and
A095801/A126216 identities remain unsupported; reversing A367177 reduces it
to the same blocked A318397 identity. Their parent rules depend on the index
and are outside both transports. The independent `hypergeometric_row`
check now proves real-rootedness of all three targets without using
these transports. When a scalar transported rule exists but division fails, the
shared recurrence-equality engine (including invariant modules) is tried;
its replayed certificate is recorded with identity status `recurrence_equality`.

`find_basis_map_lifts(rule, rows, first_index, &options)` writes the input as
`Q_n = T_P(R_n)` for a map of a `BasisMapLibrary` (default: the admitted OEIS
catalog maps, then the published Narayana maps `m = 0, 1, 2` and `A°`
(`BasisMapLibraryOptions::include_published_maps`); build one with `BasisMapLibrary::oeis_catalog()` or
`BasisMapLibrary::build` and share it): it expands the rows, rejects maps whose
coefficient rows have a root outside every source interval (exactly), fits a
derivative-free rule for `R` and certifies the candidate with
`certify_basis_map_lift`.  The certification (`BasisMapLiftCertification`,
schema `polytool.recurrence-basis-map-lift.v1`) records the identity (a
`BasisMapDivisionCertificate` or transported recurrence equality, replayed by
`verify()`), the map theorem, the
conclusion used, the root proof of `R` (`BasisMapCoefficientRootProof`: the
parent provers on `R_n(v + U')` and `R_n(L' - v)`) and the `lift_summary`
(`LiftOperation::BasisMap`).  `apply_basis_map_to_family(&map, &family,
&options)` is the forward move: the rule of `T_P(R)` (transported for maps of
order one; for higher order computed from the transported system by
`ore_algebra::find_component_annihilator`, `BasisMapImageConstruction::Eliminated`,
and fitted only when that finds nothing within its budget) with the same
certification.  The summary's `root_transfer.input_root_region` is the map
theorem's output interval as a `RootInterval`: each irrational end records its
exact value (`RootEndpoint::exact`, an `ExactQuadraticEndpoint`) next to a
rational bound strictly outside it, so `format_root_interval_exact` prints
`[-3-2*sqrt(2), -3+2*sqrt(2)]` for the A008288 (Delannoy) map while readers of
the rational values see a slightly larger correct interval; `verify()` also
accepts records written without the exact form.  See
[algorithms.md](algorithms.md#basis-map-lifts).

## Degree laws and leading coefficients of recurrence rows

`certify_leading_coefficient(rule, first_index, seeds, &options)` decides,
for a recurrence `f(n) P_n = sum s_t(n) c_t(n, x) D^(d_t) P_(n - j_t)` with
seed rows, a degree law `deg P_n = D(n)` and the sign of every leading
coefficient for all `n` (issue #37).  `D(n)` is periodic by residue class
(`RecurrenceDegreeLaw`: start, period, base degrees, growth per period and a
sign per residue), so affine laws, half growth and the periodic laws of
Veronese sections and two-step products are covered.  The law is read off
exactly computed rows; the rows before the induction start are recorded
exactly, and every later index is covered by one of the routes of the
RealRooted tactic `rr_row_leadingCoeff_pos`, each statement about all `n`
decided by `decide_index_rational_function_sign` on the residue classes:

| route | condition on the top-coefficient recurrence | RealRooted |
|---|---|---|
| `cone` | signed multipliers `m_j(n) >= 0`, `sum_j m_j(n) > 0` | `LinRec.natDegree_eq_and_leadingCoeff_pos(_of_degreeLaw)` |
| `recurrence` | a ratio invariant `mu(n) >= rho mu(n - 1)`, `rho > 0` rational | `LinRec.natDegree_eq_and_leadingCoeff_pos_of_ratio`, `ScalarRec.pos_of_ratio` |
| `subseq` | as `cone`, lags multiples of the period | `LinRec.degreeLaw_periodic_decomp` |
| `twoStep` | `P_n = q(x) P_(n-2)`, `lead q > 0` | `twoStepProduct_natDegree`, `twoStepProduct_leadingCoeff_pos` |
| `cancel` | first order, top terms grow or cancel exactly, nonnegative coefficients; optionally the invariant `[x^(D-1)] P_n >= rho lead P_n` | `derivativeRecurrence_natDegree_eq_and_leadingCoeff_pos_of_cancel`, with `rho`: `LinRec.natDegree_eq_and_leadingCoeff_pos_of_cancel` |
| `coefficients` | nonnegative coefficients in an affine envelope, positive constant terms (degree only bounded) | `LinRec.natDegree_le_and_hasNonnegCoeffs`, `HasNonnegCoeffs.pos_leadingCoeff` |

A certificate also reports a constant leading coefficient (for example monic
rows) when the window and the top-coefficient recurrence fix it.  A
certificate that is not proved is not a disproof (`not_proved`, with one line
per attempt); a zero row moves `holds_from` past it.
`LeadingCoefficientCertificate::verify` replays the recorded route and every
sign certificate.  The Liu--Wang, derivative-lag and Liu--Wang three-term
theorem checks use it where their own degree steps are too narrow (hypothesis
`degree_law`), and the hypergeometric-row check in the reversal coordinates,
where its first coefficient is the leading coefficient (hypothesis
`first_coefficient`).  The command-line query is `polytool recurrence degree`.

```rust
use num_bigint::BigInt;
use polytool::recurrence::{
    certify_leading_coefficient, BigRational, BivarPoly, LeadingCoefficientOptions,
    LeadingCoefficientSign, Recurrence, RecurrenceTerm,
};

let q = |v: i64| BigRational::from_integer(BigInt::from(v));
// P_n = P_(n-1) + x P_(n-3), P_0 = P_1 = P_2 = 1 (OEIS A102547): deg P_n = floor(n/3).
let rule = Recurrence {
    terms: vec![
        RecurrenceTerm::new(1, 0, BivarPoly::from_coefficients_normalized(vec![vec![q(1)]])),
        RecurrenceTerm::new(3, 0, BivarPoly::from_coefficients_normalized(vec![vec![q(0), q(1)]])),
    ],
    denominator: None,
    inhomogeneous: None,
};
let certificate = certify_leading_coefficient(
    &rule,
    0,
    &[vec![q(1)], vec![q(1)], vec![q(1)]],
    &LeadingCoefficientOptions::default(),
)?;
assert!(certificate.is_proved());
assert_eq!(certificate.degree_at(31), Some(10));
assert_eq!(certificate.sign_at(31), Some(LeadingCoefficientSign::Positive));
certificate.verify()?;
# Ok::<(), polytool::recurrence::RecurrenceError>(())
```

## Exact sign decisions for an integer index

`decide_index_rational_function_sign(p, q, &range, condition)` decides
`p(n) / q(n) R 0` for every integer `n` of an `IntegerRange`, exactly.  A
vanishing denominator is a failure, a failure names the smallest failing
index, and `undecided` happens only over the `IndexSignLimits`.

```rust
use num_bigint::BigInt;
use polytool::{
    decide_index_rational_function_sign, BigRational, IndexSignCondition, IndexSignDecision,
    IntegerRange,
};

let q = |n: i64| BigRational::from_integer(BigInt::from(n));
// (n^2 - 5n + 7) / (2n - 5) > 0 for n >= 3: the numerator has no real root
// and the denominator changes sign between 2 and 3.
let decision = decide_index_rational_function_sign(
    &[q(7), q(-5), q(1)],
    &[q(-5), q(2)],
    &IntegerRange::starting_at(3),
    IndexSignCondition::Positive,
);
let IndexSignDecision::Holds { certificate } = &decision else { unreachable!() };
certificate.verify().unwrap();
// From n = 0 it fails at n = 0 (value -7/5).
let decision = decide_index_rational_function_sign(
    &[q(7), q(-5), q(1)],
    &[q(-5), q(2)],
    &IntegerRange::starting_at(0),
    IndexSignCondition::Positive,
);
assert_eq!(decision.failing_index(), Some(&BigInt::from(0)));
```

The algorithm is in [algorithms.md](algorithms.md#exact-sign-decisions-for-an-integer-index).

## Shared-denominator vector recurrences

`find_vector_recurrence_with_denominator_rational` (and its integer wrapper)
searches exact polynomial-vector transitions of the form

```text
q(n,x) F_(n+1) = M(n,x,D_x) F_n + G(n,x).
```

Use `VectorRecurrenceDenominatorOptions` to set the matrix, forcing, and
common-factor degree bounds.  The returned
`SharedDenominatorVectorRecurrence` evaluates by exact polynomial division and
returns `SharedDenominatorVectorRecurrenceEvaluationError` for dimension,
zero-denominator, or non-polynomial-quotient failures.  The
fitting functions return `SharedDenominatorVectorRecurrenceFitError` and
joint diagnostics rather than the per-row diagnostics used by the normalized
vector API.  The
`find_companion_vector_recurrence_with_denominator[_rational]` variants support
lagged systems; companion shift rows contain `q(n,x) I` in the numerator.

The denominator is normalized canonically: its first nonzero coefficient in
`n^0 x^0, n^0 x^1, ..., n^1 x^0, ...` order is one.  With
`require_unique = true`, all possible normalized pivots are checked and an
ambiguous projective fit is rejected.  Existing `q = 1` vector APIs and their
options are unchanged.

For Hermite--Biehler or Euclidean-chain experiments, the library also exposes a
signed Sturm continued-fraction certificate checker over exact rationals:

```rust
use num_bigint::BigInt;
use num_rational::BigRational;
use polytool::check_sturm_continued_fraction_certificate;

let q = |n: i64| BigRational::from_integer(BigInt::from(n));
let p0 = vec![q(1), q(3), q(1)]; // x^2 + 3x + 1
let p1 = vec![q(2), q(1)];       // x + 2
let certificate =
    check_sturm_continued_fraction_certificate(&p0, &p1).expect("Sturm-CF certificate");
assert_eq!(certificate.steps, 2);
```

To build the MCP server from the repository root:

```sh
cargo build --release --manifest-path mcp/Cargo.toml --target-dir target
```

The MCP binary is at `target/release/polytool-mcp`.

## Coupled Weyl-matrix recurrences

The library also fits exact first-order systems

```text
F_(n+1) = M(n,x,D_x) F_n + G(n,x),
```

where `F_n` is a vector of polynomials. Every matrix entry is stored in the
normal form `sum_d c_d(n,x) D_x^d`; this is general for the Weyl algebra because
`D_x x = x D_x + 1`. Input has shape
`states[index][component][x_degree]`, and `first_index` explicitly fixes the
meaning of `n`:

```rust
use polytool::recurrence::{find_vector_recurrence, VectorRecurrenceOptions};

// F_n = [n]_x, including [0]_x = 0.  The affine recurrence is
// F_(n+1) = x F_n + 1.
let states = (0..=9)
    .map(|n| vec![if n == 0 { vec![0] } else { vec![1; n] }])
    .collect::<Vec<_>>();
let options = VectorRecurrenceOptions {
    var_deg: 1,
    idx_deg: 0,
    homogeneous: false,
    forcing_var_deg: 0,
    forcing_idx_deg: 0,
    held_out_transitions: 2,
    ..Default::default()
};
let fit = find_vector_recurrence(&states, 0, &options)?;
assert_eq!(fit.rows[0].rank, fit.rows[0].unknowns);
# Ok::<(), Box<dyn std::error::Error>>(())
```

Rows of `M` are solved independently over exact rationals. The result reports
the exact rank and nullity of each row; `require_unique` defaults to `true`, so
cross-component dependencies are rejected instead of being hidden by an
arbitrary choice of free parameters. Final complete transitions are held out
of the fit and then verified exactly.

For a lag-`r` system, `find_companion_vector_recurrence` returns the first-order
recurrence on `(F_(n-r+1), ..., F_n)`. It fits only the unknown final block row
and inserts the shift-identity rows directly. Unit tests recover two published
systems: the up-down-run Eulerian pair of
[Ma--Ma--Yeh--Yeh (2022)](https://doi.org/10.1016/j.disc.2021.112716), and the
lag-two type-B `1/k`-Eulerian system of
[Ma et al. (2020)](https://doi.org/10.37236/9089), specialized to `k=1`.

## Other properties

```rust
use polytool::*;

let coeffs = [1, 11, 11, 1];

assert!(is_palindromic(&coeffs));
assert!(is_unimodal(&coeffs));
assert!(is_log_concave(&coeffs));
assert!(is_ultra_log_concave(&coeffs));
// ULC with respect to a nominal degree n ≥ deg p (e.g. a matroid rank)
assert!(is_ultra_log_concave_of_degree(&coeffs, 5));
assert!(is_gamma_positive(&coeffs));

// Gamma coefficients: p(t) = Σ γ_i t^i (1+t)^{d-2i}
let gamma = gamma_coefficients(&coeffs).unwrap();
assert_eq!(gamma, vec![1, 8]);

// Resultant and discriminant
let disc = discriminant(&[1, 0, -3, 1]);
```

Hurwitz stability (all roots in the open left half-plane) is decided exactly
by `polytool::hurwitz`: `hurwitz_matrix_bigint` (classical layout, built from
the ascending coefficients as given), `hurwitz_leading_minors_bigint` (the
Hurwitz determinants `Δ_1, ..., Δ_n`) and `is_hurwitz_stable_bigint` (which
normalizes a negative leading coefficient first).  A zero constant term is a
root at the origin and makes the polynomial unstable; nonzero constants are
stable and the zero polynomial is not.  `bezoutian_bigint_coeffs(f, g)` gives
the symmetric `max(deg f, deg g)`-square Bézoutian for arbitrary degrees, with
the orientation of `bezout_matrix_bigint_coeffs` (entry `[i][j]` is the
coefficient of `x^i y^j` in `(f(x) g(y) - f(y) g(x)) / (x - y)`) and rank
`max(deg f, deg g) - deg gcd(f, g)`.

```rust
use num_bigint::BigInt;
use polytool::{bezoutian_bigint_coeffs, is_hurwitz_stable_bigint};

let big = |v: &[i64]| v.iter().map(|&c| BigInt::from(c)).collect::<Vec<_>>();
assert!(is_hurwitz_stable_bigint(&big(&[1, 3, 3, 1])));   // (1 + t)^3
assert!(!is_hurwitz_stable_bigint(&big(&[2, 1, 1, 1])));  // Δ_2 < 0
let b = bezoutian_bigint_coeffs(&big(&[-1, 0, 1]), &big(&[0, 1]));
assert_eq!(b, vec![big(&[1, 0]), big(&[0, 1])]);
```

To treat a zero polynomial as vacuously interlacing in either position, write
`vec_poly::is_zero(p) || vec_poly::is_zero(q) || check_weak_interlacing(p, q)
== Some(true)`; `interlaces_either_order` already lets zero interlace every
real-rooted polynomial.

## Enumerating real-rooted integer polynomials

`real_rooted_enumeration::enumerate_real_rooted_integer_polynomials_bigint`
returns all real-rooted `p ∈ Z[x]` of a given degree with at least three
prescribed leading coefficients (given in descending order; results are
ascending vectors in lexicographic order of the free coefficients).  It walks
the scaled derivative tower `p_i = p^(n-i)`, where
`p_i = ∫_0^x p_(i-1) + (n-i)! a_i`, and at each level keeps exactly the
constants allowed by Lemma 2.5 of Greaves--Syatriadi: for real-rooted `q` and
`P = ∫_0^x q`, `P + C` is real-rooted iff `C >= -P(µ)` at the roots with
`q'(µ) < 0`, `C <= -P(µ)` at those with `q'(µ) > 0`, and `C = -P(µ)` at
multiple roots.  The paper's floating-point endpoint step is replaced by exact
root isolation, dyadic enclosures of the critical values refined until they
are narrower than the factorial modulus (or contain none of its multiples),
and an exact real-rootedness test of the at most one undecided candidate at
each end.  Every emitted polynomial is re-checked exactly.

```rust
use num_bigint::BigInt;
use polytool::real_rooted_enumeration::{
    enumerate_real_rooted_integer_polynomials_bigint,
    real_rooted_antiderivative_integer_constants_bigint, RealRootedEnumerationOptions,
    RealRootedEnumerationStatus,
};

let prefix = [1, 0, -6].map(BigInt::from); // x^4 - 6x^2 + a_3 x + a_4
let options = RealRootedEnumerationOptions {
    max_results: Some(10_000),
    ..Default::default()
};
let result = enumerate_real_rooted_integer_polynomials_bigint(4, &prefix, &options).unwrap();
assert_eq!(result.status, RealRootedEnumerationStatus::Complete);
assert_eq!(result.polynomials.len(), 64);

// The kernel on its own: x^3 - 3x + C is real-rooted iff -2 <= C <= 2.
let q = [-3, 0, 3].map(BigInt::from);
let range = real_rooted_antiderivative_integer_constants_bigint(&q).unwrap().unwrap();
assert_eq!((range.lower, range.upper), (BigInt::from(-2), BigInt::from(2)));
```

`RealRootedEnumerationOptions` bounds examined nodes, returned results and the
bit length of tower coefficients; exhausting one gives
`RealRootedEnumerationStatus::ResourceLimit(limit)` with the results found so
far (an initial segment of the complete output), never an empty "complete"
answer.  `real_rooted_antiderivative_constant_multiples_bigint` restricts the
kernel to multiples of a modulus, and `antiderivative_exact_bigint` /
`antiderivative_rational_bigint` give zero-constant antiderivatives (the
integral version reports any non-exact division).  The search statistics are
deterministic counters; no wall-clock times are recorded.  The MCP tool
`enumerate_real_rooted` exposes the operation with conservative ceilings (see
[the MCP notes](mcp.md)).

## Direct general recurrence proofs

The exact [`bkw::effective` certificate API](effective-bkw.md) supplies the
`effective_bkw` theorem route: dominant pair expansion, remainder domination,
phase count, degree/exterior signs and a finite exact prefix. Both direct
`EffectiveBkwReport::verify` and the recurrence proof report replay it.

`RecurrenceProofDiscoveryReport::summary()` returns a compact
`RecurrenceProofSummary` (`polytool.recurrence-proof-summary.v1`) without
rerunning the search. It shares the full report's stage selection, keeps
conditional attestations separate from proofs, and preserves first-index
and zero-residue-class scope. It records the winning route, simplicity,
interlacing and root region only when established, counts theorem attempts
and includes up to three short near misses. Full report serialization and
replay remain unchanged. Storage handles belong to the MCP adapter.
`digest::sha256_hex` is the shared lowercase SHA-256 content fingerprint.

`recurrence::discover_recurrence_proofs` runs the general product, three-term,
Liu–Wang, derivative-lag and Ma–Wang theorem checks on a `RecurrenceJson`.
`RecurrenceProofDiscoveryReport::verify` replays the complete search; the
standalone `check_product_recurrence_theorem` also produces a replayable
`RealRootednessTheoremReport`. The product checker is reused by
`prove_parent_real_rootedness` when negative roots are certified. See
[General recurrence proof discovery](proof-discovery.md) for contracts and
Lean correspondence. No catalogue fallback occurs in direct discovery.
`discover_recurrence_proofs_with_stage_options` takes the bounds of the later
stages in one `RecurrenceProofStageOptions` (alternative representations,
catalog lifts and the affine-coordinate stage `AffineCoordinateOptions`).
The last stage reruns the theorems in exact coordinates `x = alpha u + beta`
derived from the rule (`Q_n(u) = P_n(alpha u + beta)`, the rule transformed
by the chain rule) and maps a proof back: root region `alpha R + beta`,
interlacing kept for `alpha > 0` and mirrored for `alpha < 0`
(`AffineInterlacingOrientation`); the report field `affine_coordinates`
(`AffineCoordinateSearch`) is replayed by `verify`. For example A118424,
`P_n = 2 P_(n-1) + (x - 1) P_(n-3)`, is the fixed-delay window in
`u = x - 1`.

## Structural inverse closures

The bounded structural closure search computes every parent from supplied rows or
recurrence coefficients. This stage reads neither the catalog nor named-family
generators, and disables caller and catalog attestations in the parent prover.
Before the expensive alternative and lift searches, a forward gamma attempt
screens the seeds for palindromicity after removing powers of x. It uses the
same bounded closure chain and records only successful attempts. The other
structural operations run after the earlier routes, including canonical reversal, fail.

| Stage | Input class and computed parent | Closure theorem |
| --- | --- | --- |
| Forward gamma | Palindromic input, optional common power of x removed, certified all-index symmetry and transported gamma recurrence | Prove nonnegative gamma rows with real roots `<=0`, then expand back by the gamma factorization |
| Weight removal | Coefficients divisible by a fixed-menu binomial, factorial or rising-factorial weight, with a smaller recurrence for the quotient | Pólya–Schur multiplier-sequence theorem; only weights with a verified multiplier justification transfer roots |
| Row factor | Rows with a fixed polynomial factor to an affine nonnegative power; exact factorization and substitution derive the cofactor recurrence | Roots of a product are the union of the factors' roots, with multiplicities |
| Gamma | Rows admitting an affine-degree inverse gamma expansion whose parent recurrence is symmetric at that degree | For symmetric PF `Q`, `Q(x)=(1+x)^d G(x/(1+x)^2)` implies that `G` has nonpositive real roots |
| Preserver image | Rows whose exact preimages under `1+D`, `1-D`, `theta+1` or `theta+2` satisfy a provable recurrence | Hermite–Poulain for constant differential operators; Pólya–Schur for the Euler multipliers |

Here `theta=xD`. For gamma proposals we use the minimal affine majorant of
twice the observed degrees, and the scales 1 and 1/4 (the latter normalizes the
branch point of `x/(1+x)^2`). Neither the observed degree schedule nor a fitted
parent recurrence is a proof. The existing gamma certifier must prove symmetry
and transport for all indices.

Forward gamma uses `recurrence transform` transport, with no gamma recurrence
fit. The observed affine symmetry indices only propose a schedule; reversal
invariance of the source recurrence, nonvanishing leaders and symmetric seeds
must certify it for all indices. `ForwardGammaCertification` embeds the
transport and initial registry proof; the enclosing `parent_proof` may
strengthen it by a nested structural chain or a gamma discovery proof with
certified alternative representations. Inside gamma discovery, catalog and
structural lifts and affine-coordinate searches are disabled; the existing
alternative-representation bounds apply (300 configurations, four alternatives,
24 generated rows). Nonzero rows and positive leading
signs follow from the recorded leading-coefficient or injectivity chain;
combined with gamma roots `<=0`, this proves nonnegative gamma coefficients.
All-index input symmetry and positive leading sign can alternatively certify
the sign of the lowest nonzero gamma coefficient. Replay recomputes the chain.
For `G(z)=g product_i(z-zeta_i)`, `zeta_i<=0`, `r=deg G<=d/2`, we use
`P(x)=x^power g(1+x)^(d-2r) product_i(x-zeta_i(1+x)^2)`.
Each quadratic with `zeta_i<0` has discriminant `1-4zeta_i>0` and negative
roots; `zeta_i=0` contributes `x`. No simplicity or interlacing is claimed.
The seed screen runs before row generation. The twelve-row/degree-24 bounds
apply, with at most 32 source terms, derivative order at most two and index
degree at most three. Forward expansion consumes one closure level; the
gamma proof cannot invoke forward expansion again. Zero lift budget disables it.

We use twelve detection rows (records needing more identifying seeds are
skipped), and degree at most 24. Weight, gamma and preserver preimage fits
use at most 32 recurrence-finder configurations; row-factor extraction uses
its existing factorization and cofactor bounds. The existing
`max_lift_candidates` option bounds retained identity candidates per stage,
capped at six for structural discovery; zero disables it. Closure recursion
has depth two. We reuse each identity certifier's direct registry proof;
root-domain transformation retries are disabled for inverse-closure parents;
forward gamma may use the existing root-domain parent route. Necessary
finite PF tests only reject proposals. Exact
coefficient division computes the weight preimages; terminating polynomial
back-substitution computes `(1+/-D)^(-1)`, and division of coefficient `k` by
`k+a` computes `(theta+a)^(-1)`.

An accepted attempt carries a chain: an all-index Ore identity, the computed
parent's own registry or recursive closure proof, the named closure theorem,
and a leading-coefficient certificate settling nonzero rows, directly or
through an injective fixed operator. A nonzero Ore
remainder, an open parent or an unchecked theorem hypothesis gives no proof.
The additive `closure_lifts` field records the search and its certificates.
Replay recomputes the bounded structural search and every named chain and
rejects altered identities, parent records, summaries or text.

The multiplier justification is the classical Pólya–Schur characterization
(G. Pólya and I. Schur, *J. Reine Angew. Math.* **144** (1914), 89–113).
Hermite–Poulain states that a constant-coefficient differential operator with
a real-rooted symbol preserves real-rootedness or gives zero. The gamma
criterion follows by pairing reciprocal negative roots of the symmetric
parent; each pair contributes a linear factor with a nonpositive root in the
gamma variable. These are the same statements used by the explicit lift APIs.

Ordinary products are included through row-factor extraction. We do not search
for arbitrary pairs of growing families, or Schur–Szegő factors: no structural
factorization into two recurrence-defined parents is implemented here.
Positive factorial or rising-factorial coefficients alone do not establish a
multiplier sequence; unresolved menu weights remain proposals only.

The recurrence theorem menu includes `check_parity_product_theorem` and
`ParityProductCertificate` for stationary cubic shared-factor parity products.
When the shared-factor Casoratian fails, the same entry point also tries
independent parity-section products. The optional `independent_sections`
field contains two `IndependentParitySectionProductCertificate` values,
each with an exact index-subsequence certificate, three seed products and
a rational scalar allocation; `factor_proofs` then contains four reports.
Existing residue-class criteria and index-section lifts prove the factors.
Stride-two and symmetric-square Cayley--Hamilton identities plus recurrence
uniqueness prove the products at every index. Independent sections transfer
real-rootedness and certified requested root regions, with no consecutive
interlacing or simplicity claim. Shared-factor certificates omit the new
field and retain their previous conclusions. Fully scalar rules with scalar
seeds are left to the existing routes.
The exact gcd divisor lattice is bounded by
`MAXIMUM_PARITY_PRODUCT_DIVISORS` (4096), and the factor proof depth by
`MAXIMUM_PARITY_PRODUCT_PROOF_DEPTH` (one). Product rows can have repeated
roots; shared-factor products transfer only weak adjacent interlacing.
`certify_constant_coefficient_index_subsequence` constructs and replays a
stationary index-section identity without a root assertion through
`ConstantCoefficientIndexSubsequenceCertificate`.

## Curated sequence families

The `families` module derives OEIS records and merges strict JSON sidecars.
Use `list_families(FamilyListOptions)` for a filtered page, `by_id` for direct
lookup, `FamilyRecord::detail` for metadata and `FamilyRecord::rows_from`
for a stream of complete integer rows at displayed indices.

```rust
let family = polytool::families::by_id("PT-F0001").unwrap();
assert_eq!(family.generate_rows(5).unwrap()[4], ["1", "53", "3"]);
let draft = polytool::families::export_oeis(family, 12).unwrap();
assert!(draft.blocks.contains("%S A000000"));
```

See [the family guide](cli-families.md) for validators and public proof attestations.
