# CLI usage

See [exponential-family rows](cli-exp-rows.md) for the exact labelled-block
generator, CLI/MCP syntax, symbolic routes and finite-rank certificates.

`polytool stability [POLYNOMIAL ...]` counts roots exactly in half-planes,
disks, exteriors and Gaussian Möbius images. Use `--format json` for compact
summaries, `--format full` or `--certificate FILE` for evidence, and
`polytool stability verify --input FILE` for replay.
See [stability.md](stability.md) for exact syntax, selectors and caps.

For complete examples see [CLI workflows](workflows.md). `polytool --help`
lists the commands grouped by task with a "Start here" block, and
`polytool help <command> [<subcommand>]` (or `<command> --help`) prints the
full page of a command: description, options, input, examples, exit status
and deprecated spellings. `sequence --format rows` emits coefficient lists
suitable for piping into the checking and recurrence commands. Invalid options
and input return a nonzero exit status; result fields still distinguish
negative mathematical answers from failed commands.

Exact data exchange: `oeis generate` and `recurrence generate` accept
`--format cbor`, a deterministic CBOR container with native big integers, and
`polytool convert` converts their JSON documents (and other float-free JSON
reports) to containers and back byte for byte:

```sh
polytool oeis generate A008292 --count 1000 --format cbor > a008292.cbor
polytool convert --input a008292.cbor > a008292.json
polytool convert --format cbor --input a008292.json | cmp - a008292.cbor
```

The format, its limits and a worked hex dump are in
[binary-format.md](binary-format.md); the default output stays decimal.

Replay: `polytool verify --input report.json` replays any replayable JSON
report (transforms, implicit transports and searches, representation searches,
recurrence spaces, root enclosures, theorem reports, proof discovery, BKW and
effective-BKW certificates, degree certificates, interlacing refinements, matrix
orbits, exponential rows and stability reports), dispatching on its `schema`
key; `polytool help json-schemas` lists the schemas and which ones replay. The
`--verify` switches of the producing commands are aliases that also require
their own schema; the MCP tool `verify_report` and the web page use the same
registry.

`polytool interlacing-refine --input request.json` checks supplied refinements
and searches bounded polynomial/Weyl coordinates. `--verify` replays a saved
report. See [interlacing refinements](interlacing-refinements.md) for schemas,
proof obligations, bounds and exact rejection witnesses.

## Help, options and compatibility

- **Topics.** `polytool help <topic>` explains concepts shared by many
  commands: `getting-started`, `input`, `coefficient-order`, `indexing`,
  `output-formats`, `json-schemas`, `exit-codes`, `budgets`,
  `recurrence-json` and `compatibility`.
- **Machine-readable index.** `polytool help --json` (schema
  `polytool.commands.v1`) lists every command and subcommand with its flags
  (value placeholder, default, choices, deprecated aliases), positionals,
  examples, exit statuses and the topics. The documentation generator and the
  shell completion use the same specification.
- **Completion.** `polytool completions bash|zsh|fish` completes commands,
  subcommands, flags, fixed flag values and `polytool help` topics.
- **Command trees.** `oeis`, `bench`, `bkw` and `recurrence` group related
  tools as subcommands. `recurrence` has `find`, `generate`, `prove`,
  `theorems`, `transform`, `implicit`, `search-representations`,
  `veronese-lifts`, `degree`, `spaces` and `verify-spaces`; `recurrence
  [OPTIONS]` without a subcommand is `recurrence find`, and `recurrence --space`
  / `--verify-space` are `spaces` / `verify-spaces`. The older top-level names
  (`recurrence-generate`, `recurrence-prove`, ...) still work and print a
  deprecation warning.
- **Typed values.** Numeric options are typed in the command specification
  (`value_kind` in `help --json`: `natural`, `positive`, `integer` or `real`).
  The parser rejects a malformed value before the command runs, with one
  message for every command (`error: invalid value '1.5' for '--count <N>':
  expected a nonnegative integer`), exit status 2 and a pointer to the help page.
- **Uniform options.** `--flag value` and `--flag=value` are equivalent. Every
  command with structured output accepts `--format <...>` and `--json`
  (`--json` = `--format json`); JSON-only commands accept `--format json` and
  `--compact`. Every command that reads input accepts `--input <file|->`
  instead of standard input.
- **Threads.** The global option `--threads N|auto` (before or after the
  command name) sets the number of threads for parallel work; `auto` uses one
  per core. Without it, `POLYTOOL_THREADS=N|auto` decides, else one thread.
  Results never depend on the thread count. An invalid `--threads` or
  `POLYTOOL_THREADS` is a usage error (a valid `--threads` overrides an invalid
  variable). `polytool help --json` lists the option under `global_flags`.
- **Integer encoding.** The global option `--integer-encoding decimal|hex`
  (default `decimal`) switches every exact integer string in JSON output to
  canonical hexadecimal (`0x1f`, `-0xff`, `0x0`; rationals `0x1/0x2`), which
  is linear-time to write and read for large integers. With `hex` a `schema`
  identifier gains the suffix `+hex` (`polytool.oeis-rows.v1+hex`), so readers
  that check the schema refuse the output; JSON without a `schema` key relies
  on the `0x` prefix. Display text (`polynomial`, labels) stays decimal and the
  CBOR output ignores the option. Under `hex`, coefficient-list input lines and
  JSON request/report input (`root-enclosures`) may use hexadecimal integers
  (decimal entries may be mixed in); polynomial expressions never do, and
  non-canonical hex (`0xFF`, `0x01`) is an error. Writers that hold the
  integers format them directly (`oeis generate`, `recurrence generate`,
  `sequence`, `properties`, `coefficient-tests` and the other commands that
  use the shared vector writer); reports a library renders as decimal strings
  (`root-enclosures`, the other commands that print through the shared result
  printer) are converted afterwards, which is correct but pays the decimal
  conversion cost. Commands that write their JSON by other routes (for
  example `oeis info`/`list`, `ehrhart`, `cyclic-sieving`, `interlacing`,
  `tnn-network`) are not yet audited and may still print decimal.
- **Errors.** A usage error is reported on stderr with exit status 2, suggests
  the nearest flag, command or topic (`did you mean`), and ends with
  ``Run `polytool help <command>` for usage.``
- **Renamed flags.** Since 0.6.0, polytool spells out the abbreviated flags and makes
  the index vocabulary consistent (`--first-index` labels the first input row,
  `--from-index` selects where output starts, `--count` is the number of rows
  to produce). The old spellings keep working and print one warning on stderr
  per use; set `POLYTOOL_DEPRECATION_WARNINGS=0` to silence them. Standard
  output is unchanged. `polytool help compatibility` lists every old -> new
  pair; the main ones are:

  | Old | New | Commands |
  |-----|-----|----------|
  | `--min/max-rec-len` | `--min/max-recurrence-length` | recurrence, oeis add |
  | `--min/max-var-deg` | `--min/max-variable-degree` | recurrence, oeis add |
  | `--min/max-idx-deg` | `--min/max-index-degree` | recurrence, oeis add |
  | `--min/max-diff-deg` | `--min/max-derivative-order` | recurrence, oeis add |
  | `--min/max-inhomo-var-deg`, `--min/max-inhomo-idx-deg` | `--min/max-inhomogeneous-variable-degree`, `--min/max-inhomogeneous-index-degree` | recurrence, oeis add |
  | `--max-denom-var-deg`, `--max-denom-idx-deg` | `--max-denominator-variable-degree`, `--max-denominator-index-degree` | recurrence, oeis add |
  | `--inhomogeneous`, `--denominator`, `--alternating-sign` | `--try-inhomogeneous`, `--try-denominator`, `--try-alternating-sign` | recurrence, oeis add |
  | `--min-margin`, `--no-verify`, `--max-laurent-x-power` | `--min-equation-margin`, `--no-held-out-rows`, `--max-laurent-power` | recurrence, oeis add |
  | `--rows` | `--count` | recurrence generate, recurrence degree, oeis generate, oeis evidence |
  | `--additional` | `--additional-count` | recurrence generate |
  | `--first-row K` | `--from-index K` | recurrence generate |
  | `--start-row K` | `--from-index K` | oeis generate |
  | `--offset` | `--first-term-index` | recurrence generate, oeis add |
  | `--reversed` | `--descending` | recurrence generate |
  | `--first-row <0\|1>` | `--first-index <0\|1>` | brenti-recognize, pf-network, left-production |
  | `--max-integer-nodes`, `--max-span`, `--max-length` | `--max-integer-search-nodes`, `--max-target-span`, `--max-step-length` | brenti-recognize, pf-network |
  | `--leading-desc` | `--leading-coefficients-descending` | enumerate-real-rooted |
  | `--recurrence` (switch) | `--find-recurrence` | family-check |
  | `--offsets` | `--order-offsets` | cyclic-sieving-sequence |
  | `--max-iter`, `--tol`, `--min-imag`, `--grid-re`, `--grid-im` | `--max-iterations`, `--tolerance`, `--min-imaginary-part`, `--real-grid-points`, `--imaginary-grid-points` | bkw-scout |
  | `--max-n` | `--max-index` | bench interlacing |

  Structured family rows use `first_row` and each row carries its index `n`.
  Planar-network reports carry `first_index` next to `first_row_index`.

The `polytool` command-line interface reads polynomials from standard input and
writes text or, with `--json`, machine-readable output.  This page covers the
input format and the general-purpose commands.  The commands for specific areas
are documented on separate pages:

- [OEIS catalog](cli-oeis.md): recurrence-backed OEIS families, catalog data
  and provenance, adding sequences.
- [Planar networks](cli-networks.md): TNN triangles, strip digraphs and Pólya
  frequency rows.
- [Recurrence search](cli-recurrence.md): `polytool recurrence find`, several
  representations, complete spaces and certificates, browser verification,
  automatic variable degree, rescaling, machine-readable JSON.
- [Recurrence transformations and implicit relations](cli-recurrence-transforms.md):
  coordinate transformations, root-domain information, implicit differential
  relations, the lossy derivative map, Veronese-section lifts.
- [Searching equivalent representations](cli-recurrence-representations.md):
  the bounded queue search over representations.
- [Ehrhart conversion, cyclic sieving and Stapledon decomposition](cli-ehrhart-sieving.md).

For the Rust API see [library.md](library.md); for the MCP server see
[mcp.md](mcp.md).

## Input format

Polynomials are given as comma-separated integer coefficients in
**ascending degree order**: `a_0, a_1, ..., a_d` represents
`a_0 + a_1 t + ... + a_d t^d`.

Parse errors identify the one-based physical input line, including skipped
comments and blank lines. Rational-list readers also identify the coefficient
position. These source locations are separate from zero-based report row indices.

A text file `polys.txt` might look like:

```
1, 11, 11, 1
1, 26, 66, 26, 1
1, 57, 302, 302, 57, 1
```

Every command with structured output accepts `--json` (or `--format json`)
for machine-readable output; `polytool help <command>` lists its formats.
Large integer coefficients in JSON output are serialized as strings.

JSON conventions. A polynomial is written as `polynomial` (display text),
`coefficients` (exact ascending decimal strings without trailing zeros) and
`degree`; the zero polynomial has `"coefficients": []` and `"degree": null`.
An item about one polynomial carries these three keys next to its zero-based
`index`; a pair carries its polynomials as the objects `p` and `q`. Every key
is written, with `null` for an absent value. `properties`, `coefficient-tests`,
`interlacing` and `interlacing-profile` print the same documents as the MCP
tools `polynomial_properties`, `coefficient_tests`,
`check_interlacing_sequence` and `check_interlacing_profile` (which add a
per-item `ok`/`error` envelope); both are built from the library's
`polytool::wire` structs.

The exact property commands `real-rooted`, `interlacing`,
`interlacing-profile`, `properties`, `gamma-expansion`, and the non-recurrence
checks inside `family-check` accept arbitrary-size integer coefficients.
Standard sequence generation, resultants, discriminants, Ehrhart conversion,
Stapledon decomposition, the standalone `recurrence` command, and
`family-check --find-recurrence` also use arbitrary-size exact integers in the
CLI.

## Check real-rootedness

```sh
polytool real-rooted < polys.txt
polytool real-rooted --json < polys.txt
```

The root-only JSON response is `{"items":[{"index":0,"degree":2,
"real_rooted":true}],"real_rooted_from_index":0}`. The suffix index is one past
the last input row with a nonreal root, or zero when every input row splits.
Zero and constant polynomials count as real-rooted. Indices are zero-based positions among parsed
polynomials. Trailing zero coefficients do not affect the degree; the zero
polynomial has degree `null`, and a nonzero constant has degree `0`.
This command performs only the real-rootedness test, without computing the
additional properties reported by `properties --json`.

`real-rooted` accepts arbitrary-size integer coefficients in dense-list and
expanded-polynomial input.

Output (one line per polynomial):

```
1 + 11t + 11t^2 + t^3: real-rooted
1 + 26t + 66t^2 + 26t^3 + t^4: real-rooted
1 + 57t + 302t^2 + 302t^3 + 57t^4 + t^5: real-rooted
```

## Check interlacing

Test whether consecutive polynomials interlace:

```sh
polytool interlacing < polys.txt
polytool interlacing --json < polys.txt
```

Count how many consecutive previous rows each polynomial interlaces, stopping
the backward scan at the first failure:

```sh
polytool interlacing-profile < polys.txt
polytool interlacing-profile --json < polys.txt
```

`interlacing --json` prints `items` (each `index`, `polynomial`, `coefficients`,
`degree`) and `pairs` (`pair_index`, `left_index`, `right_index`, the
polynomials `p` and `q` as `{polynomial, coefficients, degree}`, `strict`,
`weak` and `status`). `interlacing-profile --json` prints `items`, one per
polynomial: `index`, `polynomial`, `coefficients`, `degree`,
`previous_count`, `checked_previous_count`, `interlacing_previous_count`,
the strict and weak counts, `previous_interlacing_indices`, and the checked
pairs `previous`. These documents, `properties --json` and
`coefficient-tests --json` are the ones the MCP tools return (see "JSON
conventions" below).
Both commands accept arbitrary-size integer coefficients in dense-list and
expanded-polynomial input.

## Check unimodality, log-concavity, palindromicity, gamma-positivity

```sh
polytool properties < polys.txt
polytool properties --json < polys.txt
```

`properties` accepts arbitrary-size integer coefficients in both dense-list
and expanded-polynomial input.  When all coefficients fit in `i64`, it uses the
same fast exact path as the rest of the CLI; otherwise it falls back to exact
BigInt property checks.

`--json` prints `{"items": [...]}` with, per polynomial, `index`,
`polynomial`, `coefficients`, `degree`, `real_rooted`, `simple_roots`,
`palindromic`, `gamma_positive`, `gamma_coefficients` (`null` unless
palindromic), `unimodal`, `log_concave` and `ultra_log_concave`.

Output includes all properties for each polynomial:

```
1 + 11t + 11t^2 + t^3: real-rooted, palindromic, gamma-positive [1, 8], unimodal, log-concave, ultra-log-concave
```

For a palindromic polynomial, print the full gamma expansion:

```sh
polytool gamma-expansion < polys.txt
polytool gamma-expansion --json < polys.txt
```

`gamma-expansion` accepts arbitrary-size integer coefficients.  In JSON output,
both input coefficients and gamma coefficients are serialized as strings.

Example output:

```text
1 + 11t + 11t^2 + t^3: gamma [1, 8]; expansion: (1+t)^3 + 8 t (1+t)
```

## Expand in the Bernstein basis

The standard degree-$n$ Bernstein basis is

```text
binomial(n,j) t^j (1-t)^(n-j),  0 <= j <= n.
```

The command uses the input polynomial's degree by default.  Pass `--degree`
to elevate every input row to a common ambient degree.  Inputs and outputs may
have arbitrary-size exact rational coefficients.

```sh
echo '1, 2, 3' | polytool bernstein-expansion --degree 3
echo '1, 2, 3' | polytool bernstein --degree 3 --json
```

The text output is the exact Bernstein coordinate row:

```text
1, 5/3, 10/3, 6
```

## Coefficient-only real-rootedness tests

```sh
polytool coefficient-tests < polys.txt
polytool coefficient-tests --json < polys.txt
```

This reports Newton inequalities and Kurtz's sufficient condition.  When the
Kurtz condition holds, the polynomial has distinct real roots.

## Generate standard sequences

```sh
polytool sequence eulerian 5
polytool sequence narayana 5 --json
```

Supported sequence names are `eulerian`, `narayana`, `type-b-eulerian`,
`chebyshev-t`, `chebyshev-u`, and `hermite`.
Generated coefficients use arbitrary-size integers.  The CLI and MCP tool list
`A_1, ..., A_n` and `N_1, ..., N_n` for `eulerian` and `narayana`, and
`B_0, ..., B_n`, `T_0, ..., T_n`, ... for the others; the library functions
`polytool::sequences::eulerian_polynomials_bigint` and
`narayana_polynomials_bigint` additionally include the row `n = 0`.

## Check Family H PF/Jensen pencils

```sh
polytool pf-pencil --case A036969 --degree 5
polytool pf-pencil --case A036969 --min-degree 1 --max-degree 10 --json
polytool pf-pencil --all-family-h --max-degree 8 --json
```

`pf-pencil` builds the fixed Family H coefficient actions used in
a separate real-rootedness proof project.  For an old-row degree `d`, it forms
the integer-cleared Jensen endpoint kernels

```text
J_alpha,d(t) = sum_k binomial(d,k) alpha(k,d) t^k
t J_beta,d(t) = t sum_k binomial(d,k) beta(k,d) t^k
```

and checks exact real-rootedness of both endpoints and of the finite positive
pencil specializations `J_alpha,d + lambda * t J_beta,d`.  The default
lambda list is `0,1,10,100`; override it with `--lambdas 0,2,50`.

Supported built-in cases are:

```text
A036969 A071951 A080248 A156289 A160562 A269945
A166960 A166961 A166962 A166972 A191935
A371081 A371259 A390433 A198204
```

JSON output uses schema `polytool.pf-pencil.v1`.  Coefficients and
lambda values are serialized as strings.  Each item reports the case id,
degree, alpha/beta labels, common denominator, endpoint coefficient vectors,
endpoint real-rootedness booleans, lambda checks, and `finite_evidence_ok`.
Common-factor/residual extraction is not yet implemented; the full endpoint
polynomials are reported instead.

## Check a family in one pass

`family-check` reports properties, consecutive weak/strict interlacing, and
optionally an adaptive recurrence search.  Requirement flags make the command
exit nonzero at the first failed requested condition.
Property checks, consecutive interlacing and the recurrence search all accept
arbitrary-size integer coefficients; the gamma expansion of a palindromic row
is exact even when its gamma coefficients exceed `i64`.

```sh
polytool family-check \
  --require-real-rooted \
  --require-weak-interlacing \
  --find-recurrence \
  --json < polys.txt
```

## Exact BKW certification

```sh
polytool bkw certify --recurrence recurrence.json --max-index 200 --json
polytool bkw certify --verify --json < certificate.json
```

Input accepts the same seeded recurrence JSON, theorem reports and
representation menus as `recurrence prove` (`--candidate` selects a menu entry).
Coefficients are rational polynomials independent of the row index. Every
prescribed seed contributes to the reduced rational generating function.

The `polytool.bkw-certification.v1` report separates `limit_set_status`
(`real_limit_set`, `nonreal_limit_set`, `degenerate`, `inconclusive`) from
the all-row `result` (`proved`, `refuted`, `inconclusive`). The stable
`conditional_on` field is reserved and always empty. A real limit set
alone does not imply real-rootedness of every row. A fitted recurrence defines
a family; applying the result to another definition requires an all-index identity.

For order two, the pencil is A_1^2+s*A_2, 0<=s<=4. For the sparse recurrence
P_n=A*P_(n-1)+B*P_(n-r), it is A^r+s*B,
0<=s<=r^r/(r-1)^(r-1). These intervals follow from Tran (2014, Theorems 1
and 3; 2015, Theorem 1). Exact resultants and Sturm isolation separate
discriminant and degree-drop parameters. Every open cell and both rational
endpoints have exact root counts; algebraic boundaries follow by closure.
Fixed repeated factors are removed for the discriminant and retained in the
root counts. The rational interior `pencil.witness` is an asymptotic
refutation only after the active-branch and amplitude checks.

Cancellation, inactive branches, repeated poles, constant phase ratios,
periodic support and scalar-monomial collapses are checked before a BKW
verdict. Cases requiring periodic splitting return `degenerate` with the
period. General orders and undecided isolated amplitude zeros remain
`inconclusive`, except for standard Hessenberg Toeplitz shapes covered by the
versioned region data described below. Symbolic elimination is capped by `--max-pencil-degree`
(default 24); exceeding the cap does not give a mathematical verdict.

`proved` uses the standard quadratic-seed product formula with the exact pencil
decision, the existing product-induction route, or the circle theorem below.
Public quadratic proofs run before checking the Toeplitz circle condition.
`--radius R` supplies a positive rational candidate; automatic search uses exact
critical-radius isolation. The circle polynomial is checked nonnegative on
[-1,1] by its exact sign cells.

**Circle criterion.** Let b(z)=z^-1+b_0+sum_(j=1)^s b_j*z^j have real
coefficients, with P_0=1, P_m=0 for m<0 and
P_n(t)=(t-b_0)*P_(n-1)(t)-sum_(j=1)^s b_j*P_(n-j-1)(t).
If some R>0 satisfies Im b(R exp(i theta))>=0 for 0<theta<pi,
every standard row has simple real zeros and consecutive rows strictly
interlace. Source: "circle criterion for Hessenberg Toeplitz symbols due to Per Alexandersson and
sqrt-of-2, building on Shapiro–Štampach (arXiv:1702.00741)". The route gives `proved`, records this exact source
in `circle.provenance`, and leaves `conditional_on` empty. Only `circle`
appears in the extensible list `TOEPLITZ_CRITERIA` of proved Toeplitz criteria.

`circle.lean_declarations` records the formal references
`RealRooted.Toeplitz.Circle.strictInterl_of_circleNonneg` and
`RealRooted.Toeplitz.Circle.roots_card_of_circleNonneg`, from
`RealRooted/Toeplitz/CircleCriterion.lean`. With `b_j = tails[j-1]` for
`j >= 1`, both implementations use
`Q_R(u) = -1/R + sum_(j=1)^s b_j R^j U_(j-1)(u)` and require `R > 0`.
Lean's `CircleNonneg` includes both endpoints of `[-1,1]`; weak
nonnegativity suffices for the strict interlacing conclusion. The certificate's
nonzero affine change of the spectral variable preserves simple real roots
and strict interlacing. These declarations are formal references; individual
reports are replayed by Polytool, with no Lean replay claimed.

For standard Hessenberg Toeplitz rows with tail bandwidth s<=3, the
`toeplitz_region` certificate evaluates precomputed Schmidt-Spitzer regions
by exact integer-polynomial signs. These regions use the two smallest
denominator roots with their modulus ordering encoded. A real spectral shift
removes b_0. For b_1!=0 the sign chart is b_1/abs(b_1), and the rational
coordinates are c=b_2^2/abs(b_1)^3 and d=b_3/abs(b_1)^2. For b_1=0 we use
c=b_2^2 and d=b_3. Trailing zero tails reduce bandwidth. The certificate
records the variable order, rational point, region result and exact input/output
SHA-256 hashes. The data, normalization and generating Wolfram scripts are
in `data/bkw/`.

If the limit region is real and no all-row theorem proof or refutation applies,
the result is `inconclusive`: certifying a real limit spectrum does not imply
real-rootedness of every row. For the published discussion of Toeplitz limit
sets, see the [published correction](https://doi.org/10.1007/s00365-022-09614-0).
Outside the precomputed bandwidth range the result remains inconclusive unless
an exact theorem proof or refutation is available.
Replay rejects stale `conditional` reports, consistently with other mismatched
reports; recompute them from their embedded recurrence and options.
The circle theorem can give `proved` beyond that region bandwidth range.
Single standard active branches (including diagonal Toeplitz families) reuse
the existing product-induction route and retain its report in `product_proof`.

For unproved families, exact row search runs through `--max-index`
(default 200), stopping at the first nonzero row with nonreal zeros. Its
coefficients and counts are in `first_failing_row`. Zero rows are recorded
separately. A completed all-row proof makes this finite search unnecessary.
No failed row search proves anything about later rows.

After its proof routes fail, `recurrence prove` tries this refutation stage
and records `refuted` with `bkw_refutation` when successful. This stage
never replaces a proof, and a real limit set is never promoted to a proof.
Certification exits 0 for `proved` (or a verified replay), 1 for
`refuted` and 3 for `inconclusive` (undecided within `--max-index` and
`--max-pencil-degree`); bad input or failed replay exits 2. `recurrence
prove` exits 1 for every outcome other than `proved`.

The automatic scan checks up to index 200 and charges the total bit length of
each row's rational numerators and denominators against a cumulative budget.
If the next row exceeds it, the report says “not refuted within budget” and
`bkw_budget_stop.checked_through` gives the last checked index (null for an
empty prefix). Pass `--max-refutation-row-index N` to scan up to an explicit
absolute index without the work limit.

## Effective BKW all-index proofs

```sh
polytool bkw effective --request request.json --json > certificate.json
polytool bkw effective --verify --json < certificate.json
polytool bkw effective --recurrence recurrence.json --json
```

The request contains `generating_function` (the existing
`polytool.generating-function.v1` format), optional `interval`, optional
`target_zero_count`, optional `uniform_constants` and optional
`pair_factorization`. All coefficients and constants are rational strings.
Both variables use ascending coefficients: GF entry `[j][k]` multiplies
`z^j t^k`. The local index `n=0` is the GF's `first_index`.

For example, the Chebyshev request is:

```json
{
  "generating_function": {
    "schema": "polytool.generating-function.v1",
    "first_index": 0,
    "numerator": [["1"]],
    "denominator": [["1"], ["0", "-2"], ["1"]]
  },
  "interval": {
    "lower": {"kind": "rational", "value": "-1"},
    "upper": {"kind": "rational", "value": "1"}
  },
  "target_zero_count": {"slope": 1, "offsets": [0]}
}
```

An interval endpoint is `negative_infinity`, `positive_infinity`, `rational`
or `algebraic`. Algebraic endpoints carry ascending `polynomial` coefficients
and a closed rational `enclosure` isolating exactly one real root. Omitting
the interval selects a discriminant component. The zero count is
`(slope*n + offsets[n % offsets.length])/divisor`, with `divisor` defaulting
to one; it must match the symbolic degree
budget. A finite prefix does not establish this budget.

`polytool.effective-bkw.v1` reports contain `request`, `status`, `reason`
and an optional `certificate`. `proved` asserts nonzero rows with simple
real zeros at every index from `first_index`; `not_proved` names a failed
sufficient hypothesis or unsupported shape, and is not a refutation.
When recurrence input needs a finite shift, `source_recurrence` and
`skipped_prefix` bind the shifted GF to every original prescribed row.
The conclusion starts at the shifted GF's `first_index`.
Exit status 0 covers either report; invalid input/replay returns 2.
See [the exact certificate contract](effective-bkw.md) for the supported
geometry, uniform constants, algebraic witnesses and limitations.

## Nonreal dominance queries

```sh
polytool bkw dominance --characteristic '1; -x; 1'
polytool bkw dominance --symbol '1; -x; 1' --solver z3 --json
```

The command decides whether some nonreal `x` gives `P(x, t)` two or more
dominant roots. It answers exactly where a structural theorem applies.
Otherwise it compiles an existential real formula (`--smt2 FILE`), optionally
solved by an external Z3 (`--solver`). Rational solver models are replayed
exactly. See [dominance-queries.md](dominance-queries.md).

## Scout BKW equal-modulus loci

For a polynomial recurrence with characteristic symbol

```text
F(x,z) = a_0(x) + a_1(x) z + ... + a_r(x) z^r,
```

`bkw-scout` numerically scans a complex rectangle for points where the two
dominant characteristic roots have nearly equal modulus.  This is a scout for
Beraha--Kahane--Weiss accumulation obstructions; it does not certify dominance,
amplitudes, or eventual non-real-rootedness.

Give the symbol as the z-coefficient polynomials in ascending z-degree:

```sh
polytool bkw-scout \
  --symbol '1; -x; 1' \
  --box -3 3 -2 2 \
  --grid 61 \
  --top 10
```

The same symbol can be supplied on stdin, one coefficient polynomial per line.
Use `--json` (or `--format json`) for machine-readable output, and
`--format mathematica` for only the `Reduce` skeleton for exact equal-modulus
follow-up. (The deprecated hidden switch `--mathematica` still adds the
skeleton to the text output, or a `mathematica` string field to the JSON
document.) Floating-point options must be finite; `--tolerance` and
`--max-iterations` must be positive, and `--min-imaginary-part` nonnegative. Invalid options
are rejected before reading or scouting the symbol. If numerical overflow
prevents valid JSON, the command fails with a diagnostic and no partial result.

## Compute resultant/discriminant

```sh
# Resultant of two polynomials (given as two lines)
echo "1, 0, 1
1, -1" | polytool resultant

# Discriminant of a single polynomial
echo "1, 0, -3, 1" | polytool discriminant
```

Inputs for these CLI commands may have arbitrary-size integer coefficients.
The exact resultant or discriminant output is printed as an integer.

## Enumerate real-rooted integer polynomials

`enumerate-real-rooted` lists **every** real-rooted integer polynomial
`p(x) = a_0 x^n + a_1 x^(n-1) + ... + a_n` of degree `n` whose first `t`
leading coefficients are prescribed, for `3 <= t <= n + 1` and `a_0 != 0` of
either sign.  Reducible polynomials and polynomials with repeated roots are
included.  The search is the Greaves--Syatriadi derivative-tower algorithm
(arXiv:2504.09241) with certified endpoints (see [Enumerating real-rooted integer polynomials](library.md#enumerating-real-rooted-integer-polynomials));
nothing is read from stdin.

```sh
# All real-rooted x^3 - 3x + c: c = -2, ..., 2
polytool enumerate-real-rooted --degree 3 --leading-coefficients-descending 1,0,-3

# Monic, trace 0, a_2 = -15 (degree 6), as JSON with exact string coefficients
polytool enumerate-real-rooted --degree 6 --leading-coefficients-descending 1,0,-15 --format json
```

The prefix `--leading-coefficients-descending` is in **descending** order (`a_0, a_1, ...`), while
every output polynomial is in the usual **ascending** order `c_0, ..., c_n`
(`c_k = a_(n-k)`), one per line, so the rows can be piped into
`polytool real-rooted`.  Rows are sorted lexicographically by
`(a_t, ..., a_n)`.  Budgets: `--max-results` (default 10000), `--max-search-nodes`
(default 1000000) and `--max-coefficient-bits` (default none); pass `none` to
lift one.  The status is `complete` (the full set, possibly empty) or
`resource_limit` (an initial segment of the full sorted set; JSON
`limit_reached` names the budget), with exit status 0 and 3 respectively.
Invalid arguments exit with code 2 and,
with JSON output, print `{"status":"invalid_input", ...}`.  Text and JSON
output report the active limits and the search statistics.  With only two
prescribed coefficients the set can be infinite (`x^(n-2) (x^2 - k)` for all
`k >= 0`), which is why `t >= 3` is required.  A complete enumeration is a
certified finite computation for one prefix, not a statement about a family.

## Benchmark recurrence and interlacing performance

Run the recurrence fixture timing suite:

```sh
polytool bench recurrence-fixtures --repeat 3
polytool bench recurrence-fixtures --only 23_sparse --repeat 5
polytool bench recurrence-fixtures --only oeis --repeat 1
polytool bench recurrence-fixtures --only oeis --repeat 3 \
  --summary --report bench-results/recurrence-fixtures/oeis.md
polytool bench recurrence-fixtures --only oeis --repeat 3 --format json \
  > bench-results/recurrence-fixtures/oeis.json
polytool bench compare old.json new.json --top 10
polytool bench recurrence-fixtures --only a176204 --format json --parallelism-profile
```

`--parallelism-profile` (JSON output) adds a `parallelism_profile` object to
each run: time share of the costliest and of the winning candidate, the number
of candidates evaluated before the winner (with every candidate's time, `candidate_ms`),
and the multimodular reductions
(calls, primes per call, time per call, modular elimination versus
reconstruct-and-verify).  It is measurement only: results and counters are
unchanged, and the extra clock reads slightly inflate the timings.

Run consecutive interlacing timings for a generated sequence:

```sh
polytool bench interlacing --sequence eulerian --max-index 30 --repeat 5
```

Run the real-rootedness regression suite on positive-coefficient families of
degree 20--80:

```sh
polytool bench real-rootedness --quick            # small degrees, seconds; used by `cargo test`
polytool bench real-rootedness                    # degrees 20, 40, 60, 80 (a few minutes)
polytool bench real-rootedness --degrees 20,40 --repeat 5
polytool bench real-rootedness --only narayana
polytool bench real-rootedness --format json > rr-baseline.json
polytool bench real-rootedness --baseline rr-baseline.json --max-slowdown 2
```

The suite covers Eulerian, Narayana and type B Eulerian polynomials, h\*-vectors
(the unit cube, products of two simplices, the cross-polytope, each also
round-tripped through the Ehrhart polynomial), and positive-coefficient
counterexamples (a fixed quintic, `1 + t^n`, Eulerian polynomials times
`1 + t + t^2`, `(1+t)^m (1 + 2t + 2t^2)`, and an Eulerian polynomial with a
dented middle coefficient).  Each check has an exact expected verdict known
independently of the implementation: `real_rooted` (exact default test),
`interlacing` (strict `f << g`, including the `none` verdict for degree gaps),
`root_count` (distinct real roots by exact root isolation) and
`hstar_identity` (Ehrhart/h\* conversion round trips).  A wrong verdict, a
verdict that changes between repeats, or a verdict that differs from the
`--baseline` run is reported on stderr and makes the command exit with status 1;
`--max-slowdown <x>` additionally fails checks whose baseline median was at
least 1 ms and became more than `x` times slower.  The output is TSV by
default (`case family kind degree coeff_bits expected verdict status repeat
min_us median_us`, plus `ratio_vs_baseline` with `--baseline`) or JSON
(`polytool.bench.real-rootedness.v2`, which adds `jobs` and `threads` to v1).  The suite
is deterministic; only the timings vary.  The `--quick` mode is exercised by
`crates/polytool-cli/tests/integration/cli_bench_real_rootedness.rs`, so the
full test tier of the `polytool-cli` package (`cargo test -- --ignored
full_tests`) catches verdict regressions.  Saved timing runs are not checked in; keep them next to the
other results under `bench-results/`.

Time the exact arithmetic kernels (`bench kernels`):

```sh
polytool bench kernels --quick                    # small grid, a few seconds in release
polytool bench kernels --repeat 5 --json > kernels.json
polytool bench kernels --only resultant,discriminant
polytool bench kernels --quick --emit-cases cases # exact inputs + polytool results
polytool bench kernels --quick --check-results cases
polytool bench kernels --quick --check-results cases --jobs 8   # 8 cases at a time
```

Kernels (`--only` takes a comma-separated list): `poly_mul`, `poly_square`
(`vec_poly::mul`), `poly_divrem_q` (`Polynomial<BigRational>::div_rem`),
`poly_gcd_q` (`Polynomial<BigRational>::gcd`; each grid point has a `coprime`
and a `common` case, the latter with a shared factor of the stated degree),
`resultant`, `discriminant`, `real_root_count` (distinct real roots of a
product of integer linear factors, by `count_real_roots_prs_bigint_coeffs`),
`determinant`, `bareiss_determinant` (diagonally dominant integer matrices),
`leading_minors_poly` (`bareiss_leading_principal_minors_polynomial_bigint`)
`rational_kernel` (`exact_algebra::rational_kernel_with_certificate` on a
rank-deficient rational matrix), and `integer_format` / `integer_parse` (the
codecs of `polytool::exact_encoding` on one random integer of 10^3 to 10^6
bits, for each of the codecs `decimal`, `hex`, `bytes_le` and `bytes_be`;
only the codec call is timed, not the conversion of its output to JSON).
There is no public integer pseudo-division on
`Polynomial`, so `poly_divrem_q` divides over Q.  Workloads come from a
splitmix64 generator seeded from the case identifier, so a case does not
depend on which other cases are selected.  Each case records a *digest*:
FNV-1a (64 bit) of the compact JSON text of its result, as 16 hex digits.

Timing output is TSV (`case kernel repetitions min_seconds median_seconds
digest`) or, with `--json`, an object with `"schema":
"polytool.bench.kernels.v1"`, `quick`, `repeat`, `jobs`, `threads`, `seed` and
`cases`, each case having `id`, `kernel`, `parameters`, `repetitions`,
`min_seconds`, `median_seconds` and `digest` (`jobs` and `threads` were added
without a schema change).  `bench compare` only reads
`polytool.bench.recurrence-fixtures.v1` and `.v2` runs and does not accept this schema;
compare kernel runs by `id`.  Repeats whose digests differ make the command
exit with status 1.

*Case-file format.*  `--emit-cases DIR` writes into the directory `DIR`, for
every selected case, the files `<id>.json` and `<id>.result.json`, and one
`manifest.json`.  All
integers are JSON strings in base-10 (optional leading `-`), never JSON
numbers; rationals are strings `p/q` or `p`; a polynomial is an array of
coefficients in ascending degree order with no trailing zero (the zero
polynomial is `[]`); a matrix is an array of rows.

```json
{"schema": "polytool.bench.kernels.case.v1", "id": "poly_mul-d5-b8",
 "kernel": "poly_mul", "parameters": {"degree": 5, "coeff_bits": 8, ...},
 "inputs": {"a": ["3", "-7", ...], "b": [...]}}
```

Inputs by kernel: `poly_mul`, `poly_divrem_q`, `poly_gcd_q`, `resultant`:
`a`, `b` (integer polynomials; the first argument is `a`); `poly_square`:
`a`; `discriminant`, `real_root_count`: `f`; `determinant`,
`bareiss_determinant`: `matrix` (square integer matrix); `leading_minors_poly`:
`matrix` (square, entries are integer polynomials, so `matrix[i][j]` is an
array of strings); `rational_kernel`: `columns` (number) and `matrix` (rows of
rational strings); `integer_format`: `x` (integer string); `integer_parse`:
`encoded` (the codec's output as in the `integer_format` result).  The codec
is the case parameter `codec`.

The result file is `{"schema": "polytool.bench.kernels.result.v1", "id":
..., "kernel": ..., "result": R}` with `R` as follows.

| kernel | `R` |
| --- | --- |
| `poly_mul`, `poly_square` | integer polynomial: the product (`a*a` for squaring) |
| `poly_divrem_q` | `{"quotient": P, "remainder": P}`, rational polynomials with `a = quotient*b + remainder`, `deg remainder < deg b` |
| `poly_gcd_q` | rational polynomial: the monic gcd over Q |
| `resultant` | integer string: Res(a, b) via the Sylvester determinant, ascending coefficients |
| `discriminant` | integer string: disc(f) = (-1)^(n(n-1)/2) Res(f, f') / lc(f) |
| `real_root_count` | JSON number: number of distinct real roots of `f` |
| `determinant`, `bareiss_determinant` | integer string |
| `leading_minors_poly` | array of integer polynomials: the leading principal minors of orders 1..n |
| `rational_kernel` | `{"rank": r, "free_columns": [j, ...], "basis": [[q, ...], ...]}`: the reduced-echelon kernel basis, `basis[i]` having entry 1 in `free_columns[i]` and 0 in the other free columns |
| `integer_format` | string: `decimal` and `hex` give the canonical text of `exact_encoding::format_integer` (`-123`, `-0x7b`); `bytes_le` and `bytes_be` give the bytes of `integer_to_bytes` (sign byte `00`/`01`, then the minimal magnitude) as lowercase hexadecimal, two digits per byte |
| `integer_parse` | integer string: the decoded value in decimal (the same for every codec of one size) |

`--check-results DIR` re-runs the selected cases (use the same `--quick` and
`--only` as for `--emit-cases`), reads `<id>.result.json` from `DIR` and compares
`result` exactly after canonicalizing rationals (`4/2` equals `2`).  It prints
`<id>	ok` or `<id>	MISMATCH`, explains mismatches (and unreadable or missing
result files) on stderr and exits with status 1 if there is any.  An external
tool (for instance a python-flint script) reads the `<id>.json` files and
overwrites the `<id>.result.json` files with its own results.

*Jobs.*  `--jobs N` (default 1) computes N independent cases at a time through
`polytool::parallel::ordered_map` on N threads; it overrides `POLYTOOL_THREADS`
and must agree with an explicit `--threads`. The output order, results, digests,
case files and manifest are those of `--jobs 1`
(`crates/polytool-cli/tests/integration/parallel_determinism.rs` checks every quick case at 1 and
4 jobs). Concurrent cases slow each other down, so their timings are not
comparable with sequential runs: a timing run refuses `--jobs` above 1 unless
`--concurrent-timing` is given, while `--emit-cases` and `--check-results`
accept it freely. Record timings with `--jobs 1`.

`bench recurrence-fixtures` and `bench real-rootedness` take the same `--jobs N` and
`--concurrent-timing` (both are always timing runs, so `--jobs` above 1 needs
`--concurrent-timing`): independent fixtures or checks run through
`ordered_map`; the TSV and JSON output order, recurrences, counters, candidate counts
and verdicts are those of `--jobs 1`, and only the timings differ
(`parallel_determinism.rs` compares them at 1 and 4 jobs). Their JSON gains `jobs`
and `threads` under new schema versions (`polytool.bench.recurrence-fixtures.v2`,
`polytool.bench.real-rootedness.v2`; version 1 files are read as one job on one
thread), and `bench compare` and `real-rootedness --baseline` refuse to compare runs
whose `jobs` or `threads` differ.

*Jobs and threads.*  `--jobs` is the outer level and sizes the one pool of the process;
regions nested inside a case, such as the speculative candidate search of a fixture
(issue #91), share that pool instead of adding threads, so a run uses at most N threads
whatever the nesting. Use `--jobs N` to run many fixtures at once (best for the whole
suite) and `--threads N` alone, with `--jobs 1`, to speed up one heavy search (for
example `--only a176204`). The two must agree when both are given, and
`--parallelism-profile` needs `--jobs 1`. Measured wall times are in the changelog.

The recurrence and interlacing benchmark subcommands print tab-separated
output so results can be redirected to a log or pasted into project notes. The
recurrence fixture benchmark can also append fixture/category summaries with
`--summary` and write a Markdown report with `--report <path.md>`. Use
`--format json` for machine-readable per-run records, fixture/category summaries, and adaptive
search diagnostics. The diagnostic records include rejection counters, modular
lift counters, and cumulative timing buckets such as derivative precomputation,
modular prefiltering, modular lifting, exact solving, and held-out
verification. `polytool bench compare` compares two such JSON runs and
highlights fixture/category speedups or regressions. The recurrence fixture
suite contains synthetic stress tests and natural OEIS-derived recurrences from
a curated recurrence queue.
