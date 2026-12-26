# Recurrence search

For a complete generation/search/replay pipeline, see [CLI workflows](workflows.md).
`recurrence generate`, `recurrence degree`, `recurrence prove`, `recurrence theorems` and
`recurrence veronese-lifts` share a bounded JSON reader:
they accept plain recurrence records, theorem reports with `recurrence_json`,
and recurrence representation menus. Select a zero-based `representations`
entry with `--candidate N`; a menu with multiple entries requires this option.
`--recurrence FILE` names the record; without it (or with `--recurrence -`)
the record is the command input, standard input or the file named by the
universal `--input FILE` option. Extraction does not verify a report's claims. `recurrence generate --format rows`
names the default coefficient-list output explicitly.

Part of the [CLI reference](cli.md).  See also
[recurrence transformations](cli-recurrence-transforms.md) and
[searching equivalent representations](cli-recurrence-representations.md).

## Search for a recurrence

Given a sequence of polynomials (one per line), search for a polynomial
recurrence `f(n,t) P_n(t) = Σ c_{r,d}(n,t) D^d P_{n-r}(t)`. With
`--try-alternating-sign`, the search also allows terms
`(-1)^n c_{r,d}(n,t) D^d P_{n-r}(t)`:

```sh
polytool recurrence < polys.txt
```

The adaptive search orders candidates by a weighted parameter count. Ordinary
coefficient unknowns are cheapest; derivative, denominator, alternating-sign,
and inhomogeneous unknowns are delayed. A candidate is only solved when the
available fitting prefix has at least `unknowns + min_equation_margin` scalar equations.
By default the last input row is reserved for exact verification, the fit uses
the first solvable prefix plus one extra row, and modular prefiltering rejects
impossible candidates before exact rational solving. Use `--no-held-out-rows` to fit
against all input rows.

Options:

```
--skip-prefix <k>    Ignore the first k input polynomials before searching
--first-index <n>    Index of the first input row (nonnegative integer)
--min-recurrence-length <k>    Minimum recurrence depth to try (default: 1)
--max-recurrence-length <k>    Maximum recurrence depth (default: 5)
--min-variable-degree <d>    Minimum degree in t for coefficients (default: 0)
--max-variable-degree <d>    Maximum degree in t for coefficients (default: 3)
--min-index-degree <d>    Minimum degree in n for coefficients (default: 0)
--max-index-degree <d>    Maximum degree in n for coefficients (default: 3)
--min-derivative-order <d>   Minimum derivative order (default: 0)
--max-derivative-order <d>   Maximum derivative order (default: 2)
--try-inhomogeneous      Also try inhomogeneous recurrences
--min-inhomogeneous-variable-degree Minimum degree in t for the inhomogeneous term
--max-inhomogeneous-variable-degree Maximum degree in t for the inhomogeneous term
--min-inhomogeneous-index-degree Minimum degree in n for the inhomogeneous term
--max-inhomogeneous-index-degree Maximum degree in n for the inhomogeneous term
--try-denominator        Allow a nontrivial LHS factor f(n,t)
--try-alternating-sign   Also allow right-hand-side terms multiplied by (-1)^n
--no-laurent         Skip the left-hand side variation stage (x^e factors and
                      normalization charts; on by default in this command)
--max-laurent-power <e>
                      Largest left-hand power x^e (default: 2)
--max-denominator-variable-degree  Max degree in t for f(n,t) (default: 2, implies --try-denominator)
--max-denominator-index-degree  Max degree in n for f(n,t) (default: 2, implies --try-denominator)
--min-equation-margin <k>     Require equations >= unknowns + k (default: 1)
--fit-extra-rows <k> Extra rows after the first solvable prefix (default: 1)
--no-held-out-rows          Fit all rows instead of reserving held-out verification rows
--no-modular-prefilter
                      Disable default modular candidate rejection
--max-candidates <n> Inspect at most n adaptive candidate configurations
--max-work <n>       Stop after n deterministic work units across the whole search
--json               Emit recurrence JSON with initial conditions (same as --format json)
--format latex       Emit normalized LaTeX with initial conditions and starting index
--format python      Emit exact standalone Python code using Fraction arithmetic
--lean-name NAME     Request Lean metadata in JSON; name the definition (Lean format default P)
--lean-theorems      Append theorem stubs and report the observed real-rooted suffix in JSON
--verbose            Print each candidate tried
```

The modular prefilter is enabled by default. It is often much faster on false
candidates because it rejects a candidate when every usable fixed large-prime
reduction is inconsistent. Use `--no-modular-prefilter` only when comparing
against the exact-only search path.

`--max-candidates N` is a deterministic iteration budget, not a wall-clock
timeout. A candidate is counted as soon as its parameter configuration is
taken from the adaptive iterator, before fit-row, structural, modular, or
exact-solve filtering. Thus `0` evaluates no candidates, candidate `N` may
still succeed, and budget exhaustion is reported only when an `(N+1)`st
candidate exists. In text mode exhaustion is a distinct diagnostic and exit
status `3`; with `--format json`, the JSON status is `budget_exhausted` and
includes `candidates_considered`, `candidates_tried`, and `max_candidates`.
If all configured candidates have been checked, the JSON status is instead
`not_found`. Omitting the option preserves the unbounded behavior.

`--max-work N` bounds what happens *inside* the candidates. Work is counted in
abstract units computed from the dimensions of the systems that are solved
(a modular or exact solve of `r` equations in `c` unknowns costs
`r * c * (min(r, c) + 1)`; held-out and lift checks, derivative and modular
precomputation, and each candidate and its structural prechecks are charged
too), never from the clock, so the same input, options and `N` stop at the same
step on any machine. A stage is charged before it runs and runs only if its
whole cost fits, so the units used never exceed `N`; the first stage that does
not fit ends the search as `budget_exhausted` (exit status `3`). The JSON status
carries `work_units` and `max_work`, and a found record has `search.work_units`.
The option combines with `--max-candidates` (whichever limit is hit first
ends the search); it is not supported with `--representations`, which has its
own `--max-candidates` bound. A pipeline that fixes one `N` is both reproducible
and bounded in time.

By default, retained rows are numbered from 1, including after
`--skip-prefix`. With explicit `--first-index N`, the original first input row
is `P_N`, so `--skip-prefix K` makes the first retained row `P_(N+K)`.
Every coefficient, denominator, forcing term and alternating sign is shifted
to that numbering. Text, Python, JSON, representation LaTeX and theorem-match
reports use the same indices. Indices must be nonnegative and fit the supported
integer range.

Successful JSON search metadata includes `search.verification_equations`:
the number of dense coefficient slots checked on held-out rows. For each row
we count from degree zero through the largest degree of an evaluated summand
on either side, before cancellation between summands. Derivatives, denominators
and forcing terms contribute their actual degrees; a zero identity contributes
one slot. This counts equations, including zero or dependent ones, **not**
independent constraints or a probability of correctness. It is zero with
`--no-held-out-rows`; older JSON records without the field remain readable (default 0).
Representation entries expose the same count directly as well as in their
nested recurrence JSON.

### Several recurrence representations

Use `--representations` to compare lag length against derivative order instead
of stopping at the first match:

```sh
polytool recurrence --representations --json \
  --max-recurrence-length 3 --max-derivative-order 2 --max-variable-degree 3 --max-index-degree 1 \
  --try-denominator --max-denominator-variable-degree 0 --max-denominator-index-degree 1 \
  --max-candidates 2000 < rows.txt > representations.json
```

Without `--json`, the command prints an aligned comparison table followed by
numbered formulas and their checked index ranges. `lag` and `deriv` are actual
orders; `deg(n,t)` and `lhs(n,t)` are the coefficient/forcing and left-factor
degrees. `coeffs` counts nonzero scalar coefficients, `fit`/`check` count fitting
and held-out rows, and `eqs` counts held-out coefficient equations, including
dependent ones. A `*` marks the frontier. Table/formula indices match the JSON
menu, so the same `--candidate N` selects the displayed formula. Checked
singular indices, when present, are listed next to its formula.

The additive Rust APIs are
`recurrence::find_recurrence_representations_rational` and the `i64` convenience
wrapper `find_recurrence_representations`. Both take rows, existing
`AdaptiveSearchOptions`, and an `AdaptiveSearchLimits`, and return
`Result<RecurrenceRepresentations, RecurrenceError>`. The MCP tool
`find_recurrence` with `representations: true` returns it, with the same inputs
and controls. Existing single-result APIs and schemas are unchanged.

The `polytool.recurrence-representations.v1` report contains:

- `representations`: one preferred candidate per length/order bound pair,
  deduplicated when formula and checked domain agree. Each includes text,
  LaTeX, a reusable `recurrence_json` **object**, actual nonzero coefficient
  complexity, fit/held-out row counts, and checked starting indices.
- `frontier`: indices into that array. These candidates are nondominated in
  actual lag, derivative order, coefficient and denominator degrees, use of
  forcing/alternating terms, number of nonzero coefficients, and checked start.
  The frontier is relative to returned candidates, not a minimality theorem.
- `coverage`: requested length/order pairs, candidate indices where found,
  configuration counts, and `found`, `not_found`, `incomplete`, or
  `insufficient_rows` statuses.
- `search`, `source_rows`, and global budget/coverage counters.
  `status` is `complete` or `budget_exhausted`; CLI exhaustion exits with code 3
  **after** emitting the partial report.

Within each pair the existing weighted-complexity ordering chooses the first
successful fit. The scalar path shares derivative/modular caches, and solved pairs are
skipped without spending more of the global configuration budget.
Denominators are strictly opt-in in this API. Its denominator fallback reuses
the vector fitter's projective normalization (with a per-shape system), so denominators such as `n` or
`t`, whose constant coefficient is zero, are supported too.

Every result has `evidence: "exact_fit"`: finite rows, even held-out rows, do
not prove an identity for all indices. `complete` means this representative
search finished, **not** that all recurrences have been classified.
`not_found` is not a nonexistence certificate: fitting-prefix selection,
equation-count safeguards, and choice of a particular solution can miss
representations. On budget exhaustion, unresolved cells are conservatively
labelled `incomplete`. This API does not return a complete coefficient kernel
or an Ore-ideal basis.

Rows after `skip_prefix` are renumbered from 1 unless `--first-index` is
explicitly supplied, as described above. `first_checked_index` is the
first checked target in the output numbering; `first_checked_input_row` refers to
the original input. JSON retains **every** initial row before the checked
domain, even when the actual lag is smaller. We do not cancel polynomial
common factors or extend a checked domain implicitly. Vanishing denominators
on supplied target rows are listed in `singular_checked_indices`; a formula
with such an index cannot generate that row. Future singularities are not
classified, and the row generator reports them if encountered.

For a checked example using the canonical OEIS generator:

```sh
cargo run -p polytool --features examples --example recurrence_representations
```

For A171608 with the displayed affine index bounds and index-only denominator,
the menu includes length/order `(3,0)`, `(2,1)`, and `(1,2)`. Tests fit 40 rows,
then independently replay each exported recurrence through row 60. This is
finite exact verification, not an all-rank certificate.

To generate rows or check conditional theorem matches for one entry, select
its zero-based index directly:

```sh
polytool recurrence generate --recurrence representations.json --candidate 0 --count 60
polytool recurrence theorems --recurrence representations.json --candidate 0 --json
```

`--representations --theorem-matches` is rejected with this follow-up command;
the flag is not silently ignored. The separate theorem command checks the
selected recurrence and its exported initial rows. A conditional theorem match
does not establish the recurrence for all indices of the intended sequence.

### Complete recurrence spaces and certificates

Use `--space` for the full rational coefficient space in specified supports.
The existing single-result finder and `--representations` retain their finite-fit
semantics. The new mode reads a structured request rather than polynomial text:

```sh
polytool recurrence spaces < request.json > spaces.json
polytool recurrence verify-spaces < spaces.json
cargo run -p polytool --features examples --example recurrence_spaces > a171608-spaces.json
```

A small request for `P[n] = X^n` is:

```json
{
  "source": {"coefficients": [["0", "1"]], "seeds": [["1"]]},
  "domain_start": 0,
  "shapes": [
    {"kind": "box", "length": 1, "derivative_order": 1,
     "index_degree": 1, "variable_degree": 1, "leading_index_degree": 1}
  ]
}
```

`source.coefficients[i]` is `a[i](X)` in the defining, homogeneous monic rule
`P[n+k] = sum(i<k) a[i](X) P[n+i]`; exactly `k` seeds are required.
Coefficients are ascending-power rational **strings**. `source.origin` defaults
to zero. The source is valid from that origin and its coefficients must be
independent of `n`. Alternatively, `source_recurrence` accepts an existing
`polytool.recurrence.v1` object satisfying these restrictions. Extra initial
rows and optional `rows` are checked for consistency. A guessed source is an
assumption, not proof that an external sequence satisfies it.

Omit the source to analyze finite `rows`, with `row_origin` defaulting to zero.
`domain_start` is the first base index tested, must not precede the origin,
and defaults to zero; set it explicitly for a nonzero origin. All coefficient
polynomials use the **original** index, including on a tail.

A box includes every RHS monomial `n^u X^v D^s(P[n+j])` for
`j < length`, `s <= derivative_order`, `u <= index_degree`, and
`v <= variable_degree`. Its leader multiplies `P[n+length]` and has separate
`leading_index_degree` and `leading_variable_degree` bounds. All omitted degree
bounds default to zero. For sparse supports use
`{"kind":"explicit","target_lag":1,"monomials":[{"lag":1},{"lag":0,"variable_degree":1}]}`.
Each monomial has `lag`, `derivative_order`, `index_degree`, `variable_degree`;
omitted powers are zero. Target-lag derivatives are forbidden. Columns are
sorted and the report records that ordering. Target columns enter the residual
positively, other columns negatively.

The schema `polytool.recurrence-spaces.v1` echoes the request and returns:

- A **complete kernel basis** per completed shape, including relations with zero
  successor coefficient; its `basis` entries are coefficient vectors.
- `successor_projection_rank` and representatives with independent projections
  onto the leader coordinates. Their linear combinations together with the
  zero-leader relations describe every recurrence in that shape.
- Exact rank witnesses (an inverse pivot minor and an identity minor of the
  kernel basis), plus row-space dual witnesses for `absent_in_shape`.
- Evidence `conditional_on_source` for all-rank identities, `exact_fit` for
  finite-row positives, or `rows_only_obstruction` for bounded nonexistence.
  Budget or row shortages carry `evidence: "none"` and never mean absence.
- A frontier among compatible **requested boxes**, holding coefficient bounds
  fixed. It is not an unrestricted minimal-order claim or an Ore ideal basis.

Why finitely many rows suffice: let `chi(S)` be the monic order-`k` source
operator. For support exponent pair `(u,s)`, set `h = 1 + max(u+s)`, including
leader columns. Commutators with `n` and differentiation show that `chi(S)^h`
annihilates every residual in this support, without a simple-root assumption.
Thus zero residuals at `domain_start` through `domain_start+h*k-1` are necessary
and sufficient for an all-rank identity on that domain. We generate rows through
`domain_start+h*k-1+target_lag`. Original source order, including a nonminimal
source or zero oldest coefficient, is safe. See
[RealRooted #1978](https://github.com/PerAlexandersson/RealRooted/issues/1978)
for the formalization proposal; this implementation does not emit a Lean proof.
For an E-by-M residual matrix, elimination uses O(E M min(E,M) + M^3)
rational operations and O(E M + M^2) storage; integer bit growth is separately
bounded. The row-generation cost depends on source order and polynomial degrees.

The Rust entry points are `find_recurrence_spaces(&RecurrenceSpaceRequest)` and
`verify_recurrence_spaces(&expected_request, &report)`. Verification regenerates
residuals and checks the supplied kernel/rank/dual witnesses, reducing only the
small leader projection. It binds to the caller's expected request. CLI replay
checks against the embedded request; it does not authenticate the source.
`ConstantLagSource::generate_rows` is the canonical exact source generator.
`representative.to_recurrence(result)` converts original forward indices to the
existing backward evaluator, but callers must provide the required seeds.

`singular_ranks` lists **all nonnegative integer base ranks** at which the whole
leader vanishes as a polynomial in X. Exact Sturm analysis is limited to degree
at most 8 and coefficient bit size at most 128; outside these diagnostic bounds
it is `null`, meaning unknown. Such ranks need extra seeds for generation.
`requires_x_division` separately records a variable-dependent leader. We never
cancel boundary factors or silently extend the declared domain.

Default limits per shape/phase are 512 generated rows, 128 columns, degree 512,
500,000 matrix entries, 20,000,000 arithmetic-work units, and 4096-bit
coefficients, with at most 16 shapes. `limits` can override individual fields;
MCP and WASM allow only reductions and cap JSON input at 1 MiB. Generation,
elimination, and witness replay have separate work accounting, so replay can independently reject a report on resource grounds. Such a
rejection is not a mathematical counterexample.
CLI exit codes: 0 for completed claims, 3 if any shape is incomplete, and 2 for
invalid input or a rejected certificate. `--verify-space` reports the number of
incomplete shapes and only verifies completed claims. These two flags do not
combine with legacy search controls; all controls are in the JSON request.

### Browser verification

The recurrence browser regression drives the actual page, Web Worker and WASM
at desktop and 375-pixel widths. It checks guided full-search controls, exact
row parsing and origins, example formulas, clipboard copying, backend replay,
partial-result labels, cancellation, tab routing, stale-input invalidation,
renderer-error recovery and the older finder modes. In the Transform tab it
checks the examples, the evidence-label styles, clipboard and download export,
theorem and root sub-reports, replay of a computed report and of imported
original and tampered reports, implicit and vector results, stale-setting
invalidation, cancellation, and the hand-off from the Recurrence tab. It also
drives the representation-search mode: checklist and bounds, the tree, budget
and equal-sequence markers, duplicate and rejected maps, replay, a tampered or
relabelled import, and the phone layout.
It uses a temporary localhost server (serving `index.html`, `app.css`,
`js/*.js` and `favicon.svg` from `web/`, and `pkg/` from `POLYTOOL_WASM_DIR`)
and closes its own browser and server.
No hosting deployment is involved.

With Playwright/Chromium installed and a no-modules WASM build available:

```sh
NODE_PATH="$(npm root -g)" \
POLYTOOL_WASM_DIR=/external/path/to/wasm-bundle \
  node polytool/web/tests/recurrence_browser.cjs
```

Run from the parent workspace, or omit the initial `polytool/` in a standalone
checkout. With `POLYTOOL_SITE_DIR` naming a site staged by `web/stage-site.sh`
the test serves that site instead (this is what CI does).
`POLYTOOL_PLAYWRIGHT` can name the installed Playwright module and
`POLYTOOL_CHROMIUM` an existing Chromium executable. Optional
`POLYTOOL_BROWSER_ARTIFACTS` writes screenshots outside the source checkout.
The ordinary `node --test polytool/web/tests/*.test.cjs` checks remain useful, but
the browser test additionally checks real DOM events and visible rendering.
A viewport test does not substitute for real-device or screen-reader testing.

### Automatic variable degree, collective leaders, and indexed sources

These extensions use the same `--space` / `--verify-space` entry points and
`polytool.recurrence-spaces.v1` report. Existing requests do not enable the new
leader-combination output. The new fields are optional on replay.

To remove a guessed RHS degree in X, use this shape:

```json
{"kind":"automatic_variable_degree","length":1,"derivative_order":1,
 "index_degree":1,"leading_index_degree":1,"leading_variable_degree":0}
```

A defining source is required. Index-degree, derivative-order and leader bounds
remain prescribed. The algorithm computes a sufficient RHS variable degree
from the finite polynomial residual matrix. `automatic_degree_bound` records
the bound and its inputs. The **leader projection** then covers every RHS
X-degree; the returned kernel is the finite space at the computed cap, not the
whole polynomial module. A completed negative result therefore excludes all
RHS X-degrees under those remaining bounds. A large computed cap can exceed
resource limits and yield `incomplete_budget` with the computed degree in the
reason; this never becomes a negative mathematical result.

The bound is elementary. If `H(X)p=b(X)` has a polynomial solution, H has
rank rho, its entry degrees are at most D, and deg b <= B, then a solution
exists with degree at most `max(B+(rho-1)D, rho*D-1, 0)`. Divide nonpivot
coordinates by a nonzero rank-minor determinant and transfer their quotients
to pivot coordinates using its adjugate; Cramer's rule bounds what remains.
We use the safe upper bound `rho <= min(number of residuals, RHS columns)`.
The zero RHS-matrix case is handled separately. This preserves every allowed
leader, not only one positive witness.

Set `"include_leader_coverage": true` to request a combined recurrence. If the
independent projected representatives are `L_i` with leaders `delta_i`, the
report returns `sum_i delta_i L_i`, with leader `sum_i delta_i^2`. Its leader
vanishes identically in X at a real rank iff every original leader does. Lag
and derivative order are preserved, while coefficient degrees can increase.
For index-only leaders this coefficient is positive at every regular real
rank. The output `leader_coverage` contains the polynomial multipliers,
combined support/formula, and common singular ranks (or null if unclassified).
These ranks are unavoidable within the polynomial module generated by the
reported identities, not necessarily among arbitrary larger supports.
The combined recurrence has the same evidence and domain as its input kernel;
finite fits do not become infinite identities. Optional combination output can
be omitted if its own resource budget is exceeded. Rust callers can convert
it with `coverage.to_recurrence(result.target_lag)` for exact row generation.

For a monic source polynomial in n, use `indexed_source`, whose coefficient
arrays are `[lag][n_power][X_power]`, with ascending powers and rational strings:

```json
{
  "indexed_source": {
    "coefficients": [[["-2"], ["-2"]], [["0", "2"]]],
    "seeds": [["1"], ["0", "2"]]
  },
  "include_leader_coverage": true,
  "shapes": [{"kind":"box","length":1,"derivative_order":1,"variable_degree":1}]
}
```

This defines the physicists' Hermite polynomials by
`H[n+2] = 2X H[n+1] - 2(n+1) H[n]`; the result certifies
`H[n+1] = 2X H[n] - H'[n]`. The source holds from its `origin` (default zero).
Exactly k seeds are required; optional consistency rows and original-index
semantics are unchanged. `source`, `source_recurrence` and `indexed_source`
are mutually exclusive. The existing `source_recurrence` adapter still accepts
only constant-index sources; use `indexed_source` for the new coefficient form.
Nonmonic/rational-index source denominators are not yet supported here.

`IndexedLagSource::generate_rows` is the canonical generator. It is tested
against exact Hermite and factorial-times-monomial rows, and returned Hermite
lifts replay in the older independent row evaluator. Checked examples:

```sh
cargo run -p polytool --features examples --example recurrence_spaces -- hermite > hermite-space.json
cargo run -p polytool --features examples --example recurrence_spaces -- automatic > automatic-space.json
polytool recurrence verify-spaces < hermite-space.json
```

For maximum derivative order s, the k(s+1)-dimensional derivative state has
a polynomial transition matrix T(n,X). Each basic residual column is a row
of V(n,X) times that state; X-powers are omitted because they commute with
shift. We find a polynomial dependence among the matrices
`W_0=V`, `W_(j+1)=W_j(n+1)T(n)`. With m distinct basic columns its order is
at most `m*k*(s+1)`. The emitted `propagation.coefficients` annihilate every
residual in the support. The verifier checks that polynomial identity directly,
without rerunning the dependence search.

`propagation.regular_from` is beyond every nonnegative integer zero of the
whole leading polynomial. `cutoff_method` is `exact_integer_zeros` when the
bounded exact diagnostic applies, or `coefficient_root_bound` for a safe
Cauchy bound on a nonzero X-coefficient; in the latter case `exceptional_ranks`
is null. The sufficient prefix ends at `regular_from + order - 1`.
Thus a late exceptional rank increases the checked prefix; the constant-source
h*k shortcut is not applied to indexed sources. The result's `h` still records
the support filtration, while `residual_count` comes from the propagator.
This uniform propagator also justifies `automatic_variable_degree` for indexed
sources. Zero-order propagation certificates are supported.

The initial propagation implementation uses exact polynomial elimination,
with at most cubic-in-`m*k*(s+1)` polynomial row work plus transition products.
Degrees and coefficient sizes can grow substantially; entry/degree/bit/work
limits apply before successful certification. This is not a claim of polynomial
bit complexity or a shortest propagator. No source hypothesis or certificate
is promoted to a trusted Lean axiom.

### Complete spaces after factorial coefficient rescaling

The optional request field `coefficient_rescaling` searches the rescaled rows
`Q[n] = T_m(P[n])`, where `T_m(X^k) = X^k/(k!)^m` divides coefficient `k` by
`(k!)^m` for a fixed integer `m >= 1`. It uses the same `--space` /
`--verify-space` entry points, MCP tools and `polytool.recurrence-spaces.v1`
report; requests without the field behave exactly as before.

```json
{
  "source": {"coefficients": [["1", "1"]], "seeds": [["1"]], "origin": 0},
  "coefficient_rescaling": {"kind": "factorial_power", "power": 1},
  "shapes": [
    {"kind": "box", "length": 1, "derivative_order": 1,
     "index_degree": 1, "variable_degree": 1, "leading_index_degree": 1},
    {"kind": "box", "length": 2, "index_degree": 1, "variable_degree": 1,
     "leading_index_degree": 1}
  ]
}
```

For canonical A007318, `P[n] = (1+X)^n` from origin 0, this gives
`Q[n] = sum_k binom(n,k) X^k/k!` and certifies one-dimensional complete
kernels spanned by

```text
(1 + n) Q[n+1] = (1 + n + X) Q[n+0] + (X) D^1(Q[n+0])                 n >= 0
(2 + n) Q[n+2] = (-1 - n) Q[n+0] + (3 + 2n + X) Q[n+1]                n >= 0
```

The second is `(n+1)Q[n+1] = (2n+1+X)Q[n] - nQ[n-1]` for `n >= 1` in the
original forward-index convention. Formulas name the rescaled rows `Q`.
Each result adds `rescaling_bound`: the rescaling, source order `r`, the
support maxima `U` (index degree), `A` (variable degree) and `J` (derivative
order) over all columns including the leader, the exponent
`H = U + m(A+J) + 1` (also reported as `h`), the rescaled initial rows
`Q[domain_start + j]` for `j < target_lag` (here `Q[0] = 1`, respectively
`Q[0] = 1, Q[1] = 1 + X`), and a completeness statement.

Why `r H` residuals suffice: multiply a residual by `X^J` and pull it back by
`T_m^-1`. With `theta = X D`, a term `n^u X^a D^j S^i` becomes
`n^u X^s theta^(j falling) (prod_(h=1..s) (theta+h))^m S^i` with
`s = a + J - j >= 0`, whose derivative order is at most `m(A+J)`. As for the
untransformed bound, `chi^(u+d+1)` annihilates `n^u X^v D^d P[n+i]`, so
`chi^H` annihilates the pulled-back residual; this monic recurrence has order
`r H`. Multiplication by `X^J` and `T_m^-1` are injective, so the first `r H`
zero residuals from `domain_start` imply that all later residuals vanish. The
returned kernel is therefore the complete space of all-index identities for
`Q` in the requested support, conditional on the supplied source. This is a
sufficient uniform count; sharper counts would need separate proofs.

Validated hypotheses: `m >= 1` (and at most `limits.max_degree`), a
constant-index monic `source` or `source_recurrence`, and `domain_start` not
before the source origin. Rows-only requests, `indexed_source` and
`automatic_variable_degree` shapes are rejected with this field. Optional
consistency `rows` remain rows of the source `P`. Row generation budgets
include the target-lag shift, and a rescaled coefficient above
`max_coefficient_bits` yields an explicit `incomplete_budget` result, never an
absence claim. Verification regenerates the source rows and replays the
rescaling, support, bound and certificates against the expected request.
Rust callers can apply the exact row map and its inverse with
`RecurrenceCoefficientRescaling::{rescale_coefficients, unscale_coefficients}`.

```sh
cargo run -p polytool --features examples --example recurrence_spaces -- rescaled > rescaled-space.json
polytool recurrence verify-spaces < rescaled-space.json
```

### Machine-readable recurrence JSON and row generation

To save a recurrence with enough initial conditions to regenerate the sequence,
use JSON output:

```sh
polytool recurrence --json < polys.txt > recurrence.json
```

The JSON schema stores exact rational coefficients as strings, the recurrence
terms, the LHS denominator if present, and enough initial polynomial rows
to reach the checked recurrence domain.
Generate more rows from the saved recurrence with:

```sh
polytool recurrence generate --recurrence recurrence.json --count 100 > rows-100.txt
```

Use `--additional-count n` instead of `--count n` to keep all initial rows and append
`n` newly generated rows. By default generation preserves the record's
`first_index`. To relabel it, use:

```sh
polytool recurrence generate --recurrence recurrence.json --first-index 0 --count 100
```

This shifts the rule as well as its labels: it generates exactly the same rows,
with a different starting index. It does not skip rows or evaluate the original
rule at a different starting point. Rust callers can use
`RecurrenceJson::reindexed(first_index)` for the same operation.

The `text`, `json` and `cbor` formats write each row as it is generated, so
memory does not grow with `--count`. `--format json` prints
`{"first_index": ..., "polynomials": [["1", "1/2", ...], ...]}`; `--format cbor`
writes the same document as an exact binary container (schema
`polytool.recurrence-rows.v1`, each row an array of `[numerator, denominator]`
pairs with native big integers), which `polytool convert` turns back into the
identical JSON. See [binary-format.md](binary-format.md).

### Exact seed requirements and normalization

After fitting, the library replays the exact identity at every supplied row with
available predecessors. The initial rows end immediately before the earliest
index from which every later supplied identity holds. The search window can be
larger than this prefix. Rows before a failed identity remain initial rows.

The complete set of nonnegative integer zeros of the left-hand factor is found
exactly, including zeros beyond the supplied data. For a factor depending on t,
a zero at n means that every coefficient of t vanishes there; this is decided
using their gcd as polynomials in n. Every row through the last such zero is
initial. If any required row is missing, the report states this and omits a
defining range. A factor identically zero at every index is reported separately.

JSON adds `presentation`, containing `earliest_valid_index`, `left_hand_zeros`
(exact integer strings), `left_hand_identically_zero`, `start_index` (null when
unavailable), `status`, and `reason`. Status is `ready`,
`insufficient_initial_rows`, or `zero_left_hand_factor`. All indices in this
object use `first_index`, including zeros before the supplied prefix. This is
finite replay evidence, not a proof at unsupplied indices.

LaTeX uses a shared library normalization: clear rational denominators in the
whole identity, divide the integer content of both sides, and make the leading
coefficient of the left factor positive, ordered first by n degree and then by
t degree. Polynomial factors are retained, since their zeros matter. JSON
keeps the fitted `recurrence` and adds `normalized_recurrence`; initial row
coefficients are not rescaled. For example, a fitted scale of -1/2 in
`(n - 1) P_n = (n + 3)(n + t) P_(n-1)` disappears from the LaTeX identity.
Plain-text formulas retain the fitted scaling; no normalized-text option is
provided. Scalar factors are printed without parentheses. Text and LaTeX
omit the left-hand zero line/comment when its set is empty; nonempty sets
are unquoted integer lists. JSON always carries `left_hand_zeros`.
The same checked seeds are used by every seed-stating export, including
CLI Python and the MCP Python/Mathematica/Sage exports, and by the
Mathematica/PARI programs from `recurrence generate`.
The library entry points are `Recurrence::presentation_for_rows`,
`Recurrence::left_hand_nonnegative_integer_zeros`,
`Recurrence::normalized_presentation`, and
`RecurrenceJson::with_checked_presentation`.

### Lean definitions and semantic read-back

```sh
polytool recurrence --first-index 0 --format lean --lean-name Rows < polys.txt
polytool recurrence --json --lean-name Rows --lean-theorems < polys.txt
```

Lean output defines `Rows : ℕ → ℝ[X]`. The first input row has the label
given by `--first-index` (Lean default 0). Every row skipped by
`--skip-prefix` appears as a numeric case before the fitted seeds. The
first recursive index B follows the last seed. For a positive first index,
a final `| _ => 1` defines the polynomial at earlier naturals. Coefficients are shifted in every occurrence of the
index, division by a left-hand factor `f(n)` happens on reals inside `C (...)`,
and all subtractions in coefficients occur after casting the index to ℝ.
Integers appear as polynomial numerals; rational and index-dependent scalars
use `C`. Unit coefficients and division by 1 are omitted; negative terms use
subtraction. For example, rows print as `1 + 8 * X + 3 * X ^ 2` and coefficients
as `C (4 + 2 * (n : ℝ))`. References are `Rows n` for offset zero, or
`Rows (n + j)` with literal `0 < j < B`; derivatives use `(Rows n).derivative`
or `(Rows (n + j)).derivative`. Alternating signs use
`C ((-1 : ℝ) ^ (n + B))`. Forcing terms are additional summands.

A left-hand factor that depends on t is split as `f(n) q(n, t)`, where `f` is
the gcd of its t-coefficients in `Q[n]`. The scalar `f` is divided inside `C` as
before, and the recursive case is the quotient `(...) / (q)` of the whole sum in
`ℝ[X]`; `q` is monic when it is free of n. For the rule
`(n + 3)(1 + t) P_n = ...` found for A100754 the case is
`| n + 3 => (...) / (1 + X)`. Mathlib's `/` on `ℝ[X]` is Euclidean division, so
the definition satisfies the recurrence at an index only where `q` divides the
sum. The exporter checks this on the supplied rows and the examples, and a
comment in the output says so; a proof has to establish it for all n, for
example through `EuclideanDomain.mul_div_cancel'`.

To avoid the quotient, restrict the search to left-hand factors free of t with
`--max-denominator-variable-degree 0`. Another rule may then fit, often with
derivatives. For A100754 the option gives a rule with left-hand factor `n + 3`
and the terms `P_{n-1}`, `P_{n-1}'`, `P_{n-2}` and `P_{n-2}'`.

Each explicit base case and the next two rows have expanded examples. Base proofs are `rfl`; the two recursive
examples use `sorry`. The definition needs Mathlib in the importing file;
the output encloses `def` in a `noncomputable section` and includes
`open Polynomial`. Names must be simple ASCII identifiers of at most 60
characters. Lean keywords/reserved words and names that collide with the
binder or open polynomial API are rejected with an explanation (for example
`have`, `Type`, `n`, `derivative`, `coeff`, `Polynomial`, `Nat`, `Real`).
Namespace paths and quoted identifiers are outside this output subset.
Lines are at most 100 columns, with two-space case/proof indentation.
Long parenthesized factors break at internal `+`, `-` or `/` operators with
a deeper continuation indent. The exact Lean read-back check also checks
these multiline factors before output.
Continuation lines are indented four spaces relative to the `|` (six total),
and break before a top-level plus/minus, or between summand factors. Atoms
such as `(n : ℝ)` remain on one line. A coefficient group too long to remain
an atom is distributed over its monomials; an indivisible atom exceeding the
line limit gives a refusal reason.

Before output is returned, an independent parser reads the actual printed
text and evaluates every supplied row and every example using exact rational
arithmetic. It respects Lean's zero-valued real division by zero, truncated
natural subtraction and floored natural division. A polynomial quotient must
have a nonzero divisor and remainder zero. Wrong rows, examples, missing cases, unsupported
syntax or any unparsed suffix cause refusal. Recursive references such as
`Rows (n + 1 - 1)` are rejected even if their values agree on the supplied rows. This finite semantic check does
not replace Lean elaboration or prove the recurrence for all indices.

JSON includes `lean` on success and `lean_reason` on refusal only when
`--lean-name NAME` is supplied. Without this option neither field is present,
including in representation menus. `--format lean` requests a definition
directly and uses the name `P` when `--lean-name` is omitted. Lean format
prints no definition and exits 2 with a reason on refusal, including a left-hand factor
that vanishes identically in t at or beyond B, missing seeds and read-back disagreement.
JSON still returns the fitted record and its other presentations. Representation
menus use names `NAME_0`, `NAME_1`, ... . Each renderable candidate is printed;
an unsupported candidate gets a Lean comment giving its reason instead. The
Lean menu exits 2 only when no candidate can be rendered. A renderable menu
that exhausted its search budget exits 0 with an incomplete-menu comment;
other menu formats retain the existing budget-exhaustion exit 3. In Rust, pass
a `LeanRecurrenceExport` to `RecurrenceJson::with_indexed_lean` for the
original rows, labels and optional theorem statements. `to_lean` and
`with_lean` render retained rows from zero. `verify_lean_recurrence_output`
checks either format.

With `--lean-theorems`, the exporter checks the entire input and appends
Lean theorem statements with `sorry` proofs. The switch selects Lean output
by default. Use `--json --lean-name NAME --lean-theorems` to attach the
statements to the JSON record. The JSON field
`real_rooted_from_index` is the index N following the last nonsplit row,
or the first input index if every row splits. Zero and constant polynomials
split. The `NAME_splits` statement includes `(h : N ≤ n)` when N exceeds
the first index. If every input row is nonzero, `NAME_ne_zero` is
unconditional. If zeros occur only before N, it has the same lower bound.
A zero at or after N suppresses that statement. These thresholds describe
the supplied rows. The theorems about the infinite sequence still need proofs.

### LaTeX presentation

```sh
polytool recurrence --first-index 0 --format latex < polys.txt
```

The output contains one formula per line, with subscripts, exact fractions,
grouped coefficients and derivative notation. For example:

```latex
% Candidate fitted to finite rows; validity for all n is unproved.
$P_{0} = 1$
$P_{n} = (1 + t) P_{n-1} \quad (n \geq 1)$
```

A recurrence with index-dependent coefficients looks like this (seeds
`1` and `1 + t`):

```latex
$P_{0} = 1$
$P_{1} = 1 + t$
$(n + 2) P_{n} = (2n + 1)(1 + t) P_{n-1} - (n - 1)(1 - t)^{2} P_{n-2} \quad (n \geq 2)$
```

All supplied seed rows in the exported record are printed. The starting index
is immediately after them, including any extra seeds needed before the
recurrence can generate rows. `--first-index` and `--skip-prefix` use the same
conventions as JSON and Python export. The LaTeX comment records the finite-fit
status; the displayed continuation is a candidate recurrence for the input
sequence.

Every coefficient is factored exactly over $\mathbb{Q}$ in `n` and `t`
(`BivarPoly::irreducible_factorization`): polynomials in one variable and
polynomials monic in `n` go straight to the exact factorization routines, any
other coefficient is first sheared by `t = v + c n` (with `c` chosen so the top
homogeneous part is nonzero at `(1, c)`), which makes it monic up to a constant.
The factors are mapped back, written as primitive integer polynomials whose first
displayed term (ascending powers of `t`, then descending powers of `n`) is
positive, repeated factors carry exponents, and the rational constant and overall
sign are written in front.  The product is multiplied out and compared with the
coefficient before it is printed.  If the factorization budget (recombination
subsets) is exhausted, that coefficient stays expanded and a `%` comment line
names it; an unfinished factorization is never presented as complete.

`--json` includes the same text in the optional `latex` field, together with
`latex_checked: true`. Before printing either factored or expanded definitions,
the emitted LaTeX is parsed back and checked symbolically against the normalized
recurrence, initial row labels and coefficients, and starting index. A mismatch
returns an error. If the leader is identically zero, normalization is unavailable:
the original algebraic relation is checked, preserving its explicit reason and
absence of a defining range. The reader accepts only the writer's subset, including powers,
rational constants, derivatives, alternating signs and inhomogeneous terms. Generation
uses the exact recurrence data and ignores presentation fields. Older
records without it remain accepted. With `--theorem-matches`, the field is in
the nested `recurrence_json`; theorem notes go to stderr in LaTeX mode.

`--representations --format latex` prints each definition with a numbered LaTeX
comment. Representation JSON retains its bare formula in `latex` and includes
the complete definition in `recurrence_json.latex`.

Rust callers can use `Recurrence::to_latex()` for a bare expanded formula,
`Recurrence::to_latex_factored()` for the factored one, or
`RecurrenceJson::to_latex()` (factored) and `RecurrenceJson::to_latex_expanded()`
for the complete presentation. The latter checks
seed availability, index overflow and the symbolic read-back.
`verify_latex_recurrence_output(text, record)` exposes the same check. `RecurrenceJson::with_latex()` refreshes
the optional stored presentation; `reindexed()` refreshes it when present.

### B-files from a recurrence

`recurrence generate --format bfile` writes the generated rows as an OEIS b-file
(`index value` lines, coefficients in ascending powers within each row, so a
triangle is read by rows).  Every coefficient must be an integer.

```sh
polytool recurrence generate --recurrence recurrence.json --format bfile \
  --first-term-index 1 --max-terms 1000 > b008292.txt
```

- `--first-term-index K` is the index of the first term (the OEIS offset; default 0).
- `--max-terms N` caps the number of terms and never splits a row: by default
  the output is the longest prefix of whole rows with at most `N` terms, and the
  command fails if even the first row is longer.  `--nearest-row` instead picks
  the whole row nearest to `N` terms, which may exceed it (a tie goes to the
  shorter prefix).  Without `--count` or `--additional-count`, rows are generated until
  the cap is reached.
- `--descending` writes each row from its highest coefficient down to its
  constant term.
- `--trim-zeros none|low|high|both` drops zero coefficients at the constant
  (low) end, the leading (high) end or both ends of each stored row, before
  `--descending` is applied.  The default keeps every coefficient, as
  `oeis generate --format bfile` does.

- `--from-index K` starts at the row with absolute index `K` of the record
  (default its first index); `--regular-triangle` reads the rows as a regular
  triangle (see below).

For a catalog entry, `polytool oeis generate A008292 --count 12 --format bfile
--max-terms N` writes the same lines with the catalog's own offset; both
commands use the library function `oeis::flatten_rows_to_bfile`.

### OEIS text from a recurrence

The formats `oeis-example`, `oeis-formula`, `mathematica`, `pari` and
`oeis-json` write fields for an OEIS submission from the rows of the record:

- `oeis-example`: the `%e` block `Triangle begins:`, one line per row with the
  row number on the left and right-aligned columns;
- `oeis-formula`: the `%F` sentence, the recurrence in plain ASCII with its
  initial rows, e.g. `The row polynomials satisfy P(n,x) = (2+x)*P(n-1,x) +
  (1+x)*P(n-2,x) for n >= 2, with P(0,x) = 1, P(1,x) = 1 + x.` (derivatives as
  `d/dx P(n-1,x)`, a left-hand factor as `(n+1)*P(n,x) = ...`);
- `mathematica`: a `%t` program, a memoized `P[n_, x_] := P[n, x] =
  Expand[...]` (a left-hand factor is divided out with `Together`) and
  `Table[CoefficientList[P[n, x], x], {n, o, N}] // Flatten`;
- `pari`: a `%o` PARI/GP program listing the same rows with `T(N)`;
- `oeis-json`: all four (schema `polytool.oeis-text.v1`).

The rows from `--from-index` on are read as OEIS rows: `--first-term-index` is the OEIS
row number of the first row (default: the first row keeps its own index),
`--descending` lists each row in descending powers, `--trim-zeros` drops zeros
at the ends of each ascending row, and `--regular-triangle` gives row `i`
(counted from the first) exactly `L0 + i` entries, padding a shorter row with
zeros at its high end and stopping before a row that is longer.  The index
`n` of the formula and programs is the OEIS row number (the recurrence is
shifted to it); `--count N` sets the number of rows shown (default 10).

```sh
# A156919: the reversed rows from n = 1 on, offset 0.
polytool recurrence generate --recurrence rec.json --format oeis-formula \
  --from-index 1 --first-term-index 0 --descending --regular-triangle
```

The web interface exports this compact JSON record and links back to these
generation instructions instead of emitting a large standalone Python program.

Use Python output when a sequence extension script is more convenient than JSON:

```sh
polytool recurrence --format python < polys.txt > recurrence.py
```

The generated Python uses exact `fractions.Fraction` arithmetic and dense
coefficient lists in ascending powers of `t`.

## Degree laws and leading coefficients

`polytool recurrence degree --recurrence recurrence.json [--json]` decides the
degree law `deg P_n = D(n)` and the sign of the leading coefficient of every
row, for all `n`, exactly (library: `certify_leading_coefficient`, see
[Library usage](library.md#degree-laws-and-leading-coefficients-of-recurrence-rows)).
`D(n)` is periodic by residue class (affine, half growth, Veronese sections,
two-step products); it is read off exactly computed rows (`--count N`, default
36; `--max-period P`, default 6) and proved for every later index by one of
the RealRooted routes `cone`, `recurrence`, `subseq`, `twoStep`, `cancel` or
`coefficients`.  The text output lists the conclusion, every hypothesis with
its status, the attempts of a family that is not proved, and the RealRooted
declarations; `--json` emits `polytool.recurrence-leading-coefficient.v1`, and
`polytool recurrence degree --verify < certificate.json` replays it.  Exit
status 0 proved (or a valid replay), 1 not proved (a failed route is not a
disproof), 2 invalid input or replay.

```sh
polytool recurrence --json < rows.txt | polytool recurrence degree --recurrence - --json > degree.json
polytool recurrence degree --verify < degree.json
```

## General proof discovery

`polytool recurrence prove --explain` reads a recurrence record and prints
the proof selected by the library summary. It gives the first covered
index, the normal form, the hypotheses with their exact checks and the
reference. For a fitted record it also shows the reported numbers of
fitted and held-out rows. For example, try an auxiliary sequence and
a residue bound on a tail.

```sh
polytool oeis info A130749 --json | jq .recurrence_data | polytool recurrence prove --explain
polytool oeis info A108263 --json | jq .recurrence_data | polytool recurrence prove --explain
```

In the first case the parameters are $A=2+x$, $B=1$ and $c=1$.
In the second the theorem starts at index two because the first row
vanishes. It gives simple negative roots after removing one factor of $x$.

On failure, `--explain` shows the available diagnostics, including a
failing row when the refutation supplies one. Omit the flag for the
full list of attempts. Use `--json` separately to save a report and
`--verify` to replay it. Both flags are incompatible with `--explain`.
The text option leaves the discovery exit status unchanged.

The [auxiliary interlacing route](auxiliary-interlacing.md) runs during
`recurrence prove`. For A130749 it reconstructs a quadratic generating
function. A142706 and A111595 illustrate recovery of a primitive and a
Hermite square. Other examples include a perturbed even binomial section
(A108558), a corrected Legendre family (A080721) and two Eulerian
gamma substitutions (A225678 and A291977). The report records the
recovered parameters and the conclusions valid for that family.
Replay uses `recurrence prove --verify` on the JSON report.

For A046741 the report includes an edge mask and the two vertices
retained at each step. The [matching proof](matching-system.md)
explains why four consecutive zero residuals suffice. For A119307 and
A176331 a [gamma expansion](gamma-identity.md) and a
[signed binomial sum](signed-binomial.md) give different root arguments
from the same type of generating function.

For A157012 the report identifies [two coupled recurrences](signed-residues.md)
and gives the rational witness $u=7/8$ for the bound on signed residues.
For A390725 the `jensen_product` hypothesis shows how a coefficient identity
proved by two generators leads to [strict interlacing after division by
$x$](jensen-products.md).

For fourth-order row relations, `hypergeometric_row` tests the fitted
operator directly under the recurrence. The `structured_row_ratio`
hypothesis recognizes [coefficientwise Jacobi products](jacobi-products.md)
and fixed multipliers. This branch proves simple negative roots and
strict interlacing. See A202750 for fourth powers of binomial coefficients
and A370232 for a lag-two example.

For higher binomial powers the checker recovers the exponent directly
from the differential operator. The following example searches for the
recurrence of $\sum_k\binom nk^5 x^k$ and replays its proof.

```sh
python3 - <<'PYTHON' > rows.txt
from math import comb
for n in range(32):
    print(*(comb(n, k)**5 for k in range(n + 1)))
PYTHON
polytool recurrence find --first-index 0 --max-recurrence-length 1 \
    --max-variable-degree 5 --max-index-degree 4 --max-derivative-order 4 \
    --max-denominator-index-degree 4 --max-denominator-variable-degree 0 \
    --fit-extra-rows 16 --json < rows.txt > rule.json
polytool recurrence prove --json < rule.json > proof.json
polytool recurrence prove --verify < proof.json
```

Search is adaptive by default within the specified bounds.
If a candidate fits an initial segment and fails on later rows,
increasing `--fit-extra-rows` can resolve an underdetermined fit.
In this example 27 rows determine a candidate and five are held out.
The [symbolic identity](jacobi-products.md#recovering-higher-binomial-powers-from-the-operator)
then proves the recurrence for the formula in every degree. Its
hypothesis in the proof report is `binomial_power_identity`.

### Two weights on binomial cubes

The rows of A173882 have coefficients $C_n/(C_k C_{n-k})$, with
$C_0=1$ and $C_j=(j-1)!j!(j+1)!/2$ for $j>0$. Try fitting them
without supplying the coefficient formula to the finder.

```sh
polytool oeis generate A173882 --count 32 --format rows > rows.txt
polytool recurrence find --first-index 0 --json --max-recurrence-length 6 \
    --max-variable-degree 3 --max-index-degree 2 --max-derivative-order 1 \
    --max-denominator-index-degree 2 --max-denominator-variable-degree 0 \
    --fit-extra-rows 5 < rows.txt > rule.json
polytool recurrence prove --explain < rule.json
polytool recurrence prove --json < rule.json > proof.json
polytool recurrence prove --verify < proof.json
```

The adaptive search fits 20 rows and checks the other 12. In the proof,
`binomial_cube_identity` checks the interior coefficients as a polynomial
identity in $n,k$ after clearing denominators. It also checks the two
ends of each row. The `endpoint_convolution` argument proves negative
zeros and weak interlacing. The [same coefficient model](binomial-cube.md)
with a different weight gives A174148. That proof uses diagonal
multipliers and makes no interlacing claim.

### Recovering a second polynomial

Here the rows are generated from two polynomials $P_n,B_n$. Only $P_n$
is passed to the finder. Both start at one, and
$$
\begin{aligned}
 P_n&=(3+nx)P_{n-1}+x(1/2-x)P'_{n-1}-2B_{n-1},\\
 B_n&=2P_{n-1}-B_{n-1}.
\end{aligned}
$$
The second row update involves subtraction, so a positive combination
argument does not apply directly.

```sh
python3 - <<'PYTHON' > coupled.rows
from fractions import Fraction as Q
p, b = [1], [1]
for n in range(1, 33):
    print(*p)
    a = p + [0]
    p = [(3 + Q(k, 2))*a[k] - 2*b[k] + ((n-k+1)*a[k-1] if k else 0)
         for k in range(n)] + [a[n-1]]
    b = [2*x - y for x, y in zip(a, b)] + [0]
PYTHON
polytool recurrence find --first-index 0 --json < coupled.rows > coupled.json
polytool recurrence prove --explain < coupled.json
polytool recurrence prove --json < coupled.json > coupled-proof.json
polytool recurrence prove --verify < coupled-proof.json
```

The adaptive fit uses seven rows and checks the remaining 25. The
resulting scalar rule is
$$
 P_n=(2+nx)P_{n-1}+((n-1)x-1)P_{n-2}
       +x(1/2-x)(P'_{n-1}+P'_{n-2}).
$$
Eliminating $B_{n-1}$ in the displayed system gives exactly this
identity, with $P_0=1$ and $P_1=1+x$. This proves that the fitted
rule generates the intended family. In the reverse direction, the
[proof checker](signed-residues.md) recovers $\lambda=-1$, $h=2$,
$d=c=1$ and $s=1/2$. It verifies $u=3/16$ and $D(u)=-1/16$, proving
simple negative roots and strict interlacing in every degree.

### Recovering several auxiliary polynomials

The [two-polynomial example](auxiliary-systems.md#an-example-with-two-hidden-polynomials)
uses the same commands with 32 visible rows. The lagged derivatives
determine the denominator of a rational generating function. The
checker recovers a matrix and signed weights, verifies the operator
and seeds, and proves strict interlacing by bounding the signed residues.
The report includes the matrix, the weights and the exact inequality test.

### Recovering multipliers from coefficients

Put $g(t)=t^2+3t+1$. The following input has coefficients
$c_{n,k}=\binom nk/\prod_{j=1}^k g(j)$. Neither root of $g$ is rational.

```sh
python3 - <<'PYTHON' > rows.txt
from fractions import Fraction
from math import comb, prod
for n in range(16):
    print(*(Fraction(comb(n,k), prod(j*j+3*j+1 for j in range(1,k+1))) for k in range(n+1)))
PYTHON
polytool recurrence find --first-index 0 --max-recurrence-length 1 \
    --max-variable-degree 2 --max-index-degree 2 --max-derivative-order 2 \
    --max-denominator-index-degree 2 --max-denominator-variable-degree 0 \
    --fit-extra-rows 5 --json < rows.txt > rule.json
polytool recurrence prove --explain < rule.json
polytool recurrence prove --json < rule.json > proof.json
polytool recurrence prove --verify < proof.json
```

The fitted rule, up to an overall sign, is
$$
g(n)P_n=(g(n)+x)P_{n-1}+(n+4)xP'_{n-1}+x^2P''_{n-1}.
$$
The checker recovers $A(t)=t g(t)$ and $B(t)=t$ by
[interpolating at both ends of each row](jacobi-products.md#recovering-two-polynomial-factors).
It proves $A(k)c_{n,k}=B(n+1-k)c_{n,k-1}$ by checking
$$
(g(n)+(n+3)k+k^2)(n-k)+k g(k)=n g(n).
$$
The constant term stays one. This identifies the given formula for
every $n$, and the multiplier argument gives simple negative roots
and strict interlacing. Look for `diagonal_identity` and
`diagonal_multipliers` in the report.

### Proofs through transformations

Lift proofs retain consecutive interlacing when their exact transfer theorem
applies. Fixed global preservers gain `previous_interlaces_next` when a
replayed degree certificate proves nonzero successor image degrees. Positive
fixed multipliers and eligible cross-rank reciprocal-factorial or shifted
binomial factors also retain weak directed interlacing. Cross-rank transfer
requires PF parents, nonzero constant terms and an exact degree alignment.
Scaled reverse-Hermite basis maps retain weak PF interlacing.

The optional JSON `justification.transfer` records Lean theorem names,
degree certificates, an optional scalar constant-coefficient certificate,
and all-index hypotheses. Catalog and structural closure conclusions append
`interlacing` when supported. `recurrence prove --verify` recomputes these
claims and rejects altered metadata. This strengthens conclusions without
changing selected proof routes or real-rootedness verdicts; a finite row
check does not supply a missing hypothesis. No new command or flag is needed.

```sh
polytool oeis info A143395 --json | jq .recurrence_data | polytool recurrence prove --json
polytool recurrence prove --verify --json < proof.json
```

The `matrix_orbit` route automatically realizes stationary scalar rules as
bounded threshold, separated-characteristic or companion state systems. It
checks the scalar identity, every prescribed seed, the ordered nonnegative
interlacing start vector, nonnegative projection weights, all quantified
affine Brändén pencils and all-index nonvanishing. A successful attempt adds
`certificate.matrix_orbit` and concludes nonzero real-rootedness only.
Consecutive interlacing and simplicity are not inferred. An earlier direct
proof covering the same conclusion retains its output.

`matrix-orbit` also accepts an optional supplied state system:

```sh
polytool matrix-orbit --input request.json > certificate.json
polytool matrix-orbit --verify --input certificate.json
```

The JSON request contains `recurrence` (a `polytool.recurrence.v1` record) and
optional `state_system` with `matrix`, `start_vector`, `projection`.
Matrix entries and vector entries are ascending rational-string coefficient
lists; projection entries are constant rational strings. The report schema
is `polytool.matrix-orbit.v1`; exits are 0 for a proof or verified replay,
1 for not proved (no admissible realization in the fixed search menu), and 2
for invalid input or replay failure.
See [matrix-orbit algorithms and limits](matrix-orbits.md).

For example, this supplied one-state system proves `P_n=(1+x)^n`:

```json
{
  "recurrence": {
    "schema": "polytool.recurrence.v1",
    "first_index": 0,
    "initial_polynomials": [["1"]],
    "recurrence": {
      "terms": [{"offset": 1, "deriv_order": 0, "sign": "none",
                 "coeff": {"coeffs": [["1", "1"]]}}]
    }
  },
  "state_system": {
    "matrix": [[["1", "1"]]],
    "start_vector": [["1"]],
    "projection": ["1"]
  }
}
```

`polytool recurrence prove --recurrence recurrence.json --json` checks the
general theorem families (the parent cascade, including the iterated-preserver
and hypergeometric-row criteria) and the RealRooted row routes fixed-delay
window (`variable_delay`) and residue classes (`residue_class_subsequences`)
where the rule has their form, then the tail after rows that are zero or not
real-rooted, certified alternative representations
(`--max-representation-candidates N`, 0 disables them) and catalog lifts to a
family of the bundled OEIS catalog (`--max-lift-candidates N`, default 6, 0
disables them; a lift resting only on a catalog flag gives the status
`conditional_on_attestation`, exit status 1) and, last, the criteria in exact
affine coordinates `x = a u + b` derived from the rule
(`--max-affine-coordinates N`, default 8, 0 disables them; the proof is mapped
back with root region `a R + b`), and emits a replayable
report with exact hypotheses, conclusions and unresolved obligations. A
residue-class proof may leave whole residue classes of zero rows: the report
then omits `real_rooted_from_index` and names them in
`real_rooted_outside_zero_residue_classes`. Use
`--candidate N` for a menu and
`polytool recurrence prove --verify --json < proof.json` to replay. See
[General recurrence proof discovery](proof-discovery.md) for the supported
rules, evidence boundaries, product certificates and Lean correspondence.

A failed hypothesis may include information about other properties.
For example, the following command exits with status 1. The
`lag_coefficient_nonnegative` evidence in the lag-two Euler attempt
reports [strict gamma positivity](negative-euler-gamma.md) for all rows
of A157154. The real-rootedness status stays `not_proved`.

```sh
polytool oeis info A157154 --json | jq .recurrence_data | polytool recurrence prove --json
```

For A157153 the same hypothesis reports
[strict ultra-log-concavity](negative-euler-edge.md#ratios-on-the-coefficient-lattice).
The check also recognizes [parameters that force nonreal zeros](negative-euler-threshold.md)
when the exact recurrence and initial rows match.

The index-section lift (theorem `index_section_lift`) is recorded only when the
rows, possibly reversed, are every `p`-th row (`p <= 5`) of a
constant-coefficient parent found by factoring; its `index_section` certificate
holds the period, the transform, the parent record and the parent's proof.

The factor gauge (theorem `factor_gauge`) is recorded only when every lag-`j`
multiplier is `kappa_j(n) q(x)^j` for one fixed `q` and the residual shape is
decided; its `factor_gauge` certificate holds `q`, the scalar multipliers, the
common factor, the residual window and its coefficient polynomials (and the
dominant root that proves the rows nonzero, when used).

The `recurrence prove` and `recurrence theorems` JSON field `trivially_real_rooted_if_rule_holds`
classifies the product proof conditional on the supplied rule holding at all
indices, including when the rule was fitted. The existing
`trivially_real_rooted` remains false in discovery reports and is omitted from
theorem reports for fitted records.

`recurrence theorems` also classifies product rules with zero initial rows,
using proof discovery's exact tail and residue-class logic. Alongside the flag,
`real_rooted_from_index` gives the start of nonzero real-rooted rows, or
`real_rooted_outside_zero_residue_classes` gives `from_index` and
`zero_residue_classes: {period, residues}`. These are conditional on the rule
holding. Text reports print the same range. All-zero families and non-real-rooted
nonzero seeds do not receive a positive product classification. The exit status
still depends on the existing conditional theorem matches. The library helper
`classify_product_recurrence` returns the corresponding proved conclusion;
`is_trivially_real_rooted` includes these zero-seed cases.

When the conditional classification differs from the established flag, the
text report also prints the classification conditional on the rule holding.

The final `closure_lifts` stage computes structural preimages (coefficient
weight removal, row factors, gamma expansion, and fixed differential/Euler
preservers) and proves their parents through the registry, with closure depth
two and no parent catalog lookup or attestations. `--max-lift-candidates 0`
also disables this stage. Text output lists the identity, parent certificate,
closure theorem and nonzero-row certificate; `--verify` replays the chain.


### Terminating three-over-two row proofs

`recurrence prove` also recognizes the terminating 3F2 coefficient ratio in
`hypergeometric_row`, after the existing multiplier matcher. For the normalized
row `U`, it checks the identity

```text
U[j] / U[j-1] = s (j-M-1)(j+B1-1)(j+B2-1) / (j(j+a1-1)(j+a2-1)),
B1 = b1 + floor(M/2), B2 = b2 + floor((M-1)/2).
```

The scale `s` is a nonzero rational constant and `M` is an integer affine
function of the absolute row index. The unordered upper pair is compared
symbolically on both index parities; the two factors can exchange roles.
The route's existing affine factorization, valuation normalization and degree
reversal are used. Exact all-index annihilator, support and nonzero boundary
coefficient proofs remain required; a fit alone does not prove the identity.

All four parameters must be positive, with `a1<=b1`, `a2-1<=b1`, `a1<=b2`,
`a2<=b2`. The normalized polynomial is `U[0] threeFTwo(...,M)(s*x)`, so its
nonzero roots are **positive for `s>0` and negative for `s<0`**. Reversal keeps
that sign. An original monomial factor can add zeros at zero. Consecutive
interlacing is reported when `M` increases by one and the monomial exponent is
constant. Strict parameters imply strict interlacing only without the common
monomial factor; simplicity is reported only when that factor and the exact
earlier rows also allow it. Weak boundary parameters imply neither simplicity
nor strict interlacing.

The existing JSON schema and keys retain their order. New 3F2 outcomes add
`certificate.hypergeometric_row`, with `lower_parameters`, `upper_parameters`,
`termination`, `scale`, `reversed`, `valuation`, `degree`, `structure_start` and
`strict_parameters`. Rational and integer entries are strings; affine pairs
are `[constant,slope]`. `reference` cites arXiv:2208.03539v2, (8.1), (8.9),
Theorem 8.4 and the weak closure. `lean_declarations` names
`RealRooted.Hypergeometric.threeFTwo_splits`, `threeFTwo_interlaces`,
`threeFTwo_interlaces_and_isCoprime` and `isRoot_threeFTwo_pos` in that namespace.
`recurrence prove --verify --json` replays these outcomes; Lean replay remains
`not_attempted`. Existing multiplier proofs keep their previous reports. Invalid certificate-tag
diagnostics include the new `hypergeometric_row` tag.

For example:

```sh
polytool oeis info A087727 --json | jq .recurrence_data | polytool recurrence prove --json
polytool oeis info A318107 --json | jq .recurrence_data | polytool recurrence prove --json
```

### Shared and independent parity products

`recurrence prove` also checks `parity_product` for stationary rules
`P_(n+3)=a(x)P_(n+2)+b(x)P_(n+1)+c(x)P_n` of order three. It requires
`c=mu^3`, `b=-a*mu`, `beta=a-mu` in `Q[x]`, equivalently characteristic
polynomial `(z-mu)(z^2-beta*z+mu^2)`. For `a!=0`, `mu=-b/a` must be a
polynomial and its cube is checked exactly; otherwise `b=0` and the unique
rational polynomial cube root is used. Constant row scaling is divided out;
the existing degree-law reversal and affine-coordinate searches can also
reach the route. No special sequence names are used.

For each monic divisor `t0` of `gcd(P0,P1)`, set `s0=P0/t0`, `s1=P1/t0`,
require polynomial `t1=P2/s1`, and check
`s1*t1-(beta*s1-mu^2*s0)*t0=mu*(s1*t0-s0*t1)`. The entire divisor lattice
must have at most 4096 elements; nonzero rational scalar allocations only
rescale the factor families inversely. Both derived recurrences
`f_(m+2)=beta*f_(m+1)-mu^2*f_m` must be proved by the existing nonrecursive
residue-class theorem menu, at proof depth one. Each factor starts at zero.
The search examines the last three seeds and up to `--max-start-delay`
later windows; every preceding row is checked exactly.

A successful attempt that adds a conclusion beyond earlier direct proofs is
recorded with `certificate.parity_product` containing ascending
rational-string coefficient lists `mu`, `beta`, `initial_common_divisor`,
`exceptional_rows`, `divisors_examined`, `divisor_lattice_size`, the two
`factor_proofs`, `maximum_start_delay` and `proof_depth`. Existing fields and
their order are unchanged. `recurrence prove --verify` replays the identities
and both selected factor proofs. Text output prints the factor proof chain.
Unknown-certificate diagnostics now include `parity_product`.

Every row is nonzero and real-rooted when proved. Weak consecutive
interlacing is claimed only when both factors certify consecutive interlacing;
the first claimed index is computed from both factor starts. No strictness
or simplicity is inferred, because consecutive product rows share a factor.
Related Lean declarations are `RealRooted.eq_parityProduct_of_thirdOrderRecurrence`,
`RealRooted.splits_of_parityProduct` and, when applicable,
`RealRooted.interlaces_of_parityProduct`. Lean replay remains `not_attempted`.

When the Casoratian start condition fails, the same route tries independent
products for the two parity sections. For each section `C_m`, enumerate monic
divisors `u0 | C0`, `u1 | C1`, with at most 4096 divisor pairs. The left
factor seeds are `u0`, `t*u1`, and the right factor seeds are `C0/u0`,
`C1/(t*u1)`. The nonzero rational scalar `t` is solved exactly: every
coefficient of `x` in the third-seed product identity must vanish. This is
a common polynomial equation of degree at most two in `t`, not a finite
scalar sampling menu. Each section can move its start by at most the
requested start-delay bound; preceding rows are checked separately.

All four factors satisfy `f_(m+2)=beta*f_(m+1)-mu^2*f_m`. They use the existing
residue-class theorem menu, including `liu_wang_three_term`, and the existing
index-section lift when needed for polynomial marker substitutions. Neither
parent menu recurses into parity products. The parity-product proof depth
remains one. Here `beta` and `mu` are polynomials in `x`, constant in the
row index; scalar `mu` and constant `beta` with polynomial seeds are included.
Fully scalar rules with scalar seeds are left to the existing routes.

Both stride-two sections and products of these factors have characteristic
polynomial
`z^3-(beta^2-mu^2)*z^2+mu^2*(beta^2-mu^2)*z-mu^6`.
Cayley--Hamilton for the stride-two companion and the symmetric-square
companion, together with three exact seed products, proves the identities
for every index, including repeated characteristic roots.

`certificate.parity_product.independent_sections` is an optional additive
field, omitted for shared-factor proofs. It contains two certificates in
even/odd order, each with `subsequence` (the existing all-index index-section
certificate), `skipped_rows`, three `seed_products`, two monic
`initial_divisors`, `initial_scalar_ratio`, two `divisor_lattice_sizes`,
`allocations_examined`, and `product_characteristic_polynomial`.
The existing `factor_proofs` list then contains four reports in order
even-left, even-right, odd-left, odd-right; `initial_common_divisor` is empty.

### Product representations by residue class

`recurrence prove` tries `product_representation` last, after every other
stage. It applies to rules without derivatives with at least two terms whose
rows are products, possibly with multipliers that depend on the parity of `n`.
Exact rows (20 after the seeds) propose ratio relations
`D_r(n,x) P_n = N_r(n,x) P_(n-1)` on the classes `r = n mod m`, `m <= 2`,
from a start within `--max-start-delay` of the earliest one. The report then
decides for every index: the left-hand factor and every `D_r` are nonzero on
their range, the first rows satisfy the relations, one identity in `Q[n,x]` per
class shows that the rule propagates them, and one per class gives the product
rule `B_r(n) P_n = A_r(n,x) P_(n-k)`, `k <= 2`, `deg A_r <= 2`. The product
theorem (`product_recurrence`) proves the product family or each of its two
classes. The fitted rows are only a proposal; see
[proof discovery](proof-discovery.md#product-representations).

`certificate.product_representation` holds `modulus`, `lag`, `ratio_start`,
one entry per class with `ratio_numerator`, `ratio_denominator` and
`multiplier` (lists of `x`-coefficients, each an ascending list of rational
strings in `n`) and `scalar`, the `product_proofs` and `maximum_start_delay`.
`recurrence prove --verify` decides every identity again and replays the
product reports; text output prints them. Only nonzero real-rooted rows are
claimed. Related Lean: `RealRooted.productSequence_splits`.
The existing lattice and examination counts are sums across the two sections.
All pre-existing field positions are unchanged. Replay checks each section,
every scalar allocation, the characteristic identities and all factor proofs.

Independent products prove nonzero real-rootedness, with the requested root
region when certified. They make no claim about consecutive interlacing or
simplicity: no factor is assumed to be shared across the parity boundary.
The shared-factor path retains its previous interlacing conditions and output.
Low-level negative parity reports with zero seeds also replay independently
of the start-delay budget: the intrinsic Casoratian failure is checked before
skipping a zero seed window.

```sh
polytool oeis info A158909 --json | jq .recurrence_data | polytool recurrence prove --json
polytool oeis info A156308 --json | jq .recurrence_data | polytool recurrence prove --json
polytool recurrence prove --verify --json < proof.json
```

The library also exposes `certify_constant_coefficient_index_subsequence`:
for a stationary order-`r` source with `K` prescribed seeds, it constructs
`Q_m=P_(first_index+K-r+residue+stride*m)` with characteristic polynomial
`prod_i(z-alpha_i^stride)`. It reuses exact Newton sums and the
Cayley--Hamilton identity for the companion matrix power, supports strides
1 through 16 and order at most 24, and carries the source, anchor, section
recurrence, characteristic polynomial and replay method in
`ConstantCoefficientIndexSubsequenceCertificate`. This operation does not
prove real-rootedness or minimality and does not add a CLI command. Index-
dependent or differential parity decoupling requires additional identities.
