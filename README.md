# polytool

Dense univariate polynomial toolkit for combinatorial research. Provides
real-rootedness testing by adaptive subresultant integer root counting,
Bézout-matrix interlacing checks, exact Hurwitz stability, log-concavity,
gamma-positivity, resultants, Ehrhart/h\*-vector conversion, recurrence search
for polynomial sequences, finite Athanasiadis--Wagner interlacing matrices,
and standard sequences — all with exact arithmetic.

## Features

- Exact real-rootedness testing by adaptive subresultant integer root
  counting (the engine is the standalone `exact-real-roots` crate),
  Bézout-matrix and Sturm-chain interlacing tests, and exact Hurwitz stability.
- Unimodality, log-concavity, ultra-log-concavity, palindromicity and
  gamma-positivity (with the gamma expansion), Bernstein-basis expansion,
  resultants and discriminants.
- Ehrhart/h\*-vector conversion, h\*-inequalities, cyclic and bicyclic sieving
  checks, Stapledon decomposition.
- Exact labelled-block exponential rows with sparse extraction and in-process root checks.
- Recurrence search for polynomial sequences (with certified complete spaces,
  coordinate transformations and implicit differential relations), renewal
  recognition, and a bundled catalog of recurrence-backed OEIS families.
- [Automatic real-rootedness proofs](#proving-real-rootedness) for recurrences,
  with exact hypothesis checks and replayable certificates.
- Planar-network certificates: TNN triangles, strip digraphs and Pólya
  frequency rows.
- Finite Athanasiadis--Wagner interlacing matrices, standard sequences
  (Eulerian, Narayana, Chebyshev, Hermite, ...), and enumeration of real-rooted
  integer polynomials with a prescribed leading prefix.
- A curated family overview with public proof links, exact generators and OEIS
  draft exports; see [the family guide](doc/cli-families.md).
- A command-line tool, an MCP server and a browser (WebAssembly) wrapper, all
  over the same exact-arithmetic library.

## Installation

The library, CLI and adapters share one Cargo workspace and lockfile.
The command-line program is the package `crates/polytool-cli` (binary
`polytool`). From the repository root, build it with

```sh
cargo build --locked --release -p polytool-cli
```

The CLI binary is then at `target/release/polytool`. Run that binary directly,
or install it on your Cargo binary path:

```sh
cargo install --locked --path crates/polytool-cli
```

Use `polytool --version` (or `polytool -V`) for a single deterministic line:

```text
polytool 0.10.0 (git 0123456789ab)
```

The version comes from the CLI's manifest and the lowercase 12-hex-digit Git
commit is captured at build time from the last commit affecting the Polytool
subtree (the repository commit in a standalone checkout).  If the source is built without trustworthy
Git metadata, the suffix is `(git unavailable)` rather than a fabricated
revision.  Reproducible packaging environments may set `POLYTOOL_GIT_COMMIT`
to a full or at least 12-digit hexadecimal revision; an empty or malformed
value deliberately selects the unavailable form.

## Using as a crate

The library crate is usable today from another Rust project by depending on
this directory:

```toml
[dependencies]
polytool = { path = "../polytool" }
```

From GitHub, depend on the repository's standalone `main` branch:

```toml
[dependencies]
polytool = { git = "https://github.com/PerAlexandersson/polytool.git" }
```

Crates.io publication is currently held: the bundled `exact-algebra` package
is not published, and path-only sibling dependency metadata must be prepared
before publishing this package graph. Git and local builds include those crates.
After publishing to crates.io, the dependency would be:

```toml
[dependencies]
polytool = "0.8"
```

The public API is re-exported from `polytool`, so a downstream crate
can write:

```rust
use polytool::{check_weak_interlacing, is_real_rooted};

assert!(is_real_rooted(&[1, 11, 11, 1]));
assert_eq!(check_weak_interlacing(&[-1, 1], &[2, -3, 1]), Some(true));
```

Coefficient vectors are always in ascending degree order. Most convenience
functions accept `&[i64]`; use the `*_bigint_coeffs` variants when coefficients
may exceed `i64`. Interlacing functions return `Option<bool>`: `None` means the
directed degree relation is not valid for that test, not that interlacing failed.
For the undirected question "do `f` and `g` interlace in some order?", use
`interlaces_either_order`, which returns a plain `bool`.

More library examples (real-rootedness and interlacing, Athanasiadis--Wagner
interlacing matrices, planar networks, polynomial arithmetic, recurrence
search, enumeration of real-rooted integer polynomials, ...) are in
[doc/library.md](doc/library.md). Build searchable API documentation with
`cargo doc --no-deps --open`. The crate has not yet been published on docs.rs.
The [documentation build guide](doc/development.md#documentation-site)
combines the guides, generated CLI reference and rustdoc into a static site.

## CLI quick start

| Command | Purpose |
| --- | --- |
| `families` | Curated OEIS and submission-bound families, generation and OEIS drafts; [guide](doc/cli-families.md) |
| `exp-rows` | Exact exponential-family rows from series expressions, in-process checks and symbolic routes; [guide](doc/cli-exp-rows.md) |

Polynomials are read from standard input, one per line, as comma-separated
integer coefficients in ascending degree order (`1, 11, 11, 1` is
`1 + 11t + 11t^2 + t^3`):

```sh
echo "1, 11, 11, 1" | polytool real-rooted
polytool sequence eulerian 8 --format rows > polys.txt
polytool interlacing --json < polys.txt
polytool properties < polys.txt
polytool sequence eulerian 5
polytool oeis generate A008292 --count 8 --format triangle
polytool recurrence < polys.txt
echo "1, 0, -3, 1" | polytool discriminant
```

Many commands accept `--json` for machine-readable output, and large integer
coefficients are serialized as strings.  See [doc/cli.md](doc/cli.md) for the
input format and the full command reference.

Start with the [CLI workflows](doc/workflows.md) for generation, recurrence
discovery, report reuse and shell pipelines. `polytool --help` groups commands
by task; `polytool help --json` provides a machine-readable command index.

## Proving real-rootedness

Start with a recurrence and its seeds, or let `recurrence find` guess one
from coefficient rows. The search is adaptive by default.

```sh
polytool sequence eulerian 8 --format rows | polytool recurrence find --json > rule.json
polytool recurrence prove --explain < rule.json
polytool recurrence prove --json < rule.json > proof.json
polytool recurrence prove --verify < proof.json
```

Here the finder fits five rows and checks three more. It recovers
$P_1=1$ and
$$
P_n=(1+(n-1)x)P_{n-1}+x(1-x)P'_{n-1}.
$$
The Liu–Wang check shows that $x(1-x)<0$ for $x<0$ and the leading
coefficient stays positive. It proves that **every row has only negative
real zeros** and consecutive rows interlace. To apply this to a separately
defined sequence, prove the recurrence and match its seeds.

`--explain` shows the selected argument, its range and the evidence for
each hypothesis. Omit it to see all attempts. Replay checks the saved
report in Rust. Check its `status` as well, since an inconclusive report
can also replay successfully.

For a proof with an auxiliary polynomial, try Riordan's generalized
Eulerian triangle.

```sh
polytool oeis info A157012 --json | jq .recurrence_data | polytool recurrence prove --explain
```

The two lag terms determine a [coupled recurrence](doc/signed-residues.md).
The report gives the parameters, the bound on signed residues and
the pair of rows where strict interlacing starts.

The checker can also recover [several auxiliary polynomials](doc/auxiliary-systems.md#an-example-with-two-hidden-polynomials).
In the example, adaptive search fits nine rows of a single sequence
and checks 23 more. The proof reconstructs two hidden updates with
multipliers $1/2$ and $-1/2$ and proves strict interlacing in every degree.
Related residue arguments give [Eulerian rows with a binomial row removed](doc/eulerian-residual.md)
and [Eulerian rows with a geometric sum removed](doc/eulerian-geometric.md).

For a longer recurrence, the [binomial cube example](doc/cli-recurrence.md#two-weights-on-binomial-cubes)
starts with 32 rows and proves the identity in the row and column indices.
The [Narayana examples](doc/schroeder-narayana.md) show how a single
argument covers three different recurrences.

A long run of real-rooted rows can be misleading. For partitions into
blocks of size at most five, the [first nonreal pair](doc/restricted-stirling.md)
occurs at $n=718$. A [single sum of squares](doc/restricted-stirling.md#a-certificate-for-every-order-starting-at-718)
then rules out real-rootedness for every $n\ge718$.
For the [Eulerian recurrence with a negative lag](doc/negative-euler-lag.md),
a [parameter bound](doc/negative-euler-threshold.md) gives a positive
fraction of nonreal zeros for every fixed $1\le m\le1.7454219730979334$
and all sufficiently large $n$. For every fixed real $m\ge2$,
[all sufficiently large rows](doc/negative-euler-eventual.md) have
simple negative zeros and consecutive rows strictly interlace.
For A157153 through A157156, a separate check covers degrees through
1000. An explicit starting degree in these cases remains open.
The [two Wronskians](doc/negative-euler-forward.md#two-wronskians)
give an induction criterion and a proof through row 101 on the entire
ray $m\ge2$.

The [proof guide](doc/proof-discovery.md) covers [residue bounds](doc/residue-cone.md),
[auxiliary sequences](doc/auxiliary-interlacing.md) and
[recovering coefficient ratios](doc/jacobi-products.md#recovering-two-polynomial-factors).

## MCP server and web app

- `mcp/` contains a local Model Context Protocol server (`polytool-mcp`) that
  exposes the exact routines to MCP clients over stdio.  Build, install and
  client configuration are described in [mcp/README.md](mcp/README.md); the
  remaining notes on the tool set are in [doc/mcp.md](doc/mcp.md).
- `web/` contains a browser wrapper over the same Rust code (WebAssembly); see
  [doc/web.md](doc/web.md) for the arbitrary-precision contract and the build.
- The library itself is split into layered crates under `crates/`, which the
  `polytool` crate re-exports at the same paths: `polytool-core` (polynomials,
  real-rootedness, interlacing, linear algebra, sequences and the recurrence
  model), `polytool-oeis` (the bundled catalog), `polytool-recurrence` (the
  recurrence searches), `polytool-theorems` (the real-rootedness theorem
  checks and BKW), `polytool-proofs` (lifts, proof discovery, renewal) and
  `polytool-combinatorics` (network, sieving and h* certificates). The front
  ends share the JSON conversions of the reports through `polytool-json`. See
  [doc/library.md](doc/library.md#crate-layers).
- `crates/exact-real-roots` is the standalone exact root-counting crate that
  polytool depends on; see
  [crates/exact-real-roots/README.md](crates/exact-real-roots/README.md).
- `crates/ore-algebra` is the standalone exact Ore-algebra crate (shift and
  derivative operators, pseudo-division, common left multiples, image
  annihilators with identity certificates) behind polytool's recurrence
  transport and image recurrences; see
  [crates/ore-algebra/README.md](crates/ore-algebra/README.md).

## Documentation

- [doc/cli.md](doc/cli.md): CLI input format and general commands
  (real-rootedness, interlacing, properties, Bernstein basis, sequences,
  family checks, BKW scouting, resultants, enumeration, benchmarks).
  - [doc/cli-oeis.md](doc/cli-oeis.md): bundled OEIS catalog, provenance,
    adding sequences.
  - [doc/cli-networks.md](doc/cli-networks.md): planar networks, TNN triangles,
    strip digraphs, Pólya frequency rows.
  - [doc/cli-recurrence.md](doc/cli-recurrence.md): recurrence search, complete
    spaces, [degree laws and leading signs](doc/cli-recurrence.md#degree-laws-and-leading-coefficients)
    with `recurrence degree`, and machine-readable recurrence JSON.
  - [Effective dominant pairs](doc/effective-bkw.md) with `bkw effective` and
    [nonreal dominance queries](doc/dominance-queries.md) with `bkw dominance`.
  - [doc/cli-recurrence-transforms.md](doc/cli-recurrence-transforms.md):
    coordinate transformations, root-domain information, implicit relations.
  - [doc/cli-recurrence-representations.md](doc/cli-recurrence-representations.md):
    search for equivalent representations.
  - [doc/cli-ehrhart-sieving.md](doc/cli-ehrhart-sieving.md): Ehrhart and
    h\*-vectors, cyclic and bicyclic sieving, Stapledon decomposition.
- [doc/library.md](doc/library.md): Rust library usage.
- [doc/mcp.md](doc/mcp.md) and [mcp/README.md](mcp/README.md): MCP server.
- [doc/python.md](doc/python.md) and [python/README.md](python/README.md): Python bindings.
- [doc/web.md](doc/web.md): web wrapper contract and build.
- [doc/development.md](doc/development.md): tests and checked examples.
- [doc/algorithms.md](doc/algorithms.md): algorithm notes.
- [doc/bezout-interlacing.md](doc/bezout-interlacing.md) and
  [doc/athanasiadis-wagner-lace.md](doc/athanasiadis-wagner-lace.md):
  mathematical notes.
- [CHANGELOG.md](CHANGELOG.md): release history.

## Support

Report issues in the Git repository, or contact Per Alexandersson
(@PerAlexandersson, <per.w.alexandersson@gmail.com>).
