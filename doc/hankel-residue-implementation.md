# Implementation specification: two-Hankel residue certificates

Status: implemented. The `residue_cone` route reports the method as the
certificate `auxiliary_hankel`; see
[the auxiliary-system guide](auxiliary-systems.md#two-hankel-matrices-of-the-reduced-transfer).
This document remains the specification of that extension.

The goal is to make the two-Hankel corollary in
[the matrix residue theorem](ellipsoidal-residues.md#two-hankel-matrices-as-a-certificate)
available through ordinary recurrence proof discovery, saved JSON reports,
and exact replay. The existing recurrence recognizer already recovers the
rational transfer function and verifies its startup. The new work consists
of a second sufficient bound on that recovered transfer.

The mathematical reference and independent exact examples are in
[the research note](ellipsoidal-residues.md) and
[check-auxiliary-residues.py](../scripts/check-auxiliary-residues.py).
The implementation must use the existing Rust exact arithmetic facilities.

## 1. Scope and required behavior

Add an `AuxiliaryHankel` method to the existing `ResidueCone` route.
It should prove the worked family in Section 7, which the previous matrix
norm bound cannot prove, and produce a certificate that verifies after a
JSON round trip. Successful existing methods retain their priority and
their certificate contents.

This first implementation covers the positive-feedback corollary
$H\succ0$, $2sH-H_2\succeq0$. The general metric search, negative-feedback
metric criterion, Gram/finite-transfer criterion, infinite moment kernels,
new recurrence search heuristics, and new command-line switches are separate
extensions. Failure of this sufficient criterion is not a counterexample
to real-rootedness.

Retain the existing auxiliary-system recognition limits: scalar lag order
from 3 through 33, at most 32 states before transfer reduction, derivatives
of order at most one, and the current degree restrictions on the lag
coefficients. The exact Hankel calculation must support reduced dimension
one; broadening the outer recognizer to additional lag orders is not part
of this change.

## 2. Mathematical contract

The existing normalization writes the input rows as
$P_{b+j}=Lr^j p_j$, where $b$ is the first index after the constant prefix,
$L,r\ne0$, $p_0=1$, and $p_1=1+dx$. The signs of $L$ and $r$ need not be
positive. The parameters must satisfy $d,s>0$ and $c\ge0$.

Put
$$
 R^0_jp=(1+(d+c(j-1))x)p+x(s-cx)p',
 \qquad E_j=p_j-R^0_jp_{j-1}.
$$
The recovered rational transfer $F=N/D$, with $D(0)=1$, must satisfy the
exact operator identity and the starting-row identity
$$
 D(z)\sum_{j\ge1}E_jz^j
 =zN(z)\sum_{j\ge1}(p_j-p_{j-1})z^j.
$$
`Transfer::recover` and `Transfer::check_seeds` currently perform these
checks. A fit to finitely many rows alone does not establish this contract.

Reduce $N/D$ over $\mathbb Q[z]$, normalize its denominator constant
coefficient to one, and set
$$
 m=\max(1,\deg D,1+\deg N).
$$
A zero numerator gives no certificate from this method. After reduction,
pad coefficients only when performing arithmetic; serialize the trimmed
polynomials. Write missing coefficients as zero. Compute exactly
$$
 g_k=N_k-\sum_{i=1}^{\min(k,m)}D_i g_{k-i}
 \qquad(0\le k\le2m),
$$
and form
$$
 H=(g_{i+j})_{0\le i,j<m},\qquad
 H_2=(g_{i+j+2})_{0\le i,j<m},\qquad M=2sH-H_2.
$$
The acceptance conditions are precisely
$$
 H\succ0,\qquad M\succeq0.
$$
The first condition is strict. The second includes singular matrices and
the zero matrix. Positive diagonal entries, nonnegative leading principal
minors, and floating-point eigenvalue estimates are not replacements for
these conditions. In particular, a zero pivot with a nonzero remaining
row must not be accepted as semidefinite.

For reference, the proof uses the companion realization
$$
 Ce_i=e_{i+1}\ (i<m-1),\qquad
 Ce_{m-1}=-\sum_{r=0}^{m-1}D_{m-r}e_r,
 \qquad e=e_0,\quad w=He_0.
$$
The moment recurrence gives $w^\top C^ke=g_k$ and
$C^\top HC=H_2$. With $h=g_0>0$ and $Q=H/h$, the metric theorem applies
with squared norm bound $2s$ and explicit parameter $u=3s/(4h)$.
No search for a matrix realization, eigenvalues, or a numerical witness
is needed.

The resulting normalized $p_j$ has $j$ simple negative zeros, with strict
interlacing of consecutive rows. Nonzero row rescaling preserves that
conclusion. The existing handling of constant prefixes and requested root
regions remains in force.

## 3. Exact transfer reduction and matrix checks

Keep the unreduced transfer returned by the existing recognizer for all
operator and starting-row checks. Make a separate reduced copy for the
Hankel calculation and certificate.

1. Trim $N,D$ and reject the zero numerator for this method.
2. Cancel their polynomial gcd exactly and divide both quotients by the
   denominator's constant term, so that the resulting $D_0=1$.
3. Derive $m$ from those reduced polynomials, with checked size arithmetic
   and the existing state cap. Compute the $2m+1$ required moments.
4. Form $H$ and $M$ and compute their exact rational inertia. Accept when
   the inertia of $H$ is $(m,0,0)$ and the negative count of $M$ is zero.

Reuse these existing helpers:

- `crate::recurrence::generating_function::RationalGeneratingSeries::new`
  cancels the exact polynomial gcd and normalizes $D(0)=1$. Construct the
  canonical series with `new(&numerator, &denominator)` first, then call
  `coefficients()` to obtain rational arrays. Calling `coefficients()` on
  a manually constructed, unreduced series only validates it; it does not
  return the reduced arrays. The implementation is in
  `crates/polytool-recurrence/src/recurrence/generating_function/rational.rs`.
- `exact_algebra::inertia::symmetric_inertia` accepts rational matrices,
  checks symmetry and dimensions, and handles singular matrices and
  two-by-two pivots. `polytool-theorems` already depends on `exact-algebra`.
  Test positive definiteness by all $m$ eigenvalues being positive and
  semidefiniteness by zero negative eigenvalues. No new dependency or
  matrix algorithm is required.

Map a helper error to the route's ordinary failure handling, never to an
accepted certificate or a panic. Do not clear matrix denominators
independently by row: that generally destroys symmetry.

Reducing $N/D$ is safe because its canceled factor has nonzero constant
term and is invertible as a formal power series. It also avoids false
failures caused by redundant states. This cancellation is distinct from
the scalar coefficient $f(n)$ multiplying the recurrence's left side.
The original `left_factor_nonzero` obligation for $f(n)$ must be retained
over its original index range, even if $f(n)$ divides every lag operator.

Do not add a quotient construction for a singular $H$. Reduction of the
rational transfer is the only dimension reduction required here. If the
strict matrix test fails, this method has supplied no proof.

## 4. Integration and method selection

The relevant files are:

| File | Required change |
| --- | --- |
| `crates/polytool-theorems/src/recurrence/lift/parent_theorems/residue_cone/system.rs` | Reuse transfer recovery, normalization, prefixes and seed checks; add the reduced-transfer Hankel fallback. |
| `crates/polytool-theorems/src/recurrence/lift/parent_theorems/residue_cone/hankel.rs` | Suggested private module for canonical transfer reduction, moments, inertia checks, and focused unit tests. An equivalent small internal organization is acceptable. |
| `crates/polytool-theorems/src/recurrence/lift/parent_theorems/residue_cone.rs` | Add the certificate variant, exhaustive match arms, and strict-interlacing conclusion handling. |
| `crates/polytool-cli/src/recurrence_prove.rs` | Add the certificate's recovered-parameter display to the exhaustive `Cone` match. |
| `tests/integration/auxiliary_system.rs` | Extend the existing transfer, normalization, replay, and discovery tests. |
| `crates/polytool-cli/tests/integration/cli_recurrence_prove.rs` | Cover human-readable explanation, JSON output, and CLI replay. |
| `doc/auxiliary-systems.md`, `doc/residue-cone.md`, `doc/ellipsoidal-residues.md`, `doc/proof-discovery.md`, `doc/library.md` | Document the newly implemented sufficient criterion and its certificate; update implementation-status sentences. |

Preserve the outer `RouteCertificate::ResidueCone` wrapper, route registry,
and public theorem entry point. The JSON layer uses the shared typed
report; inspect its tests and any exhaustive certificate matches, but do
not create a second representation of the certificate.

Within `system::recognize`, retain this order:

1. Recover and verify the full transfer and every supplied starting row.
2. Run the existing realization selection. If its matrix bound succeeds,
   return its existing `AuxiliarySystem` report unchanged.
3. Otherwise try the two-Hankel test directly on the recovered transfer.
   If both matrix conditions succeed, return `AuxiliaryHankel`, carrying
   the original denominator obligation as well.
4. If the new test fails, preserve the old inconclusive report when one
   exists; otherwise return the existing not-applicable behavior.

In particular, do not propagate `None` from `System::recover` with `?`
before trying the Hankel method. Coordinate recovery is not a hypothesis
of this new theorem. No changes are needed to the priorities of the other
successful residue methods. A successful matrix test with a failed
`left_factor_nonzero` hypothesis must still produce an unproved report.

Keep these new hypothesis names stable:

- `auxiliary_transfer`: exact operator identity, normalization, all
  supplied startup rows, and equality of the original and reduced $N/D$.
- `hankel_positive_definite`: dimension, $g_0$, and inertia of $H$.
- `hankel_norm_bound`: inertia of $2sH-H_2$, explicitly permitting equality.

The explanation should identify $N,D$ in ascending coefficient order,
the reduced dimension, $d,c,s$, the normalization/prefix, and the two
inertia triples in the order (positive, negative, zero). It must cite
`doc/ellipsoidal-residues.md` as the theorem source. Avoid referring to a
coordinate matrix with initial vector $\mathbf1$: the Hankel proof uses
$e_0$ instead.

## 5. Certificate and replay contract

Add this variant, with rustdoc for every field, to the existing enum:

```rust
AuxiliaryHankel {
    prefix: usize,
    d: String,
    c: String,
    s: String,
    numerator: Vec<String>,
    denominator: Vec<String>,
}
```

With the existing serde attributes, its tag is
`"method": "auxiliary_hankel"`. The numerator and denominator are the
canonical, reduced, trimmed transfer polynomials in ascending powers of
$z$, with denominator constant term `"1"`. Rational entries use
`format_rational_coeff`, as in the other residue certificates. Derive the
dimension, moments, matrices, and inertia during replay; do not serialize
a second copy of this deterministically recoverable data. The row scale
and ratio are reconstructed from the enclosing recurrence and seeds.

For the main fixture, the inner certificate must be exactly:

```json
{
  "method": "auxiliary_hankel",
  "prefix": 0,
  "d": "1",
  "c": "1",
  "s": "1",
  "numerator": ["3", "4"],
  "denominator": ["1", "0", "-2"]
}
```

This is the value under the existing
`certificate.residue_cone` key, not a new top-level report schema.

Replay must reconstruct the transfer from the reported recurrence and all
seeds, repeat reduction and the matrix checks, and compare the resulting
canonical certificate with the saved one. Reuse
`verify_certificate_in_report` and the enclosing report verification.
The certificate's strings, prefix, and any claimed report status are
untrusted input. Recomputed obligations must prevent an inconclusive
result from being relabeled as proved.

Update the conclusion handling so this variant follows `AuxiliarySystem`
for the constant prefix and growing degree: `simple_roots = true`,
`RowInterlacing::Strict`, the open negative ray, and the existing
`interlacing_from = first + prefix + 1` convention. Preserve the requested
root-region checks. Accepting a valid certificate must not silently
weaken the conclusion to weak interlacing.

## 6. Required unit and boundary cases

All scalar arrays below are in ascending powers. Unless indicated,
$d=c=1$. These are exact checks; no tolerances are appropriate.

| Input | Expected result |
| --- | --- |
| $N=[3,4]$, $D=[1,0,-2]$, $s=1$ | Accept in dimension 2; moments $[3,4,6,8,12]$; $H=\left[\begin{smallmatrix}3&4\\4&6\end{smallmatrix}\right]$; $M=0$. |
| Same transfer, $s=1/2$ | Reject this bound: $H\succ0$ but $M=-H\prec0$. |
| $N=[2,-1]$, $D=[1,-1]$, $s=1/2$ | Accept in dimension 2; $H=\left[\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right]$ and $M=\operatorname{diag}(1,0)$. |
| $N=[3]$, $D=[1]$, $s=1$ | Accept the constant-transfer calculation in dimension 1. |
| $N=[3,7,4]$, $D=[1,1,-2,-2]$, $s=1$ | Cancel $1+z$ and accept exactly the main reduced transfer; do not reject its unreduced rank-two, size-three Hankel matrix first. |
| Multiply both arrays in the preceding case by a nonzero rational, and add trailing zeros | Same canonical transfer and result. |
| $N=[1]$, $D=[1,0,1]$, $s=1$ | Reject the Hankel criterion because $H=\operatorname{diag}(1,-1)$ is indefinite. The general metric theorem can prove this family, so do not mark it refuted. |
| $N=[1,40]$, $D=[1]$, $s=1$ | Use dimension 2 and reject: $H=\left[\begin{smallmatrix}1&40\\40&0\end{smallmatrix}\right]$ has determinant $-1600$. Using only the denominator degree would incorrectly pass a one-dimensional test. |
| $N=0$, or a transfer with $g_0\le0$ | No certificate from this positive-feedback criterion. |

The polynomial-transfer example $N=[1,40]$, $D=[1]$ is a mandatory
false-proof regression through the public route as well. Its scalar rule
is
$$
 p_n=(2+nx)p_{n-1}+x(1-x)p'_{n-1}+39p_{n-2}-40p_{n-3},
$$
with seeds $1$, $1+x$, $1+5x+x^2$. The next row is
$1+57x+14x^2+x^3$, with discriminant $-100607$. It must not be certified
as real-rooted. This demonstrates why the numerator degree is a
soundness requirement, including for polynomial transfers.

Exercise the strict/non-strict matrix predicates with a singular positive
semidefinite matrix, the zero matrix, and
$\left[\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right]$.
The last matrix has one positive and one negative eigenvalue. Use the
existing inertia helper tests where possible; add route-level tests for
the distinction between $H\succ0$ and $M\succeq0$ rather than duplicating
the whole linear-algebra test suite.

Include $c=0$ as an allowed boundary and $d\le0$, $s\le0$, $c<0$ as
inapplicable inputs for the Hankel auxiliary-system recognizer. Other
theorem methods may still apply. Retain the state cap and checked index
arithmetic.
Malformed certificate arrays, unknown fields, numeric JSON entries in
string fields, and noncanonical or invalid coefficient strings must fail
deserialization or replay without a panic. Empty arrays and an altered
denominator constant term must not create a dimension-zero success.

## 7. Required end-to-end fixture

Use the recurrence, valid for $n\ge3$,
$$
\begin{aligned}
 p_n={}&(4+nx)p_{n-1}+x(1-x)p'_{n-1}+3p_{n-2}\\
 &-2\bigl((3+(n-2)x)p_{n-3}+x(1-x)p'_{n-3}\bigr),
\end{aligned}
$$
with seeds
$$
 p_0=1,\qquad p_1=1+x,\qquad p_2=1+7x+x^2.
$$
The next row is $p_3=1+39x+20x^2+x^3$. Its transfer is
$(3+4z)/(1-2z^2)$, so Section 5 gives the expected certificate.
The research note proves that no realization passes the earlier matrix
norm criterion; this is a required new success, not just another way to
certify an already successful matrix example.

Using `tests/integration/common` helpers, the fixture is:

```rust
let rec = rule(
    &[
        (1, 0, &[&[4], &[0, 1]]),
        (1, 1, &[&[0, 1, -1]]),
        (2, 0, &[&[3]]),
        (3, 0, &[&[-6, 4], &[0, -2]]),
        (3, 1, &[&[0, -2, 2]]),
    ],
    None,
);
let seeds = rows(&[&[1], &[1, 1], &[1, 7, 1]]);
```

Require the following integration checks:

1. The direct theorem call is proved with `AuxiliaryHankel`; all new
   hypotheses verify; the conclusion has simple negative zeros and strict
   interlacing from index 1. The report verifies before and after JSON
   serialization. `discover_recurrence_proofs` also finds a proved report
   and verifies it with default options. Exercise
   `prove_parent_real_rootedness` and replay its parent proof as well.
2. Tamper individually with `d`, `c`, `s`, `prefix`, one numerator
   coefficient, one denominator coefficient, and the method tag. Each
   saved certificate must fail deserialization or replay. Also alter the
   recurrence while preserving the saved certificate, and alter a seed's
   interior coefficient while retaining its constant and leading
   coefficients. Neither can remain proved.
3. Supply additional correct rows and verify them all; change an interior
   coefficient of the last redundant seed and require failure. Do not
   inspect only the minimum number of seeds needed to recover the rule.
4. Adapt the existing normalization test: prepend a nonzero constant,
   shift the absolute first index, and rescale rows by $Lr^j$ with
   $L=-7$, $r=-2$. Check the same normalized transfer, prefix, and absolute
   interlacing index, then reject a modified redundant row.
5. Multiply the entire recurrence, including its left-side coefficient,
   by $n-101$. The Hankel matrices remain valid, but the report must be
   unproved because `left_factor_nonzero` fails. Retain the original
   starting index of that obligation when startup rows are generated.
   For the fixture above, materialize its implicit left-side coefficient
   one as `Some(n-101)` after multiplication; leaving `None` would encode
   a different recurrence.
6. Recover an equivalent higher-order rule whose unreduced transfer is
   $[3,7,4]/[1,1,-2,-2]$. It must reach the same reduced Hankel certificate
   after checking the higher-order operator and every seed. This tests
   cancellation through the public route, not only its private helper.
7. Preserve the existing successful diagonal, cubic-feedback, and
   finite-delay `AuxiliarySystem` fixtures and their selected matrices and
   weights. Keep the existing inconclusive-transfer regression unproved
   and replayable.
8. Exercise `recurrence prove --explain`, `--json`, and `--verify` through
   the existing CLI harness using the known recurrence record. The
   explanation must identify the two Hankel checks, reduced dimension 2,
   and equality in the semidefinite bound. Both the new report and an old
   successful auxiliary-system report must replay. A corrupted new report
   must be rejected by the CLI.

An adaptive-search smoke test may reuse a sufficiently long exact prefix,
but recurrence search tuning is not a completion requirement. The
mandatory discovery test starts from the known recurrence record, so a
search heuristic cannot hide a defect in the theorem implementation.

## 8. Documentation and verification gates

Update the auxiliary-system guide to say which two criteria Rust now
implements. Add the Hankel method to the proof-discovery guide and library
certificate description. Link to the proof and show the short worked
transfer. Update the implementation-status sentences in the residue-cone
and ellipsoidal-residue notes. Preserve a clear distinction between
implemented Hankel recognition and the other research criteria. No OEIS
catalog entries or proof flags need to change for this implementation.

Run the focused checks first:

```sh
cargo test -p polytool-theorems residue_cone
cargo test -p polytool --test integration auxiliary_system::
cargo test -p polytool --test integration residue_cone::
cargo test -p polytool-cli --test integration cli_recurrence_prove::
python3 scripts/check-auxiliary-residues.py --rows 12
```

Use an external `CARGO_TARGET_DIR`, follow the current `AGENTS.md`, and run
its required formatting, explicit route-module rustfmt, Clippy, doctest,
rustdoc, and Rust 1.82 checks. The complete discovery fingerprint gate is:

```sh
cargo test -p polytool --release --test integration discovery_fingerprints::every_ -- --ignored
```

Run that gate without blessing. If the new theorem changes a recorded
discovery result, identify the affected input and the newly added Hankel
proof, including when another route already proved the input, before
making any intentional fixture update under the repository guidelines.
Existing successful auxiliary-system certificates should not change
merely because the new fallback exists. A complete discovery report can
change when a formerly inconclusive residue attempt acquires a proof;
this specification does not promise identical historical discovery reports.

Completion requires the Rust method, deterministic certificate and replay,
library discovery, CLI explanation and verification, the boundary and
tampering tests above, and updated user documentation. The implementation
PR should report the exact validation commands and any environmental
limitations. A standalone experiment or Python-only implementation does
not complete this specification.
