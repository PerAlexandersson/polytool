# Nonreal dominance queries

`exact_stability::dominance` (also `polytool::stability::dominance`) decides
the spectral half of a Beraha–Kahane–Weiss argument. Given `P(x, t)` with
rational coefficients, monic of fixed degree `d` in `t`, is there a nonreal
`x` at which `P(x, ·)` has two or more roots of maximal modulus, counted with
multiplicity? A yes can mean two distinct dominant roots or one repeated
dominant root. Amplitudes, nondegeneracy and real-rootedness of rows are
separate questions: `p_n = (x+1)^n (2^n x² + 1)` has no nonreal dominance
failure, yet every row has nonreal zeros.

For a recurrence with generating-function denominator `D(x, z)`,
`D(x, 0) = 1`, the characteristic polynomial is `P(x, t) = t^r D(x, 1/t)`;
cancel common factors with the numerator first.

## Result contract

`analyze_dominance` returns the exact reductions it applied and one of:

| Outcome | Meaning |
| --- | --- |
| `NonrealDominanceFailure(evidence)` | Decided exactly: a failure exists. |
| `UniqueSimpleDominantRoot(reason)` | Decided exactly: no nonreal parameter fails. |
| `RequiresSolver(formula)` | An existential quantifier-free real formula that is satisfiable exactly when a failure exists. |

A term limit or an expired checkpoint returns `ConstructionError`, never a
verdict. `dominance::solving::solve_dominance_formula` runs an external SMT
solver (`SmtSolverCommand::z3`) on the formula. A `sat` answer with a rational
model is replayed exactly (`replay_rational_model`): the formula is
evaluated at the model, and an independent check follows when the point is
Gaussian rational. For parameter routes, `x = a + i√y` is substituted and the
specialized polynomial is checked by `fixed_polynomial_dominance`. For pencil
routes, `w = u + i√Y` gives the level `y = A(w)/B(w)`; the check confirms
that `φ(x) = y` has a nonreal solution and reduces the coefficients of the
original `P(x, t)` modulo `φ(x) − y` before the same dominance test
(`ModelReplay::LevelConfirmed`, JSON replay `level_confirmed_exactly`).
Algebraic models are reported but not replayed. `unsat` is solver-backed
and is not a proof object.

An independent contradiction is recorded as `ParameterContradicts` for a
direct parameter or `LevelContradicts` for a pencil level, and
`failure_exists()` returns `None`. These outcomes are distinct from an
unavailable independent check, for which the result remains `FormulaHolds`.
The original polynomial is checked, including its fixed and zero factors.
Algebraic solver coordinates still need a more general replay backend.

## Decision order

1. Degree one: no failure.
2. Zero radius: if `P = t^d` (`d ≥ 2`), or the gcd of the lower coefficients
   has a nonreal root, all roots vanish at a nonreal `x`.
3. Structural zero roots `P = t^q Q` are removed for positive radii.
   In automatic mode, rotational symmetry and the sufficient trinomial
   certificate below run before the bivariate squarefree computation.
4. Parameter-free input: decided by the conjugate-product polynomial
   `M(R) = Π (R − λ_i conj λ_j)`. Its largest real root is `ρ²`, with
   multiplicity `Σ m_ν²` over the dominant roots.
5. Squarefree support `Q = P / gcd(P, P_t)` and marker
   `V = g / gcd(g, g_t)`. A root is repeated in `P` exactly when it is
   repeated in `Q` or a root of `V`. If `V = Q`, every root is repeated.
6. Pencils `P = A(t) − φ(x) B(t)`, recognized by a rank-one test on the
   coefficients of the powers of `x`:
   - **Degree gap.** If `deg A − deg B ≥ 2` and `deg φ ≥ 3`, there are
     ties at unbounded nonreal parameters. The certificate consists of
     rational winding and lifting bounds and is existential. For an even gap,
     and for quadratic `φ` with the right sign, there is an explicit witness:
     a rational level `y` and a disk isolating a nonreal root of `φ − y`.
   - **Constant-term cubic** `t³ + αt² + βt + γ − x`. This is a complete
     classification. Unsafe coefficients get an algebraic witness
     `x = U ± i√V`.
   - **Coprime pencil.** Two real variables `(u, Y)` of a dominant root
     `w = u + i√Y`, with `q_w(z) = K(w, wz)` from the Bezoutian `K`. The
     unit-disk chains apply to a polynomial of degree `d − 1`. A degree-two
     `q_w` (cubic pencils) uses a matrix-free predicate. For composed `φ` the
     nonreal-preimage condition uses the real level interval
     `I_φ = {r : φ − r real-rooted}`, whose endpoints are isolated algebraic
     numbers.
   When the original coprime-pencil route does not apply, a bounded
   reciprocal-parameter transformation tries to expose a degree-gap
   certificate before falling back to fixed-factor or general formulas.
7. Degree two: `B²/C ∈ [0, 4]` in `(a, y)`.
8. First-order Schur–Cohn chains in `(a, y, R)` on `Q`, with the marker. The
   first nonzero coefficient of each row of `det(G_k + εL_k)` must be
   positive. If `disc_t Q` has a nonreal root, the radial formula restricted
   to `Δ(x) = 0` is added as a second branch.

`DominanceCompiler::Radial` forces the reference formula after step 4:
`y > 0 ∧ R ≥ 0 ∧ D_d = ∂_R D_d = 0 ∧ ⋀_k RightPositive(D_k, R)`.
`DominanceCompiler::FirstOrder` skips steps 6 and 7.

All Schur minors are computed in one unpivoted fraction-free Bareiss run, with
the squared radius `R` kept as an indeterminate. Every division is an exact
polynomial division whose zero remainder is checked. `RightPositive` and the
first-order rows are compiled as nested sign chains, so no infinitesimal
variable reaches the solver. `exact_stability::parametric` exposes these
pieces: sparse integer polynomials in up to four variables, Schur matrices,
`closed_disk_formula`, `simple_boundary_closed_disk_formula`, and
`RealQuery`. A `RealQuery` supports exact evaluation, SMT-LIB export and
statistics.

### Structural prepasses and normalization

After structural zeros have been removed, let `g` be the gcd of the nonzero
characteristic exponents. If `g > 1`, every nonzero root belongs to a full
rotational orbit of `g` equal-modulus roots. The parameter `x=i` is a spectral
witness; fixed root-of-unity ratios must still be handled separately in a BKW
application.

For a trinomial

\[
P(x,t)=t^d+B(x)t^m+C(x),\quad d\ge3,\quad 0<m<d,\quad\gcd(d,m)=1,
\]

put `F=B^d-(-1)^(d(m+1)) C^(d-m)`. A nonreal zero of `F` where `C != 0`
is a sufficient witness. The prepass squarefree-normalizes `F`, removes its
common factors with `C`, and counts real roots of the remaining univariate
polynomial. The stored `TrinomialCertificate` can be replayed against the
original input. If `F` is identically zero, it chooses a Gaussian-rational
parameter avoiding `C=0`. If the sufficient test fails, analysis continues.
The general proof is in the `dominance::trinomial` module documentation.

For reciprocal parameters, choose the least integer `k` satisfying
`deg c_j <= k(d-j)` and form

\[
\widetilde P(z,t)=z^{kd}P(1/z,t/z^k).
\]

It is monic with polynomial coefficients. The map `x=1/z` bijects nonreal
parameters, and uniform root scaling preserves all modulus comparisons and
multiplicities. Automatic mode only tries the existing degree-gap theorem on
the transformed pencil: it neither recurses into analysis nor emits a solver
formula with a changed interpretation. The certificate records and verifies
the transformation. For example, `t^3-x t^2+x^2 t-1` becomes
`t^3-t^2+t-z^3`. See [the proof note](quadratic-dominance.md#8-parameter-inversion-can-expose-existing-structural-decisions).

Pencil quotient construction removes a common power of the chosen nonzero
root before expanding its real and imaginary parts. For
`t^d-x t^(d-1)-1`, the quotient becomes
`1+z+...+z^(d-2)+w^d z^(d-1)`, removing an irrelevant factor `w^(d-2)`.
Linear and quadratic quotients use complete direct unit-disk predicates,
including repeated boundary roots and the reciprocal inside/outside trap.
First-order discriminant fallback reuses `E[k][0]=D[k]` instead of computing
the radial minors again.

The sparse product kernel reserves space proportional to the operand term
counts and grows with the actual product support. It no longer reserves one
bucket for every pair of input terms before monomial collisions are known.
This removes a source of multi-gigabyte allocations; it does not remove the
intrinsic size or time limits of arbitrary symbolic elimination.

## Formal background

The mathematics is being formalized in
[RealRooted](https://github.com/PerAlexandersson/RealRooted) under
`RealRooted/ConjugateProduct/`; the
[coverage map](https://github.com/PerAlexandersson/RealRooted/issues/2708#issuecomment-7372592277)
lists each step of this module with its Lean status. Proved:

- the multiplicity of the largest root of the conjugate product
  (`Multiplicity`);
- the universal polynomial in `(a, y = b², R)` (`Universal`,
  `UniversalSpectral`);
- real level intervals and nonreal preimages (`UniversalLevels`);
- the quadratic boundary criterion (`Quadratic`) and closed-disk
  containment for linear and quadratic quotients (`Containment`);
- the support marker under specialization (`Support`);
- the constant-term cubic classification (`CubicClassification`);
- the Bézoutian quotient of a pencil and the nonreal-level lemma (`Pencil`);
- the fixed-factor combination and the structural prepasses (`FixedFactor`,
  `FixedFactorPrepasses`);
- the rotational and trinomial certificates (`Rotational`,
  `TrinomialCertificate`) and the reciprocal-parameter transform
  (`ReciprocalTransform`).

Also proved: the Schur determinant identity and the closed-disk sign chains
(`SchurDeterminant`, `ClosedDisk`), discriminant coverage, the degree-gap
theorem for every gap of size at least two (`DegreeGapGeneral`), and the
first-order guards (`FirstOrderGuard`). For the first-order rows, the
direction that the first-order route relies on for its failure verdicts is
proved: if every full row `E_{k,0..k}` has a positive first nonzero
coefficient, all roots lie in the closed disk (`FirstOrderFullContainment`).

Not yet formalized: the converse, that simple boundary roots make every row
pass. Until it is proved, an `unsat` from the first-order route also rests
on this unproved statement, besides being solver-backed.

A Lean theorem covers the
mathematics, not this code. The exact replay of rational models is the
independent check on the implementation.

## CLI

```sh
polytool bkw dominance --characteristic '1; -x; 1'
polytool bkw dominance --symbol '1; -x; 1' --solver z3 --json
polytool bkw dominance --characteristic 'x; -x-1; 1' --smt2 query.smt2
```

`--characteristic` lists the `t`-coefficients of `P` in ascending order;
`--symbol` lists the `z`-coefficients of `D`. Each coefficient is a
polynomial in `x`, and the pieces are separated by semicolons. Other options:

- `--compiler automatic|radial|first-order` selects the compiler.
- `--max-terms N` bounds intermediate polynomials.
- `--smt2 FILE` writes the query.
- `--solver PATH --solver-seconds N` runs Z3.

Exit status is 0 for an answer or formula, 2 for invalid input, and 3 when
the term limit is reached. The JSON schema is `polytool.bkw-dominance.v1`.

## Benchmarks

`cargo run --release -p exact-stability --example dominance_benchmark -- z3 60`
prints, for each input and compiler, the construction time, the formula size
and the solver answer and time.

The example also accepts an optional final input-name substring after the
compiler list. For instance, `... -- z3 60 - automatic 't^3-(x+1)'` benchmarks
only that cubic. Times below are individual runs, not statistically averaged.

### Optimization comparison, December 3, 2026

The unchanged algorithms at `aee68cecc472bd106175fef6642f02f794be8d7e` were
compared with this branch using Rust 1.82.0 and Z3 5.4.1 on the same host.
The sweep used a two-second solver limit; the first cubic was also rerun with
a sixty-second limit to obtain its completed baseline time.

| Input | Baseline | Updated automatic route |
| --- | --- | --- |
| `t^3-(x+1)t^2+x t-x` | SAT in 6,598 ms; 125 terms, degree 16 | SAT in 15 ms; 93 terms, degree 12 |
| `t^4-x t^2-1` | Solver timeout at 2 s | Rotational certificate, build under 1 ms; no solver |
| `t^5-x t^4-1` | Build 21 ms, solver timeout at 2 s | Trinomial certificate, build under 1 ms; no solver |
| `t^6-x t^5-1` | Build 412 ms, solver timeout at 2 s | Trinomial certificate, build under 1 ms; no solver |
| `t^8-x t^7-1` | Aborted while attempting an 11,005,853,712-byte allocation | Trinomial certificate, build under 1 ms; no solver |
| `t^3-x^2 t-x` | Solver timeout at 2 s | Trinomial certificate using `x^4+1`, build under 1 ms; no solver |
| `t^3-x t^2+x^2 t-1` | First-order query, solver timeout at 2 s | Reciprocal-parameter degree-gap certificate, build under 1 ms; no solver |

The allocation failure occurred in symbolic construction, before Z3. The
new prepass avoids that construction, and the sparse-product reservation fix
also applies to inputs that still require symbolic elimination. The timings
do not establish a uniform speedup for arbitrary inputs.

In the initial optimized sweep, all 21 benchmark inputs completed: nine
returned exact structural certificates without a solver, and the remaining
twelve received Z3 `sat`/`unsat` answers in 10--32 ms. A subsequent run with
the independent pencil-level replay from `aac299d` confirmed the same nine
structural decisions and twelve solver answers in 10--91 ms, with no
contradictory replay; the first cubic took 20 ms in that run. Algebraic
solver models retain their `AlgebraicModel` status; a solver answer is not
promoted to an independently replayed certificate. The last baseline cubic
above was measured with the other initial changes already present but before
the new reciprocal prepass.

### Earlier baseline measurements

Measured on one core with Z3 5.4.1 (`pip install z3-solver`) and a 60 s limit.
"Automatic" is the default dispatch. Build times are under 3 ms unless stated.

| Input `P(x, t)` | Route | Polys / terms / max degree | SMT-LIB bytes | Z3 |
| --- | --- | --- | --- | --- |
| `t² − xt + 1` | pencil | 5 / 13 / 4 | 439 | unsat, 15 ms |
| `(t − x)(t − 1)` | pencil | 5 / 12 / 2 | 353 | sat, 15 ms |
| `(t − 2(x+1))(t − (x+1))` | quadratic | 2 / 10 / 4 | 280 | unsat, 10 ms |
| `t³ − 3t + x(1 − 5t²/2)` | pencil (cubic) | 7 / 84 / 16 | 2168 | sat, 30 ms |
| `(t² + 1)(t + x)` | fixed factor + pencil | 4 / 10 / 4 | 390 | sat, 15 ms |
| `(t − 2)(t² − xt + 1)` | fixed factor + pencil | 8 / 22 / 4 | 698 | sat, 15 ms |
| `(t − x)²(t − 1)` | fixed factor `t − 1` + radial | 10 / 46 / 8 | 1253 | sat, 15 ms |
| `t³ − (x+1)t² + xt − x` | pencil (cubic) | 7 / 125 / 16 | 3023 | sat, 4.7 s |
| `t⁴ − xt³ + xt − 1` | pencil | 6 / 16 / 4 | 658 | unsat, 15 ms |
| `t⁴ − xt² − 1` | pencil | 20 / 542 / 30 | 23854 | timeout |
| `t⁵ − xt⁴ − 1` | pencil | 42 / 3642 / 64 | 289020 | timeout (build 25 ms) |
| `t⁸ − xt⁷ − 1` | pencil | 186 / 93263 / 196 | 20.5 MB | timeout (build 49 s) |
| `t³ − x²t − x` | first-order | 25 / 275 / 13 | 7313 | timeout |
| `t³ + t² + t − x³`, `t⁴ + t² + t − x³` | degree gap | — | — | exact (certificate / witness) |
| `t³ + t² + t − x` | constant-term cubic | — | — | exact witness |

The general three-variable formulas are the reference. With `--compiler
radial` or `first-order`, the cubic pencils above all exceed 60 s. One
exception is `t³ − xt − 1`, where radial takes 35 ms and first-order 51 s.
These baseline timeouts motivated the structural prepasses and quotient
normalization above. Unrecognized dense pencils and non-pencil inputs can
still require large formulas and long solver runs. Their SMT-LIB export
remains available to other solvers.

The next general algorithm is documented in
[Complete quadratic dominance decisions](quadratic-dominance.md). It reduces
every quadratic-characteristic query to finitely many exact univariate
real-rootedness checks, with an additional common-interlacer shortcut under
degree and leading-sign guards. That algorithm is derived and reviewed, but
is not implemented by this change.

Sources: polytool issue #121 and its follow-up comment; Plaumann–Putinar,
*A Relative Grace Theorem for Complex Polynomials* (Schur kernel);
Lóczi, *Optimal subsets in the stability regions of multistep methods*, Theorem 2.4.
