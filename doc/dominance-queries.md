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
model is replayed exactly: the formula is evaluated at the model, and when
`x = a + i√y` is Gaussian rational the specialized polynomial is checked
independently by `fixed_polynomial_dominance`. Algebraic models are reported
but not replayed. `unsat` is solver-backed and is not a proof object.

## Decision order

1. Degree one: no failure.
2. Zero radius: if `P = t^d` (`d ≥ 2`), or the gcd of the lower coefficients
   has a nonreal root, all roots vanish at a nonreal `x`.
3. Structural zero roots `P = t^q Q` are removed for positive radii.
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

BENCHMARK_TABLE

Sources: polytool issue #121 and its follow-up comment; Plaumann–Putinar,
*A Relative Grace Theorem for Complex Polynomials* (Schur kernel);
Lóczi, *Optimal subsets in the stability regions of multistep methods*, Theorem 2.4.
