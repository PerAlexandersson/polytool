# Algorithm notes

## Real-rootedness algorithms

The default real-rootedness check uses an adaptive exact path from
`root_count`. Degrees at most four are decided directly by exact discriminant
and quartic-invariant signs, including the repeated-root cases; they do not
construct a remainder sequence or square-free quotient. For higher degrees,
the signed PRS of `p` and `p'` simultaneously counts
the distinct real roots and ends in their gcd, whose degree determines the
square-free degree. Thus the general check avoids constructing the square-free
quotient and running a second Euclidean pass. The polynomial is real-rooted
precisely when the root count equals the square-free degree. Public operations
that do need the quotient use the same fraction-free primitive integer GCD.
Degree five omits content normalization because its short chain does not repay
the scaling bookkeeping. From degree six onward, a signed Collins--Brown
subresultant PRS divides out predictable exact factors, avoiding both
coefficient swell and a coefficient-content GCD after every pseudo-division.
The root-counting path streams this sequence through two active polynomials
and one reusable pseudo-remainder buffer. It records only the requested Sturm
endpoint variations and the final gcd degree rather than retaining the full
chain. Pseudo-division also moves out the leading coefficient and skips the
large-integer multiply/subtract pair that would cancel it exactly.

For one-signed coefficient polynomials, the backend first tries cheap
coefficient filters (Kurtz, sufficient; Newton, necessary) and then counts the
distinct real roots with the subresultant PRS: after removing powers of `t`,
such polynomials can only have negative real roots, so only the signs at
`±∞` are needed. Subresultant PRS is the general backend. An earlier rule
switched large palindromic inputs (Eulerian, type-B Eulerian, Touchard) to
Uspensky; after the Collins--Brown PRS that rule made those families about
10--26 times slower at degree 79, so it was removed. `polytool bench
real-rootedness` tracks these cases.

From degree 16 on, distinct-real-root counts (and the square-free degree,
real-rootedness and root-sign counts built on them) can also come from the
signs of the principal subresultant coefficients `psc_j(p, p')`
(Sturm--Habicht; Basu, Pollack and Roy, Chapter 4): with `j_1 > ... > j_k`
the indices of the nonzero coefficients, the count is
`1 + sum over odd gaps of (-1)^(n - j_t) sign(psc_(j_t) psc_(j_(t+1)))`, the
same number the PRS gives. The coefficients are computed modulo primes in
`(2^62, 2^63)` (only primes dividing the leading coefficient are unlucky)
and recovered exactly by CRT up to the smaller of a Hadamard bound and a
root bound (subdiscriminant formula, Fujiwara radius). The PRS runs first and
hands over when its extrapolated cost exceeds the modular estimate, so both
routes are exact and the choice only affects time; positive-root counts stay
on the PRS. Dense degree-100 inputs with 64-bit coefficients drop from about
0.18 s to 7 ms.

For algorithm comparisons, `is_real_rooted_uspensky_bigint_coeffs` uses an
independent exact Uspensky/Descartes path.  It applies a strict Fujiwara root
bound, separates roots into dyadic magnitude bands (using the reciprocal
polynomial below `1`), and applies homographic subdivision with Descartes sign
variations.  It does not use finite fields, floating point, or approximate
roots. The explicit PRS and Uspensky entry points remain available for direct
comparison.

Explicit matrix comparison paths remain available as
`is_real_rooted_bezout`, `is_real_rooted_bezout_squarefree`, and
`is_real_rooted_hermite`.

All interlacing checks use the **Bézout matrix** (Fisk, Cor. 9.145). For
polynomials f (degree d) and g (degree d−1), the Bézout matrix B(f,g) is the
d×d symmetric matrix with (i,j) entry equal to the coefficient of x^i y^j in
`(f(x)g(y) - f(y)g(x)) / (x-y)`.

**Theorem:** f and g are both real-rooted and g strictly interlaces f
if and only if B(f,g) is positive definite.

This reduces interlacing to a single exact matrix definiteness check, avoiding
root isolation entirely. It is 100–400× faster than Sturm chains at degree 15+
for interlacing checks.  The definiteness implementation uses fraction-free
BigInt Bareiss elimination below dimension `30`, and switches to a
CRT-over-prime-fields path for larger matrices.  The modular path reconstructs
the leading principal minors exactly using Hadamard bounds.  For speed
comparisons, the explicit entry points are `is_positive_definite_bareiss`,
`is_positive_definite_modular`, and `modular_leading_principal_minors_bigint`.

Run the local comparison example with:

```bash
cargo run --release -p polytool --features examples --example bench_bareiss_vs_modular_linalg
```

For **same-degree** polynomials, `check_weak_interlacing` reduces to the
deg+1 case by extending one polynomial with a root far to the right
(using the Cauchy bound for root radius). When all coefficients are
positive (all roots negative), multiplying by t suffices, skipping the
Cauchy bound computation.

See `doc/bezout-interlacing.md` for the Mathematica reference implementation.

## Interlacing matrices

Athanasiadis--Wagner's interlacing matrix construction packages a polynomial
sequence or polynomial matrix into an infinite block Toeplitz matrix `Lace(A)`.
For a column vector, total nonnegativity of this infinite matrix is called
full interlacing and implies pairwise interlacing of the entries.  The converse
fails, so this gives a stronger finite-experiment target than checking
ordinary pairwise interlacing.

The crate implements finite truncations through `lace_matrix_i64`,
`lace_matrix_bigint`, and the sequence wrappers
`lace_matrix_sequence_i64` / `lace_matrix_sequence_bigint`.  Exact finite TNN
checks are available with `check_lace_totally_nonnegative_by_minors_i64` and the faster
Neville-elimination wrappers (`check_lace_totally_nonnegative_neville_i64`,
`check_lace_totally_nonnegative_neville_bigint`).  They return `InterlacingMatrixError`;
`InterlacingMatrixError::NotTotallyNonnegative` wraps the `TotalPositivityError`
naming the failing minor or Neville elimination step (the same error type as
`linalg::check_totally_nonnegative_neville` and `linalg::check_total_positivity`).

## Recognizing weighted renewal recurrences

`renewal::recognize_weighted_renewal(&Recurrence)` recognizes
`P_n = sum_j r_j t^j P_(n-1-ell*j)`, with positive integer `ell`,
nonnegative rational `r_j`, `r_0=1`, and an exactly real-rooted seed
`R(z)=sum_j r_j z^j`. It normalizes a constant LHS and combines duplicate
terms. Derivatives, alternating signs and index-dependent coefficients are
conservatively rejected. Failure means this criterion did not apply.

The returned `WeightedRenewal` provides the canonical generator `rows(count)`
for `1/(1-x R(t x^ell))`, and checks supplied initial rows with
`matches_initial_rows(first_index, rows)`. At least `1+ell*degree(R)` rows,
starting at zero, must match. Its paper theorem gives oriented weak
interlacing `P_n << P_(n+s)` for `degree(R)*s <= degree(R)*ell+1`.
`max_interlacing_step()` returns this bound, or `None` for the constant
family. Repeated roots are allowed; no numerical root finding is used.

An example accepts the existing recurrence JSON format on stdin:

```sh
cargo run -p polytool --features examples --example recognize_renewal < recurrence.json
```

Its JSON distinguishes structural recognition from matching initial data.
Neither proves that a recurrence guessed from finite rows holds for the
intended combinatorial sequence. The all-index identity remains a caller
obligation: this Rust feature is not a formal certificate.

## Variable-predecessor recurrences

`renewal::VariablePredecessorRecurrence` represents
`Q_0 = 1`, `Q_n = Q_(n-1) + w(n) t Q_(p(n))` (`n >= 1`) with the predecessor
rule and the weight kept apart from the fixed-offset `RecurrenceTerm`. If
`w(n) >= 0`, `0 <= p(n) < n` and `p` is nondecreasing, every `Q_n` has
nonnegative coefficients and constant term 1, is real-rooted, and
`Q_i << Q_n` for `p(n) <= i <= n`; for `p(n) = max(0, n-L)` this gives
`Q_A << Q_B` whenever `0 <= A <= B` and `B - A <= L` (a window of `L+1` rows,
not derived from transitivity). The paper proof is in
[RealRooted#2037](https://github.com/PerAlexandersson/RealRooted/issues/2037)
and is not Lean checked.

Supported symbolic forms are `PredecessorRule::FixedDelay { delay: L }` with
`PredecessorWeight::Polynomial` (coefficients in ascending powers of `n`) or
`PredecessorWeight::Periodic` (`w(n) = values[(n-1) mod period]`).
`certify()` returns a `VariablePredecessorCertificate` or an error naming a
violating index:

- the delay must satisfy `L >= 1` (symbolic: `p` is nondecreasing and
  `0 <= p(n) < n`);
- a polynomial weight is proven nonnegative on every integer `n >= 1`, never
  sampled: the certificate stores the least integer `c >= 1` such that
  `w(c+m)` has nonnegative coefficients in `m` (so `w >= 0` on `[c, oo)`) and
  the exact values `w(1), ..., w(c-1)`. A negative leading coefficient yields a
  witness beyond the Cauchy root bound. Certificates needing `c > 65536` are
  rejected as not certified;
- a periodic weight has each residue value checked.

`PredecessorRule::Explicit` and `PredecessorWeight::Explicit` lists certify only
the supplied prefix: the certificate scope is `prefix` with `last_index`, the
conclusion says so, and `certify_all_indices()` rejects them.
`verify_certificate` replays a certificate (any valid shift is accepted).
`rows(count)` is the canonical generator (exact `BigRational` rows), and
`recognize_fixed_delay_predecessor(&Recurrence)` recognizes
`P_n = P_(n-1) + w(n) t P_(n-L)` with `w` polynomial in `n`. Note that the
canonical family uses `Q_(max(0, n-L))`, so for `n < L` it adds `w(n) t Q_0`
where a fixed-offset recurrence would use a zero row.

## Conditional theorem matches

`renewal::match_recurrence_theorems(&Recurrence, first_index, rows)` checks a
found or supplied recurrence against `weighted_renewal_window` and
`fixed_delay_predecessor_window` and returns explicit conditional matches plus
rejection reasons. `RecurrenceTheoremReport` (schema
`polytool.recurrence-theorems.v1`) wraps them with the recurrence record and
its `finite_evidence` (`adaptive_search_fit` or `supplied_recurrence`, status
`finite_evidence_only`). Each match lists the exactly checked hypotheses, the
conclusion, the window (`d*s <= d*ell+1`, or `B - A <= L`), the boundary
contract with a finite comparison of the supplied rows (`canonical`,
`canonical_after_relabel` when the first supplied row plays index 0,
`mismatch` or `insufficient_rows`), `remaining_obligations` (always including
the all-`n` validity of the recurrence) and `proof_status:
"paper_proof_not_lean_checked"`.

```sh
polytool recurrence --theorem-matches < rows.txt          # text report
polytool recurrence --json --theorem-matches < rows.txt   # theorem report JSON
polytool recurrence --json < rows.txt | polytool recurrence theorems --recurrence -
```

Default `recurrence` output is unchanged: a match is only noted on stderr, and
`--json` still emits the plain `polytool.recurrence.v1` record. With
`--theorem-matches --json` the record is nested as `recurrence_json`.
`recurrence theorems` exits 0 with a match, 1 without, 2 on invalid input. The
MCP `find_recurrence` response gains the additive `theorem_matches` field, and
the MCP tool `recurrence_theorems` checks a supplied record.

#### Trivially real-rooted sequences

`recurrence::is_trivially_real_rooted(rule, first_index, seeds)` classifies the
*proof* of a recursively defined sequence: the defining recurrence has the
product form `B(n) P_n = A(x,n) P_(n-k)` and `check_product_recurrence_theorem`
proves it (nonzero seeds that are real-rooted, `B(n) != 0` and `A(x,n)`
real-rooted on the whole index range, exactly and uniformly in `n`). It is no
low-degree heuristic and says nothing about a single polynomial, so
`polytool real-rooted`, which sees only polynomials, has no such flag. The flag
appears where the recurrence is known: `trivially_real_rooted` in each
`polytool.recurrence-real-rootedness-theorem.v1` report (true only for a proved
product theorem, and omitted there when false so that older reports keep their
exact serialization), at the top of `polytool.recurrence-proof-discovery.v1`
(`recurrence prove`), and in `polytool.recurrence-theorems.v1`
(`recurrence theorems`, supplied records only). It is false or absent for a
record carrying search metadata, because a fit does not establish the
recurrence.

## Veronese-section lifts

`recurrence::find_veronese_section_lifts(&Recurrence, initial_rows,
first_index, &VeroneseSectionLiftOptions)` recognizes a recurrence-defined
sequence `Q_n(y)` as a coefficient section of a parent sequence `P_n(x)`:

```text
V_(r,j)(P)(y) = sum_k [x^(r k + j)] P(x) y^k,   Q_n = V_(r,j)(P_n)  (n >= n0).
```

The transfer theorem: if `P` is real-rooted with coefficients of one sign
(all roots in `(-inf, 0]`), every section is zero or real-rooted with
nonpositive roots.  The coefficient sequence of `P` is a Pólya frequency
sequence (Aissen--Schoenberg--Whitney, Edrei), and the Toeplitz matrix of
`a_(r k + j)` is the submatrix of the Toeplitz matrix of `a` with rows `r i`
and columns `r k + j`, so it is totally nonnegative as well.

Supported input: derivative-free terms without `(-1)^n` factors and with
coefficients independent of `n`, an absent or nonzero constant denominator, no
inhomogeneous term.  With `Q_m = sum_k c_k(y) Q_(m-k)` and order `d`, the
characteristic polynomial is `chi(L, y) = L^d - sum_k c_k(y) L^(d-k)`.

A parent with monic characteristic polynomial `G(L, x)` (`P_(n+e) = -sum_i
g_i(x) P_(n+i)`) has all `r` sections satisfying the recurrence with
characteristic polynomial `N = Norm_r(G) = prod_(w^r=1) G(L, w x)`, written in
`y = x^r`: `N(E, x^r)` is a multiple of `G(E, x)` with coefficients in
`Q[x^r]`, which commute with taking sections.  `N` is computed exactly as the
determinant of multiplication by `G` on `1, x, ..., x^(r-1)` in
`Q[L, y][x]/(x^r - y)` (cofactor expansion, `r <= 6`).

For each modulus `r = 2..max_modulus` (at most `d`):

1. factor `F(L, x) = chi(L, x^r)` over `Q` (`polytool::factorization`); a
   failure records the modulus in `skipped_moduli`;
2. enumerate the monic divisors `G` of `F`, nonconstant with
   `r deg_L G <= d`, by increasing `L`-degree and then `x`-degree, at most
   `max_parent_candidates` per modulus (`exhausted_budget` when reached);
3. keep `G` when `N` divides `chi` in `Q[y][L]` (the quotient is the reported
   `cofactor`);
4. for each residue `j`, solve the `r e` seed sections `s_(i,a)(y)` of
   `P_(n0+i) = sum_a x^a s_(i,a)(x^r)` from `V_j(P_n) = Q_n` on the first `d`
   rows.  The map is linear with polynomial matrix `O(y)` (column `(i,a)` is
   `V_j` of the rows from the basis seed `x^a` at position `i`), solved by
   fraction-free elimination with row pivoting over `Q[y]`; the seeds must be
   polynomials (`seeds_not_polynomial`), rank below `r e` is not supported
   (`seeds_not_determined`), and the rows from the solved seeds must match all
   `d` identifying rows (`row_mismatch`);
5. check the first `parent_rows_to_check` parent rows exactly (nonzero, one
   coefficient sign, real-rooted after clearing denominators);
6. an order-one parent `G = L - c(x)` gives `P_n = c^(n-n0) P_(n0)`; when `c`
   and `P_(n0)` are real-rooted with coefficients of one sign the lift is
   `proved_product_parent`.  Other parents with passing rows go to the
   shared parent provers (`prove_parent_real_rootedness`, no attestations):
   a polytool proof gives `proved_parent_route`, otherwise the lift is
   `parent_real_rootedness_open` (finite evidence only); a failing row
   gives `parent_row_zero`, `parent_row_mixed_signs` or
   `parent_row_not_real_rooted` with its index.

Why `d` matching rows prove the identity for all `n`: `S_n = V_j(P_n) - Q_n`
satisfies the `chi` recurrence at every target `>= n0 + d` (the sections
satisfy `N`, and `N | chi`), `chi` is monic of order `d`, and `S` vanishes at
the `d` identifying indices, so `S = 0`.  A few further rows are compared as a
defensive self-check.

Example: `Q_(n+2) = 2 Q_(n+1) + (y - 1) Q_n`, `Q_0 = Q_1 = 1` has
`chi = (L - 1)^2 - y`, and `chi(L, x^2) = (L - 1 - x)(L - 1 + x)`.  The norm of
`L - 1 - x` is `chi` itself, the seed is `P_0 = 1`, and the parent is
`(1 + x)^n`: proved.  The conjugate `L - 1 + x` (parent `(1 - x)^n`) is listed
with `parent_row_mixed_signs` at index 1.  The trivial lift `Q_n(x^r)` has a
norm of degree `r d > d` and never appears.  For the even sections of the
Fibonacci polynomials (`chi = L^4 - 2L^3 + L^2 - y`) the parent
`G = L^2 - L - x` with seeds `1, 1` is found with an open status.

Limitations of this version: no `n`-dependent or differential recurrences,
modulus at most 6, undetermined seeds are rejected rather than parametrized,
and only order-one parents are proved.  Natural next steps are proved parent
templates of higher order (for example interlacing-preserving matrix
recurrences), parameterized seeds when `O(y)` is rank deficient, and an exact
replay format for the identification certificate.  The CLI command is
`polytool recurrence veronese-lifts`; the MCP tool is
`find_veronese_section_lifts`.

### Certifying one candidate (v2)

`recurrence::certify_veronese_section_lift(&input, rows, n0, &candidate,
&options)` certifies a candidate `Q_n = lambda(n) V_(r,j)(P_(n+s))` for an
input with index-dependent coefficients, derivatives on earlier rows and a
denominator `f(n, y)` (its leading row carries no derivative), and a parent
whose leader is free of `x`.  Bounds: `r <= 4`, `|s| <= 4`, derivative order
at most 6, at most 10000 operator terms, at most 64 compared rows; hitting one
is a typed error.

**Transport.**  Write `P(x) = sum_(a<r) x^a F_a(x^r)`, `y = x^r`; an
operator matrix acts by `(A F)_b = sum_a A[b][a] F_a`.  Multiplication by `x`
is `X` with `X[0][r-1] = y` and `X[b][b-1] = 1`; differentiation is `DD` with
`DD[b][b+1] = (b+1) + r y D_y` (`b < r-1`) and `DD[r-1][0] = r D_y`; `n` and
`S` act diagonally.  Since `DD X - X DD = I`, the map
`phi(sum c(n, x) D^d S^i) = sum c(n, X) DD^d S^i` is a homomorphism of Ore
algebras, and the sections of `(L P)_n` are `(phi(L) F)_n`.  In Euler form,
`x^s a(n, theta_x)` sends component `b` to `(b + s) mod r` with the factor
`y^floor((b+s)/r) a(n, r theta_y + b)`.  These conventions are tested against
direct section computations on rows.

**Gauge.**  With `lambda(n)/lambda(n-1) = a(n)/b(n)` (checked nonzero for
every `n > n0`, and `lambda(n0) != 0`), the parent relation
`sum c_(i,d)(n, x) D^d P_(n+i) = 0` (leader `g(n) S^k`) becomes
`sum c_(i,d)(n+s, x) prod_(t=i+1..k) a(n+t) prod_(t=1..i) b(n+t) D^d P~_(n+i) = 0`
for `P~_n = lambda(n) P_(n+s)`; its leader stays free of `x`.

**Pseudo-division.**  `e_j^T M` (`M` the input rule as a relation at base `n`)
is divided by `Phi = phi(L~)`, whose shift-`k` part is `g~(n) S^k I`: at
every level `m` from the top shift of the row down to `k`, multiply the
remainder (and the recorded quotients) by `g~(n + m - k)` and subtract
`c o S^(m-k) o Phi` for its coefficient row `c` of `S^m`
(`ore_algebra::right_pseudo_division_of_row`).  The result is
`w(n) e_j^T M = sum_nu H_nu S^nu Phi + R`, `R` of shift `< k`, rechecked with
exact operator arithmetic.

**Soundness.**  The first rows (at least the `K` identifying rows) are
compared exactly; a difference refutes the candidate at that index.  With
`R = 0`, `w(n) (M V_j(P~))_n = sum_nu H_nu (phi(L~) F~)_(n+nu) = 0` at every base
`n` where `L~` holds (`n >= max(n0, p0 + Kp - k - s)`).  `w` depends on `n`
only; its integer roots, and the bases between `n0 + K - R` and that bound,
are evaluated exactly on the compared rows.  So `V_j(P~)` satisfies `M`
wherever `Q` does (bases `n >= n0 + K - R`); the difference `S = Q - V_j(P~)`
then satisfies `f(m, y) S_m = (earlier rows)` for every target `m >= n0 + K`,
`f(m, .)` is never the zero polynomial there (checked from the exact integer
roots of its coefficients), and `S` vanishes at the identifying rows, so
`S = 0`.  With `R != 0` the identity is only `supported_by_rows`.

**Parent.**  The parent statement (every used `P_m` is zero or real-rooted
with coefficients of one sign) is proved by a periodic product
`P_(n+k) = c(x) P_n`, by `match_recurrence_theorems` with a canonical
boundary, or by a root-domain claim of `transform_recurrence` (maps: identity,
`f_polynomial` and `reversal` with a degree schedule fitted to the first rows,
the inverse `f`-map; accepted only for an unconditional all-index claim that
the source is real-rooted in an interval ending at or below 0), and then by
the three-term and Liu--Wang theorems with the root region `(-inf, 0)`, the
Liu--Wang derivative-lag theorem (roots in `(-inf, 0]`), the Ma--Wang
interval theorem when its interval `[L, U]` has `U <= 0` (next section) and
the iterated-preserver theorem when its region is `(-inf, 0]`.  The root-domain menu is repeated with the parent's first index
moved one to three rows later (the skipped rows are among the parent rows
checked exactly, each zero or real-rooted with one-signed coefficients), and
both theorems move their own induction start the same way.  The Eulerian
parent A008292 is proved by the `f_polynomial` route
(and by Liu--Wang without it), the Narayana parent A001263 by the three-term
route and the type-B Eulerian parent A060187 by Liu--Wang.  A caller
attestation matching the parent record exactly gives a conditional verdict,
and so does a bundled OEIS catalog entry flagged `lean_proved` whose rule,
first index and initial rows equal the parent exactly (label
`oeis_catalog:<A-number>:lean_proved`).  The flag gives real-rootedness only,
so this route also proves that every row has coefficients of one sign: the
seeds are nonnegative, the leader is free of `x` and positive, no term has a
factor `(-1)^n`, and for every offset `r` and shift `e` the combined weight
`W_(r,e)(n, s)` that carries the coefficient of `x^s` of `P_(n-r)` to the
coefficient of `x^(s+e)` is nonnegative for every `n` from the first computed
index and every `s` up to an inductive degree bound `alpha + beta (n - r)`;
nonnegativity is shown by nonnegative coefficients in a falling-factorial
basis.
A checked parent row that fails refutes the parent statement.

Examples (tests): the even sections of the Eulerian polynomials satisfy a
monic order-3 successor recurrence with second derivatives on the earlier
rows; its forward certificate and the `f_polynomial` parent proof give
`proved`.  The even Narayana sections satisfy an order-4 recurrence with a
leader depending on `y` (multiplier `w(n) = (n+3)(n+4)(n+5)`); the identity is
certified and the order-two Narayana parent is proved by the three-term route,
so they are proved too, as are the even type-B Eulerian sections.  Gauged and shifted
binomial sections (`V_(2,0)((1+x)^n)/n!`, `2^n V_(3,1)((1+x)^(n+2))`) are
proved.

Limitations: inputs whose leading row carries a derivative, the reverse
(reconstruction) certificate, candidate search and Lean replay are not part
of this stage.

## Real-rootedness theorems for recurrences

`recurrence::check_three_term_recurrence_theorem`,
`recurrence::check_liu_wang_theorem`,
`recurrence::check_liu_wang_derivative_lag_theorem`,
`recurrence::check_liu_wang_three_term_theorem` and
`recurrence::check_ma_wang_interval_theorem` take a rule
`f(n) P_n = sum c_(k,d)(n, x) D^d P_(n-k)` (`f` free of `x`, no `(-1)^n`
factors, no inhomogeneous term), a first index and `K` seed rows; the rule
applies from `N = first_index + K` on, the induction starts at the last
seeds, and earlier seed rows are checked exactly.  Every hypothesis on a
rational function of `n` over `[N, inf)` is decided by the index sign checker
(below), whose failure index is the reported witness; statements about rows
are exact (`is_real_rooted_bigint_coeffs`, the Bezout interlacing test,
Taylor shifts and Descartes' rule).

**Three-term recurrences.**  For `Q_n = (a_n y + b_n) Q_(n-1) - c_n Q_(n-2)`
(`n >= N`) with leading coefficients `L_n` and monic rows `p_n = Q_n / L_n`,
`p_n = (y - alpha_n) p_(n-1) - beta_n p_(n-2)` with `alpha_n = -b_n / a_n`,
`beta_N = c_N L_(N-2) / (a_N L_(N-1))` and `beta_n = c_n / (a_n a_(n-1))` for
`n > N`.  Hypotheses: `a_n != 0`; `beta_N > 0` (exact) and `beta_n > 0`
(checker); `Q_(N-2)`, `Q_(N-1)` with simple real roots, degrees `e`, `e + 1`,
strictly interlacing.  Then each `p_n` has simple real roots strictly
interlaced by those of `p_(n-1)`: at the roots `xi_1 < ... < xi_m` of
`p_(n-1)`, `p_n(xi_i) = -beta_n p_(n-2)(xi_i)` alternates in sign with
`p_n(xi_m) < 0` (zero separation for orthogonal polynomials, Szegő,
*Orthogonal Polynomials*, §3.3; for the seeds `1`, linear this is the setting of
Favard's theorem).  The rule `f P_n = c_1 P_(n-1) + c_2 P_(n-2)` is matched
when `deg_x c_1 <= 1` and `c_2 = gamma(n) w(x)`: with `w` constant `Q = P`;
with `w = kappa (x + v_0)^2`, `Q_n(y) = y^(d_n) P_n(1/y - v_0)`,
`d_n = deg P_(N-2) + n - N + 2`, satisfies the three-term recurrence with
`a_n`, `b_n` the coefficients of `c_1 / f` in the basis `1, x + v_0` and
`c_n = -kappa gamma / f`.  Since `P_n = L_n prod (1 - y_i (x + v_0))` over
the roots `y_i` of `Q_n`, `P_n` is then real-rooted with simple roots
(`deg Q_(N-2) = deg P_(N-2)` is checked).  The Narayana rule
`(n+1) N_n = (2n-1)(1+x) N_(n-1) - (n-2)(1-x)^2 N_(n-2)` becomes a Jacobi-type
recurrence with `alpha_n = -1/2` and `beta_n = n(n-2)/(4(2n-1)(2n-3))`.

**Root regions.**  An open region `(l, u)` for `P` becomes an open interval
`(s, t)` for `Q` (identity, or the decreasing map `x -> 1/(x + v_0)` when the
region avoids the pole; an infinite end maps to `0`, outside the open image,
so every root `y_i` is nonzero and `deg P_n = d_n`).  "Every root of every
`p_n` is `< t`" holds when both seeds have every root `< t` (Taylor shift and
Descartes), the computed rows have `p_n(t) > 0`, and a rational `g(n)`
satisfies `g(n) > 0` for `n >= N`, `r_N >= g(N)` for
`r_n = p_n(t) / p_(n-1)(t)`, and `(t - alpha_n) - beta_n / g(n-1) - g(n) >= 0`
for `n > N`: then `r_n = (t - alpha_n) - beta_n / r_(n-1) >= g(n) > 0`, and a
monic `p_n` strictly interlaced by `p_(n-1)` (all roots `< t`) has at most one
root `>= t`, which `p_n(t) > 0` excludes.  Candidates: the exact ratio when
the computed ratios fit a rational function of degrees at most `(2, 2)`
(Laguerre, Legendre), and `(t - alpha_n) / 2`,
which is the classical chain-sequence bound
`beta_n <= (t - alpha_(n-1))(t - alpha_n) / 4` (Chebyshev, Narayana).  A
failed candidate is not a disproof; a computed row with `p_n(t) <= 0` is.  The
lower end uses the reflected rows `(-1)^(deg) p_n(-y)`.

**Liu--Wang.**  L. L. Liu and Y. Wang, Adv. in Appl. Math. 38 (2007),
Theorem 2.1: if `F = a f + b g`, `deg F` is `deg f` or `deg f + 1`, `f`, `g`
real-rooted with `g ⪯ f`, `F` and `g` have leading coefficients of one sign
and `b(r) <= 0` at every zero `r` of `f`, then `F` is real-rooted and
`f ⪯ F`.  Their Corollary 2.4 takes `g = f'` for sequences with nonnegative
coefficients.  `check_liu_wang_theorem` replaces nonnegativity by an exact
induction keeping every root in `(-inf, 0)`: for
`P_n = a_n(x) P_(n-1) + b_n(x) P'_(n-1)` with `deg a_n <= 1`, `deg b_n <= 2`,
`P_(N-1)` real-rooted with roots `< 0` and degree `d`, it checks
`lambda_n = [x] a_n + (d + n - N) [x^2] b_n > 0` (degree step, leading
coefficients of one sign), `b_n(0) = 0`, `b_n(x) <= 0` on `(-inf, 0)` (for
`b_n = gamma(n) w(x) / f(n)` with `w` of one sign there, a sign of
`gamma / f`; otherwise the sufficient test `(-1)^k [x^k] b_n <= 0`), and
`a_n(0) > 0`.  Then interlacing leaves at most the largest root of `P_n` at or
right of `0`, and `P_n(0) / lead P_n = (a_n(0) / lambda_n) P_(n-1)(0) /
lead P_(n-1) > 0` excludes it.  Type-B Eulerian:
`B_n = (1 + (2n-3) x) B_(n-1) + 2x(1-x) B'_(n-1)` (catalog indexing) has
`lambda_n = 1`, `a_n(0) = 1`, `b_n = 2x(1-x)`.

**Liu--Wang derivative lag.**  `check_liu_wang_derivative_lag_theorem`
takes `f(n) P_n = c_0 P_(n-1) + c_1 P'_(n-1) + c_2 P_(n-2)` with
`deg_x c_0 <= 1`, `deg_x c_1, deg_x c_2 <= 2`; write `A_n = c_0 / f`,
`V_n = c_1 / f`, `W_n = c_2 / f`, `d = deg P_(N-1)`,
`lambda_n = [x] A_n + (d + n - N) [x^2] V_n` and `mu_n = [x^2] W_n`.
Hypotheses for `n >= N`: `P_(N-2)`, `P_(N-1)` real-rooted with roots `< 0`,
degrees `d - 1`, `d`, leading coefficients of one sign, strictly interlacing
(Bezout); `lambda_n > 0` (or, when `mu != 0`, `lambda_n, mu_n >= 0` and
`lambda_n + mu_n > 0`); `V_n(0) = W_n(0) = 0` and `A_n(0) > 0`;
`V_n, W_n <= 0` on `(-inf, 0)`, and `V_n < 0` there for every `n` or
`W_n < 0` there for every `n`.  Induction with positive leading
coefficients: the coefficient of `x^(D+1)` is
`lambda_n lead P_(n-1) + mu_n lead P_(n-2) > 0`; `P_n(0) =
A_n(0) P_(n-1)(0) > 0`; at the roots `r_1 > ... > r_D < 0` of `P_(n-1)`,
`P'_(n-1)(r_i)` and `P_(n-2)(r_i)` have the sign `(-1)^(i-1)` (strict
interlacing), so `P_n(r_i) = V_n(r_i) P'_(n-1)(r_i) + W_n(r_i) P_(n-2)(r_i)`
has the sign `(-1)^i`; with `P_n(0) > 0` and the sign at `-inf` this gives
`D + 1` roots in `(-inf, r_D)`, the gaps and `(r_1, 0)`: `P_n` has simple
roots `< 0`, strictly interlaced by those of `P_(n-1)`.  For a real-rooted
row with a positive leading coefficient, roots `< 0` is the same as
nonnegative coefficients and a positive value at `0`, which the Lean
statements (`derivLag_strictInterl_of_nonnegCoeffs`, route `halfGrowth`;
`threeTerm_interlaces_of_nonnegCoeffs`, route `sign`, when `V = 0`) assume
row by row and the induction proves.  Conditions "for every `x < 0`" are
decided for separable `c = gamma(n) w(x)` with `w` of one sign on
`(-inf, 0)` by the sign of `gamma / f`, otherwise by the sufficient test
`(-1)^k [x^k] c / f <= 0` (one of them `< 0` for the strict form) after
`x = -t`.  **Gauge by `x^e`:** when `x^e` divides `P_(N-2)` and `P_(N-1)`
and `V_n(0) = 0`, it divides every later row (`x^(e-1)` divides
`P'_(n-1)`, `x` divides `V_n`), and `Q_n = P_n / x^e` satisfies
`Q_n = (A_n + e V_n / x) Q_(n-1) + V_n Q'_(n-1) + W_n Q_(n-2)`; the theorem
for `Q` gives every root of `P_n` in `(-inf, 0]` and weak interlacing of
consecutive `P_n` (common root `0`).  Earlier seed rows may be zero (they are
named in the conclusion, and the interlacing claim is not extended over
them).  Derangement excedances (A271697): `P_1 = 1`, `P_2 = 0`,
`P_n = (n-2) x P_(n-1) + x(1-x) P'_(n-1) + (n-2) x P_(n-2)`; the start moves
two rows to `P_3 = x`, `P_4 = x + x^2`, and the quotients are the A046739
rows.  Not covered: the half-growth degree law `D0 + (n + e)/2` (plateaus;
`check_liu_wang_three_term_theorem` covers it with weak interlacing),
and lag coefficients of the wrong sign, such as binomial Eulerian (A046802,
`W_n = (1 - n) x`). A [residue bound](eulerian-residual.md#levels-of-the-binomial-eulerian-polynomials)
handles A046802 directly.

**Liu--Wang three-term.**  L. L. Liu and Y. Wang, Adv. Appl. Math. 38
(2007) 542-560, Theorem 2.1: for `F = a f + b g` with `deg F` in
`{deg f, deg f + 1}`, `f, g` real-rooted, `g << f` (weak), `F` and `g` with
leading coefficients of one sign and `b(r) <= 0` at the roots of `f`, `F` is
real-rooted and `f << F` (Theorem 2.3: several interlacers, here `P'_(n-1)`
and `P_(n-2)`).  `check_liu_wang_three_term_theorem` iterates it (Corollary
2.4) for `f(n) P_n = c_1 P_(n-1) [+ c_d P'_(n-1)] + c_2 P_(n-2)` from the last
two seeds (checked exactly: real-rooted, degree step `0` or `1`, weak
interlacing).  After normalizing the signs (rows times `-1` or `(-1)^n`, so
`A_n` and `V_n` change sign) the degree law is a finite state machine on
`deg P_(n-1) - deg P_(n-2)` in `{0, 1}`: each reachable step gives
`l_n = u_n l_(n-1) + v_n l_(n-2)` for the leading coefficients (with
`u_n = [x^k] A_n + deg P_(n-1) [x^(k+1)] V_n`), and `l_n > 0` follows from
`u_n, v_n >= 0`, `u_n + v_n > 0` (with `deg P_(n-1)` replaced by its value at
the seeds and `[x^(k+1)] V_n >= 0` when the schedule has two states), or, on
one state, from a positive-ratio induction `l_n / l_(n-1) >= g(n) > 0`
(`v_n <= 0`, `u_n + v_n / g(n-1) - g(n) >= 0`).  The sign condition holds
when `B_n` (and `V_n`) is `<= 0` everywhere (degree `0`, or degree two with
`p_2, p_0 <= 0` and `p_1^2 <= 4 p_2 p_0`; a vanishing discriminant is
Proposition 3.3), or on `x <= 0` together with a root location: seeds with
roots `< 0` and `P_n(0) > 0` for every `n` (the same positive-sequence
tests on `p_n = A_n(0) p_(n-1) + B_n(0) p_(n-2)`, `V_n(0) = 0`; since
`P_(n-1) << P_n` puts every root but the largest at most the largest root of
`P_(n-1)`, `P_n(0) > 0` excludes a largest root `>= 0`), or nonnegative
coefficients of the seeds and of `A_n, B_n, V_n`.  Windows (no derivative
term): `B_n <= 0` on `W` (Taylor-shift monomial tests, or convexity with
`B_n(L), B_n(U) <= 0`), `A_n > 0`, `B_n >= 0` right of `U` (then
`F(x) = a f + b g > 0` there), and, with full growth, `A_n < 0`, `B_n >= 0`
left of `L` (then `(-1)^(deg g) F(x) > 0`), and seeds with roots in `W`.
Coordinates: `P_n / x^m` (same rule; with a derivative term `A_n + m V_n / x`),
the reversal at the nominal degree `deg P_(N-2) + n - N + 2` (an upper
bound for `deg P_n`; `x A_n(1/x)` and `x^2 B_n(1/x)` are polynomials) and a
gauge `P_n / (x + v)^(e + n - N + 2)` with `x + v` dividing `c_1` and
`(x + v)^2` dividing `c_2`; the last two give real-rootedness and a root
region of `P_n`, but no interlacing claim.  A failed sufficient test is not
a disproof.  Covered: Lucas and Fibonacci-type rows (A034807, A061896),
A008306, the Narayana-type squares (A084534), Legendre-type gauges
(A090452, A109983), windows (A209599, A236076) and the half-growth
derivative-lag rows A008299, A124324, A136011, A358623.  Not covered:
A235706 (the power of `x` dividing `P_n` grows with `n`) and A039692
(`B_n(-1) > 0` at the common root `-1`).

**Ma--Wang interval step.**  S.-M. Ma and Y. Wang, Electron. J. Combin. 15
(2008) R17, Theorem 2 and Corollary 3, in the closed two-endpoint form of
RealRooted (`affineEndpointStep_closed`, with
`affineEndpointStep_roots_mem_Icc_iff` and the multiplicity updates
`affineEndpointStep_rootMultiplicity_zero`, `_neg_one`): for `p` real-rooted
with every root in `[-1, 0]` and `a > 0`, `F = (a y + c) p + y (y + 1) p'` has
degree `deg p + 1`, is real-rooted, `p` interlaces `F`, every root of `F` lies
in `[-1, 0]` iff `c + m_0 >= 0` and `a + m_(-1) - c >= 0` (the endpoint
multiplicities of `p`), and each multiplicity grows by one exactly when its
expression vanishes.  For `f(n) P_n = c_0(n, x) P_(n-1) + gamma(n) (x - L)
(x - U) P'_(n-1)` (`L < U` rational, `h = U - L`), the substitution
`x = U + h y` turns the right side into `(gamma / f) h [(a_n y + c_n) g +
y (y + 1) g']` with `g(y) = P_(n-1)(U + h y)`, `a_n = [x^1] c_0 / gamma` and
`c_n = c_0(n, U) / (h gamma)` (a nonzero factor moves no root; a negative
leading coefficient is handled by linearity).  The hypotheses are
`a_n > 0` (sign checker) and the thresholds
`E_U(n) = c_0(n, U) / (h gamma) + m_U(n) >= 0`,
`E_L(n) = -c_0(n, L) / (h gamma) + m_L(n) >= 0` with `m(N)` read off the last
seed and `m(n + 1) = m(n) + [E(n) = 0]`.  Since `m` never decreases, the
sign checker proving `e(n) + m >= 0` from some index on settles the rest;
otherwise its smallest failing index `i` is either reached without a zero of
`e + m` in between (an exact failure: by the equivalence, `P_i` has a root
outside `[L, U]`) or the first zero `j` is a hit, after which the test
restarts at `(j + 1, m + 1)`.  For `e(n) = e_0 - d n` affine with `1/d` a
positive integer and `E` a nonnegative multiple of `d`, `E` stays in
`d Z_(>= 0)` forever (it drops by `d` per step and a hit raises `0` to
`1 - d`), which proves the infinite hit sequence of the affine-parameter
family `(n + 1) P_(n+1) = (a x + b - d n) P_n + x (x + 1) P_n'` with `b = s d`
(the ceiling-division multiplicity of `MaWang.affineEndpointSequence`); a
misaligned lattice (for example `b = d = 2/5`) fails at an exact index.  An
end of the certified interval is closed unless no row can have a root there.

**Iterated preservers.**  For a first-order rule `P_n = T_n(P_(n-1))`,
`T_n = (1/f(n)) sum_d c_d(n, x) D^d`, let `g(x)` be the monic gcd of all
`n^i`-coefficients of all `c_d`.  For each split `g = x^k g_k` the operator
`x^k (1/g) sum c_d D^d` is matched against the preserver menu (no
derivatives: the identity; coefficients free of `x`: `phi(n, D)`; the Euler
form `x^J L = sum_s x^s a_s(theta)` with one level: `f(n, theta)`, with two
levels of `theta`-degrees 2 and `<= 1`: the Euler step; one monomial
`kappa(n) x^m D^j`; `kappa(n) D^j x^m`), and the remaining index factors form
`h(n, x)`; a candidate is kept only when `q delta_S sum c_d D^d = f (g_k H)
o S_num` holds in the Ore algebra.  If `S_n` maps rows with roots in a
closed region `R` to zero or such rows (the menu theorem, its side
conditions for every `n >= N`, and the region transfer: the menu image of
`(-inf, 0]` inside `(-inf, 0]`; for `[0, inf)` also commutation up to sign
with `x -> -x`, true for `f(theta)`, `x^m D^j`, `D^j x^m`; for the line the
menu theorem on the line), `a_n = g_k h` has every root in `R` and
`Lambda(n, e) = sum_(deg c_d - d = delta) lead_x c_d(n) e^(d falling)`
does not vanish at `e = deg P_m + delta (n - 1 - m)`, then induction from the
last seed row `P_m` keeps every row nonzero and real-rooted in `R` (the roots
of a product are those of its factors).  For `S_n = id` and `delta = 1` the
new root of `a_n` gives the weak interlacing `P_(n-1) ⪯ P_n`.

**Moving the induction start.**  The theorems fail when the first rows do
not behave like the later ones, for example the Eulerian `A_0 = A_1 = 1`
(`lambda_1 = 0`) or three-term seeds of equal degree.  When the check at the
supplied seeds is neither proved nor not applicable, it is repeated with
`1, ..., maximum_start_delay` (default 3) further rows, generated by the
rule, passed as seed rows.  The family is unchanged, and every seed row before
the theorem's own induction start is checked exactly (nonzero, real-rooted,
in the certified region), so the conclusion covers every
`n >= first_index`.  The interlacing claim is extended back over the moved
rows only as far as consecutive rows are checked to interlace exactly.  The
report records `start_delay` and `verify()` replays that delay.

Not covered yet: Liu--Wang with several interlacers beyond `P'_(n-1)` and
`P_(n-2)`, a gauge `P_n -> lambda(n) P_n` or affine change of `x` before
matching, and interlacing-preserving matrices for vector recurrences.

## Symmetric-companion lifts

`recurrence::find_symmetric_companion_lifts(&Recurrence, initial_rows,
first_index, &SymmetricCompanionLiftOptions)` inverts the symmetric
decomposition: given a scalar recurrence `M` and seeds for a palindromic
sequence `A_n` (symmetric at `d_n = d_(n0) + (n - n0)`, an ambient index that
allows degree deficits and zero rows), it looks for a parent rule

```text
P_(n+1) = (a_n + b_n x) P_n + c_n x (1 - x) D P_n,   P_n = A_n + x B_n.
```

With `delta_n = b_n - a_n - c_n d_n`, `epsilon_n = c_n - delta_n` and
`H(d, a, c) f = [a + (a + c d) x] f + c x (1 - x) f'`, the decomposition
evolves as `A_(n+1) = U_n A_n + epsilon_n x B_n`,
`B_(n+1) = delta_n A_n + V_n B_n` with `U_n = H(d_n, a_n, c_n)` and
`V_n = H(d_n - 1, a_n + delta_n, c_n)`.  Eliminating
`B_n = R_n / (epsilon_n x)`, `R_n = A_(n+1) - U_n A_n`, gives the operator

```text
E = eps_n S^2 - [eps_n U_(n+1) + eps_(n+1) Vt_n] S
    + [eps_(n+1) Vt_n U_n - eps_n eps_(n+1) delta_n x],   Vt_n = V_n - c_n (1 - x).
```

**Search.**  `a_n`, `c_n`, `epsilon_n` are exact rational polynomials of
degree at most `max_parameter_degree_in_n` (0 or 1), tried in increasing
degree on `fit_rows` rows.  `R_n(0) = 0` fixes `a_n` by exact interpolation of
`A_(n+1)(0) / A_n(0)` (an unknown when every constant term vanishes; ratios
that fit no polynomial of the degree are an obstruction).  Substituting `B` in
the second equation gives `G_n = eps_n R_(n+1) - eps_(n+1) Vt_n R_n -
eps_n eps_(n+1) delta_n x A_n = 0`, of degree at most three in the unknown
coefficients with an `epsilon` factor in every monomial.  Its `x`-coefficients
form a homogeneous linear system in those monomials (at most
`max_linearized_monomials` columns).  A one-dimensional exact kernel gives the
point directly (scale from `t k[e]^2 = k[e^2]`, coordinates `k[v e] / k[e]`,
full consistency check).  Otherwise the independent equations, together with
`z epsilon(n0) = 1`, are solved exactly: lex Gröbner basis (Buchberger), the
rational roots of its univariate element (`polytool::factorization`),
substitution and recursion, within `max_groebner_steps`.  A positive
dimensional system or a budget stop is reported as `underdetermined` or
`budget_exceeded` (`exhausted_budget`).  The search finds rational solutions
only, and it stops after the first degree with a certified lift.

**Certificate.**  `verify_symmetric_companion_certificate` replays a recorded
certificate without the search.  It recomputes `E`, the companion seed and the
parent from the parameters, then establishes for every `n >= n0`:

1. `(E A)_n = 0`: an exact Ore-algebra identity `g(n) E = sum_nu H_nu S^nu M`
   (right division when `M` has a constant leader, `g = 1`; for an order-two
   source with an `x`-free leader `f`, `f(n + 2) E = eps_n M`).  `M` holds at
   every base whose leading row the source rule generates; the remaining
   bases and the roots of `g` are checked on exact rows.
2. `eps_n != 0` on the domain (the exact index sign checker); a vanishing
   coupling is `unsupported`, never cancelled.
3. `R_n(0) = 0`: the derivative terms of `E` vanish at `x = 0` and the
   projection factors as `(eps_n S - g_n) o (S - a_n)`, so
   `w_n = A_(n+1)(0) - a_n A_n(0)` satisfies `eps_n w_(n+1) = g_n w_n`; with
   `w_(n0) = 0` it vanishes identically.
4. The second equation: `(E A)_n = eps_n E_(n+1) + eps_n eps_(n+1) x F_n -
   eps_(n+1) Vt_n E_n` (with `E_n`, `F_n` the residuals of the two equations)
   is checked as two operator identities (the `B` component is
   `Vt_n x = x V_n`); with `E_n = 0` by definition, `F_n = 0`.
5. Symmetry by induction on pairs from the two seeds, since `H(d, a, c)` maps
   symmetric-at-`d` to symmetric-at-`(d + 1)` and `x` adds two; `d_(n0) >= 1`.
6. The collapse identities `L_n = U_n + delta_n x`,
   `L_n x = eps_n x + x V_n` give the parent rule.

A row replay of `self_check_rows` indices is a defensive check only.

**Real-rootedness.**  For `d >= 1`, `r >= 0` and `0 <= eta <= c`, the step
`(a, b) -> (H(d, r, c) a + (c - eta) x b, eta a + H(d - 1, r + eta, c) b)` maps
pairs with nonnegative coefficients, `deg a <= d`, `deg b <= d - 1` and
`b <= a` to such pairs (partial fractions of `b / a` give `R' <= 0` and
`R + x R' >= 0`, which control the sign of `b+` at the roots of `a+`; boundary
cases by limits), and `a + x b` is then real-rooted (Brändén--Solus,
arXiv:1808.04141, Theorem 2.6).  The route applies when the identity is
certified, `a_n >= 0` and `0 <= delta_n <= c_n` for all integers `n >= n0`
(decided exactly by the index sign checker, below), `d_(n0) >= 1`, and `A_(n0)`, `B_(n0)` are
nonnegative with `B_(n0) <= A_(n0)`.  Here `f <= g` is directed weak
interlacing with `g` holding the rightmost root, which for nonzero rows is
`check_weak_interlacing(f, g) == Some(true)`; a zero member is accepted when
the other is real-rooted.  Real-rootedness of the parent alone is never used
for `A_n`.

Worked fixture (Ma--Ma--Yeh--Yeh, arXiv:2102.00899): the symmetric parts of
the `1/k`-Eulerian polynomials, given only their eliminated recurrence and
`A_2 = 1 + x`, `A_3 = 1 + (3k + 1) x + x^2`, give `a_n = 1`, `b_n = k n`,
`c_n = k`, `delta_n = k - 1`, `epsilon_n = 1`, `B_2 = k - 1`, `P_2 = 1 + k x`
for `k = 1` (zero companion), `2`, `3/2`, and the theorem applies.  With
`A_3 = 1 + 8x + x^2` and `k = 2` the same rule with `B_2 = 2` is a separately
valid certificate.

Limitations: parameters of degree at most one in `n`; only rational
solutions; a derivation of `E` from orders other than one (with a constant
leader) or two is not attempted, which leaves the identity a `candidate`; no
CLI or MCP adapter and no integration into `search_representations` yet.

## Hadamard-factor lifts

`recurrence::find_hadamard_factor_lifts` looks for
`Q_n = lambda(n) sum_k u(n, k) p(n, k) x^k` with `u` from a menu of binomials,
factorials and rising factorials (and products of two), and a parent `P` with
a smaller rule found by the bounded exact search on the quotient rows.

**Conjugation.**  Write the input relation `M` (leader shift `R`) in
Laurent--Euler form `sum x^s m_(i,s)(n, theta) S^i`, `theta = x D`, `s` possibly
negative.  For `U = lambda u` and any rows `P`, the coefficient of `x^k` in
`(M (U ⊙ P))_n` is `E(n, k) = sum m_(i,s)(n, k - s) U(n + i, k - s)
p(n + i, k - s)`.  Every factor is a product of Gamma atoms `Gamma(n + c)`,
`Gamma(k + c)^(+-1)`, `Gamma(n - k + c)^(-1)` (with `1/Gamma = 0` at the
poles), so `rho = U(n + i, k - s) / U(n + R, k)` is a quotient of products of
linear factors.  With `D` the least common multiple of the denominators,
`M''` has the terms `x^(s + J'') (D rho)(n, theta + s) m_(i,s)(n, theta) S^i`.
The conjugation lemma: for `n >= n0`, `k >= 0`, if `U(n + R, k) != 0` then
`D(n, k) != 0` and `D E = U(n + R, k) [x^(k + J'')](M'' P)_n`; otherwise
`E(n, k) = 0`.  It holds under per-atom conditions that rule out the boundary
problems: `Gamma(n + c)` needs `n0 + c >= 1`; `1/Gamma(k + c)` with integer
`c <= 0` (zero at small `k`) needs every `s >= 0`; `Gamma(k + c)` with integer
`c` needs `c >= 1` and every `s <= c - 1`; non-integer `c` needs nothing;
`1/Gamma(n - k + c)` (zero above the support) needs every `i + s <= R`;
`Gamma(n - k + c)` is not supported.  When they fail the identity is reported
as `supported_by_rows`.  The values of `p` where `u = 0` never matter.

**Certificate.**  `M''` is pseudo-divided by the parent relation `L` (leader
`g(n) S^k` free of `x` and `D`): `w(n) M'' = sum H_nu S^nu L + r`.  A nonzero
remainder is removed by a row annihilator `A(n)` of the parent, with
`mu r = Z A` by right pseudo-division and `mu = c(n) p(x)` (`c` is folded into
`w`):

- a product parent `g(n) P_(n+1) = a(n) c(x) P_n` with seed `f`: its rows are
  annihilated by `A(n) = c f D - ((n - n0) c' f + c f')` (`A(n0) f = 0`,
  `A(n + 1) c = c A(n)`);
- any first-order parent `g(n) P_(n+1) = T(n) P_n`: an invariant annihilator,
  certified by an exact identity `nu(n, x) A(n + 1) T(n) = B(n) A(n)` and
  `A(s) P_s = 0` at the first used base `s`.  By induction
  `g(n) nu(n, x) (A P)_(n+1) = B(n) (A P)_n = 0`, and `g(n) != 0` (parent leader,
  decided exactly), so `(A P)_(n+1) = 0` unless `nu(n, .)` is the zero
  polynomial; at those finitely many integer `n` (roots of the gcd of the
  `x`-columns of `nu`) `(A P)_(n+1) = 0` is checked exactly.  The candidate is
  a right gcd of `r(n)` and `r(n + 1) T(n)` over `Q(n, x)`, iterated until the
  step is a left multiple, with common bivariate coefficient factors removed;
  only the exact identities enter the proof.

- a parent of any order `k`, `g(n) P_(n+k) = sum_(i < k) T_i(n) P_(n+i)`
  (`L = g(n) S^k + sum_(i < k) C_i(n) S^i`, `T_i = -C_i`): an invariant
  annihilator system on the row windows `(P_n, ..., P_(n+k-1))`.  Its
  generators are operators `A^(l) = sum_(i < k) A^(l)_i(n) S^i` of shift
  below `k`; the companion step maps `A` to
  `N(A) = g(n) S A - A_(k-1)(n + 1) L`, of shift below `k`, with
  `(N(A) P)_n = g(n) (A P)_(n+1)` wherever `L` holds.  The certificate records
  exact identities `nu_l(n, x) N(A^(l)) = sum_j B_(l,j)(n) A^(j)` and
  `(A^(l) P)_s = 0` for every `l` at the first used base `s`.  By induction
  `g(n) nu_l (A^(l) P)_(n+1) = sum_j B_(l,j) (A^(j) P)_n = 0`, so
  `(A^(l) P)_(n+1) = 0` unless `nu_l(n, .)` is the zero polynomial; at those
  finitely many integer `n` every `(A^(j) P)_(n+1) = 0` is checked exactly.
  The remainder is `mu r = sum_l Z_l A^(l)` with `mu = c(n) mu_2(n, x)`:
  `c` is folded into `w`, and the integer zeros of `mu_2(n, .)` (none when it
  is primitive over `Q[n]`, as produced) are exceptional bases.  The
  generators are guessed from the parent rows: for a growing ansatz
  (derivative order up to 3, degrees up to 3 in `n` and 6 in `x`) the exact
  kernel of the conditions `(A P)_n = 0` on the rows, with the unknowns
  ordered by shift and then derivative order, is computed by modular
  elimination, Chinese remaindering and rational reconstruction (every vector
  checked exactly against every row); per shift the vector with the smallest
  leading term is a pivot of an echelon basis of the annihilator module over
  `Q(n, x)<D>`.  The step images and the remainder are reduced by right
  pseudo-division column by column, and the system is kept when every
  reduction ends in zero.  Only the exact identities and row checks enter the
  proof.  The search uses this route for parents of order two or more (for a
  first-order parent it is the invariant annihilator with one generator).

If no annihilator applies, the identity is only supported by rows.  Otherwise
`(M'' P)_n = 0` at every base where `L` holds, except the integer roots of
`w`; at those and at the bases between the two rules' domains `M` is evaluated
exactly.  So
`lambda u ⊙ P` satisfies `M` from `n0 + K - R`, agrees with `Q` on the `K`
identifying rows, and the leader of `M` (nonzero at every target, decided
exactly) gives `Q_n = lambda(n) u ⊙ P_n` for every `n >= n0`.
`HadamardFactorCertificate::verify` recomputes `M''`, the parent relation and
the product-parent annihilator (or replays the invariance identities, the
restart bases and the exact row checks) and checks
`mu w M'' = sum H_nu S^nu L + Z A` (or `+ sum_l Z_l A^(l)`).

Example: the Baxter triangle A056939 (the Hoggatt rows with `m = 3`) is
`binom(n + 2, k + 1) ⊙ P_n` with
`P_n = sum_k binom(n+2, k) binom(n+2, k+2) x^k / ((n+2) binom(n+2, 2))`.  The
parent search finds a first-order derivative rule for `P` (proved by
Liu--Wang); the division leaves an order-3 remainder, which is a left multiple
of the hypergeometric operator `x (x - 1) D^2 - (3 + (2n + 1) x) D + n (n + 2)`,
invariant under the parent step with `nu = x^2 (1 - x)^2`.  The transfer is
the multiplier sequence `binom(n + 2, k + 1)` (`sum_k binom(N, k + 1) x^k / k!
= L_(N-1)^(1)(-x)`).  Without derivative terms in the parent search, the
parent is a gauged three-term (Jacobi) rule of order two, proved by the
three-term theorem, and the identity is certified by an annihilator system.

Example: the descent polynomials of 321-avoiding permutations (A091156) and
the peak polynomials of 123-avoiding permutations, both given by third-order
rules free of derivatives, are `binom(n + 1, k) ⊙ P_n` with second-order
parents `g(n) P_(n+2) = T_1(n) P_(n+1) + T_0(n) P_n` that contain
derivatives of `P_n`.  The annihilator system has two generators:
`c(n) P_(n+1) = E(n) P_n` with a quadratic `c` and a third-order differential
operator `E(n)`, and a third-order differential equation of `P_n`.  The
identities are certified; the verdicts wait for a proof of the parents.  The
`1/k!` lift of the 321-avoiding family stays `supported_by_rows` (no system in
the ansatz).  Also open: the Hoggatt rows with `m >= 4`,
where the quotient by one binomial factor is again a product of three
binomials whose fitted rule is not smaller than the input's (a product of two
binomial factors, with a Jacobi-type quotient, is the natural candidate).

**Root transfer.**  The Pólya--Schur characterization of multiplier sequences
(Pólya and Schur 1914; Theorem 7.1 of Brändén, arXiv:1410.6601):
`(lambda_k)` is a multiplier sequence iff `sum_k lambda_k x^k / k!` (or its
reflection) is `C x^m e^(a x) prod (1 + alpha_j x)` with `a, alpha_j >= 0`, iff
`sum_k binom(m, k) lambda_k x^k` is real-rooted with zeros of one sign for every
`m`.  For every `n`, `k -> u(n, k)` is a nonnegative multiplier sequence for
`binom(n + a, k + b)` (`sum u x^k / k!` is a generalized Laguerre polynomial
`L^(|b|)(-x)`, times `x^(-b)` for `b < 0`, whose zeros are real and positive:
Szegő, *Orthogonal Polynomials*, Theorem 3.3.1), `1/k!` (Brändén, Example
41), `1/(alpha)_k` with `alpha > 0` (`sum binom(m, k) x^k / (alpha)_k` is a
multiple of `L_m^(alpha - 1)(-x)`), `1/(n - k)!` (`(1 + x)^n / n!`),
`k! binom(n + a, k - c)` with `c >= 0` (`x^c (1 + x)^(n + a)`), and products of
these.  So every `Q_n` is zero or real-rooted with roots `<= 0` once every
parent row is (the parent provers' statement).  `k!`, `(n - k)!` and
`(alpha)_k` are not multiplier sequences; their lifts stay open.

## Row-factor lifts

`recurrence::find_row_factor_lifts` detects `Q_n = F^(e(n)) S_n`,
`e(n) = alpha n + beta`, from the exact factorizations and multiplicities of
the first rows.  With `T_d = F^d F^(-w) D^d F^w`
(`T_0 = 1`, `T_(d+1) = F D T_d + (w - d) F' T_d`) and `w_i = e(n + i)`,
`(M F^e S)_n = F^(e(n) - J) (M_S S)_n` for
`M_S = sum c_(i,d) F^(alpha i + J - d) T_d(w_i) S^i` (`J` the largest
derivative order).  If `F^h`, `h = alpha R + J`, divides every coefficient
of `M_S` exactly, `M'_S = M_S / F^h` has the leader `g(n) S^R` free of `x`, so
the cofactor rows generated from the seeds `S_n = Q_n / F^(e(n))` are
polynomials (the leader is nonzero at every target, decided exactly), and
`F^(e(n)) S_n` satisfies `M` and agrees with `Q` on the identifying rows:
`Q_n = F^(e(n)) S_n` for every `n`.  Real-rootedness transfers through the
union of root sets: `F` is checked once exactly, the cofactors by the parent
provers; a non-real-rooted `F` fails the route.

*Division route.*  When `M_S` is not `F^h` times an operator with an `x`-free
leader, a cofactor rule `L_S` (leader free of `x`, order and derivative order
at most those of `M`) is fitted to `S_n = Q_n / F^(e(n))` and `M_S` is right
pseudo-divided by it, `w(n) M_S = sum_nu H_nu S^nu L_S` with remainder zero.
Then `(M F^e S)_n = 0` wherever `L_S` holds and `w(n) != 0`; the other bases
are evaluated exactly, and the identifying rows agree, so again
`Q_n = F^(e(n)) S_n`.

*Exceptional leading rows.*  When the rule does not reproduce the rows from
`n0`, or gives no lift there, the same rule is prepared from `n0 + p`
(`p <= max_exceptional_prefix_rows`); it reproduces the supplied tail rows
and applies the rule only at the input's targets, so its rows are the input
rows.  The `p` leading rows are decided exactly (zero or real-rooted, roots
`<= 0`); the summary keeps `n0` and records them as a hypothesis.

## Gamma lifts

`recurrence::certify_gamma_lift` certifies `Q_n = lambda(n) Gamma_(n+s)(c z)`
for every `n >= n0`, where `Gamma_m` is the gamma polynomial of a parent row
`P_m` symmetric at `d_m`:
`P_m = sum_j Gamma_(m,j) x^j (1 + x)^(d_m - 2j)`.

1. **Parent symmetry for every row.**  The reversal transport of the parent
   rule (`x^(d_m) P_m(1/x)`, an exact consequence of the rule for any rows,
   as Laurent polynomials) must define the same row map as the rule, both left
   factors must be nonzero polynomials at every target `m >= p0 + K_p`
   (decided exactly) and the seeds must be symmetric.  The reversed rows then
   satisfy the parent rule with the same seeds, so they are the rows.
2. **Gamma rule.**  `transport_gamma` turns the parent rule into a relation of
   the gamma rows (the scalar rule, or a part of the transported identity with
   a nonzero leader); it holds wherever the parent rule holds, by step 1.
3. **Candidate relation.**  The affine transport `z -> c z`, the index shift
   and the gauge give a relation `L` (leader `g(n) S^k` free of `x`) of the
   candidate rows `H_n = lambda(n) Gamma_(n+s)(c z)`, valid from base
   `max(n0, p0 + K_p - k - s)`.
4. **Division.**  The input relation `M` is pseudo-divided by `L`; with
   remainder zero, `w(n) M = sum_nu H_nu S^nu L` shows that `H` satisfies `M`
   at every valid base where `w != 0`; the finitely many other bases from
   `n0 + K - R` are checked exactly.  `H` agrees with `Q` on the identifying
   rows and the leader of `M` is nonzero at every target, so `H = Q`.

Root transfer (RealRooted, `IsGammaExpansion.isRealRooted_and_hasRootsNonpos_iff`):
with `deg Gamma <= d/2`, `P` is nonzero and real-rooted with roots `<= 0` if
and only if `Gamma` is.  For the direction used, write
`P(x) = g (1 + x)^(d - 2e) prod_i (x - zeta_i (1 + x)^2)`; a root `x` of a
factor satisfies `x/(1 + x)^2 = zeta_i`, which is real and `<= 0` for real
`x <= 0`, so a root `zeta_i` outside `(-inf, 0]` would give a root of `P`
outside it.  The criterion gives gamma roots in `(-inf, 0]`, not a narrower
interval (`1 + 3x + x^2` has the gamma root `-1`).  The input rows are then
zero or real-rooted with roots in `(-inf, 0]` for `c > 0` (`[0, inf)` for
`c < 0`) once the parent provers prove every used parent row zero or
real-rooted with roots `<= 0`.

Example: with the Foata--Schützenberger expansion
`A_n(t) = sum_j gamma_(n,j) t^j (1 + t)^(n-1-2j)` and the peak count
`2^(n-1-2j) gamma_(n,j)` (Stembridge; Petersen, *Eulerian Numbers*, Ch. 4),
the peak polynomials are `W_n(z) = 2^(n-1) Gamma_n(z/4)`: candidate parent
Eulerian, `c = 1/4`, `lambda(n) = 2^(n-1)`.  `find_gamma_lifts` detects
`c` from two consecutive nonzero coefficients and `lambda` from the rows
(constant, or of constant ratio), for each parent of its menu and each index
shift.

## Preserver-image lifts

`recurrence::certify_preserver_image_lift` certifies
`Q_n = lambda(n) T_n(P_(n+s))` for every `n >= n0`, where `P` is a parent
rule with a leader `g(n) S^k` free of `x` and of derivatives and `T_n` an
operator of the menu.  With `P'_n = P_(n+s)` (rule `L'`, the substitution
`n -> n + s`):

1. **Gauge.**  A Weyl operator is written `T_n = T'_n / delta(n)` with `T'`
   polynomial in `(n, x, D)`; `delta(n) != 0` for every `n >= n0` is decided
   exactly, and `mu = lambda / delta` has the ratio
   `alpha(n)/beta(n) = a(n) delta(n - 1) / (b(n) delta(n))`.  For the input
   relation `M` (leader shift `R`),
   `(M H)_n prod_(t=1..R) beta(n + t) = mu(n) (M_mu T' P')_n` with
   `M_mu = sum m_(i,d)(n, x) prod_(t <= i) alpha(n + t) prod_(i < t <= R) beta(n + t) D^d S^i`.
2. **Dividend.**  `E = M_mu o T'` in the Ore algebra (`S^i o T'(n) =
   T'(n + i) S^i`).  For coordinate maps `M_mu` is conjugated through each
   step instead: `y -> (y - b)/a` with `D^d -> a^d D^d` for
   `F(a x + b)`; for `x^(d_n) F(1/x)` the identities
   `D_x C_n = C_n (d_n y - y^2 D_y)`, `c(x) C_n(F) = C_n(c(1/y) F)` and
   `C_(n+i)(F) = C_n(y^(-h i) F)`, then a power `y^N` (`N = b + h R`, `b`
   the degree in `x` of `M`); a Möbius map is affine, reversal, affine.
   These are the pullbacks of the `ore-algebra` crate: `ore_algebra::pull_back`
   through the gauge (and `T'`), then, for a coordinate map,
   `ore_algebra::pull_back_substitution` through the map as an
   `ore_algebra::Substitution` with the same bounds; the largest power of `x`
   dividing `E` is removed.  In each case `(M H)_n = 0` exactly when
   `(E P')_n = 0`.
3. **Division.**  `w(n) E = sum_nu H_nu S^nu L'` by right pseudo-division
   (remainder zero), or with the remainder removed by row annihilators of
   `P'` (as for the Hadamard-factor lifts): `mu r = sum Z A` with
   `mu = c(n) p(x) mu_2(n, x)`, so `p mu_2 (c w) E = sum (mu H_nu) S^nu L' +
   sum Z A`; the index content `c(n)` enters both the multiplier and the
   quotients.  So `H` satisfies `M` at every
   base where `L'` holds and `w != 0`; the finitely many other bases from
   `n0 + K - R` on are evaluated exactly.
4. **Induction.**  `H = Q` on the identifying rows and the leader of `M` is
   nonzero at every target, so `H_n = Q_n` for every `n >= n0` (for a
   reversal or Möbius map the argument runs over Laurent polynomials or
   rational functions, and the polynomial rows force `deg P'_n <= d_n`).

Hypergeometric multipliers are certified by the Hadamard conjugation against
`P'`.  The transfer theorems and side conditions (each decided for every
`n`):

| Operator | Theorem | Side condition | Region from `(-inf, 0]` |
|---|---|---|---|
| `f(n, theta)` | Laguerre: `f` with real roots `<= 0` gives a multiplier sequence | `f(n, .)` real-rooted, roots `<= 0` (exact if fixed; discriminant and coefficient signs for degree `<= 2`; Hermite minors for higher degree) | `(-inf, 0]` |
| `phi(n, D)` | Laguerre: `phi` real-rooted gives a preserver (`p + c p'`, Rolle on `e^(x/c) p`) | `phi(n, .)` real-rooted (exact if fixed; discriminant for degree 2) | `(-inf, 0]` if the coefficients have one sign, else the line |
| `D^j o x^m`, `x^m D^j` | Rolle | none | `(-inf, 0]` |
| `P(a x + b)` | substitution | `a != 0` | `(-inf, -b/a]` or `[-b/a, inf)` |
| `x^(d_n) P(1/x)` | substitution | none | `(-inf, 0]` |
| Möbius, `c != 0` | substitution | `a e - b c != 0` | between `-e/c` and `-b/a` if `a/c > 0` |
| `u(n, k)` hypergeometric | Pólya--Schur | `u(n, .)` a multiplier sequence | `(-inf, 0]` |
| `kappa (theta + a)(theta + b) + x (u + v theta)` | Euler step, RealRooted `IsPFPolynomial.generalStep_of_natDegree_le` (nonnegative coefficients and real roots preserved) | `kappa, kappa (a + b), kappa a b, u > 0`, `v >= 0`, discriminant `>= 0`, and `B = u - (a + b + 1) v/2 >= 0` or `B^2 < v^2 ((a + b + 1)^2/4 - a b)` | `(-inf, 0]` (no real-line statement) |

The parent statement is that of the parent provers (rows zero or real-rooted
with roots `<= 0`); when it is not proved and the theorem needs only
real-rootedness, the three-term theorem is tried on the whole line (Hermite,
Chebyshev, shifted Legendre), and the input region is then the line.

**Interval parents.**  A parent may also be proved real-rooted with every
root in a bounded interval `[L, U]` (rational ends, each open or closed): by
the Ma--Wang interval theorem, or by the three-term theorem with the open
region `(l, u)`, `l < u` the integers in `[-64, 64]` closest to the roots of
the first twelve rows (the choice only selects the request; the theorem
certifies it).  The image regions are exact: `P(a x + b)` gives
`[(L - b)/a, (U - b)/a]` (ends exchanged for `a < 0`); `D^j o x^m` and
`x^m D^j` give the hull of `[L, U]` and `0` (Rolle: every derivative of a
real-rooted polynomial has its roots between the extreme roots), or
`[L, U]` for `m = 0`; the reversal gives `[0, 1/L]` for `L > 0`,
`[1/U, 0]` for `U < 0`, a ray when an end is `0`, else the line; a Möbius map
with its pole `a/c` outside `[L, U]` gives the hull of
`phi(L), phi(U)` (`phi(r) = (e r - b)/(a - c r)`, monotone there) and the
point `-e/c` of the degree defect, else the line.  Multipliers, `phi(D)` and
the Euler step use their ray theorems only (when `U <= 0`).  The interval
route is used when the ray statement is not proved or its image is strictly
smaller than the ray image; when no image theorem applies and the operator
preserves real-rootedness on the line, the interval report proves the parent
rows real-rooted and the input region is the line.  The interval report is
part of the certification and is replayed by `verify()`.
`find_preserver_image_lifts` tries each parent of a `PreserverParentLibrary`,
each index shift `0, 1, -1, ...` and each shape: the polynomial shapes are
fitted by solving `Q_n = sum_j y_j(n) B_j(P'_n)` exactly on each detection row
and fitting `y_j` (or `y_j / y_pivot` with a gauge) as rational functions of
`n`; the affine map comes from the root moments (`V(Q) = V(P)/a^2`), the
schedules from the degrees and valuations, the gauge from exact row ratios
(constant, rational, or of rational ratio).

Interlacing: for an operator `T` independent of `n` that maps every
real-rooted polynomial to a real-rooted polynomial or zero, and a parent whose
consecutive rows are proved to interlace (a replayed three-term, Liu--Wang,
derivative-lag or Ma--Wang interval report), every `alpha P_(m-1) + beta P_m` is real-rooted or zero
(Hermite--Kakeya--Obreschkoff), hence so is
`alpha T(P_(m-1)) + beta T(P_m)`, and by the converse `T(P_(m-1))` and
`T(P_m)` interlace weakly; the claim records no orientation.  Index-dependent
operators get no claim.

## Basis-map lifts

For a family `P` (rule, first index `i0`, seeds) the basis map is
`T_P(sum p_k u^k) = sum p_k P_(i0 + k)`.

**Intertwining.**  The rule `f(n, t) P_n = sum_j c_j(n, t) D^(d_j) P_(n-r_j)`
applied at `n = i0 + k` to the monomials of `u^R p` gives
`sum_i f_i(theta + i0) ...`: with `theta = u d/du`, `n` acts as `theta + i0`
on the target monomial and as `theta + i0 + r_j` on `u^(k - r_j)`.  For a rule
free of `n` with a constant leader and no exceptional prefix this is the
companion form: the state `V(p) = (T(p), ..., T(u^(R-1) p))` satisfies
`V(u p) = C V(p)`, hence `V(e(u) p) = e(C) V(p)`.

**Theorems** (`check_basis_map_preserves_pf`; hypotheses decided exactly):

| Shape | Statement | Reference |
|---|---|---|
| `P_k = g (a + d t)^k` | `T(p) = g p(a + d t)`; `(-inf, a] -> (-inf, 0]` for `d > 0`, `g` with roots `<= 0` | elementary |
| eventually geometric, prefix discrepancy | no source interval of positive length; a failing `T((u + 1)^N)` is reported | RealRooted `exists_not_splits_shiftedPower_of_eventually_geometric` |
| `P_(k+2) = a P_(k+1) + (b t + c) P_k`, `P_1 = s` | PF inputs give real-rooted images with roots `<= -c/b`; PF images iff `a^2 + 4c >= 0` and (`2s >= a` or `c >= s^2 - a s`) | RealRooted `orderTwoBasis_pf_equivalences`, `OrderTwoBasis.forall_isPFPolynomial_iff_of_root_bounds`; Brändén arXiv:1410.6601 Thm 8.5 |
| `P_(k+2) = (a + d t) P_(k+1) + (b t + c) P_k`, `P_1 = l + m t` | `E = [-beta - sqrt(K), -beta + sqrt(K)] -> R`; target `I` under `|s - e beta| <= e sqrt(K)`; PF on `[-beta - sqrt(K), 0]` | common-interlacer proof (module docs); Iserles--Saff 1989 Thm 1 (Chebyshev case); RealRooted `orderTwoConstants_nonneg_iff` |
| `(a + b t) f + kappa (t - h) f'` | `(-inf, a + b h + kappa m] -> (-inf, h]`, iff | RealRooted `rayBasisMap_maps_realRootedIn_iff`; Ma--Wang 2008 Thm 2 |
| `(a + b t) f + kappa (t - l)(t - h) f'` | `[a + b l - kappa (h-l) m_l, a + b h + kappa (h-l) m_h] -> [l, h]`, iff | RealRooted `intervalBasisMap_maps_realRootedIn_iff` |
| `(a + b t) f - kappa f'` | real-rooted inputs to real-rooted images | Ma--Wang Thm 2 |
| `(L + k s) P_k`, `s >= 0` | `T = U_g o R_s`; `(-inf, 0] -> (-inf, h]` | RealRooted `basisMap_factorization_of_scalarIndex_recurrence`; Su--Yang--Zhang 2013 Thm 4; Brenti 1989 Thm 2.4.3 |
| Narayana `N_(k,m)`, `m >= 0` | `(-inf, 0] -> (-inf, 0]` (PF to PF) | Mao--Wang arXiv:2607.01572 Thm 1; RealRooted `IsPFPolynomial.narayanaTransform`, `narayanaPolynomial_deriv_lag_rec` |
| Eulerian `A°`: `1, t A_k` | `[-1, 0] -> (-inf, 0]` | Athanasiadis arXiv:2302.00754 Thm 1; RealRooted `EulerianTransform.transform_magicExpansion_isPF` |
| derangement `d_k` | `[-1, 0] -> (-inf, 0]` (forward only) | Brändén--Solus arXiv:1808.04141 Cor 3.7; RealRooted `DerangementTransform.transform_magicExpansion_isPF` |

The last three are recognised by an all-index recurrence-equality certificate
with the canonical (RealRooted) rule.  Athanasiadis' and Brändén--Solus'
hypothesis is a nonnegative combination of the magic basis
`u^k (1 + u)^(d - k)`; an input `p = c prod (u - x_i)` of degree `d` with
`c > 0` and roots in `[-1, 0]` has the magic coordinates of
`(1 - s)^d p(s/(1 - s)) = c prod ((1 + x_i) s - x_i)`, all nonnegative, which
is how the hypothesis is decided.  (Brenti's conjecture for all inputs with
nonpositive roots is false and is not used.)

Here `beta = b/d`, `K = beta^2 + a beta - c > 0`, `eta = m/d >= 0`,
`s = l - eta a`, `e = 2 eta - 1`.  The affine-current proof (common interlacer
`V_p = (p(lambda_+) - p(lambda_-))/(lambda_+ - lambda_-)`, sign alternation
along `y = 2 sqrt(K) cos theta - 2 beta`, endpoint values, and the scalar
constant-term criterion for PF images) is written out in the `basis_map`
module documentation.

**Transport and certificate.**  A coefficient rule `sum_i e_i(n, u) R_(n+i) =
0` without `u`-derivatives and with a leader `g(n) S^k` free of `u` gives
`Phi W = 0` for `W_n = V(R_n)`, `Phi = sum_i e_i(n, C) S^i` (leader
`g(n) S^k I`), and `H_n = T(R_n)` is the first component.  The row
`e_0^T M` of the input relation is pseudo-divided by `Phi`; a zero remainder
gives `w(n) (M H)_n = 0` from the first base of `R`'s rule on, the other
bases (finitely many) are evaluated exactly, the identifying rows agree, and
the leader of `M` never vanishes, so `H = Q`.  For maps of order one the
reverse division `w Phi = sum H_nu S^nu M` is also tried.

**Index-side transport.**  An index-dependent basis rule has no companion
form.  If the coefficient family is Riordan, `sum_m R_(n0+m) z^m =
g(z)/(1 - u f(z))` (a rule free of `n` and of derivatives, a constant leader,
coefficients of degree at most one in `u`, and a numerator `N` free of `u`;
`f = b/a`, `g = N/a`), then `H~(z) = g P~(f(z))`.  The basis rule gives
`Lambda P~ = pi(w)` with `Lambda = f_P(i0 + theta_w) - sum_j w^(r_j)
c_j(i0 + r_j + theta_w) D^(d_j)` and a polynomial `pi` from the seeds; the
homomorphism `w -> f`, `theta_w -> rho (theta_z - gamma)`,
`rho = f/(z f')`, `gamma = z g'/g`, turns it into `Lambda^ H~ = g pi(f)`.
Clearing denominators on the left gives `sum c_(a,b,d)(t) z^a theta_z^b D^d
H~ = psi(z)`, a polynomial of degree `delta`, i.e. the scalar rule
`sum c_(a,b,d)(t) (n + A - a - n0)^b D^d H_(n + A - a) = 0` from the base
`max(n0, n0 + delta + 1 - A)`.  It enters the division certificate like a
transported system of size one (its own leader, first base and identifying
rows).

**Forward rules.**  `apply_basis_map_to_family` needs a rule `M` for
`H_n = T(R_n)`.  For a map of order one it is the transported scalar rule.
For a map of order `r >= 2` it is computed from `Phi` (order `k`): an ansatz
`M = m_R S^R + sum_(i < R, d <= J) m_(i,d) D^d S^i` with coefficients of
bounded degree in `n` and `x`, `k <= R <= r k`; for a fixed top level the
remainder of the row division of `e_0^T M` by `Phi` is linear in the
unknowns, so a zero remainder is a homogeneous linear system, solved exactly
(`ore_algebra::find_component_annihilator`).  The found `M` satisfies the
division identity above by construction and is certified like any input
rule; only when no `M` is found within the budget is a rule fitted to the
image rows (and then certified).

**Root location.**  The coefficient rows must lie in a source interval `S`
(checked exactly on the compared rows, else the route fails).  Rational
bounds `L' >= inf S`, `U' <= sup S` are proved by the parent provers on the
transported families `R_n(v + U')` and `R_n(L' - v)` (rows zero or
real-rooted with coefficients of one sign, so roots `<= 0`).

## Exact sign decisions for an integer index

`decide_index_rational_function_sign(p, q, range, condition)` decides
`p(n) / q(n) R 0` for every integer `n` in `[first, last]` or `[first, +inf)`,
with `R` among `> 0`, `>= 0`, `< 0`, `<= 0`, `!= 0`, `= 0`, without floating
point.

1. **Taylor shift.**  If the coefficients of `p(first + u)` have one sign, and
   those of `q(first + u)` too with a nonzero constant term, the sign of `f` is
   known at `u = 0` and for every real `u > 0`; when the condition holds for
   both, the shifted coefficients are the certificate.
2. **Sign samples.**  Otherwise each nonzero polynomial gets a Sturm chain
   (`sturm::SturmChain`, on a positive integer multiple).  With `U` the
   ceiling of the Cauchy bound, every real root lies in `(-U, U)`.  The part
   `[max(first, -U), min(last, U)]` of the range is bisected at integer
   midpoints: a window `(l, h)` with no root (one Sturm count) is not split,
   and a window of width one with roots is recorded as a root cell.  The
   samples are `first`, `last`, every window end, and `l + 1` for a root-free
   window both of whose ends are roots.  So between consecutive samples
   `s < t` with `t - s >= 2` the polynomial has no root and does not vanish at
   both ends, and beyond the last sample of an unbounded range it has no root
   and does not vanish at the sample.  Hence its sign at every integer of the
   range is the sign at a sample.  The samples of `p` and `q` are merged (a
   refinement keeps both properties), `p` and `q` are evaluated exactly at
   each, and the smallest failing index is read off (a vanishing denominator
   fails every condition).

Each polynomial needs `O(deg * log U)` Sturm counts, independent of the length
of the range, so the decision is complete; the budget (degree, bisection
steps) is the only source of `undecided`.  The certificate replay recomputes
the signs, recounts the roots in every gap of length at least two and beyond
the last sample (up to the Cauchy bound), checks the root cells and the
condition, and rechecks the Taylor-shift data.

## Common lift summary

Every lift report carries a `LiftSummary`: operation, parent, identity status,
root transfer (theorem, parent and input root regions), hypotheses (sign
hypotheses with the decision above), parent proof and verdict.  The verdict is
computed by one function, `lift_verdict`: `route_failed` if the identity is
refuted, the parent fails or a hypothesis fails; `proved` if the identity is
certified, the parent is proved and every hypothesis is verified;
`conditional_on_attestation` with an attested parent instead; `open`
otherwise.  The mappings preserve each operation's own verdict: a Veronese
v1 lift is proved exactly for `proved_product_parent` and
`proved_parent_route` (its identity is
certified by the identifying rows), a v2 certification exactly for
`VeroneseSectionVerdict::Proved`, and a symmetric-companion lift exactly when
the preservation theorem applies (its parent proof is the preservation
induction).  A `route_failed` or `open` summary says nothing against
real-rootedness of the input.
