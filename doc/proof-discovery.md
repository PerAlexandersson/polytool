# General recurrence proof discovery

`recurrence prove` discovers proofs by matching general theorem hypotheses.
It uses the recurrence, its starting index and its seeds. There are no
sequence-name tests or caller attestations in this search; only one stage
(catalog lifts, below) consults the bundled OEIS catalog, and it keeps
a catalog flag apart from a proof.
`recurrence theorems` is a different command: the conditional
renewal/predecessor-window matcher, whose schema is unchanged.

```sh
polytool recurrence --json < rows.txt > recurrence.json
polytool recurrence prove --explain < recurrence.json
polytool recurrence prove --recurrence recurrence.json --json > proof.json
polytool recurrence prove --verify --json < proof.json
```

`--explain` follows one proof from the supplied record. It shows
the recovered formula and parameters, the conclusion and the hypotheses
with their evidence. This includes a tail or a certified change of
recurrence when needed. The default text lists all attempts. See the
[CLI examples](cli-recurrence.md#general-proof-discovery) for both
output modes and replay.

For a representation menu, select a candidate explicitly:

```sh
polytool recurrence prove --recurrence menu.json --candidate 0
```

The finder fits a recurrence to finite data. A successful proof concerns
the sequence **defined by that recurrence and its seeds**. To apply it to an independently defined combinatorial sequence, we
still need an all-index recurrence identity and agreement of the seeds.
Neither fitting nor held-out checks prove that identity.

## Available general rules

| Rule | Input shape and main checks | Conclusion |
| --- | --- | --- |
| Product induction | `B(n) P_n = A(n,x) P_(n-k)`, `k >= 1`; nonvanishing scalar denominator; uniformly nonzero real-rooted multipliers; every seed nonzero and real-rooted | Nonzero real-rooted rows; no automatic interlacing |
| Three-term/Favard | Affine preceding-row coefficient and scalar lag-two coefficient, also supported reciprocal coordinates; positive normalized recurrence coefficients and interlacing seeds | Real-rootedness, simple roots and strict interlacing; optional root region |
| Liu–Wang first order | `P_n = A_n P_(n-1) + V_n P'_(n-1)`; degree, sign, seed and root-location induction | Real-rootedness, negative roots and weak interlacing |
| Auxiliary interlacing | [Recovered auxiliary family](auxiliary-interlacing.md) with exact seed and operator checks | Real roots. Interlacing, simplicity and root location depend on the family. |
| Residue bounds | [Delayed differential recurrences](residue-cone.md), [coupled systems](auxiliary-systems.md) and Eulerian rows with a [binomial row](eulerian-residual.md) or a [geometric sum](eulerian-geometric.md) removed | Simple negative roots after removing a common monomial. The interlacing conclusion depends on the family. |
| Degree pattern (RealRooted `degreePattern`) | `P_n = A_n P'_(n-1) + B_n P_(n-1)` with degree steps `0` or `1` (degree plateaus, for example half growth): `A_n(x) <= 0` on `(-inf, 0]`; the degree law by residue class, positive leading and nonnegative coefficients proved for every index by the `cancel` route of [degree laws](#degree-laws); real-rooted seeds | Real-rootedness with roots in `(-inf, 0]`, or `(-inf, 0)` when the constant terms stay positive; weak interlacing after a row of positive degree; no simplicity claim |
| f-polynomial transform (RealRooted `fTransform`) | `P_n = c_0 P_(n-1) + c_1 P'_(n-1)` with `c_1` divisible by `1 + x`; `P_n(x) = (1+x)^(d_n) Q_n(x/(1+x))` with an affine `d_n` read off the rule, `deg P_n <= d_n` for every index; a nonrecursive theorem proves the exactly transported rule of `Q_n` | Real-rootedness, roots in `[-1, u/(1-u)]` when `Q_n` has roots `<= u < 1`; no simplicity or interlacing |
| Product representation (run last) | No derivatives; exact rows propose ratio relations `D_r(n,x) P_n = N_r(n,x) P_(n-1)` on the classes `r = n mod m`, `m <= 2`; one identity in `Q[n, x]` per class proves them for every index from the rule; `B_r(n) P_n = A_r(n,x) P_(n-k)`, `k <= 2`, `deg A_r <= 2`, follows, and the product theorem proves every class (see [product representations](#product-representations)) | Nonzero real-rooted rows; no interlacing |
| Derivative-lag | An additional `W_n P_(n-2)` term; degree/sign conditions, including supported half-growth patterns | Real-rootedness and the reported interlacing/root domain |
| Ma–Wang interval | Derivative coefficient `kappa_n (x-L)(x-U)` or `K_n(x-U)`; exact degree, leading sign and endpoint conditions with multiplicities | Real-rootedness in a fixed interval or closed half-line and weak interlacing |
| Liu–Wang three-term | Polynomial lag coefficient, optionally a derivative; degree growth zero or one, appropriate sign and root-location checks; also the degenerate case `A_n = a_n g(x)`, `B_n = b_n g(x)^2` with proportional seeds, where every row is `c_n g^(n-N+2) P_(N-2)` and the check proves `c_n != 0` (a positive sequence, or a hypergeometric closed form `c_n / c_(n-1) = r(n)`, which allows `a_n` to vanish at isolated indices) | Real-rootedness and weak interlacing; root domain when certified |
| Iterated preserver | First-order or single-lag rules `P_n = a_n(x) S_n(P_(n-L))`: a real-rooted multiplier after the identity or a preserver of the menu (Laguerre, Pólya–Schur, Rolle, Euler step, Brändén's Weyl step), also in gauge, translation and reversal coordinates; lag-one second-order steps can also be factored into first-order menu or Liu–Wang steps; earlier seed rows checked exactly | Real-rootedness with roots in `(-inf, 0]`, `[0, inf)` or on the line |
| Hypergeometric row | Rows whose coefficient ratio is a product of factors linear in `k` (a row relation proved for every `n`), the image of `(1 + x)^M(n)` under nonnegative multiplier sequences, or (bilateral) `sum_k binom(M, k) alpha_k beta_(M-k) x^k` for two such sequences, by two reversals at the degree `M` (for example normalized Jensen rows) | Real-rootedness with roots in `(-inf, 0]` |
| Hypergeometric row, further ratios | [Triangle squares and reversals](triangle-powers.md) or [odd binomial sections with Euler factors](recurrence-proof-candidates.md), after the multiplier and terminating three-over-two checks | Negative roots, with weak interlacing in the consecutive cases |
| Fixed-delay window (RealRooted `variableDelay`) | `f(n) P_n = A(n) P_(n-1) + B(n) x P_(n-L)`, `L >= 2`; `A/f > 0`, `B/f >= 0` for every index, constant first row, seed rows as exact window steps | Nonnegative coefficients, roots in `(-inf, 0)`, `P_A << P_B` for `A <= B <= A + L` |
| Residue classes (RealRooted `subseq`) | Every lag a multiple of `p >= 2`; each class `P_(first + j + p m)` proved by one of the rules above (zero classes allowed, but not only zero classes) | Zero or real-rooted rows: the zero classes are named in `conclusion.zero_residue_classes`, every other row is nonzero and real-rooted; hull of the class root regions; no interlacing of consecutive rows |
| Index-section lift (RealRooted `pathPower`) | Multipliers depending on `x` only; `P_(first + s + m) = T(Q_(p m))` for every `m`, with `T` the identity or the reversal `x^(d m + e) P(1/x)`, `p <= 5`, `s` exceptional prefix rows, and a parent `Q` with a constant-coefficient rule found by factoring `chi_T(w^p)`: `Res_w(psi(w), z - w^p) = chi_T(z)` and polynomial parent seeds (an equal-order recurrence argument, nothing fitted); the parent proved by one of the rules above | Nonzero real-rooted rows; the parent region (identity) or its reciprocal image closed at `0` (reversal); no interlacing |
| Factor gauge (RealRooted `powerForm`, `closedForm`, `factorPower`) | `f(n) P_n = sum_j kappa_j(n) q(x)^j P_(n-j)`, order `L >= 2`, one monic `q` (a constant allowed, found exactly as a root of a lag multiplier); `P_n = q^(n-e) g S_n` (`e` the last seed row, `g` the gcd of the gauged window `q^(e-m) P_m`) with `S_n` in the fixed span of the residual window, its coordinates moved by the scalar recurrence. `S_n` real-rooted for every index: degree at most 1; `B^2 - 4AC >= 0` (degree 2); the formal cubic discriminant `>= 0` (degree 3); palindromic quartics through `u = x + 1/x` (outer coefficient of one sign and one of three sign cases). For degree 2 and more the coefficients of `S_n` must be polynomials in `n` satisfying the scalar recurrence identically (otherwise `not_applicable`); `S_n != 0` by a coefficient polynomial, a dominant rational characteristic root, or the shared leading-coefficient certificate; `q`, `g` and the seeds checked exactly | Nonzero real-rooted rows; `(-inf, 0)` or `(-inf, 0]` when every factor and coefficient sign is certified; weak interlacing only for a constant residual and linear `q` |
| Positive lag-two Euler (RealRooted `lagTwoEuler`) | `theta=x D`, `m=n-first_index`: `P_n=[(a+b theta)+x(a+b(m-1)-b theta)]P_(n-1)+c x(theta+1)(m-1-theta)P_(n-2)`; full operator identity, nonzero denominator, `a>0`, `b-a>=0`, `c>=0` decided for every integer; positive constant/linear seeds and exact later seed steps | `n-first_index` simple negative roots, adjacent strict interlacing and auxiliary `(theta+1)(m-theta)P_(n-1) StrictInterl P_n`; replayable normalized coefficients and seed steps |
| Binomial-perturbed Euler orbit (RealRooted issue #2513) | `m=n+offset`, `theta=u D`: `Q_m=[((2m-3)/(m-2))(2u+1)+s(u+1)theta]Q_(m-1)-((m-1)/(m-2))(2u+1)[(2u+1)+s(u+1)theta]Q_(m-2)`; exact rational operator identity, `s>=1`, `kappa>=s+4`, canonical seeds `1`, `1+2u`, `1+kappa*u+kappa*u^2`, rule starts at `m>=3`, all scalar denominators nonzero; also exact Eulerian Mobius transport | `m` simple roots in `(-1,0)` in Q coordinates or `(-inf,0)` in original coordinates; strict directed adjacent interlacing; replayable operator, coordinate and seed certificate |

The `effective_bkw` route additionally checks rational generating functions
by an exact dominant-pair sign grid. It supports quadratic no-remainder
expansions, cubic amplitude domination on rays (with exact infinity-edge
limits), and compact quartic bounds. It proves simplicity and splitting
after closing the symbolic degree budget and checking the finite prefix.
Discovery records it only when it strengthens earlier conclusions; a direct
`bkw effective` request also accepts supplied higher-order pair factors.
See [effective-BKW certificates](effective-bkw.md) for the input, replay
evidence and unsupported shapes.

## Delayed differential recurrences

The direct route `residue_cone` checks the [residue inequalities](residue-cone.md)
when the supplied seeds and operator match. The same check is available
for an open parent. The growing and split methods check polynomial
inequalities in a single positive parameter. The alternating method
checks index signs and accounts for a possible zero seed. In A108263
it proves simple nonpositive roots from row 2 and weak interlacing
from row 3. In A157012 the [signed residue bound](signed-residues.md)
uses an auxiliary polynomial and a single quadratic inequality.
With several auxiliary polynomials, the checker recovers a matrix
from the lag terms, verifies a polynomial identity and tests a cubic
inequality. When no tested matrix passes, it tests
[two Hankel matrices](auxiliary-systems.md#two-hankel-matrices-of-the-reduced-transfer)
of the reduced recovered transfer by exact inertia
([proof](ellipsoidal-residues.md#two-hankel-matrices-as-a-certificate)).
For $(3+4z)/(1-2z^2)$ with $s=1$ the moments $3,4,6,8,12$ give
$H=\left(\begin{smallmatrix}3&4\\4&6\end{smallmatrix}\right)\succ0$
and $2sH-H_2=0$; the certificate `auxiliary_hankel` records the reduced
$N,D$ and replay recomputes both matrices. For the binomial Eulerian polynomials $F_n$ it proves
strict interlacing of $mF_n-(m-1)(1+x)^n$ for $m\ge1$.
Replay checks the entire recurrence and seeds. There is no Lean declaration for this route.

The [table of auxiliary families](auxiliary-interlacing.md) gives the
root location, simplicity and interlacing guaranteed in each case.
Failure to find a proof has several possible explanations. For the
[negative Eulerian lag](negative-euler-lag.md), the single-step
interlacing bound fails to propagate for general seeds. The four
catalog cases still lack a proof in every degree. A
[written argument](negative-euler-eventual.md) gives strict
interlacing for every sufficiently large row of all four families,
without specifying a starting degree. The [two Wronskians](negative-euler-forward.md#two-wronskians)
connect the determinant and Turán arguments and give an exact
check through row 101 for all real $m\ge2$. These are separate
mathematical checks, outside the automatic proof report.
For these seeds there is a
[parameter bound](negative-euler-threshold.md) below which some
rows have nonreal zeros and a [gamma positivity result](negative-euler-gamma.md)
for $m\ge3/2+\sqrt2$. The [exterior interlacing argument](negative-euler-edge.md)
also proves strict ultra-log-concavity for every $m\ge1$.
For [restricted set partitions](restricted-stirling.md)
with block size at most five, a nonreal pair first appears at $n=718$.
This counterexample is checked separately from proof discovery.

## Further coefficient ratios

For A390725 two generators prove the coefficient relation. The
`jensen_product` hypothesis recognizes [two Laguerre series](jensen-products.md)
even after a linear factor cancels. Removing a common zero at the
origin gives strict interlacing.

For A095801, A318397, A367177 and A108759, `hypergeometric_row` proves
the coefficient identity by the same invariant system of annihilators as
in the multiplier cases. The hypothesis `structured_row_ratio` identifies
the factors. In these cases the row relation determines all coefficients
from the constant term, including the zero tail. The scalar recurrence
certifies that the constant term never vanishes. The report replays all
these checks. No Lean declarations are attached to this branch.

For a fourth-order operator the checker uses the proposed relation
itself as a generator. For lag two it also looks for an identity
between adjacent rows. Strict interlacing follows when the verified
ratios identify [Jacobi products or fixed multipliers](jacobi-products.md).
The checker bounds the degree separately to exclude a second block
of coefficients above a pole.

The separate [binomial power check](jacobi-products.md#recovering-higher-binomial-powers-from-the-operator)
recovers the exponent and argument scale from two polynomial evaluations
and a derivative. It clears the coefficient ratios and checks a single
identity in the index and coefficient number. It also checks the support,
every supplied seed and the nonvanishing of both scalar factors.

If the general ratio fit cannot find a split relation,
the checker can also [recover two polynomial factors](jacobi-products.md#recovering-two-polynomial-factors)
of degree up to twelve from the first two and last two coefficients
of each row. An exact identity for the supplied recurrence and seeds
certifies the ratio. This works even for repeated irrational roots of
the factors. The conclusion is strict interlacing and simple negative roots.

## Auxiliary interlacing sequences

The [auxiliary theorem](auxiliary-interlacing.md) reconstructs the
horizontal weights of a Motzkin path model from four consecutive rows,
then checks the recurrence on its quadratic generating function by
exact polynomial operations. For derivative families it reconstructs
an integration constant and a first-order recurrence from the two
lag operators. For Hermite squares it checks the shift, scale and lag
identity and locates the roots on the correct side of the endpoint.
The direct report stores the auxiliary parameters and checks them
again during replay. Further cases use [trigonometric signs](rational-interlacing.md),
[perturbations of binomial and Legendre polynomials](perturbed-binomial.md)
and [real substitutions](real-substitutions.md). The checker can also
recover [four states for graph matchings](matching-system.md),
[a gamma expansion](gamma-identity.md) and
[a signed binomial sum](signed-binomial.md). Parent proofs requiring
nonpositive roots reject conclusions on the full real line.

## Degree plateaus

The `degree_pattern` route proves first-order derivative rules whose degree
stays constant on some steps, such as
`P_n = (3 + 2(n-1)x) P_(n-1) + x(5-3x) P'_(n-1)`, `P_0 = 2`, where the top
coefficient cancels once in three steps. The Liu--Wang check needs degree
growth one and rejects them at `degree_step_positive`. Each step is Theorem 2.1
of L. L. Liu and Y. Wang, *Adv. in Appl. Math.* **38** (2007), 542--560, with
`f = P_(n-1)` and `g = f'`: nonnegative coefficients put every zero of `f` in
`(-inf, 0]`, where `A_n <= 0`, and the theorem admits equal degrees.

Finitely many rows only propose the degree law. The leading-coefficient
certificate proves `deg P_(s+pq+r) = b_r + g q`, positive leading coefficients
and nonnegative coefficients by exact sign decisions on every infinite residue
class; on a plateau it proves that the top multiplier is identically zero and
that the next coefficient is positive. `certificate.degree_pattern` stores it
and replay decides it again. A law with a step other than `0` or `1`, a
vanishing next coefficient, or a multiplier that changes sign fails with the
smallest witness index found.

This check comes after every other stage, so a family with another proof keeps
that proof. In an affine coordinate it follows the direct routes. The parents
of structural closures may use it too, so a closure can give the first proof of
a family that this check proves directly. Rules with
constant degree, with `deg_x B_n >= 2`, or with negative leading coefficients
are outside this route, and the coefficient conditions are sufficient, not
necessary.

## The f-polynomial transform

The `f_polynomial_transform` route proves a family through the coordinate
`t = x/(1+x)`. With `d_n = e + s (n - n_0)` put
`Q_n(t) = (1-t)^(d_n) P_n(t/(1-t))`, so that
`P_n = sum_k h_(n,k) x^k (1+x)^(d_n-k)` for `Q_n = sum_k h_(n,k) t^k`. For
example `P_n = (5 + 5x + (n-1)x^2) P_(n-1) + x(1+x)(2-x) P'_(n-1)`, `P_0 = 1`,
has `d_n = n` and
`Q_n = (5 + 2(n-1)t) Q_(n-1) + t(2-3t) Q'_(n-1)`, a family with
[degree plateaus](#degree-plateaus).

A linear factor `t - t_i` becomes `(1 - t_i)x - t_i`, and missing degrees give
the root `-1`. So `P_n` is real-rooted when `Q_n` is, wherever its roots lie.
The check is for first-order derivative rules whose derivative coefficient is
divisible by `1 + x`, and it decides:

- the degree bound: if the two top coefficients cancel in degree
  `d_(n-1) = s n + b`, this is the schedule; otherwise `s` is the largest
  degree growth and `e` is the smallest offset allowed by the seeds. The seeds
  satisfy `deg P_n <= d_n`, and every multiplier into a higher degree is the
  zero polynomial in `n`;
- the family `Q_n`: its rule is the exact Mobius transport of the rule
  (`RecurrenceTransformation::Mobius`), an operator identity for every index,
  and every seed is transformed;
- its proof by one of the theorems that the degree-law reversal may use,
  including the degree pattern. No change of coordinates is nested.

`certificate.f_polynomial_transform` stores the schedule and the complete
report on `Q_n`; replay recomputes the degree bound and the transformed family
and replays that report. The route runs last, after the degree-pattern check,
and does not run in an affine coordinate.

## Product representations

Some families are stored with a general rule although their rows are
products. For example the rule
`P_n = 2 P_(n-1) + (2n - 2)(x + 2n - 3) P_(n-2)`, `P_0 = 1`, `P_1 = 2`, has
`P_n = 2n P_(n-1)` for odd `n` and `P_n = (x + 2n - 1) P_(n-1)` for even `n`,
and the rule `P_n = -2x P_(n-1) + (((n-1)(n-2) + 5) x^2 - 3) P_(n-2)`,
`P_1 = 1`, `P_2 = -2x`, has `P_n = (v(n) x^2 - 3) P_(n-2)` for odd `n` and
`(n - 2) P_n = n (v(n-1) x^2 - 3) P_(n-2)` for even `n`,
`v(n) = n(n - 1) + 5`. The product theorem needs the product rule itself, and
the multipliers depend on the parity of `n`, which a single fitted rule with
polynomial coefficients cannot express. The `product_representation` route
finds and proves such a representation.

*Search.* With `L` the order of the rule and `N` its first computed row, exact
rows `P_n` (20 after the seeds) propose, for `m = 1, 2` and a start
`S = N - L + 1 + delay`, `delay <= max-start-delay`, ratio relations
`D_r(n, x) P_n = N_r(n, x) P_(n-1)` for `n >= S`, `r = n mod m`. The reduced
ratio `P_n / P_(n-1)` must have constant degrees at most two on each class,
and `D_r`, `N_r`, with coefficients of degree at most four in `n`, are fitted
by an exact kernel on the class rows except the last two, which must satisfy
the fitted relation. Then `k = 1` when every `D_r` is free of `x`, else
`k = 2`, and `A_r / B_r = prod_(i<k) N_(r-i)(n-i) / D_(r-i)(n-i)` must be a
polynomial in `x` of degree at most two over `Q(n)` (exact pseudo-division).
A family none of whose last three rows is divisible by the row one or two
steps before is rejected at once. The search proposes; it proves nothing.

*Proof.* Writing `N_i = N_(r-i)(n-i)`, `D_i = D_(r-i)(n-i)`, the report
decides, for every index:

1. `f(n) != 0` for `n >= S + L - 1`, and `D_r(n, .)` is not the zero
   polynomial on its whole class (the sum of the squares of its coefficients
   is positive, an exact sign decision);
2. the ratio relations on the rows `S, ..., S + L - 2`;
3. per class, the identity
   `f(n) prod_(i<L) N_i = sum_j c_j(n, x) prod_(i<j) D_i prod_(j<=i<L) N_i`
   in `Q[n, x]`, so that the rule propagates the ratio relations from
   `n - L + 1, ..., n - 1` to `n` (a product of the relations and the rule,
   no division by a row);
4. per class, `A_r prod_(i<k) D_i = B_r prod_(i<k) N_i` in `Q[n, x]`, so
   `B_r(n) P_n = A_r(n, x) P_(n-k)` for every `n >= S + k - 1`;
5. the product theorem on the product family (`m = 1`), or on each class
   `P_(first + c + 2t)` (`m = 2`), whose lag-one rule in `t` has the
   multiplier `A_r` (`k = 2`) or `A_r(n) A_(r-1)(n-1)` (`k = 1`): `B` nonzero
   on the whole class, nonzero real-rooted seeds, and real-rooted multipliers
   for every index of the class (a quadratic by its discriminant on the
   integer range of the class).

Every row from the first index on is then nonzero and real-rooted
(`RealRooted.productSequence_splits` for each class). Interlacing and simple
roots are not claimed. `certificate.product_representation` stores `m`, `k`,
`S`, the polynomials `N_r`, `D_r`, `B_r`, `A_r` and the product reports;
replay decides every hypothesis again from them, rebuilds the product
families and replays their reports. Rules with derivatives, with one term,
with ratios of higher degree, or whose rows have no product structure of lag
at most two are outside the route. It runs after every other stage (also
after the f-polynomial transform), so a family with another proof keeps it,
and it does not run in an affine coordinate. Two catalog families,
A060523 (`m = 2`, `k = 1`) and A137477 (`m = 2`, `k = 2`), are proved this
way, besides one more record of the catalog.

## Rational PF Riordan arrays

We recognize the reduced generating function
`F(x,z)=d(z)/(1-x h(z))`, where `h=z d K`, `d(0)>0`, and `d,K` are nonzero
rational PF series regular at zero. For
`D(x,z)=D_0(z)-x L(z)` and an `x`-free numerator `N(z)`, we compute
`d=N/D_0`, `h=L/D_0`, `K=L/(zN)`, cancelling exactly in each quotient.
The numerator includes every prescribed row, including prefix rows and
extra seeds beyond the recurrence order. An `x`-dependent reduced numerator
is outside this route.

The left production matrix is `Q=T(d) diag(1,T(K))`, a product of TNN
matrices. Its column recurrence generates `[z^n]d h^k`.
[X. Chen, L. Fu and J. Ruan, arXiv:2512.08369v1](https://arxiv.org/abs/2512.08369v1),
Theorem 3(3), gives real-rooted row polynomials. Theorem 4 identifies each
finite row Toeplitz matrix inside products of block embeddings of `Q`,
giving PF rows, hence nonpositive zeros. The definition preceding Theorem 3
explicitly includes noninvertible arrays; `K(0)=0` is allowed.

We decide rational PF by the rational case of
[A. Edrei, Canadian J. Math. 5 (1953), 86--94](https://doi.org/10.4153/CJM-1953-010-3),
the Edrei generating-function theorem, specialized to rational series:
after cancellation the series is
`c z^r prod(1+alpha_i z)/prod(1-beta_j z)` with `c>0`, `r>=0` and
`alpha_i,beta_j>=0`. We test that numerator zeros are real and nonpositive,
denominator zeros are real and strictly positive, and the initial nonzero
scalar is positive. Squarefree gcd layers factor each polynomial exactly;
PRS sign counts and dyadic root isolation cover real algebraic factors and
all multiplicities. These are finite exact decisions of the theorem's
hypotheses, rather than finite checks of its conclusion.

The shared `degree_law_reversal` closure tries
`x^(a*m+b) P_(first_index+m)(1/x)` after every direct route and direct lift,
including affine coordinates, has failed. We use only the canonical reversal:
the least integer slope allowed by the lag multipliers and the least offset
allowed by every seed. The slope can be zero; `MAXIMUM_REVERSAL_DEGREE_SLOPE`
(3) is a guard on this minimum, not a loop over padded reversals.
We skip identities with direct records, including already tried index shifts,
and theorem shapes that reversal cannot enable. The exact transformed rule
and every seed go to the eligible nonrecursive theorem routes, with their
usual start retries. The Riordan theorem needs no such retries: extending the
prescribed prefix by generated rows leaves its all-seed rational GF unchanged.
We reuse that constructed GF when recording its identity step; independent
certificate replay reconstructs it afresh. Section and reversal searches
are not nested in that menu.
`DegreeLawTransform` is also the index-section transform (the public alias
`IndexSectionTransform` retains its JSON shape). Both certificates replay
the same inductive degree bound and rule/seed reversal. Index sections keep
their existing smallest-slope search, including zero. The closure theorem
itself has no slope limit. It preserves zero rows and real-rootedness and
transports one-sided root regions by reciprocation, allowing extra zeros at
0; it does not transport simplicity or interlacing. The existing
affine-coordinate stage handles marker shifts and transports the root region.
The parent menus for residue classes, index sections and catalog lifts
include the Riordan route.

`RouteCertificate::RationalPfRiordan` records the full generating function,
reduced `d,h,K`, their PF factorizations, root signs and isolating intervals,
and isolated zero indices. The six separately recorded and replayed steps are:

1. The formal generating-function identity from the rule and all seeds,
   checked by exact cross multiplication `N E = M D`.
2. The reduced Riordan identity `F=d/(1-x z d K)`.
3. The rational Edrei criterion for `d`, with `d(0)>0`.
4. The rational Edrei criterion for `K`, including positive valuation.
5. The PF Toeplitz characterization and finite Cauchy--Binet:
   `Q=T(d) diag(1,T(K))` is TNN, and `A=Q diag(1,A)`.
6. Chen--Fu--Ruan Theorems 3(3), 4 give PF rows; the
   Aissen--Schoenberg--Whitney theorem gives real nonpositive zeros.

The text report prints this chain and each used closure separately:
polynomial reversal, affine coordinate change, or the Cayley--Hamilton
index section. Other theorem routes keep their JSON fields.
PF supports are intervals; the union of supports of `d h^k` determines
exactly the isolated zero rows and any periodic zero classes. The conclusion
starts after the last isolated zero and names periodic zeros in
`zero_residue_classes`. We assert neither simplicity nor interlacing.

For example, `d=1/(1-z)` and `h=z` gives `K=1-z`, which is rejected:
the rows `1+x+...+x^n` are not all real-rooted. Conversely
`F=1/(1-z-xz)` gives `K=1` and the PF rows `(1+x)^n`.

The binomial-perturbed Euler-orbit route is recorded only when the operators
match, after the existing routes. Its Eulerian Mobius map is exactly
`Q_m(u)=(1+u)^m P_n(u/(1+u))`, with inverse
`P_n(t)=(1-t)^m Q_m(t/(1-t))`. We transport the full rule, check the
inductive degree cap and compare every supplied seed with the canonical
family. The increasing map `t=u/(1+u)` sends `(-1,0)` onto `(-inf,0)`;
degrees, simple roots and directed interlacing are preserved. This proves
A141689 `(s,kappa)=(1,5)`, A141690 `(1,8)`, A141696 `(1,10)`, A141697
`(1,18)` and A147565 `(2,6)`. The first three catalog rules have `m=n+1`;
the last two have `m=n`. Finite exact checks through degree 60 are sanity
checks, separate from the theorem. The reference is
[RealRooted issue #2513](https://github.com/PerAlexandersson/RealRooted/issues/2513);
`lean_declarations` names `RealRooted.strictInterl_of_orbitPerturbation_recurrence`
and, for rows in the Eulerian coordinate, the Cayley-transform interlacing lemma
`RealRooted.strictInterl_cayleyTransform_succ_of_roots_mem_Icc`. Lean replay
remains `not_attempted`.

The positive lag-two Euler route follows the existing routes, preserving
their proof priority. It proves A157147–A157151 (`a=1`, `b=m>=1`, `c=m`)
and A157637 (`c=n/2`). A negative lag correction fails `c>=0`: it does
not prove A157152 (row 8 is not real-rooted) or the open A157153–A157156.
For the [prescribed seeds](negative-euler-lag.md), the failed sign
hypothesis can still report an obstruction, strict ultra-log-concavity
or strict gamma positivity.
The checker requires an identity of rational functions, a nonsingular
rule range and agreement of every supplied seed. The parameter
is the constant value of `b`, with `a=1` and `c=-b`.
These diagnostics never set a real-rootedness proof flag.

The dispatcher tries the first eight, in the order of the parent cascade of
the lift provers, and records every result; the RealRooted row routes
after them are recorded only when the rule has their form, and the
index-section lift only when it finds a section identity (its search and the
all-index argument are documented in the module `index_section` of
`recurrence::lift::parent_theorems` and in `library.md`), and the factor
gauge only when the rule has its form and the residual shape is decided
(module `factor_gauge`). `proved` means that at least one
attempt checked every hypothesis. `not_proved` means that this search did
not find a proof; failure of a sufficient hypothesis is not a
counterexample. Each attempt records its own starting index, interlacing
range, root domain and unresolved obligations, and the RealRooted
declarations of its route where they are recorded (`lean_route`,
`lean_declarations`). `real_rooted_from_index` is the first index `N` with
every row `P_n`, `n >= N`, proved nonzero and real-rooted.

**Zero residue classes.** A residue class whose seed rows are all zero is
zero at every index (for example `P_n = x^2 P_(n-2)` with `P_0 = 1`,
`P_1 = 0`: every odd row is zero; OEIS A003982, A132918 and A286100 have
such a class). The residue-class conclusion then records
`zero_residue_classes: {period, residues}` (residues of the index `n`
modulo the period, not of its offset from the first index): every row
`P_n`, `n >= conclusion.first_index`, with `n mod period` in `residues` is
zero, and only the other rows from `conclusion.first_index` on are nonzero
and real-rooted. Since no index has every later row nonzero, the
discovery report then omits `real_rooted_from_index` and sets
`real_rooted_outside_zero_residue_classes: {from_index,
zero_residue_classes}`; the status stays `proved` (the attempt proves its
stated conclusion) and the statement names the zero rows. A consumer that
turns a report into the claim "real-rooted from index `N` on" must read
`real_rooted_from_index`, or check
`RealRootednessTheoremConclusion::has_zero_residue_classes` on an attempt.
The field is omitted for every other conclusion, so their JSON is
unchanged. A rule whose classes are all zero is not applicable.

## When no criterion proves the record

**Tail.** When one of the first rows (the seeds and the next
`max-start-delay` rows) is zero or not real-rooted, no criterion can prove
the record from its first index. Discovery then reruns every criterion on
the *tail record*: the same rule, starting after the last such row, with
seeds that are rows of the family (generated exactly where needed), so that
the rule computes the same rows. A proof of the tail is the statement
"every row from index `N` on is nonzero and real-rooted", reported as
`real_rooted_from_index = N` with the tail under `tail` (its `reason` names
the excluded row). Typical inputs are OEIS triangles with prefix rows that
are not real-rooted or are zero. (Zero seed rows that the derivative-lag
and iterated-preserver criteria handle themselves give such a proof
directly.)

**Alternative representations.** When neither the record nor its tail is
proved, the recurrence finder (`recurrence --representations`) runs on
exact generated rows in two bounded passes: first-order rules with
derivatives and a left-hand factor `f(n)` (the Liu–Wang and Ma–Wang
shapes), and rules of lag at most two. A common factor `c(n)` of the
fitted coefficients is cancelled (rows where `c` vanishes stay seeds).
Each fitted rule is only a candidate: it is used once
`certify_recurrence_equality` proves, for every index, that it defines
the family's rows (schema `polytool.recurrence-equality.v1`):

- right pseudo-division in the Ore algebra, `w(n) E = H o L + R`, of one rule
  by the other (`ore-algebra`), so that the rows of `L` satisfy `E` at every
  base where `w(n) != 0`;
- when the remainder `R` is not zero and `L` has order one, an invariant
  row annihilator `A(n)` with `nu A(n+1) o T(n) = B(n) o A(n)` and
  `mu R = Z o A` (as for the Hadamard-factor lifts), so that `R` kills
  every row;
- otherwise (neither rule divides the other, or a left-hand factor depends
  on `x`), an *invariant module*: the remainder of one rule modulo the
  other, together with relations of the rows fitted exactly to rows (a
  first-order rule and a row annihilator, used only as seeds), is closed
  under the shift in the module of operators of shift below the order of
  the target rule over `Q(n, x)<D>`, kept in an echelon (Hermite) form.
  The generators `G_l` may carry derivatives on any row, including the
  leading one, and the identities `W_i (S o G_i) = Y_i o L + sum_l
  Z_(i,l) o G_l` and `W E = Y o L + sum_l Z_l o G_l` prove by induction
  that every generator, and then the rule, holds for every index once the
  generators kill the rows at a start base and after the bases where a
  multiplier vanishes (exact row checks, recorded in `checked_bases`; the
  generators are in `invariant_module`);
- exact row checks at the integer roots of `w`, at the restart bases of the
  annihilator induction and at the bases before the rule starts, equal seed
  rows, and left-hand factors that are not the zero polynomial where a rule
  computes a row (they may depend on `x`).

Either direction may succeed: the family's rows satisfy the alternative
rule, or the alternative rows satisfy the defining rule. A candidate not
certified against the family is compared with the alternatives certified
before it (equality is transitive). The criteria then run on the certified
alternative; the report keeps both certificates (`equality` and
`attempts`). This proves, for example, the convolution triangles A030524,
A049324–A049326 and A383348 (constant-coefficient lag rules) by Ma–Wang
through a derivative rule `n P_n = (a + b n + 2 x) P_(n-1) + x (x + c)
P'_(n-1)`, A321966 and A271704 through first-order and derivative-lag
rules, and A180013 by the product route. The search is bounded:
`--max-representation-candidates N` (default 300; 0 disables the stage)
counts finder configurations per pass deterministically, at most four
fitted rules are certified, and the Ore-algebra arithmetic has term,
coefficient-size and work budgets (the invariant-module search stops
early on large intermediate operators). Finding nothing proves nothing.

**Catalog lifts.** When nothing above proves the record (and no root region
is requested), the fourth stage connects it to a family of the bundled OEIS
catalog (930 entries, no external database) by an identity certified for
every index, and transfers that family's statement. Two lifts are tried:

1. *Normalized identification.* A catalog family `S` with
   `T_n = c(n) x^(alpha n + beta) S_(n + s)` for every `n` from some index
   on (`certify_normalized_recurrence_equality`: index shift, dropped
   leading rows, a power of `x` with an affine exponent, a hypergeometric
   scalar proved nonzero for every index). Candidates come from a
   fingerprint index of the catalog, built once per process: the first 16
   rows of every family with the power of `x` removed, denominators cleared,
   the content divided out and a positive leading coefficient, so that the
   scalar and the power of `x` do not change them and the index shift only
   moves them. A family is a candidate when at least 6 of the record's first
   16 rows match at one shift; a family with the record's own rule (up to
   that shift) is skipped. The index is only a hint: each candidate's
   equality is certified, the family is proved from scratch by the stages
   above (never by another lift: depth one), and the proved statement
   "every row from `f` on is nonzero and real-rooted with every root in
   `R`" is carried to the record by
   `transfer_real_rootedness_along_normalization` (a power of `x` adds the
   root `0` to the region; rows the identity does not cover are checked
   exactly). For example A123125 (Eulerian rows with an extra factor `x` and
   a first row `1`) is the catalog family A008292 shifted by a power of `x`,
   which Liu--Wang proves.
2. *Backward basis-map lift.* `find_basis_map_lifts` with the library of
   proved basis maps of the catalog and the published Narayana and Eulerian
   transformations, on the record (on its tail record when discovery has a
   tail): `Q_n = T_P(R_n)` for every `n`, the map theorem sends
   polynomials with roots in a source `S` to ones with roots in a target
   `J`, and the coefficient family `R` is proved to have its roots in `S`
   by the shared parent provers (the same registry theorems). When the
   identity is certified but those provers leave `R` open, `R` is
   identified with a catalog family as in 1, and its transferred region must
   lie in the source of a conclusion of the map theorem. For example A067613
   is `T(R)` for the Hermite basis map of A060821.

The record's statement is "every row from `N` on is nonzero and real-rooted
with every root in the lift's region". Nonzero rows come from the identity
(a nonzero scalar and a power of `x` times a nonzero parent row) for an
identification with a polytool proof; otherwise (an attested parent, which
only states "zero or real-rooted", and the basis-map routes) from the
record's own leading-coefficient certificate (`recurrence degree`), with the
rows before its `holds_from` checked exactly.

*Polytool proofs and catalog attestations.* A parent is either proved by
polytool (its discovery report or theorem route is replayed) or only
asserted by the catalog flag `lean_proved` of the identified family (label
`oeis_catalog:<A-number>:lean_proved`, a Lean proof made outside polytool),
also through the catalog-flag route of the parent provers for a basis-map
coefficient family. A lift with a polytool parent is preferred. A lift
that rests only on a flag gives the status `conditional_on_attestation`
(exit status 1), never `proved`: `real_rooted_from_index` is omitted and the
conditional claim is `catalog_lifts.conclusion` with its labels in
`conditional_on`.

The stage is bounded: `--max-lift-candidates N` (default 6; 0 disables the
stage) counts the catalog families sent to certification (the record's and
the coefficient families' together, more matching rows first, then catalog
order); the backward search tries at most 512 maps, certifies at most 16
candidates, runs only when the record's first 12 rows have degree at most
24 (exact root location of the expanded rows is its cost), and keeps one
geometric map `g (a + d t)^k` per pair (`g`, sign of `d`), since the lifts
through the others differ from it by an affine change of the variable. The
fingerprint index and the map library are built once per process; on a
record the other stages leave unproved the stage costs about one second.
The report records
every identification (catalog id, the normalized-equality certificate, the
parent's own discovery report, the transfer or the reason none applies),
the basis-map search with its certifications and the coefficient
identifications, and the `conclusion` (`route`: `normalized_identification`,
`basis_map` or `basis_map_with_identified_coefficients`; `catalog_family`
or `basis_map`; `parent_proof`: `polytool` or `catalog_attestation`;
`from_index`, `root_region`, the leading-coefficient certificate and the
exactly checked rows; `statement`).

**Affine coordinates.** When still nothing gives a polytool proof (a
conditional catalog lift does not stop the stage), the criteria run on the
record in exact affine coordinates. For rational `alpha != 0` and `beta`
put `x = alpha u + beta` and `Q_n(u) = P_n(alpha u + beta)`. By the chain
rule (`D_u = alpha D_x`) the rule

```text
f(n, x) P_n = sum_j sign_j(n) c_j(n, x) D_x^(d_j) P_(n - r_j)
```

becomes, for every index,

```text
f(n, alpha u + beta) Q_n = sum_j sign_j(n) alpha^(-d_j) c_j(n, alpha u + beta) D_u^(d_j) Q_(n - r_j)
```

with the seeds `Q_k(u) = P_k(alpha u + beta)`: an identity of the two
records, not a finite check. `P_n` is zero exactly when `Q_n` is, and the
roots of `P_n` are `alpha r + beta` for the roots `r` of `Q_n`, so

- nonzero rows, real-rootedness, zero residue classes and simple roots carry
  over row by row (the summary fields `real_rooted_from_index` and
  `real_rooted_outside_zero_residue_classes` are those of the inner proof);
- a root region `R` of the rows `Q_n` gives `alpha R + beta` (ends swapped for
  `alpha < 0`; an index-dependent end `v + p n` becomes
  `alpha v + beta + alpha p n`, an exact quadratic end is mapped exactly);
- interlacing: for `alpha > 0` the relation of the inner theorem holds for
  `P_(n-1)` and `P_n` (`interlacing_orientation: preserved`). For
  `alpha < 0` the order of the roots is reversed (`mirrored`): in increasing
  order the roots of `P_n` and `P_(n-1)` alternate starting with the
  smallest root of `P_n`. That is `P_(n-1)` interlacing `P_n` when
  `deg P_n = deg P_(n-1) + 1` and `P_n` interlacing `P_(n-1)` when the
  degrees are equal; the stage records the orientation and claims nothing
  more. The inner statement (for example the windows `P_A << P_B` of the
  fixed-delay route) is about the rows `Q_n`.

The candidate coordinates come from the rule alone, in a deterministic
order: the nonzero rational roots `beta` of the factor free of `n` of each
coefficient polynomial (the term coefficients in the order of the rule,
then the left-hand factor), each with `alpha = 1` and then `alpha = -1`,
and last the reflection `x = -u`. A coefficient `x - 1` thus suggests
`u = x - 1`. The iterated-preserver criterion uses the same root helper for
its translation coordinates. At most `--max-affine-coordinates N`
coordinates are tried (default 8; 0 disables the stage); a requested root
region is pulled back to `u`. In each coordinate every criterion runs on
the transformed record, and on the transformed tail record when discovery
has a tail; no other stage runs there (depth one), and the parents of
catalog lifts are proved without this stage. The search stops at the first
coordinate with a proof. On a record that nothing proves, the stage costs
about as much as running the criteria once per coordinate.

The report field `affine_coordinates` holds `options`,
`candidates_available` (the size of the menu), `coordinates` (each with
`coordinate` = `slope`, `intercept`, `reason`; the transformed `recurrence`
and its `attempts`; an optional transformed `tail`; `proved`) and the
`conclusion` (`coordinate`, `theorem`, `on_tail`, `from_index`,
`zero_residue_classes`, `root_region` mapped to `x`, `simple_roots`,
`interlacing_from`, `interlacing`, `interlacing_orientation`, `statement`).
For example A118424 and A118884, `P_n = 2 P_(n-1) + (x - 1) P_(n-L)` with
`L = 3, 4`, are the fixed-delay window `Q_n = 2 Q_(n-1) + u Q_(n-L)` in
`u = x - 1`: every row is real-rooted with every root in `(-inf, 1)`.

**Not applicable.** A rule with an inhomogeneous term matches none of the
criteria (they all need a homogeneous rule); the status is then
`not_applicable` with `not_applicable_reason`.

**Known limitation: left-hand factors depending on `x`.** A left-hand
factor `x^e f(n)` is normalized exactly when `x^e` divides every
right-hand coefficient. Other left-hand factors that depend on `x` (for
example `prod_j (x + n + 2 + j)`) are not supported: the criteria report
`not_applicable` with that reason, and the equality certificates reject
them. Normalizing by exact division of the whole rule by a factor `h(n, x)`
dividing every coefficient would be the natural extension; no catalog rule
needs it yet.

`--max-start-delay N` allows a theorem induction to start later after checking
the skipped rows exactly (default 3, maximum 16 in CLI/MCP). The library also
accepts a requested root region through `RealRootednessTheoremOptions`.
The report schema is `polytool.recurrence-proof-discovery.v1`.
Exit codes are 0 for a proof, 1 for no proof (including
`conditional_on_attestation`), and 2 for invalid input.
With `--verify`, 0 means the report replays, including a valid `not_proved`
report; the replay output preserves the discovery status.

`--verify` checks a saved report's claims, not byte equality with a
recomputation. The search is rerun on the recorded record and options
(same recurrence, seeds, start delay bound and root region); the recorded
attempts must be of exactly the criteria of the recomputed attempts, in
order, and each recorded attempt must equal its recomputed attempt or
replay on its own (a report of an earlier version of that check). A
recorded attempt that proves nothing where the current check proves is
accepted as superseded; a proved attempt always replays. The tail record is
re-derived from the supplied record, every
alternative's equality certificate and attempts are recomputed, and the
summary fields (`status`, `real_rooted_from_index`,
`real_rooted_outside_zero_residue_classes`, `trivially_real_rooted`,
`statement`) must follow from the recorded
attempts alone, so a report never claims more than its attempts prove.
The catalog-lift stage is replayed from its certificates: every normalized
equality (its source must be the named catalog family's record), every
parent report (a depth-one discovery on that record, replayed itself), every
transfer and its premise (a proved conclusion of the parent report, or the
catalog flag of the named entry), the basis-map search with every
certification, and each coefficient identification against its lift; the
conclusion is then recomputed from the recorded attempts. The
affine-coordinate stage is replayed by recomputing the candidate menu (the
recorded coordinates must be its first ones, in order, up to the bound or
the first proof), every transformed record and the reference attempts on
it; the recorded attempts are replayed like those of the record and the
conclusion is recomputed. A
recomputation that proves more is fine; a report saved before a criterion
was added no longer replays and is recomputed. Missing, extra or repeated
attempts, reordered attempts and attempts flipped to proved are rejected.

## Degree laws

The Liu--Wang, derivative-lag and Liu--Wang three-term criteria need a degree
law with leading coefficients of one sign.  Each first tries its own exact
degree step; where that is too narrow (a negative lag multiplier of the top
coefficients, top terms that cancel, a degree-step table outside the
supported cases) it takes the hypothesis `degree_law` from the shared
leading-coefficient module (`certify_leading_coefficient`, also the command
`polytool recurrence degree`), whose certificate is recomputed when the
report is replayed.  The hypergeometric-row criterion does the same for its
first coefficient in the reversal coordinates (the leading coefficient,
hypothesis `first_coefficient`).  Reports proved by the local steps are
unchanged.  The module works without any real-rootedness hypothesis, so it
can also be run first to see the degree schedule, the exceptional initial
rows and the leading-coefficient signs of a fitted recurrence.

## Product certificates

For each recurrence index, the multiplier checker supports:

- `g(n) h(x)`, with arbitrary-degree fixed `h` checked exactly and `g(n)`
  proved nonzero on the entire integer range;
- `a(n)x^2+b(n)x+c(n)`, including linear and constant cases, using
  `b(n)^2-4a(n)c(n) >= 0` and `a(n)^2+b(n)^2+c(n)^2 > 0` throughout the
  range; this allows a quadratic to drop to a nonzero linear or constant;
- products of these factors discovered by exact bivariate factorization
  when the leading coefficient in `x` is a nonzero constant.

All coefficients are rational. Sign statements use exact integer-range
certificates, not a finite sample of indices. For example, the multiplier
`x^2+n-10000` fails at `n=10001`, even though the first 10000 steps pass.
Quadratics such as `x^2-n` need no rational linear factorization.

Automatic bivariate factorization is limited to degree 12 in each variable
and 256 recombination subset trials. An unsupported factor or exhausted
factorization budget leaves an unresolved obligation. Nonconstant leading
coefficients are supported directly for degree at most two and for separable
multipliers; general higher-degree factorization over `Q(n)` is not provided.
The current conclusion requires nonzero rows, so zero seeds and zero
multipliers are not accepted by this rule. Repeated roots are allowed.

Requested open root intervals can be checked for separable factors and
linear/quadratic factors of fixed degree. For a quadratic with real roots,
the vertex and endpoint evaluation decide whether both roots lie beyond an
endpoint. Degree drops with a requested interval may remain unresolved or
fail a sufficient fixed-degree hypothesis even when real-rootedness alone
is proved. In the existing parent-transfer pipeline, the new product rule
is tried directly with negative roots required; a proof of arbitrary real
roots alone is not used for a transfer requiring nonpositive roots.

## Lean correspondence and evidence

The report records `lean_replay: "not_attempted"`. Rust checks and certificate
replay do not generate a Lean kernel certificate. Existing Lean declarations
are reusable building blocks; normalizations, exact arithmetic certificates,
index shifts and inductions still require formal replay when one is wanted.
The inventory below was source-inspected at RealRooted revision
`1fc0e36cc67a28fa0fa0be4a1bab818926e020fd` (the two row routes at
`0d0bf80e278275b57f8a1ba4b12edce102b56747`; the positive lag-two Euler
route at `5d30bc9fc69d3473c7b7d97afadf04921be45f7f`; the degree-pattern and
f-polynomial routes at `f0f5e430a5d1e7be39eeab0d7b901662f3d5ee34`).

| General building block | Primary Lean source | Additional correspondence work |
| --- | --- | --- |
| `RealRooted.productSequence_splits` | [Product induction](https://github.com/PerAlexandersson/RealRooted/blob/1fc0e36cc67a28fa0fa0be4a1bab818926e020fd/RealRooted/Interlacing/Euclid.lean#L118) | Scalar division, residue classes and multiplier certificates |
| `RealRooted.favardInterlacing` | [Favard](https://github.com/PerAlexandersson/RealRooted/blob/1fc0e36cc67a28fa0fa0be4a1bab818926e020fd/RealRooted/Favard.lean#L21) | Its normalized constant/linear seeds cover a subcase; general seeds, reciprocal coordinates and region certificates need their step arguments |
| Derivative recurrence interlacing | [Derivative recurrence](https://github.com/PerAlexandersson/RealRooted/blob/1fc0e36cc67a28fa0fa0be4a1bab818926e020fd/RealRooted/DerivativeRecurrence/Interlacing.lean) | Degree, leading signs and root-location induction; do not substitute a global-sign theorem for a sign condition only at roots |
| `derivativeRecurrence_splits_of_degree_pattern_of_nonnegCoeffs`, `derivativeRecurrence_strictInterl_of_degree_pattern_of_nonnegCoeffs` (route `degreePattern`) | [Derivative recurrence](https://github.com/PerAlexandersson/RealRooted/blob/f0f5e430a5d1e7be39eeab0d7b901662f3d5ee34/RealRooted/DerivativeRecurrence/Interlacing.lean#L231) | The periodic degree law and the coefficient signs from the `cancel` certificate; Lean's `StrictInterl` allows repeated and shared roots, so polytool reports weak interlacing |
| `splits_fPolynomial`, `eq_fPolynomial_of_derivativeRecurrence_of_natDegree_zero`, `splits_of_eq_fPolynomial` (route `fTransform`) | [f-polynomial recurrence](https://github.com/PerAlexandersson/RealRooted/blob/f0f5e430a5d1e7be39eeab0d7b901662f3d5ee34/RealRooted/SymmetricDecomposition/FPolynomialRecurrence.lean#L159) | Lean's recurrence identity is for a constant first row and `d_n = n - n_0`; other schedules use only `splits_fPolynomial`. The inner theorem has its own correspondence |
| `derivLag_strictInterl_of_nonnegCoeffs` and Liu–Wang steps | [Derivative-lag](https://github.com/PerAlexandersson/RealRooted/blob/1fc0e36cc67a28fa0fa0be4a1bab818926e020fd/RealRooted/DerivativeRecurrence/QuadraticLagStrict.lean) | Report-specific `halfGrowth`/`sign` conditions and any power-of-x normalization |
| `affineEndpointStep_closed` and endpoint multiplicities | [Ma–Wang endpoint step](https://github.com/PerAlexandersson/RealRooted/blob/1fc0e36cc67a28fa0fa0be4a1bab818926e020fd/RealRooted/MaWang/EndpointTwoSided.lean#L298) | Affine coordinate change and multiplicity-counter induction |
| Three-term sign and window steps | [Three-term recurrence](https://github.com/PerAlexandersson/RealRooted/blob/1fc0e36cc67a28fa0fa0be4a1bab818926e020fd/RealRooted/ThreeTermRecurrence/Interlacing.lean) | Degree and root-region invariants appropriate to the selected route |
| `strictInterl_of_scaled_fixedDelay_recurrence`, `hasNonnegCoeffs_of_scaled_fixedDelay_recurrence` (route `variableDelay`) | [Fixed-delay window](https://github.com/PerAlexandersson/RealRooted/blob/0d0bf80e278275b57f8a1ba4b12edce102b56747/RealRooted/Interlacing/VariableDelay.lean#L280) | Division by the constant first row, the seed rows as window steps, the sign certificates of `a` and `b` |
| `LinearRecurrence.ofMatrix_pow_isSolution_subsequence`, `RealRooted.Tactic.reflectedRecurrence_isSolution`, `RealRooted.Tactic.prependedRecurrence_isSolution` (route `pathPower`) | [Subsequence recurrence](https://github.com/PerAlexandersson/RealRooted/blob/0d0bf80e278275b57f8a1ba4b12edce102b56747/RealRooted/Mathlib/Algebra/LinearRecurrence/Subsequence.lean#L121), [path-power route](https://github.com/PerAlexandersson/RealRooted/blob/0d0bf80e278275b57f8a1ba4b12edce102b56747/RealRooted/Tactic/Row/PathPower.lean) | Lean's route fixes the parent (path-power clique polynomials, the `CubicParent` instance of Tran--Zumba); here any constant-coefficient parent found by factoring `chi_T(w^p)` and proved by a polytool theorem, whose report is the parent's correspondence |
| `forall_eq_C_mul_pow_of_rec2`, `forall_eq_C_mul_pow_of_rec3`, `interlaces_of_forall_eq_C_mul_pow` (route `powerForm`), `splits_C_add_C_mul_X_add_C_mul_X_sq`, `splits_palindromic_quartic` (route `closedForm`), `eq_pow_mul_of_factoredThreeTerm` (route `factorPower`) | [Power form](https://github.com/PerAlexandersson/RealRooted/blob/0d0bf80e278275b57f8a1ba4b12edce102b56747/RealRooted/ProductSequence/Interlacing.lean#L140), [quadratic and palindromic quartic](https://github.com/PerAlexandersson/RealRooted/blob/0d0bf80e278275b57f8a1ba4b12edce102b56747/RealRooted/QuadraticRoot.lean#L160), [factor power](https://github.com/PerAlexandersson/RealRooted/blob/0d0bf80e278275b57f8a1ba4b12edce102b56747/RealRooted/Recurrence/FactorPower.lean#L19) | Lean's routes fit a closed form per family (orders two and three, a linear `q`, positive palindromic coefficients); here the gauge, the residual span and the coefficient polynomials come from the rule and the seeds exactly, for any order, with the mirror and straddling palindromic cases, the cubic discriminant (no Lean counterpart) and a dominant-root argument for nonzero rows |
| `exists_mul_add_lt` (route `subseq`) | [Residue reassembly](https://github.com/PerAlexandersson/RealRooted/blob/0d0bf80e278275b57f8a1ba4b12edce102b56747/RealRooted/ThreeTermRecurrence/HalfGrowth.lean#L127) | The class rules in the class index and each class report's own correspondence; Lean's `rr_row_subseq_splits` covers periods 2 to 6 and class rules with one or two lags |
| `RealRooted.lagTwoEuler_recurrence_certificate`, `RealRooted.lagTwoEuler_recurrence_simpleNegRooted` (route `lagTwoEuler`) | [Lag-two Euler recurrence](https://github.com/PerAlexandersson/RealRooted/blob/5d30bc9fc69d3473c7b7d97afadf04921be45f7f/RealRooted/EulerianTriangles/LagTwoRecurrence.lean), [operators](https://github.com/PerAlexandersson/RealRooted/blob/5d30bc9fc69d3473c7b7d97afadf04921be45f7f/RealRooted/EulerianTriangles/LagTwoOperators.lean), [triangle corollary](https://github.com/PerAlexandersson/RealRooted/blob/5d30bc9fc69d3473c7b7d97afadf04921be45f7f/RealRooted/EulerianTriangles/LagTwoTriangle.lean) | Exact theta identity, scalar division and index shift; positive constant/linear seeds and piecewise seed-step scalars; the three rational-function sign certificates. The triangle corollary specializes `a=1`, `b=m>=1`, `c=m lambda_n>=0` |

The existing theorem reports retain their paper references and applicable
Lean declaration names. No theorem is labeled Lean-replayed merely because
its general step appears in the formal library.

### Reverse-Hermite recurrence export

`export_reverse_hermite_replay(&source, &target)` is a small library adapter
for two independently defined recurrence sequences. It accepts homogeneous
unit-leader rules starting at index zero with the same seed count `B >= 2`,
and checks each of the two lag operators in full exact arithmetic:

```text
source: a_j(n) (X + X D) + b_j(n)
target: a_j(n) (X + 2 X D) + b_j(n),     j = 1, 2.
```

Here `n` is the absolute target index and `D` is differentiation in `X`.
Missing lags are zero. Coefficients may be arbitrary rational polynomials in
`n`, and repeated terms are added before comparison. This is a symbolic
coefficient comparison; agreement on finitely many generated rows cannot
make an incompatible operator pass. Every one of the `B` seeds is checked
against the exact reverse-Hermite basis
`H_k(X) = sum_j k!/(2^j j! (k-2j)!) X^(k-j)`.

The result has schema `polytool.reverse-hermite-replay.v1`. It records the
ordinary source and target recurrence records, two `lag_coefficients`
entries (lag one, then lag two, each with ascending `multiplication` and
`constant` coefficients), and `lean_replay: "not_attempted"`. `verify()`
repeats all structural and seed checks and rejects altered coefficients,
derived fields or a claimed Lean replay. It does not call the basis-map
Ore-division verifier: the general derivative transport needed by that
verifier remains outside its supported class.

`export.to_lean("ExampleNamespace")` generates two independent recursive
Lean definitions, a finite seed proof and an application of
`RealRooted.eq_reverseHermiteTransform_of_lag_two`. It imports
`RealRooted.Transforms.ReverseHermiteTransport`, supplied by
[RealRooted #2697](https://github.com/PerAlexandersson/RealRooted/pull/2697).
The generated source requires a checkout containing that transport API.
The recurrence tail starts
at `B`, while the theorem's shift is `B-2`; its seed hypothesis also covers
every earlier exceptional row. The output contains no proof holes, but it
must still be compiled in a RealRooted checkout with that module. Exporting
source text leaves the replay status at `not_attempted`.

The first fixture uses the catalog definitions of A261139 and A261318:
source seeds `1, 0, X^2`, target seeds `1, 0, X + X^2`, and lag coefficients
`(a_1,b_1)=(1,-2)`, `(a_2,b_2)=(1,-1)`. To reproduce the finite record and
Lean source:

```sh
cargo run --locked -p polytool --features examples --example reverse_hermite_replay -- --json
cargo run --locked -p polytool --features examples --example reverse_hermite_replay
```

The fixtures are `tests/fixtures/lean-replay/a261318.json` and
`tests/fixtures/lean-replay/a261318.lean`. An exported identity concerns the
recurrence-defined sequences. Identifying a sequence with an external
family, supplying a source PF proof and using the preserving-transform
theorem are separate formal obligations. This adapter does not change
proof-discovery results or promote a finite fit to a proof.

### Poisson differential recurrence export

`export_poisson_replay(&recurrence, &parameter)` recognizes a homogeneous
single-lag differential rule with unit leading coefficient:

```text
P_n(X) = sum_j A_j(n, X) D^j P_(n-1)(X).
```

The parameter `c` is an exact nonnegative rational. The coefficients may be
arbitrary rational polynomials in the absolute target index `n` and `X`.
The recognizer adds repeated terms exactly, sets `F(n, X) = A_0(n, X)`, and
checks the complete polynomial identities

```text
j! A_j(n, X) = c^j X^j D^j F(n, X)
```

through the maximum of the supplied differential order and the degree of
`F` in `X`. Missing coefficients are zero. The degree bound certifies the
remaining tail; a truncated differential operator cannot pass merely
because its lower-order coefficients agree. The case `c = 0` is ordinary
multiplication and is handled without dividing by the parameter. Zero and
constant factors are also supported.

The exporter accepts at most 64 seed rows and bounds the complete output
by `MAX_POISSON_REPLAY_COEFFICIENT_CELLS = 20_000` exact coefficient strings,
including repeated polynomial arrays, seeds and factorial witnesses. It
checks this bound before constructing the witnesses. This limits the
representation size, not the degree range of the Lean theorem.

The `polytool.poisson-replay.v1` record contains the canonical recurrence,
parameter, `poisson_factor`, padded `derivative_coefficients`,
`replay_order`, full `coefficient_identities`, pinned Lean API provenance,
`unresolved_obligations`, and `lean_replay: "not_attempted"`. The full
factorial identities are witnesses in `Q[n, X]`; finite row samples are
not used to establish them. `verify()` reconstructs all canonical fields,
including the obligations and status, and rejects altered derived data.
The provenance fields `lean_module`, `lean_identity_theorem`,
`lean_certificate_type`, and `lean_source_revision` identify the API used by
the renderer; they are checked by reconstruction and do not attest replay.

`to_lean("ExampleNamespace")` generates an independent recurrence
definition, proves its finite coefficient identities, and constructs a
conditional `RealRooted.Poisson.RecurrenceCertificate`. Its core identity
uses `RealRooted.Poisson.sum_mul_iterate_derivative_eq_starC` in
`RealRooted.Transforms.PoissonTransport`, supplied by
[RealRooted #2699](https://github.com/PerAlexandersson/RealRooted/pull/2699).
The exporter does not invoke Lean; the generated source must be compiled
against the recorded API revision or a compatible successor.

Every supplied seed is retained. For `B` seeds, the first recurrence
output is row `B`, the certificate's `start` is `B-1`, and its factor at
relative index `n` is `F(n+B, X)`. The caller must prove PF of every seed
and every factor used in the tail. These hypotheses remain explicit even
when coefficient recognition succeeds. An identification with an external
OEIS or combinatorial family is a further obligation when such a family
is claimed.

The example uses the expanded third-order operator
`(N + 1/2)(N^2 + 9/4)`, where `N = X(1+D)`. Its Poisson factor is
`(X + 1/2)(X + 3/2)^2`, including the repeated-root boundary:

```sh
cargo run --locked -p polytool --features examples --example poisson_replay -- --json
cargo run --locked -p polytool --features examples --example poisson_replay
```

The corresponding fixtures are
`tests/fixtures/lean-replay/poisson_cubic.json` and
`tests/fixtures/lean-replay/poisson_cubic.lean`. In RealRooted, a supplied
certificate is consumed by `rr_row_splits (certificate := cert)`; its
diagnostic variant prints a replayable call. This library export does not
change the automatic proof-discovery search or infer an unknown parameter.

### Touchard product recurrence export

`export_touchard_replay(&source, &target)` checks two independently supplied
recurrences. The source must have a homogeneous single-lag product rule with
unit leading coefficient:

```text
P_n(X) = g(n, X) P_(n-1)(X).
```

The target may be an expanded differential rule. The exporter first recognizes
it with the Poisson exporter at parameter one and then checks its full factor
identity `F(n, X) = S(g(n, X))`, where `S(X^k) = T_k(X)` is the Touchard basis
transform. Coefficients are exact rational polynomials in the absolute target
index `n` and `X`. Repeated source terms are added before comparison. The
Touchard rows come from the canonical recurrence `T_0 = 1`,
`T_(k+1) = X (T_k + T_k')`, through the existing basis-map routines.

Both records must start at zero and provide the same number of seeds,
between one and 64. Every target seed must be the exact Touchard image of
the corresponding source seed, including any exceptional prefix before the
recurrence starts. Comparing a finite sample of later rows is not used as
evidence. Before either input is parsed, the exporter bounds the aggregate
rectangularized coefficient arrays, including zero padding, denominators,
inhomogeneous terms and seeds. The aggregate output and temporary basis table
are checked separately against the same
`MAX_TOUCHARD_REPLAY_COEFFICIENT_CELLS = 20_000` bound; the nested Poisson export
also retains its existing bound. These checks precede dense basis generation.

The `polytool.touchard-replay.v1` record contains the canonical `source`,
`source_factor`, basis identifier `touchard`, and the existing Poisson export
as `target`. This nested record owns the target recurrence, seeds and all
factorial identities. The outer record adds the Touchard transport API module,
theorem and source revision. Its PF and external-family obligations are copied
from the target's canonical obligations, and both replay statuses remain
`not_attempted`. `verify()` reconstructs the complete record and rejects
altered factors, seeds, provenance, obligations or replay claims.

`to_lean("ExampleNamespace")` renders the independent differential target in
`ExampleNamespace.Target`, followed by the independent product source. It
proves each needed Touchard basis row from the preceding row, then the factor
identity and every seed identity, and invokes
`RealRooted.eq_basisTransform_touchard_of_factor_recurrence` from
`RealRooted.Transforms.TouchardTransport` to identify every row. The target's
conditional PF certificate can then be consumed by
`rr_row_splits (certificate := cert)` as before.

The mathematical assumption is PF of each transformed factor `S(g_n)` and
each transformed seed. The source factors and source rows need not be PF.
The example uses
`g(X) = (X + 1/2)(X^2 + 9/4)`, whose nonreal roots are harmless because
`S(g)(X) = (X + 1/2)(X + 3/2)^2` is PF:

```sh
cargo run --locked -p polytool --features examples --example touchard_replay -- --json
cargo run --locked -p polytool --features examples --example touchard_replay
```

The exact fixtures are `tests/fixtures/lean-replay/touchard_cubic.json` and
`tests/fixtures/lean-replay/touchard_cubic.lean`. Source generation does not
run Lean or identify either recurrence with an external combinatorial family.

## Library and MCP

The library entry point is
`polytool::recurrence::discover_recurrence_proofs(&record, &options)`.
It returns `RecurrenceProofDiscoveryReport`; `report.verify()` replays the
recorded routes (above) and every attempt's exact certificates. Altered
conclusions, missing attempts and mismatched seeds are rejected.
`discover_recurrence_proofs_with_options` takes the bounds of the
alternative-representation stage (`AlternativeRepresentationOptions`),
`discover_recurrence_proofs_with_stages` also those of the catalog-lift
stage (`CatalogLiftOptions`; the report field `catalog_lifts` is a
`CatalogLiftSearch`), `discover_recurrence_proofs_with_stage_options`
takes the bounds of every later stage (`RecurrenceProofStageOptions`,
including `AffineCoordinateOptions`; the report field `affine_coordinates`
is an `AffineCoordinateSearch`), and
`certify_recurrence_equality` certifies two definitions of one sequence on
its own. `check_product_recurrence_theorem` is also available independently.

MCP tools:

- `discover_recurrence_proofs`: `recurrence_json` as JSON text, optional
  `max_start_delay` (default 3, maximum 16),
  `max_representation_candidates` (default 300, maximum 2000, 0 disables the
  alternative-representation stage) and `max_lift_candidates` (default 6,
  maximum 100, 0 disables the catalog-lift stage) and
  `max_affine_coordinates` (default 8, maximum 64, 0 disables the
  affine-coordinate stage);
- `verify_report`: `report` (the object or its JSON text) or `report_id`.

Both tools use the same library code as the CLI and retain the MCP input
limits. The existing `recurrence theorems` command remains the separate
renewal/predecessor-window matcher, with its existing schema and evidence labels.

## Extending coverage

New discovery rules should match a general structural hypothesis and emit
replayable obligations. Named families belong in regression tests only.
Further useful general routes include derivative-of-product induction,
Euler-bidiagonal degree patterns, matrix interlacing with a closed refinement,
and compositions of preserving transformations. Several of these already
have specialized library adapters; composing their certificates into this
direct search and formal Lean replay are further work. This command does not
yet dispatch every theorem or transformation in RealRooted.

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
must certify it for all indices. Its certificate embeds the transport and
the gamma registry proof, or references a nested structural proof in
`parent_proof`. Nonzero rows and positive leading signs are certified by
the registry theorem, a nested structural chain, or a gamma discovery proof
with certified alternative representations. Gamma discovery disables catalog
and structural lifts and affine-coordinate searches, and uses the existing
alternative bounds (300 configurations, four alternatives, 24 generated rows).
These bounds are replayed along with the proof. Nonzero rows also follow from
the recorded leading-coefficient or injectivity chain. Together with gamma
roots `<=0`, this establishes nonnegative gamma coefficients. Equivalently,
all-index symmetry and a positive input leading sign make the lowest nonzero
gamma coefficient positive. Replay recomputes all these obligations.
For `G(z)=g product_i(z-zeta_i)`, `zeta_i<=0`, `r=deg G<=d/2`, we use
`P(x)=x^power g(1+x)^(d-2r) product_i(x-zeta_i(1+x)^2)`.
Each nonconstant quadratic has discriminant `1-4zeta_i>0` and nonpositive
roots; `zeta_i=0` contributes `x`. We claim no simplicity or interlacing.
The seed screen runs before row generation. Forward transport retains the
twelve-row/degree-24 bounds, admits at most 32 source terms of derivative
order at most two and index degree at most three, and consumes one of the
two closure levels. A nested gamma proof cannot invoke forward expansion
again. The existing zero lift budget disables it.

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

## Detailed MCP discovery stages

The compact MCP description is expanded here for reference. The response
view and storage options are described in [mcp.md](mcp.md).

Discover general all-index proofs for a supplied recurrence and seeds.

Forward gamma screens palindromic seeds cheaply, certifies all-index symmetry and gamma
recurrence transport, proves nonnegative gamma rows with roots <=0 through registry or
bounded structural proofs, then expands back; closure_lifts embeds transport and gamma
proof for replay, with nonzero/positive-sign certificates, twelve detection rows, degree
<=24 and one closure level; zero lift budget disables it.

The direct checks retain the order of the parent cascade: product induction,
Favard/three-term, Liu-Wang, derivative-lag, Ma-Wang interval or closed half-line
(linear derivative multiplier with exact endpoint multiplicity), Liu-Wang three-term,
iterated preserver and hypergeometric row, then (only where the rule has their form) the
RealRooted row routes fixed-delay window (variable_delay) and residue classes
(residue_class_subsequences), index-section lift, factor gauge and positive lag-two
Euler (lag_two_euler: theta=x D, positive constant/linear seeds, a>0, b>=a, c>=0 on the
full integer rule range; simple negative roots and strict adjacent/auxiliary
interlacing, exact operator and seed-step certificates; negative lag corrections
excluded), then binomial-perturbed Euler orbit (binomial_perturbed_euler_orbit,
RealRooted issue #2513: exact lag-two theta operators, s>=1, kappa>=s+4, canonical
seeds, integer degree shifts, rule starts at degree >=3 and nonzero denominators; exact
Eulerian Mobius transport Q_m(u)=(1+u)^m P_n(u/(1+u)); simple roots in (-1,0) or
(-inf,0), strict directed adjacent interlacing; replayable coordinate and seed
certificate, RealRooted strictInterl_of_orbitPerturbation_recurrence).

Rational PF Riordan (rational_pf_riordan) builds the reduced exact row generating
function from an index-free homogeneous rule without derivatives and every seed;
recognizes F=d/(1-x z d K), d(0)>0, nonzero rational PF d,K by exact gcd layers, PRS
root signs and dyadic isolation (numerator zeros nonpositive, denominator poles
positive, positive initial scalar).

Chen--Fu--Ruan Theorems 3(3) and 4 include K(0)=0 and noninvertible arrays.

Composes with index-section parents and affine marker shifts; separately replayed GF
identity, Riordan identity, Edrei criterion for each of d and K, TNN product by Cauchy--
Binet and Chen--Fu--Ruan row theorem, with exact zero rows and no simplicity or
interlacing.

Shared degree-law reversal closure (degree_law_reversal), after direct routes and direct
lifts: only the minimal admissible slope (including zero), guarded by 3, and the minimal
seed offset, with an inductive bound from every multiplier and seed; identical already
tried records (up to index shift) and invariant shape failures are skipped; the all-seed
Riordan GF is not retried after extending the prefix with generated rows; transform,
certificate shape and replay shared with index sections; any nonrecursive theorem route
can prove the transformed family, with reciprocal root-region transfer and possible
extra zeros at 0.

Iterated preserver also searches bounded exact second-order factorizations over Q(n)[x]
into first-order menu or Liu-Wang steps on a common closed region, with actual
intermediate degrees and full Ore-identity replay; factorization alone makes no
simplicity or interlacing claim.

Checks hypotheses exactly and returns replayable certificates (with RealRooted
declarations where recorded) and failed/unresolved obligations.

When none proves the record: (tail) if one of the first rows is zero or not real-rooted,
the criteria run on the record after the last such row, and real_rooted_from_index
states 'every row from index N on is real-rooted'; (alternative representations) the
recurrence finder proposes other rules on generated rows (bounded by
max_representation_candidates per pass, default 300, 0 disables), each used only after
an all-index equality certificate (polytool.recurrence-equality.v1, exact Ore-algebra
identity), then the criteria run on it.

A residue-class proof may leave whole residue classes of zero rows
(conclusion.zero_residue_classes, residues of n modulo the period):
real_rooted_from_index is then omitted and real_rooted_outside_zero_residue_classes
gives from_index and the zero classes (every other row from that index on is nonzero and
real-rooted).

(catalog lifts, last) the record is connected to a family of the bundled OEIS catalog by
an identity certified for every index: a normalized identification T_n = c(n) x^(a n +
b) S_(n+s) (candidates from a fingerprint index of the catalog rows) or a backward
basis-map lift Q_n = T_P(R_n); the parent is proved by the stages above (depth one), and
its report, the identity and the transfer are recorded in catalog_lifts (bounded by
max_lift_candidates, default 6, 0 disables; not run with a requested root region).

A lift whose parent is only flagged lean_proved in the catalog (a proof outside
polytool) gives status conditional_on_attestation, never proved.

(affine coordinates, after the lifts) when still nothing proves the record, the criteria
run on it in exact coordinates x = a u + b (Q_n(u) = P_n(a u + b), every coefficient
substituted, D_u = a D_x on derivative terms, seeds mapped; b a rational root of an
n-free factor of a coefficient with a = 1 and a = -1, then the reflection x = -u; depth
one); a proof maps back with root region a R + b and interlacing kept (a > 0) or
mirrored (a < 0), recorded in affine_coordinates (bounded by max_affine_coordinates,
default 8, 0 disables).

Final structural closures compute weight quotients, row-factor cofactors, inverse gamma
expansions and preimages under 1 +/- D or theta+a (a=1,2); registry parent proofs
exclude attestations, closure depth is two, and every identity has an all-index Ore
certificate.

No parent lookup is used in this stage.

The additive closure_lifts field contains named chains with parent proof references;
max_lift_candidates bounds each stage, capped at six (0 disables).

Degree pattern (degree_pattern), after every other stage: first-order rules
P_n = A_n P'_(n-1) + B_n P_(n-1) with degree steps 0 or 1; a residue-class degree law,
positive leading and nonnegative coefficients certified for every index, A_n <= 0 on
(-inf,0]; real-rootedness and weak interlacing, replayable degree-law certificate.

f-polynomial transform (f_polynomial_transform), last: first-order derivative rules with
derivative coefficient divisible by 1+x, P_n(x) = (1+x)^(d_n) Q_n(x/(1+x)); certified
degree bound, exact Mobius transport, one nonrecursive theorem on Q_n; real-rootedness
only.

Parity products (parity_product) check a stationary cubic factorization
(z-mu)(z^2-beta*z+mu^2), polynomial gcd seed allocation (at most 4096 divisors), the
Casoratian start identity and two nonrecursive factor proofs at depth one.

The certificate records both factors; splitting and weak consecutive interlacing
transfer when certified, with no simplicity or strict-interlacing claim.

If the Casoratian fails, independently allocate each parity section as a product of two
same-rule families, using at most 4096 divisor pairs per section and exact rational
relative seed scalars.

Existing residue-class/Liu-Wang and index-section factor checks prove four factors.

Stride-two and symmetric-square Cayley-Hamilton identities plus three seed products per
section certify every index; the additive independent_sections field records both
identities, and factor_proofs contains four reports.

Independent sections claim real-rootedness only, without consecutive interlacing or
simplicity.

Fully scalar rules with scalar seeds use existing routes.

Recorded only when adding a proved conclusion.

An inhomogeneous rule gives status not_applicable.

Stationary affine matrix orbits (matrix_orbit) search bounded companion, threshold and
separated-characteristic realizations, decide every positive-parameter pencil exactly,
and check the nonnegative interlacing start, projection, scalar identity and
nonvanishing.

Their additive certificate.matrix_orbit payload proves real-rootedness only, without
consecutive interlacing.

No named-sequence algorithms.

A proved result concerns the recurrence-defined sequence; a finite fit still needs an
all-index identity for another family.

Lean replay is not attempted.

## Seeded half-step windows

The `half_step_lag` route checks the defining operator, positive lag weights
throughout the integer rule range, unit seeds below the lag, and exact
positive lag steps for extra seeds. It supplies PF rows, the exact degree
and an interlacing window. See
[interlacing refinements](interlacing-refinements.md#seeded-half-step-windows)
for the hypotheses and replay certificate.
