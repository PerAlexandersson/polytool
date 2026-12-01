# exact-real-roots

Exact real-root counting and real-rootedness tests for dense univariate
polynomials with integer coefficients.

The crate accepts coefficient slices in ascending degree order and uses
arbitrary-precision integer arithmetic. It handles repeated roots by counting
the distinct roots of the square-free part. The implementation combines exact
low-degree formulas, a signed Collins--Brown subresultant pseudo-remainder
sequence, and an independent Uspensky/Descartes path. The subresultant path
divides out predictable exact factors instead of computing a coefficient GCD
after every pseudo-division. Root-counting calls stream the sequence through
two active polynomials and one reusable scratch buffer; they retain only the
endpoint sign variations and final gcd degree needed by Sturm's theorem.

From degree 16, distinct-real-root counts, square-free degrees and the PRS
real-rootedness test take a multimodular Sturm--Habicht route when it is
cheaper. The count is read off the signs of the principal subresultant
coefficients `psc_j(P, P')`: each is computed modulo word-size primes by one
remainder sequence over `F_p`, and its sign is recovered exactly by the
Chinese remainder theorem once the product of the primes exceeds twice a
rigorous bound (the smaller of Hadamard's bound and a root-separation bound).
Only primes dividing the leading coefficient are skipped; no modular result is
trusted beyond the bound. The subresultant PRS runs first and continues while
its extrapolated cost stays below the estimated modular cost, because it wins
whenever its coefficients stay far below those bounds (large `gcd(P, P')`,
products of small linear factors). Positive-root counts always
use the PRS, since they need signs at zero.

With the optional cargo feature `parallel` (off by default; never on wasm32) the per-prime
residues of the multimodular route are computed on the shared pool of
`exact_algebra::parallel` and combined in prime order, so results do not depend on the
thread count. The default is one thread; choose it with
`exact_algebra::parallel::set_thread_count` or `POLYTOOL_THREADS=N|auto`.

```rust
use exact_real_roots::{
    count_real_roots_prs_bigint_coeffs, is_real_rooted_fast_bigint_coeffs,
};
use num_bigint::BigInt;

// (x + 1)^3
let polynomial: Vec<BigInt> = [1, 3, 3, 1].into_iter().map(BigInt::from).collect();
assert!(is_real_rooted_fast_bigint_coeffs(&polynomial));
assert_eq!(count_real_roots_prs_bigint_coeffs(&polynomial), 1);
```

`isolate_real_roots_bigint_coeffs` isolates the distinct real roots by Sturm
bisection: each root is returned either exactly (a `DyadicRational`) or in an
open interval with dyadic endpoints that are not roots, sorted increasingly.

`polytool` re-exports this API from `polytool::root_count` (and the most-used
items from its crate root).

## Source layout

The crate-root facade keeps all public paths unchanged. Private modules separate
integer arithmetic (`arithmetic`), signed remainder sequences and Sturm--Tarski
counts (`prs`), the independent Descartes path (`uspensky`), coefficient filters
and adaptive tests (`coefficient_tests`), dyadic root isolation (`isolation`)
and the multimodular Sturm--Habicht count (`sturm_habicht`).
Independent regression oracles live in `tests`.

## Algorithm lineage

The subresultant scaling is a clean Rust implementation of the classical
Collins--Brown recurrence described by Brown and Traub and by Cohen. FLINT's
public root-counting documentation is used as a design and performance oracle;
this crate does not translate or incorporate FLINT source code.

- S. Basu, R. Pollack and M.-F. Roy, *Algorithms in Real Algebraic
  Geometry*, Chapter 4 (signed subresultants, Sturm--Habicht sequences and
  the Cauchy index), Springer, 2nd edition, 2006.
- W. S. Brown and J. F. Traub, “On Euclid's Algorithm and the Theory of
  Subresultants,” *JACM* 18 (1971), 505–514,
  <https://doi.org/10.1145/321662.321665>.
- FLINT `fmpz_poly` root-counting documentation,
  <https://flintlib.org/doc/fmpz_poly.html#roots>.
