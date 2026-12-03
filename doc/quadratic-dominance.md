# Complete quadratic dominance decisions using univariate real-rootedness

This note derives a proposed complete replacement for the two-variable NRA query for a
monic characteristic polynomial

\[
P(x,t)=t^2+B(x)t+C(x),\qquad B,C\in\mathbb Q[x].
\]

The univariate decision procedure below is not implemented in the current branch.
Its equivalence, exceptional cases and degree bounds have been independently
reviewed, and the displayed diagnostics were checked with exact symbolic algebra.

The target remains the spectral statement used in `exact-stability`: existence
of a nonreal parameter at which the two characteristic roots have equal modulus,
including a double dominant root. It does not by itself settle active amplitudes,
BKW nondegeneracy, or finite-index real-rootedness.

## 1. Main equivalence

For `C(x) != 0`, the characteristic roots have equal modulus if and only if

\[
\frac{B(x)^2}{C(x)}\in[0,4].
\]

Indeed, for the two nonzero roots `lambda_1, lambda_2`, the ratio on the left
is `lambda_1/lambda_2 + lambda_2/lambda_1 + 2`. The quadratic equation for their
ratio proves both implications. At `C(x)=0`, equality of moduli holds exactly
when `B(x)=0`, when both roots vanish.

First run the existing zero-radius prepass. If `gcd(B,C)` has a nonreal root,
that is already a witness. If `C` is identically zero, this prepass completely
decides the question. From now on assume `C != 0` and all common zeros of `B,C`
are real.

Set, with one common normalization,

\[
H=\gcd(B^2,C),\qquad U=B^2/H,\qquad V=C/H.
\]

Then `gcd(U,V)=1`, and all zeros of `H` are real. Therefore

\[
\text{No nonreal dominance failure}
\iff U-sV\text{ is nonzero and real-rooted for every }s\in[0,4].
\]

This removes the complex parameter from the decision problem. It changes the
question into real-rootedness of an ordinary one-parameter pencil in `x` over
a compact real interval.

The gcd removal is essential. Keeping fixed repeated real factors can make
a discriminant vanish identically; deleting `H` is safe here because the
zero-radius prepass proved that its zero set is real. It is not a generic
license to discard multiplicities in the characteristic polynomial.

## 2. A complete finite algorithm with only rational samples

Let `n=max(deg U,deg V)`.

### Constant ratio

If `n=0`, `V` is a nonzero constant. If `U/V` lies in `[0,4]`, every parameter
outside the zeros of `C` is a witness; one can choose `x=ij` from
`j=1,...,deg C+1`. If `U/V` is outside `[0,4]`, no nonreal witness exists after
the zero-radius prepass.

This branch includes `B=0`: then `U/V=0`, and the two characteristic roots
always have equal modulus. It also handles a polynomial pencil that becomes
the zero polynomial for one `s` without mistakenly treating that zero
polynomial as a safe real-rooted specialization.

### Nonconstant ratio

If `n>0`, put

\[
W=U'V-UV',\qquad
L(s)=u_n-sv_n,\qquad
E(s)=L(s)\operatorname{Res}_x(U-sV,W).
\]

Here `u_n,v_n` denote coefficients at the common degree bound `n`; either can
vanish, but `L` is not identically zero. Since `U,V` are coprime and their ratio
is nonconstant, `W != 0` and `E != 0`.

1. Isolate the distinct real roots of `E` in `(0,4)`.
2. Select one rational number `s_j` in each connected component of
   `(0,4) minus {E=0}`.
3. Use an exact univariate root counter to test whether `U-s_j V` has `n`
   real roots. These sample polynomials have degree `n` and are squarefree.
4. A failed sample yields a nonreal dominance witness. If every sample passes,
   no nonreal dominance witness exists.

**Why event parameters need no algebraic specialization.** Away from `E=0`,
the degree stays `n` and every root is simple, so the real-root count is constant
on each interval. If `U-s_0V` had a finite nonreal root at an excluded event
parameter, that root would persist at nearby real parameters, including a
non-event parameter. Equivalently, a nonzero coefficientwise limit of
real-rooted polynomials is real-rooted, even if its degree drops. The polynomial
`U-sV` is never identically zero in the nonconstant-ratio case: otherwise `U,V`
would be proportional and coprimality would force both to be constant.

Thus the endpoints `0,4`, collisions, and roots escaping to infinity are all
covered without arithmetic over algebraic extensions or evaluating at an
algebraic critical level. The leading-coefficient factor `L` must nevertheless
be present so that the open-cell root counts are constant.

The degree bounds are

\[
\deg W\le2n-2,\qquad \deg_s E\le2n-1.
\]

Consequently, at most `2n` rational sample tests suffice. This is a structural
bound, not a measured runtime claim. The resultant can use the existing exact
univariate kernels. In particular, put `ell=deg W`, evaluate
`Res_x(U-sV,W)` at `ell+1` distinct rational or integer values of `s`, and
interpolate with degree bound `ell`. **Skip the at-most-one value where
`L(s)=0`.** Numerical univariate routines that trim a specialized polynomial
use its actual degree, whereas the polynomial resultant uses the generic degree
`n`. These need not agree at a degree drop. Keep the same normalization of
`U,V,W` at every interpolation point; primitive-normalizing each input separately
would likewise destroy the values being interpolated. No multivariate QE/SMT
is needed.

For a concrete regression, take `B=x`, `C=x^2+3x+5`. Then `H=1`,
`U=x^2`, `V=x^2+3x+5`, `W=3x^2+10x`, and `L=1-s`. The polynomial resultant
is `25s(11s-20)`, equal to `-225` at `s=1`. But trimming the first input to
`-3x-5` and taking its actual-degree resultant with `W` gives `-75`.
Skipping `s=1` in interpolation prevents this error. Alternatively, normalize
`W` to be monic and interpolate `Res_x(W,U-sV)` with `W` first. Its product
formula commutes with the degree drop, but rational monic normalization must
then be preserved exactly.

## 3. Exact witnesses and replay

For a failed rational sample `s_j`, let `F_j=U-s_jV`. Isolate a nonreal root of
the rational polynomial `F_j` in a rational disk wholly in the upper half-plane.
The certificate can store `s_j`, `F_j`, the disk, and the division/gcd identities.
The existing exact centered-disk counter verifies that the disk contains one
root and no boundary root. Since all zeros of `H` are real and `U,V` are coprime,
this root has `C(x) != 0`, and the identity `B(x)^2=s_j C(x)` proves the spectral
claim. No arithmetic in the algebraic parameter field is required.

A certificate for a safe input can store `E`, isolating intervals for its
distinct roots in `(0,4)`, the rational samples, and the exact real-root counts.
Replay checks the algebraic identities, the interval coverage, and the counts.

## 4. An endpoint common-interlacer shortcut

Let

\[
F_0=U,\qquad F_4=U-4V.
\]

If `F_0,F_4` have the same degree and their leading coefficients have the same
sign, then

\[
\text{No nonreal dominance failure}
\iff F_0,F_4\text{ have a common interlacer}.
\]

Multiply both by `-1` if necessary to make their leading coefficients positive.
Now use

\[
U-sV=(1-s/4)F_0+(s/4)F_4
\]

and the common-interlacer/compatibility theorem. A primary source is
A. W. Marcus, D. A. Spielman and N. Srivastava, *Interlacing families I: Bipartite Ramanujan graphs
of all degrees*, Lemma 4.5:
https://cs-www.cs.yale.edu/homes/spielman/PAPERS/Marcus_Spielman_SrivastavaIFI.pdf
(arXiv:1304.4132, Annals of Mathematics 182 (2015), 307--325).

For sorted root multisets `alpha_1 <= ... <= alpha_n` of `F_0` and
`beta_1 <= ... <= beta_n` of `F_4`, the exact test is

\[
\max(\alpha_i,\beta_i)\le
\min(\alpha_{i+1},\beta_{i+1})\qquad(1\le i<n).
\]

This uses exact univariate root isolation and comparison. It is weaker than
requiring `F_0,F_4` themselves to interlace; the latter would miss safe inputs.
The guards on degree and leading signs are essential. Use the event-polynomial
algorithm when they fail.

Two preliminary endpoint checks are even cheaper: a nonreal root of `B`
is a witness at `s=0`, and a nonreal root of `B^2-4C` is a witness at `s=4`.
If either polynomial is identically zero, it gives an immediate global tie
(`B=0`) or an identically repeated characteristic root (`B^2-4C=0`).
Endpoint real-rootedness alone is insufficient; the common-interlacer condition
is what controls the whole segment.

## 5. Diagnostics

### Safe non-pencil family with a short certificate

\[
P(x,t)=t^2+(x^3-9x)t+\frac{3x^4-3x^2+64}{4}.
\]

Here `H=1`, and

\[
F_0=(x^3-9x)^2,\qquad
F_4=(x^2-16)(x^2-4)(x^2-1).
\]

A common interlacer is

\[
g(x)=x(x^2-9)(x^2-9/4).
\]

The coefficient vectors are not rank-one in the nonconstant powers of `x`, so
the existing composed-pencil route does not apply. This is an exact safe result
without an NRA solver. No current-code timeout claim has been measured for it.

### Real-rooted endpoints can hide an interior failure

\[
B=x^2-1,\qquad C=(11x^2-35)/4.
\]

Both `B` and `B^2-4C=(x^2-4)(x^2-9)` are real-rooted. At the rational interior
sample `s=2`, however,

\[
B^2-2C=x^4-\frac{15}{2}x^2+\frac{37}{2}.
\]

As a quadratic in `x^2`, its discriminant is `-71/4`, so it has no real roots.
Any of its four roots supplies a nonreal equal-modulus parameter.

### Degree drops are safe when handled by continuity

\[
B=x,\qquad C=(x^2-x)/2.
\]

The common factor is `H=x`, and `U=x`, `V=(x-1)/2`. Thus
`U-sV=(1-s/2)x+s/2` is linear except at `s=2`, where it is the constant `1`.
Every specialization is real-rooted, so no nonreal dominance failure exists.
The leading coefficients of the two endpoints have opposite signs: this is a
regression for the guard on the common-interlacer shortcut.

### Degree difference two at an endpoint

\[
B=1,\qquad C=x^2+1/4.
\]

For `0<s<=4`, the equation `1-s(x^2+1/4)=0` has only real roots (a double root
at zero when `s=4`). At `s=0` it is constant. This is another safe example that
must use the general event algorithm rather than the equal-degree shortcut.

### Identically zero pencil specialization

For `B=x+1`, `C=(x+1)^2`, one has `H=(x+1)^2`, `U=V=1`, so `U-sV` is zero at
`s=1`. This gives a tie at every nonreal parameter, not a safe specialization.
The constant-ratio branch makes that distinction explicit.

## 6. Implementation placement

Implement the complete decision in a new
`crates/exact-stability/src/dominance/quadratic.rs`, using `univariate` and
`exact-real-roots`. Dispatch for degree-two characteristic input after the
zero-radius prepass and before bivariate squarefree gcd or pencil recognition.
Keep `compile::quadratic_query` as the independent reference route and for
differential tests. Add a typed univariate witness and a typed interval-coverage
certificate; never label a budget exhaustion as a decision.

The common-interlacer shortcut needs an exact common-interlacer test, not the
existing `check_weak_interlacing`/`interlaces_either_order` predicate. Root-array
interval overlap is sufficient and can later become a shared univariate API.

## 7. Secondary general normalization

Before a costly bivariate gcd, detect a polynomial `h(x)` for which
`h^(d-j)` divides every coefficient `c_j(x)` of `t^j`. Then

\[
P(x,t)=h(x)^d Q(x,t/h(x)).
\]

At `h(x)!=0`, all characteristic roots are multiplied by the same nonzero
complex number, so modulus order and multiplicities are unchanged. Any nonreal
zero of `h` was already caught by the zero-radius prepass. Thus this is an exact
coefficient-degree reduction on the remaining domain. It can expose a pencil
or a parameter-free polynomial hidden by a common parameter-dependent root
scaling. This normalization is distinct from translating `t`, which does not
preserve modulus order.


## 8. Parameter inversion can expose existing structural decisions

There is a second general normalization that applies even when the polynomial
root-scaling factor in Section 7 does not divide the coefficients.

Write

\[
P(x,t)=t^d+\sum_{j<d}c_j(x)t^j.
\]

Choose an integer `k >= 0` with `deg c_j <= k(d-j)` for every nonzero `c_j`,
and a rational number `a`. Define

\[
\widetilde P(z,t)
=z^{kd}P\left(a+\frac1z,\frac{t}{z^k}\right)
=t^d+\sum_{j<d}z^{k(d-j)}c_j(a+1/z)t^j.
\]

This is a monic polynomial in `t` with rational polynomial coefficients in `z`.
The map `x=a+1/z` is a bijection of nonreal finite parameters, and the new
characteristic roots are `z^k` times the old ones. Thus the original and
transformed inputs have **exactly the same answer** to the off-real dominance
question, including root multiplicities. Both excluded points, `x=a` and `z=0`,
are real and are outside the query domain.

The implemented `dominance::reciprocal` prepass tries `a=0` and the smallest
allowed `k`, with a size bound checked before constructing the coefficients.
After the original coprime-pencil path, it attempts pencil recognition and the
existing degree-gap theorem on the transformed input. It returns an exact
certificate only when that theorem applies, and otherwise continues with the
original input. It does not recursively invoke formula construction.

Other structural recognizers and rational centers `a` are future extensions.
Degree can increase, so transformed inputs should be tried under a budget,
rather than replacing the original input unconditionally. Recursively sending
the transformation through the full dispatcher would also risk cycling.

For example, the remaining non-pencil cubic

\[
P(x,t)=t^3-xt^2+x^2t-1
\]

is transformed with `a=0,k=1` to

\[
\widetilde P(z,t)=t^3-t^2+t-z^3.
\]

The transformed polynomial is a constant-term composed pencil to which the
already implemented degree-gap theorem applies (`deg A-deg B=3`,
`deg phi=3`). The change of variables therefore makes the existing structural
decision available for this input.

An especially short explicit witness is `x=omega`, a primitive cube root of
unity. Scaling the characteristic variable by `omega` gives

\[
P(\omega,\omega t)=t^3-t^2+t-1=(t-1)(t^2+1).
\]

Hence its characteristic roots `omega`, `i omega`, and `-i omega` are distinct
and all have modulus one.

## 9. A separate modular-support sufficient witness

More generally, suppose integers `r` and `N >= 3` satisfy

\[
k+r(j-d)\equiv0\pmod N
\]

for every nonzero coefficient term `c_{j,k} x^k t^j` of a monic degree-`d`
input. At a primitive `N`-th root `omega`,

\[
\omega^{-rd}P(\omega,\omega^r t)=P(1,t).
\]

Thus an exact failure of unique simple dominance for the **fixed rational
polynomial** `P(1,t)` proves a failure for the original family at the nonreal
parameter `omega`. The existing fixed-polynomial routine can supply the root
modulus comparison. This is a sufficient certificate: a unique dominant root
of `P(1,t)` is inconclusive about other parameters.

For a fixed trial integer `r`, the allowed `N` can be detected from the gcd of
the integers `k+r(j-d)`. If that gcd is at least three, use that gcd as `N`.
If every integer is zero, the identity holds for all nonzero parameters and
one can use `x=i` directly. Gcd one or two gives no certificate by this test.
This recognizer should record the congruences and the fixed-polynomial
certificate; it needs no multivariate solver or arithmetic in a cyclotomic
number field. It includes the cubic example above with `r=1,N=3`.
