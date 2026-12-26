# A negative lag in the Eulerian recurrence

For A157153 through A157156 take $m=2,3,4,5$, respectively.
Write $P_n(x)=A_n(x,1)$, where $A_n$ is homogeneous of degree $n$.
With $D_x=1+x\partial_x$ and $D_y=1+y\partial_y$, the rule is
$$
 A_n=(x+y)A_{n-1}+mxy(\partial_x+\partial_y)A_{n-1}
      -mxyD_xD_yA_{n-2},\qquad A_0=1,\quad A_1=x+y.
$$
For every fixed real $m\ge2$, **all sufficiently large rows have
simple negative zeros and consecutive rows strictly interlace**.
The [proof and zero count](negative-euler-eventual.md) use the
prescribed starting rows. A [separate check](negative-euler-eventual.md#a-finite-check)
covers every degree through 1000 for the four catalog parameters.
The eventual result gives no explicit starting degree. For every real
$m\ge10^{130}$ a separate [induction on the roots](negative-euler-density.md)
proves strict interlacing in **every** degree. The all-degree question
remains open at $m=2,3,4,5$. At $m=2$ a proposed
[four-state argument](negative-euler-polar.md) has a counterexample
to its derivative interlacing step in row 15. There is also a
[rigidity theorem at two](negative-euler-weight-bounds.md).
Any induction that propagates individual lower bounds by direct
substitution in the weight update must eventually use the exact
weight at every root.

For **every real $m\ge2$**, a [Turán inequality](negative-euler-turan.md)
proves simple negative zeros and strict interlacing through degree
**100**. The all-degree version would suffice by a sign induction
on the negative axis. The inequality holds on that entire axis
[in all sufficiently large degrees](negative-euler-turan-eventual.md)
for each fixed real $m\ge2$, and
[in every degree](negative-euler-turan-induction.md) for
$m\ge10^{160}$. A [root criterion](negative-euler-trajectories.md)
would give a direct induction at small parameters by bracketing
the next squared roots between arithmetic and geometric bounds.
These bounds hold strictly [at all ranks in sufficiently large degrees](negative-euler-all-ranks.md)
for each fixed real $m\ge2$. For the four catalog parameters
[the first twenty ranks](negative-euler-prefix.md) satisfy the
bounds in every degree in which they occur. At the outermost rank
the [elementary proof](negative-euler-trajectories.md#the-outermost-rank-in-every-degree)
covers every real $m\ge2$ and every degree.

There is also a [second difference that interlaces](negative-euler-bracket.md#interlacing-of-the-second-difference-in-large-degree).
For each fixed real $m\ge2$ in all sufficiently large degrees,
$(\Gamma_{n+1}-2\Gamma_n+\Gamma_{n-1})/t$ strictly interlaces
$\Gamma_{n-1}$. All the polynomials
$\Gamma_{n+1}-\lambda\Gamma_n+\mu\Gamma_{n-1}$ for
$\lambda\le2$ and $\mu\ge\lambda-1$ have only real nonpositive zeros.
In fact the [sharp limiting bound](negative-euler-pencil.md)
is $m+2$. Every fixed $\lambda<m+2$ works on the whole ray
$\mu\ge\lambda-1$ in all sufficiently large degrees. At $\lambda=m+2$
an explicit choice of $\mu$ gives nonreal zeros in every degree $n\ge3$.

The first and last variables in a multiaffine refinement give the
Turán inequality on the diagonal, but unrestricted real stability
of that refinement fails at degree 13.

The following approaches address the remaining degrees.

* A [forward determinant test](negative-euler-differences.md)
  uses $\lfloor n/2\rfloor+1$ signs to prove strict interlacing and
  total nonnegativity for the three repeating rows of coefficients.
  The signs hold through $n=32$ for all real $m\ge2$.
  [All forward differences](negative-euler-forward.md) have
  nonnegative ordinary coefficients after homogenization.
* A [semidefinite test](negative-euler-kernel.md) strengthens
  strict Turán positivity to a complex half-plane inequality.
  One spectral factor decides feasibility. The paired root bounds
  also give [positive coefficients on every vertical line](negative-euler-kernel.md#a-coefficient-inequality-on-every-vertical-line)
  in the open left half-plane.
* A [polynomial identity](negative-euler-bracket.md) reduces strict
  Turán positivity to determinants of order two. Allowing a
  multiplier of arbitrary degree makes the test necessary and
  sufficient. One extra coefficient sign gives the separation
  $c_{j+1}<a_j$ for roots two rows apart.
* The [determinant criterion](negative-euler-homotopy.md) reduces strict
  interlacing for every real $m\ge2$ to excluding zeros of one explicit
  polynomial $H_n(m)$ in each degree. An elementary induction settles
  $n\le4m-8$. Exact polynomial signs prove the result through degree 50
  on the entire parameter ray. In all degrees there are positive
  [highest coefficients](negative-euler-disk.md) and a growing set
  of [coefficientwise positive minors](negative-euler-columns.md).
* The [Bézout matrix](negative-euler-bezout.md) gives a separate test for
  a single row. Two signs rule out multiple roots as $m$ varies.
  A [backward interpolation condition](negative-euler-backward.md)
  would instead let one descend from eventual real-rootedness without an
  explicit starting degree. The general sign conditions remain open.
* A [three-row criterion](negative-euler-triples.md) characterizes total
  nonnegativity by two finite moment matrices. Applied to the shifted
  rows $\Gamma_{n-1},\Gamma_n,t\Gamma_n'$, the
  [exact sign test](negative-euler-triples.md#exact-signs-in-the-eulerian-case)
  proves total nonnegativity through degree 32 on the entire parameter
  ray $m\ge2$. The [bordered minors](negative-euler-bordered.md) give
  a way to study those signs directly by word switching.
* The [phase test](negative-euler-samples.md) reduces real-rootedness
  for the four catalog parameters to alternating signs in specified
  intervals in the middle. It also gives a way to check individual
  rows directly, including degree 4000.

| Parameter range | Conclusion |
|---|---|
| $m\ge1$ | [Strict ultra-log-concavity](negative-euler-edge.md#ratios-on-the-coefficient-lattice) in every degree. [Switching suffixes](negative-euler-switch.md) proves the inequalities coefficientwise in $m-1$. [Arithmetic subsequences](negative-euler-sparse.md#arithmetic-subsequences) with $4g^2\ge(n+2-g)\log 4$ have simple negative zeros. |
| $m>1$ | For $c<1/(\sqrt2\,\pi)$ the first $\lfloor c\sqrt{n\log n}\rfloor$ zeros at each end are [real, simple and strictly interlacing](negative-euler-edge.md) for all sufficiently large $n$. |
| $m\ge2$ | [Explicit interlacing at each end](negative-euler-effective-edge.md) for $\lfloor2\sqrt n/3\rfloor$ zeros from degree 900. For $m=2,3,4,5$ this increases to $\lfloor4\sqrt n/5\rfloor$ from degree 1000. |
| $m\ge2$ | A [weighted word argument](negative-euler-curvature.md) gives the exterior count $\lfloor c\sqrt{n\log n}\rfloor$ uniformly for every $0<c<1/\pi$ and all sufficiently large $n$. |
| $m\ge3/2+\sqrt2$ | [Strict gamma positivity](negative-euler-gamma.md) in all degrees. An [obstruction at $m=2$](negative-euler-obstruction.md) explains the limit of this induction. |
| $m\ge2$ | [Eventual strict interlacing](negative-euler-eventual.md). The [empirical distribution of zeros](negative-euler-distribution.md) converges to an explicit probability measure on the negative axis. |
| $1\le m<m_c$ | A positive fraction of zeros stay in a compact set disjoint from the real line. The [critical value](negative-euler-threshold.md) is $m_c=1.7454219730979334078652998\ldots$. |

For rational $m$ the [Rust API](library.md#eulerian-rows-with-negative-lag)
generates exact rows and gives an [exterior bound from a single row](negative-euler-finite.md).
From degree 460 onward, this certifies 16 zeros at each end for
A157153 and 17 at each end for A157154 through A157156.

The [growth law](negative-euler-convergence.md) and its
[boundary case](negative-euler-one.md) use the positive recurrence
below. At and above $m_c$ the [limiting moments](negative-euler-moments.md)
admit a positive measure. At $m=2$, the [spectral bound](negative-euler-distribution.md#failure-of-the-bound-at-two)
used to prove convergence for $m\ge3$ fails. A
[characteristic argument](negative-euler-contact.md) recovers the
needed estimate at two. An [interval calculation](negative-euler-range.md)
extends that argument to $2\le m\le3$.

## A positive recurrence

Set $B_0=1$. For $n\ge1$ compute
$$
\begin{aligned}
 B_n&=xA_{n-1}+(m-1)xy\partial_x A_{n-1}+mxy\partial_y B_{n-1},\\
 A_n&=B_n+yD_x A_{n-1}.
\end{aligned}
$$
Substituting $B_{n-1}=A_{n-1}-yD_x A_{n-2}$ gives the original rule.
This proves coefficient nonnegativity for every real $m\ge1$.

## A word interpretation

For an integer $m\ge1$ read a word on $x,y$ from left to right.
At each letter either leave it unmarked, or choose an earlier occurrence
of the other letter and one of $m$ colors. Forbid adjacent $yx$ when
the $y$ is unmarked or uses color 1 and the $x$ is marked.
Then the coefficient of $x^iy^j$ in $A_{i+j}$ counts the admissible
decorated words.

Indeed an unrestricted last $x$ gives $1+mj$ choices and an
unrestricted last $y$ gives $1+mi$ choices. For a forbidden final
$yx$, the $y$ has $1+(i-1)=i$ choices and the $x$ has $mj$.
Such pairs cannot overlap. Subtracting these extensions of admissible
prefixes gives precisely the negative lag. The auxiliary $B_n$
counts words to which a marked $x$ could be appended without violating
the adjacency rule, ignoring whether a previous $y$ is available.

## What one interlacing step requires

Set $z=(1+x)/(1-x)$ and $q_n(z)=P_n(x)/(1-x)^n$. Put
$$
 L_d=(z^2-1)\partial_z-dz,\qquad C_d=((d+2)^2-L_d^2)/4.
$$
On degree $d$ homogeneous rows, $D_x,D_y$ become $(d+2\pm L_d)/2$.
Thus
$$
 q_{n+1}=zq_n+\frac m2(z^2-1)\left(q'_n-\tfrac12 C_{n-1}q_{n-1}\right).
$$
Suppose $q_n$ has $n$ simple zeros in $(-1,1)$ and the rows satisfy
$q_j(1)=1$, $q_j(-1)=(-1)^j$. For $m>0$ the next row has one
zero in each gap, including the two end gaps, exactly when
$$
 \rho_r=\frac{(C_{n-1}q_{n-1})(r)}{q_n'(r)}<2
 \qquad(q_n(r)=0).
$$
Indeed, the signs of $q_{n+1}$ and $q_n'$ must be opposite at each
$r$. These signs and the endpoint values also suffice by degree.

## The bound need not propagate

Take $m=2$ and start at indices 5 and 6 with the coefficient vectors
$$
 (1,121,2566,2566,121,1),\qquad
 (1,364,22759,250712,22759,364,1).
$$
These have the same constant and linear terms as the catalog rows.
Their transforms
$$
 q_5=z(7z^2-6)(24z^2-23),\qquad
 q_6=(4z^2-3)(16z^2-15)(145z^2-143)/2
$$
strictly interlace. At the three pairs of roots of $q_6$, in the
displayed factor order, substitution gives
$\rho_r=579/4384,917/14464,45122/2244745$.
Hence $q_6,q_7$ strictly interlace as well. Yet at $r=0$ for $q_7$
the ratio is $69528/32449>2$. Direct iteration gives
$$
 P_8(-1)=2^8 q_8(0)=-444480.
$$
The eighth row is monic and reciprocal with positive coefficients.
If all roots were real, grouping them into negative reciprocal pairs
would give four nonpositive quadratic factors at $-1$, a contradiction.
For comparison, the actual A157153 seeds give $P_8(-1)=25792$.
