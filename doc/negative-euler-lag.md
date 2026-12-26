# Eulerian rows with negative lag

For A157153 through A157156 take $m=2,3,4,5$, respectively.
Set $D_x=1+x\partial_x$, $D_y=1+y\partial_y$ and
$$
 A_0=1,\quad A_1=x+y,\quad
 A_n=(x+y)A_{n-1}+mxy(\partial_x+\partial_y)A_{n-1}
      -mxyD_xD_yA_{n-2}.
$$

**Open problem.** For every real $m\ge2$, does $P_n(x)=A_n(x,1)$
have only simple negative zeros, with consecutive rows strictly
interlacing, in **every** degree? This remains open for all four
catalog parameters. The prescribed starting rows matter.

| Range | What is proved |
|---|---|
| All real $m\ge2$ | [Strict interlacing through degree 101](negative-euler-forward.md#exact-checks) and [through degree $4m-8$](negative-euler-homotopy.md#a-direct-induction-for-large-parameters) when $m\ge3$. |
| $m=2,3,4,5$ | [Every row through degree 1000](negative-euler-eventual.md#a-finite-check). |
| Each fixed real $m\ge2$ | [Every sufficiently large degree](negative-euler-eventual.md), with no numerical starting degree. |
| All real $m\ge10^{130}$ | [Every degree](negative-euler-density.md), by a lower bound for the angular density of the roots. |

For the general problem it suffices to treat $n>101$ and
$2\le m<\min(10^{130},(n+8)/4)$. A proof for each fixed $m$
eventually does not fill this gap. At the four catalog parameters
only degrees above 1000 need attention.

## One notation for three rows

Use the gamma polynomials and their monic transforms
$$
 P_j(x)=(1+x)^j\Gamma_j\!\left(\frac{x}{(1+x)^2}\right),
 \qquad p_j(z)=z^j\Gamma_j(-1/z^2).
$$
Since $P_j(-s)=s^{j/2}p_j((1-s)/\sqrt s)$, $s>0$, the question
is equivalent to strict interlacing of the $p_j$ on the real line.
For middle index $n$ put
$$
 G=\Gamma_{n-1},\quad P=\Gamma_n,\quad H=\Gamma_{n+1},
 \qquad F=(P-G)/t,\quad J=(H-2P+G)/t.
$$
Write $g,p,h$ for the three monic transforms. The
[coefficient recurrence](negative-euler-homotopy.md#exact-calculation)
generates the inputs to the exact checks.

## Three ways to close the gap

**1. Induct on the degree.** Given strict interlacing of $g,p$, let
$d=\lfloor(n-1)/2\rfloor$ and $W(A,B)=A'B-AB'$. For $n\ge3$ it
suffices to prove
$$
 [t^d]J>0,\qquad W(G,J)>0,\qquad W(J,F)\ge0
 \quad\text{on }t<0.
$$
The [two Wronskians](negative-euler-forward.md#two-wronskians)
characterize when every totally nonnegative two-by-three matrix
of rank two with positive first column sends $(G,tF,tJ)^\top$
to an ordered interlacing pair. The rows $(1,1,0),(1,2,1)$ give
$P,H$. With the last inequality strict, this also proves
[interlacing after taking first differences](negative-euler-forward.md#interlacing-after-taking-first-differences).

There is an equivalent matrix test under the same hypotheses.
The [leading blocks of both Bézout matrices](negative-euler-forward.md#growing-principal-blocks-without-a-root-hypothesis)
are positive definite through order $q$ whenever $n\ge64(q+1)^2$.
A proof up to order $d$ would suffice. The
[highest parameter coefficients](negative-euler-forward.md#highest-parameter-coefficients-in-every-degree)
are strictly totally positive in the full matrices, so it also
suffices to exclude [two vanishing determinants](negative-euler-forward.md#two-determinants-on-a-parameter-interval)
as $m$ decreases.

Two previously separate approaches imply the Wronskian signs.

* The [forward determinants](negative-euler-differences.md) come
  from the repeating coefficient rows $J,G,tF,tJ,tG,t^2F,\ldots$.
  One vector of determinants $B_j$ solves a Bézout system up to
  scale. Its [linear inequalities](negative-euler-differences.md#a-linear-test-and-the-full-moment-test)
  suffice for the Wronskians with the leading sign above. Its
  Hankel minors give the stronger total nonnegativity test by
  the [three-row theorem](negative-euler-triples.md).
* [Strict Turán positivity](negative-euler-turan.md) alone gives
  interlacing. Together with $h(s)/(sp(s))>2$ at the positive
  roots of $g$ it also gives the [Wronskian signs](negative-euler-forward.md#how-the-two-proofs-meet).
  The [polynomial identity](negative-euler-bracket.md) and
  [semidefinite kernel](negative-euler-kernel.md) certify both.
  The forward determinants imply the first block inequality in
  the polynomial identity. [Modified successors](negative-euler-differences.md#why-the-remaining-signs-require-more-information)
  show why the remaining blocks need more information.

**2. Deform the parameter from large $m$.** The first loss of
strict interlacing requires a common zero of $g,p$. Equivalently
the [adjacent determinant](negative-euler-homotopy.md#the-determinant)
vanishes. A second way to exclude such a collision uses only
[$B_0>0$ and $B_1\ge0$](negative-euler-differences.md#two-signs-on-a-parameter-interval)
throughout the relevant parameter interval. At a shared negative
gamma root $t_0$ one would have $B_1=t_0 B_0$.
This argument concerns the preceding pair and needs no induction
hypothesis about its zeros.

**3. Descend from large degree.** For a row $p_n$ with simple
real zeros, [backward interpolation](negative-euler-backward.md)
would give interlacing of the preceding row. The same three-row
theorem applies to $\Gamma_{n-1},\Gamma_n,t\Gamma_n'$ after a
central correction. The [Bézout coordinates](negative-euler-bezout.md)
are its moments. [Localization](negative-euler-localization.md)
gives positive Hankel minors of growing orders for **both**
interpolations in sufficiently large degrees. This proof itself
uses eventual interlacing.

## What the exact checks cover

Here $n$ is the **middle index** for three rows. A successful
forward induction through $n=N$ reaches row $N+1$.

| Certificate | Every real $m\ge2$ | Further checks at $m=2,3,4,5$ |
|---|---|---|
| [Wronskians and leading sign](negative-euler-forward.md#exact-checks) | $3\le n\le100$ | |
| [Every coefficient matrix in $m-2$ is positive definite](negative-euler-forward.md#exact-checks) | $3\le n\le50$ | |
| [Turán on the negative axis](negative-euler-turan.md#finite-proof-on-the-parameter-ray) | $1\le n<100$ | [Paired root bounds](negative-euler-trajectories.md#finite-checks) for $2\le n<100$ |
| [Short polynomial identity](negative-euler-bracket.md#exact-checks) | $2\le n\le30$ | $2\le n\le128$ |
| [Full forward determinant test](negative-euler-differences.md#finite-calculation) | $2\le n\le32$ | $2\le n\le72$ |
| [Semidefinite kernel](negative-euler-kernel.md#exact-certificates) | | $2\le n\le64$ |

For a single row the [adjacent determinant](negative-euler-homotopy.md#exact-calculation)
has the conjectured coefficient signs through degree 50 and the
[backward determinants](negative-euler-triples.md#exact-signs-in-the-eulerian-case)
through degree 32 on the entire parameter ray. Each linked
calculation includes the command to reproduce it. The
[Rust API](library.md#eulerian-rows-with-negative-lag) generates
exact rows at rational parameters and certifies exterior zeros
from a single row.

## Further results and proof dependencies

* **Where to start with the analytic proof.** The
  [zero count](negative-euler-eventual.md#the-estimates-used-in-the-count)
  lists the estimates in order. The [growth law](negative-euler-convergence.md)
  and [limiting moments](negative-euler-moments.md) supply the
  analytic branch. For $m\ge3$ one uses the strip bound in the
  [distribution theorem](negative-euler-distribution.md). For
  $2\le m<3$ use [characteristics](negative-euler-contact.md)
  and [interval estimates](negative-euler-range.md). The
  [phase test](negative-euler-samples.md) treats individual rows.
* **Three consecutive degrees.** The [squared-root bounds](negative-euler-trajectories.md)
  hold at the outermost rank in every degree, at the
  [first twenty ranks](negative-euler-prefix.md) for all four
  catalog parameters, and [at all ranks eventually](negative-euler-all-ranks.md)
  for each fixed real $m\ge2$. They imply [coefficientwise inequalities on vertical lines](negative-euler-kernel.md#a-coefficient-inequality-on-every-vertical-line).
  There is also a [direct eventual Turán proof](negative-euler-turan-eventual.md)
  and an [all-degree proof for $m\ge10^{160}$](negative-euler-turan-induction.md).
* **Linear combinations.** For each fixed $\lambda<m+2$ and
  $m\ge2$, $H-\lambda P+\mu G$ has real nonpositive zeros
  simultaneously for $\mu\ge\lambda-1$ in all sufficiently large
  degrees. The [sharp bound](negative-euler-pencil.md) fails at
  $\lambda=m+2$ for an explicit $\mu$ in every degree $n\ge3$.
* **Exterior roots.** The [explicit estimates](negative-euler-effective-edge.md)
  cover $\lfloor2\sqrt n/3\rfloor$ roots at each end from degree
  900, or $\lfloor4\sqrt n/5\rfloor$ from 1000 for the four catalog
  values. See also the [finite propagation test](negative-euler-finite.md),
  the [curvature bound](negative-euler-curvature.md), and
  [incoming and outgoing residues](negative-euler-residues.md).
* **Coefficients and minors.** [Strict ultra-log-concavity](negative-euler-edge.md)
  holds for $m\ge1$ with a [word proof](negative-euler-switch.md).
  The [first columns](negative-euler-columns.md), [bordered minors](negative-euler-bordered.md)
  and [highest parameter coefficients](negative-euler-disk.md)
  give partial sign results. [Gamma positivity](negative-euler-gamma.md)
  for $m\ge3/2+\sqrt2$ extends to [all forward differences](negative-euler-forward.md#differences-of-every-order).
  The same induction has an [obstruction at two](negative-euler-obstruction.md).
* **Two different thresholds.** For $1\le m<m_c\approx1.74542$
  a [positive fraction of zeros is nonreal](negative-euler-threshold.md),
  including the [boundary case](negative-euler-one.md).
  The [threshold $m_*\approx2.067$](negative-euler-weight-bounds.md)
  instead concerns propagation of lower bounds on individual
  residues. Such bounds must eventually be exact at $m=2$,
  while $1/2$ works eventually for $m=3,4,5$.
* **Failed induction hypotheses.** The [four-state derivative test](negative-euler-polar.md)
  fails in row 15 at two. [Perturbed initial rows](negative-euler-seeds.md)
  show that matching an increasing number of coefficients is
  insufficient. A [multiaffine refinement](negative-euler-turan.md#the-turán-polynomial-as-a-rayleigh-difference)
  fails real stability in degree 13.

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
