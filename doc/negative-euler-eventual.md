# Eventual real-rootedness of the Eulerian polynomials with negative lag

For real $m>0$ define $P_n(x)=\sum_{j=0}^n T(n-j,j)x^j$ by
$$
 T(i,j)=(1+mj)T(i-1,j)+(1+mi)T(i,j-1)-mijT(i-1,j-1),
 \qquad T(i,0)=T(0,j)=1.
$$

**Theorem.** For every fixed real $m\ge2$ there exists $N(m)$ such that
for every $n\ge N(m)$ all zeros of $P_n$ are simple and negative.
Consecutive rows strictly interlace. More precisely, writing
the zeros as $-\xi_{n,j}$ in increasing order of modulus,
$$
 0<\xi_{n+1,1}<\xi_{n,1}<\xi_{n+1,2}<\cdots
 <\xi_{n,n}<\xi_{n+1,n+1}.
$$

In particular this holds for every integer $m\ge2$, including
A157153 through A157156. A [separate finite check](#a-finite-check)
covers every degree through 1000 for $m=2,3,4,5$. The proof does
not give a numerical starting degree, so the two results leave
the all-degree assertions open for those four parameters.
An independent [Poisson kernel argument](negative-euler-density.md)
settles every degree when $m\ge10^{130}$. The [determinant approach](negative-euler-homotopy.md)
covers every real $m\ge2$ through degree 50, and
[Turán inequalities](negative-euler-turan.md) extend this to degree 100.
The [Wronskian test](negative-euler-forward.md#exact-checks) reaches degree 101. The
[phase test](negative-euler-samples.md) supplies a different
sufficient condition for simple negative zeros in individual rows.

With this indexing, the [squared roots](negative-euler-all-ranks.md)
satisfy strict convexity and strict log-concavity across three rows
at every rank for all sufficiently large degrees.

The proof counts zeros in two overlapping ranges. Near zero a
[coefficient estimate and Poisson summation](negative-euler-edge.md)
separate the roots by circles. In the middle we need actual signs
of $P_n$ at negative arguments. Weak convergence of the zero measures
alone would allow nonreal pairs arbitrarily close to the axis.

## The estimates used in the count

First the [real branch bound](negative-euler-moments.md#a-uniform-bound-at-the-middle)
keeps the defining square root away from its second branch point
through $s=\pi/2$. The [continuation into a strip](negative-euler-moments.md#analytic-continuation-into-a-strip)
and the [growth estimates](negative-euler-convergence.md) then give
the analytic function and real estimates used on both sides of the
count. Neither the numerical threshold nor the limiting distribution
of the zeros is needed.

1. For $m\ge3$ the [strip estimate](negative-euler-distribution.md) bounds the
   exponential growth of the rows. The strict matrix inequalities
   on its boundary use [rational interval arithmetic](../scripts/check-negative-euler-strip.py).
2. The [interior formula](negative-euler-interior.md) gives the leading
   term with a nonvanishing analytic amplitude. A
   [comparison on the coefficient lattice](negative-euler-lattice.md)
   controls the tails of the generating function.
3. At a fixed negative argument the
   [two singularities](negative-euler-waves.md) of the exponential
   generating function give conjugate leading terms.
   The [uniform estimate](negative-euler-uniform.md) extends the
   calculation to the range where the two counts meet. A difference
   of consecutive coefficients also determines the direction of
   interlacing.

For $2\le m<3$ replace step 1 by the
[continuation along characteristics](negative-euler-contact.md)
with [bounds on the whole parameter interval](negative-euler-range.md).
One of the spectral inequalities of step 1 fails at $m=2$. The
[argument at two](negative-euler-two.md) explains how to start
step 2 near zero and transport the leading singular term in step 3
past the point where the two matrix eigenvalues coincide. The
estimates below are identical in both cases.

Specifically, put $s=-e^{-2x}$, $x\ge0$, $t=x+i\pi/2$ and
$$
 \beta(x)=e^t/R(t),\quad 1/\beta=a-i d,\quad
 \theta_n(x)=n\arg\beta(x)-\arg A(t).
$$
Here $R,A$ are from the interior formula. Both are even and real
on the real axis. For $R$ this follows from its definition, and
for $A$ it follows by taking the limit in the first component and
using reciprocity. They are nonzero up to the edges and positive
on the imaginary segment from $0$ to $i\pi/2$. Take logarithms
real on that segment. Then $\theta_n(0)=n\pi/2$. From $1/R=2u(it)$
we have
$$
 \arg\beta=\pi/2-\arg u(\pi/2+ix)
$$
decreasing from $\pi/2$ to zero with strictly negative derivative
by the [edge calculation](negative-euler-moments.md#behavior-at-infinity-and-the-cut).
Thus $d>0$. As $x\to\infty$ the expansions (1) and (3) of the uniform
estimate give
$$
 \arg\beta=\frac{\pi}{2(x+C_m)}+O(x^{-3}),\qquad
 \arg A(t)=\pi/m+o(1).
$$
Also $(\arg\beta)'\sim-\pi/(2x^2)$ and $(\arg A(t))'=O(x^{-2})$
by the differentiated expansions there. Consequently $\theta_n$
is strictly decreasing on $[0,\infty)$ for all sufficiently large $n$.

For every fixed $K>0$, uniformly on $0\le x\le K\sqrt{n/\log n}$,
there are positive factors $M_n(x)$ such that
$$
 \frac{P_n(s)}{n! M_n(x)}=\cos\theta_n(x)+o(1),\qquad
 \frac{P_{n+1}(s)/(n+1)!-a P_n(s)/n!}{d M_n(x)}
             =-\sin\theta_n(x)+o(1). \tag{1}
$$
Indeed any sequence violating uniformity would have a subsequence
with $x$ bounded or tending to infinity, excluded respectively by
the compact and unbounded parts of the uniform estimate.

## Joining the counts

Take $0<c<1/(\sqrt2\,\pi)$, $J=\lfloor c\sqrt{n\log n}\rfloor$,
$\eta=1/m$ and
$$
 X_n=\frac{n}{2(J+\eta)}-C_m,\qquad
 \rho_J=e^{-2X_n}.
$$
By the [separating circles](negative-euler-edge.md#counting-the-zeros),
precisely $J$ zeros lie inside $|s|=\rho_J$. They are simple and negative
and there is no zero on the circle. At this same point,
$$
 \theta_n(X_n)=\pi(J+\eta)-\pi/m+o(1)=\pi J+o(1),
$$
since $n/X_n^3=o(1)$. The shift $\eta$ in the circle and the
constant term of the phase cancel.

Write $k=\lfloor n/2\rfloor$. Starting at $x=X_n$, move toward
zero through the unique points where $\theta_n$ takes the values
$(J+1)\pi,\ldots,k\pi$. For even $n$ the last point is zero.
By (1) these give alternating signs starting with $(-1)^J$
at $X_n$. Thus there are at least $k-J$ additional real zeros
with $\rho_J<|s|<1$. Together with the first $J$ these account
for $k$ zeros. Reciprocity supplies $k$ more of modulus greater
than one. For odd $n$ reciprocity also gives the zero $-1$.
This exhausts the degree. Each sign change therefore accounts
for one simple zero and all zeros are real.

## Strict interlacing

We show that $P_{n+1}(-\xi_{n,j})$ has sign $(-1)^j$.
For $1\le j\le J$ this is the
[exterior residue calculation](negative-euler-edge.md#comparing-consecutive-rows).
For $J<j\le k$ the phase at the zero is $(j-1/2)\pi+o(1)$
by the first estimate in (1) and the sign intervals just found.
The second estimate gives the required sign. In odd degree the
same estimate at $x=0$ covers $j=k+1$. Reciprocity supplies the
rest, since replacing $s$ by $1/s$ multiplies the sign of
$P_{n+1}(s)$ by $(-1)^{n+1}$. These signs, the value one at zero
and monicity at infinity give all $n+1$ strict interlacing gaps.

## A finite check

For $m=2,3,4,5$ the [integer checker](../scripts/check-negative-euler-rows.cpp)
verifies all adjacent pairs through degree 1000. This extends
the [earlier check through 460](https://github.com/PerAlexandersson/RealRooted/issues/2506#issuecomment-7185253357).
Run from the repository root with GMP installed.

```sh
c++ -std=c++17 -O3 scripts/check-negative-euler-rows.cpp -lgmpxx -lgmp -o /tmp/check-rows
for m in 2 3 4 5; do /tmp/check-rows "$m" 1000 || exit 1; done
```

For a pair of rows $P_n,P_{n+1}$ the program finds
$0<r_1<\cdots<r_n<1$ with
$$
 \operatorname{sgn}P_n(-r_i)=(-1)^{\lfloor i/2\rfloor},\qquad
 \operatorname{sgn}P_{n+1}(-r_i)=(-1)^{\lceil i/2\rceil}.
$$
Each interval from the preceding point, starting at zero, gives a
zero of the indicated row, alternating between the two rows.
Reciprocity supplies $n$ more zeros and the odd row vanishes at
$-1$. This accounts for all $2n+1$ zeros with the required order.

Floating point arithmetic only proposes points. Each modulus is
a dyadic $u/2^e$ with $2^{47}\le u<2^{48}$ and $e\ge48$. The
program checks those inequalities and the ordering with integers.
It generates coefficients scaled by $2^{32}$ exactly and uses
Horner evaluation, flooring each product by the positive modulus
before subtraction. At most one unit of absolute error is introduced
at each step, and the next multiplication cannot amplify the error.
A sign is accepted only when the computed magnitude exceeds the
number of coefficients.
