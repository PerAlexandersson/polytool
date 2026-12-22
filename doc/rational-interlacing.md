# Cubic denominators and trigonometric sign tests

Two cases of [auxiliary interlacing](auxiliary-interlacing.md) use a
quadratic factor of a cubic denominator. Write $P_{s+n}$ for row $n$
of the supplied sequence, where $s$ is its first index. Throughout,
$c>0$ and $K\ne0$.

## Even binomial sections with the constant term removed

For $n\ge0$, let
$$
B_n(x)=\sum_{k\ge0}\binom{n+2}{2k+2}(cx)^k,
\qquad P_{s+n}=K B_n.
$$
The choices $(K,c)=(1,1)$ and $(4,4)$ give the stored rules and seeds
of A210039 and A277513, respectively. Summing first over $n$ gives
$$
\sum_{n\ge0}B_n(x)z^n
=\sum_{k\ge0}\frac{(cx)^kz^{2k}}{(1-z)^{2k+3}}
=\frac{1}{(1-z)((1-z)^2-cxz^2)}.
$$

**Proposition.** The $\lfloor n/2\rfloor$ roots of $B_n$ are simple
and negative. The roots of consecutive rows alternate strictly whenever
the later row is nonconstant, with the rightmost root in the later row.

**Proof.** Set $m=n+2$, $t=\tan\theta$ and $x=-t^2/c$ for
$0<\theta<\pi/2$. Taking the real part of $(1+it)^m$ gives
$$
t^2\cos^m\theta\, B_n(x)
=\cos^m\theta-\cos(m\theta)=H_m(\theta).
$$
At $\theta=j\pi/m$ for $1\le j\le\lfloor m/2\rfloor$ the sign of
$H_m$ is $(-1)^{j+1}$. This includes the endpoint $\pi/2$ when $m$
is even, by continuity of $H_m$. We obtain one zero in each open
interval $(j\pi/m,(j+1)\pi/m)$ for $1\le j\le\lfloor n/2\rfloor$.
The number of intervals equals the degree, so these account for all
zeros with multiplicity one.

The map $\theta\mapsto x$ is decreasing. At the $j$-th zero counted
from the right, $H_m=0$ implies
$$
H_{m+1}(\theta)=\sin(m\theta)\sin\theta,
$$
of sign $(-1)^j$. Since $B_{n+1}(0)>0$, there is a new root between
the rightmost old root and zero, and one between each consecutive
pair of old roots. If the degree increases, the sign at minus infinity
gives the last root to the left of all old roots. The rows $B_0=1$
and $B_1=3$ have no roots, and $B_2=6+cx$ starts the alternation.
This proves the claim.

The report records weak interlacing from $s+2$ because the degree
can stay constant. The inequalities between successive roots are
strict even at these steps.

## Level sets of Chebyshev polynomials

Let $-2<b<2$ and $P_{s+n}=K(2T_n(1+cx/2)-b)$, where
$T_n(\cos\theta)=\cos(n\theta)$. The case $K=c=b=1$ gives A208513.
The Chebyshev recurrence gives
$$
\sum_{n\ge0}P_{s+n}z^n
=K\left(\frac{2-(2+cx)z}{1-(2+cx)z+z^2}-\frac{b}{1-z}\right).
$$

For $n\ge1$, set $x=2(\cos\theta-1)/c$. At
$\theta=j\pi/n$ for $j=0,\ldots,n$ the values $2(-1)^j-b$
alternate in sign. Thus all $n$ roots are simple and lie in
$(-4/c,0)$. At $b=2$ the initial row vanishes, and at $b=-2$ the
second-degree row has a multiple root. The checker excludes both
endpoints. Consecutive rows need not interlace. For $b=1$ the last
zero in angle order for $n=2$ occurs at $5\pi/6$, after the last
zero $7\pi/9$ for $n=3$.

## Exact recognition and replay

Write $P_i=\sum_{j=1}^3 a_j(x)P_{i-j}$ after clearing a common
scalar factor $d(i)$. The two generating functions give the following
multipliers and initial rows.

| Family | $(a_1,a_2,a_3)$ | $(P_s,P_{s+1},P_{s+2})/K$ |
| --- | --- | --- |
| Even binomial tail | $(3,cx-3,1-cx)$ | $(1,3,6+cx)$ |
| Chebyshev level | $(3+cx,-3-cx,1)$ | $(2-b,2-b+cx,2-b+4cx+c^2x^2)$ |

The degree of the second row selects the candidate. The coefficient
of $x$ in $a_2$ or $a_1$, respectively, gives $c$. The first row
gives $K$ in the binomial case. In the Chebyshev case,
$K=([x]P_{s+1})/c$ and $b=2-P_s/K$.

The checker compares each multiplier with $d(i)a_j(x)$ before
division, as a polynomial identity in $i,x$, and rules out any
other terms. It tests the first three rows and every further supplied
row using the displayed formulas. With $q\ge3$ initial rows, it
requires $d(i)\ne0$ for every integer $i\ge s+q$. Consequently
the recurrence determines every remaining row uniquely. Replay
repeats these steps over the rationals.
