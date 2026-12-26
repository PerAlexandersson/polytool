# A determinant for adjacent Eulerian rows

**Theorem.** For every real $m\ge2$ and $1\le n\le50$, the
[negative-lag Eulerian polynomial](negative-euler-lag.md) $P_n$ has
$n$ simple negative zeros. Consecutive rows strictly interlace. A separate elementary induction
proves the same conclusion for all $n\le4m-8$ when $m\ge3$.
A [Poisson kernel estimate](negative-euler-density.md) removes the
degree restriction entirely for $m\ge10^{130}$.

A separate [Turán sign test](negative-euler-turan.md) extends the
real-rootedness and interlacing conclusion through degree 100,
and the [Wronskian test](negative-euler-forward.md#exact-checks) through 101.
The coefficient conjecture for $H_n$ below is checked through degree 50.

We use the deformation argument from the
[Toeplitz problem](https://github.com/PerAlexandersson/RealRooted/issues/2164).
As a parameter varies, strict interlacing can first fail only at a
common zero of adjacent rows. Here one determinant in $m$ detects
all such collisions, including the one at $-1$.

## The determinant

Define $\Gamma_n$ by
$$
 A_n(x,y)=(x+y)^n\Gamma_n\!\left(\frac{xy}{(x+y)^2}\right),\qquad
 G_n(z)=z^n\Gamma_n(-1/z^2).
$$
Then $G_n$ is monic and $P_n(-s)=s^{n/2}G_n((1-s)/\sqrt{s})$.
The change of variable maps $s>0$ bijectively and monotonically onto
the real line. Hence it suffices to prove strict interlacing of the $G_n$.

For $n\ge2$ write $a=\Gamma_{n-1}$, $b=\Gamma_n$.
Let $D_k(a,b)$ be the determinant of the first $k$ coefficient rows
$$
 a,\ b,\ ta,\ tb,\ t^2a,\ t^2b,\ldots
$$
on the columns $1,t,\ldots,t^{k-1}$. Put $H_n(m)=D_n(a,b)$.
For example $\Gamma_2=1+mt$, $\Gamma_3=1+m(m+3)t$ and
$$
 H_3=\det\begin{pmatrix}1&m&0\\1&m(m+3)&0\\0&1&m\end{pmatrix}
     =m^2(m+2).
$$

**Lemma.** $H_n(m)\ne0$ if and only if $G_n$ and $G_{n-1}$
have no common complex zero.

Indeed, only the last row can contribute in the last column. Expanding gives
$$
 H_n=[t^k]\Gamma_{2k}\cdot D_{n-1}(a,b),\qquad k=\lfloor n/2\rfloor.
$$
The first factor vanishes exactly when the even row also has a zero at
$z=0$. A common nonzero root $z$ makes all the rows in $D_{n-1}$ vanish at
$t=-1/z^2$, since none of those rows has degree greater than $n-2$.

Conversely, suppose the first factor is nonzero and $a,b$ are coprime.
A dependence in $D_{n-1}$ is an identity $Ua+Vb=0$ with
$\deg U<\lfloor n/2\rfloor$, $\deg V<\lfloor(n-1)/2\rfloor$.
Thus $b$ divides $U$ and $a$ divides $V$. One of $a,b$ is the even
row with full degree $k$, forcing $U=V=0$. Since $a(0)=b(0)=1$,
every common root of $a,b$ would give a common nonzero root of
$G_n,G_{n-1}$. This proves the lemma.

## A direct induction for large parameters

**Proposition.** For $m\ge3$ the rows of degrees $d\le4m-8$ have
simple negative zeros and strictly interlace.

This supplies a starting point for the deformation in every degree.
Use the [one-step recurrence](negative-euler-lag.md#what-one-interlacing-step-requires)
for $q_n$ and the operators $C_n,L_n$ there. At each zero $r$ of
$q_n$ define
$$
 w_r=1-\frac{(C_{n-1}q_{n-1})(r)}{2q_n'(r)}.
$$
We will keep $w_r\ge 1/(2m)$. Positivity already gives the next
interlacing step. The lower bound also controls the second derivative
in the following step.

First let $R_n=P_n(1)/P_{n-1}(1)$. We have
$$
 R_2=(m+4)/2,\qquad R_3=2+2m-4m/(m+4)\ge\max(6,2(m-1)).
$$
For $n\ge3$ evaluation at one and coefficient positivity give
$$
 R_{n+1}\ge 2+mn-\frac{m(n+1)^2}{4R_n}\ge 1+(m-1)n.
$$
Indeed $(1+j)(n-j)\le(n+1)^2/4$ in the lag term. In the last
inequality use $R_n\ge(m-1)(n-1)$ by induction, $m/(m-1)\le2$
and $n+1\le2(n-1)$.

Suppose $q_n$ has simple roots in $(-1,1)$ with the stated weight
bound. Partial fractions and the recurrence give
$$
 F(z)=\frac{q_{n+1}}{q_n}
 =z+\frac m2(z^2-1)\sum_r\frac{w_r}{z-r},\qquad
 F'(z)=\frac{R_{n+1}}2+\frac m2\sum_r\frac{w_r(1-r^2)}{(z-r)^2}.
$$
The polynomial part of $F'$ is the ratio of leading coefficients,
since $[z^n]q_n=P_n(1)/2^n$. Put
$$
 S=(1-z^2)\sum_r\frac{1-r^2}{(z-r)^2},\qquad
 H=\sum_r\frac{1-rz}{z-r}.
$$
Then $F'\ge R_{n+1}/2+S/4$ on $(-1,1)$ away from the poles.
Also $L_nq_n=-Hq_n$ and $(1-z^2)H'=-S$, so
$L_n^2q_n=(H^2-S)q_n$. At a root $z$ of $q_{n+1}$ the new weight is
$$
 w_z=1-\frac{(n+2)^2-H^2+S}{8F'(z)}.
$$
Thus $w_z\ge1/(2m)$ follows from the scalar inequality
$$
 4(1-1/(2m))R_{n+1}\ge(n+2)^2 .
$$
For $n=2$ this follows from $R_3\ge6$. For $n\ge3$ the left
side is at least $(4m-6)n+4+2(n-1)/m$, which suffices whenever
$n+2\le4m-8$.

Finally $q_1=z$ has weight $1/2$, and the two roots of
$q_2=(1+m/4)z^2-m/4$ have weights $1-2/(m+4)$. Applying the
induction through row $d-1$ gives interlacing through row $d$.

## An all-degree criterion

For any $N\ge2$, strict interlacing and simple negative zeros throughout
the first $N$ rows for **every** $m\ge2$ are equivalent to
$$
 H_n(m)\ne 0\qquad (2\le n\le N,\quad m\ge2). \tag{1}
$$
Necessity follows from the lemma. For sufficiency it is enough to start
at one parameter where all these pairs strictly interlace. Induct on
$n$, starting with $G_1=z$. The ordered roots of $G_{n-1}$ vary
continuously with $m$. At those roots $G_n$ keeps its signs by (1).
Together with monicity this forces a root in each of the $n$ gaps,
including the two unbounded ones. This accounts for all roots and
proves simplicity.

The proposition supplies the starting parameter $m=\max(3,(N+8)/4)$.
Moreover for $n\ge4$ we need only exclude zeros of $H_n$ on
$2\le m<(n+8)/4$. The lemma and proposition handle the rest.

The remaining problem is to prove (1) with no bound on $N$.
The stronger statement
$$
 H_n(2+u)\in\mathbb Z_{\ge0}[u],\qquad H_n(2)>0 \tag{2}
$$
is a concrete conjecture. The calculation below proves (2) through
degree 50. It also checks interlacing independently at $m=2$.

## Partial results on the coefficient signs

Two parts of the determinant problem admit proofs for unbounded $n$.

* For the full determinant $H_n$, the [first variation at infinity](negative-euler-leading.md)
  gives its exact degree $D=(n-1)(n-2)+\lfloor n/2\rfloor$ and proves
  positivity of the two highest coefficients even in $H_n(1/4+u)$.
  A [complex perturbation argument](negative-euler-disk.md) gives
  $[u^{D-j}]H_n(2+u)>0$ for $0\le j\le c n/(1+\log n)$ with an
  absolute $c>0$.
* For **all** minors supported in the first $k$ columns, a
  [direct determinant expansion](negative-euler-columns.md) proves
  nonnegativity in every coefficient when $n\ge4k^2$.
  It groups rows of equal shift and uses a
  [word switching inequality](negative-euler-switch.md). That inequality
  also settles all order-two minors of the pair $P_{n-1},P_n$ in every
  degree, coefficientwise in $m-1$.
  One can also allow [arbitrary order and column span](negative-euler-diagonal.md)
  when the sorted diagonal offsets are at most $\sqrt n/8$.
  For the original pair there are separate arguments for
  [boundary minors of orders three and four](negative-euler-boundary.md)
  and [widely spaced rows and columns](negative-euler-sparse.md).

The full conjecture requires all coefficients at order $n$.
For real-rootedness of one row, [two smaller determinants](negative-euler-bezout.md)
of order $\lfloor n/2\rfloor$ give a sufficient test on a parameter ray.
For the weaker nonvanishing problem, [the all-degree induction](negative-euler-density.md)
and the [Wronskian test](negative-euler-forward.md) reduce the remaining range to
$2\le m<\min(10^{130},(n+8)/4)$ for $n>101$.
The [two forward minors](negative-euler-differences.md#two-signs-on-a-parameter-interval)
give a sufficient test on this same interval.

## Exact calculation

With $g_{d,j}=[t^j]\Gamma_d$, substitution in the
[gamma recurrence](negative-euler-gamma.md#a-recurrence-for-each-column) gives
$$
\begin{aligned}
 g_{d,j}={}&(1+mj)g_{d-1,j}+2m(d+1-2j)g_{d-1,j-1}\\
 &-mj(d-j)g_{d-2,j-1}-m(d+1-2j)(d+2-2j)g_{d-2,j-2}.
\end{aligned}
$$
Start with $\Gamma_0=\Gamma_1=1$ and use zero for missing entries.
Thus $\deg_m\Gamma_d\le d-1$ for $d\ge1$. The first column of
$H_n$ contributes degree zero, giving the bound
$$
 D=\left\lfloor\frac n2\right\rfloor(n-1)
 +\left\lfloor\frac{n-1}2\right\rfloor(n-2).
$$
The [integer checker](../scripts/check-negative-euler-homotopy.cpp)
evaluates at $m=2,3,\ldots,2+D$. It uses forward differences divided by
factorials and expands the Newton form in powers of $m-2$, checking every sign.
It also checks the exact degree and the two highest signs after shifting by $1/4$.

To evaluate the determinants, start with $R_0=b,R_1=a$,
$c_i=R_i(0)$ and $c_{-1}=1$. Compute
$$
 t c_{i-2} R_{i+1}=c_i R_{i-1}-c_{i-1}R_i.\tag{3}
$$
All divisions are checked to be exact and all pivots at the sample
points are positive. Then $D_k(a,b)=c_k$. Indeed, in
$D_k(R_i,R_{i-1})$, replace each shifted $R_{i-1}$ by the corresponding
shift of the right side of (3). Expand the first column and put
$h=\lfloor k/2\rfloor$. This gives
$$
 D_k(R_i,R_{i-1})=c_i^{1-h}c_{i-2}^h D_{k-1}(R_{i+1},R_i).
$$
Iterating from $i=1$ cancels the intermediate factors since $c_{-1}=c_0=c_1=1$.

At $m=2$, $S_i(z)=z^{n-i}R_i(-1/z^2)$ is a polynomial with positive
leading coefficient since $\deg_t R_i\le\lfloor(n-i)/2\rfloor$.
Equation (3) becomes
$$
 c_i S_{i-1}=c_{i-1}zS_i-c_{i-2}S_{i+1}.
$$
Starting with $S_n=c_n$ and $S_{n-1}=c_{n-1}z$, the signs at
successive zeros of $S_i$ give strict interlacing by backward
induction, ending with $S_1=G_{n-1}$ and $S_0=G_n$.

Run from the repository root with GMP and a C++17 compiler.
OpenMP is optional.

```sh
c++ -std=c++17 -O3 -fopenmp scripts/check-negative-euler-homotopy.cpp -lgmpxx -lgmp -o /tmp/check-homotopy
/tmp/check-homotopy 50
```
