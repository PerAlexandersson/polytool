# Schröder paths and a transform of the Narayana polynomials

For $j\ge1$ put
$$
 N_j(x)=\sum_{k=0}^{j-1}\frac{1}{j}\binom jk\binom j{k+1}x^k.
$$
Define
$$
 G_n=\sum_{j=1}^n\binom{n+j-1}{2j-1}N_j,\qquad
 H_n=\sum_{j=1}^n\binom{n+j}{2j}N_j=\sum_{i=1}^nG_i.
$$

**Theorem.** For $n\ge1$ and $0<\alpha\le1$, the polynomials
$$
 G_n(x),\qquad Q_n(x)=\alpha+H_n(x),\qquad
 P_n(x)=\alpha+xH_n(x)
$$
have only simple negative zeros. Their degrees are $n-1,n-1,n$,
respectively. This also holds for $H_n$ of degree $n-1$.
Moreover, $G_n$ strictly interlaces $G_{n+1}$.

The proof below controls the critical values of a polynomial under a
product of differential operators. It yields the two different bounds
needed after adding a constant to $H_n$ and to $xH_n$.

## The three triangles

Write $G=\sum_{n\ge1}G_n z^n$. Lagrange inversion gives
$Y=\sum_{j\ge1}N_j w^j=w(1+Y)(1+xY)$. Thus
$$
 G=Y\left(\frac z{(1-z)^2}\right),\quad
 P=\frac{\alpha+xG}{1-z},\qquad Q=\frac{\alpha+G}{1-z},
$$
where $P,Q$ include $P_0=Q_0=\alpha$. At $\alpha=1$ this gives
$P=1+zP+xzPQ$ and $Q=1+zQ+zPQ$. The first-return decomposition
of a Schröder path counts up steps starting at even heights in $P$
and at odd heights in $Q$. An initial horizontal step contributes $z$.
An initial up step changes the height parity up to its matching down step.

| Catalog entry | Row at recurrence index $m$ | First three recurrence rows |
| --- | --- | --- |
| A101919 | $P_{m-1}$ | $1$, $1+x$, $1+4x+x^2$ |
| A101920 | $Q_m$ | $2$, $5+x$, $13+8x+x^2$ |
| A257142 | $G_{m+2}$ | $8+7x+x^2$, $21+34x+12x^2+x^3$, $55+141x+89x^2+18x^3+x^4$ |

Here $m$ starts at one. The two earlier rows of A257142 are $G_1=1$
and $G_2=3+x$. In the formula for A257142 the identity
$\binom{j-1}k\binom jk/(k+1)=\binom jk\binom j{k+1}/j$ gives the
displayed Narayana coefficients.

## A differential operator

For $s\ge0$ define
$$
 T_s f(t)=\sum_{j\ge0}\frac{(-s)^j}{j!(j+1)!}f^{(2j)}(t).
$$
We have $T_s(t^{j-1})|_{t=1-s}=N_j(-s)$. Indeed, expanding the left
side gives
$$
 \sum_{i\ge0}\binom{j-1}{2i}\frac{1}{i+1}\binom{2i}{i}
 (-s)^i(1-s)^{j-1-2i}.
$$
Summing over $j\ge1$ with weights $w^j$ and using the Catalan generating
function $C=1+w C^2$ gives $w(1+Y)(1-sY)=Y$ for the sum $Y$.

Let $U_j$ denote the Chebyshev polynomial of the second kind, with
$U_{-1}=0$. Put
$$
 L_n(t)=U_n(1+t/2)-U_{n-1}(1+t/2),\qquad h(t)=\frac{L_n(t)-1}{t}.
$$
The generating functions $z/(1-(2+t)z+z^2)$ and
$(1-z)/(1-(2+t)z+z^2)$ of $U_{n-1}(1+t/2)$ and $L_n(t)$ give
$$
 G_n(-s)=(T_s U_{n-1}(1+t/2))\big|_{t=1-s},\qquad
 H_n(-s)=(T_s h)(1-s).
$$
In the first formula the operator acts on the whole polynomial in $t$.
In particular $h=\sum_{j=1}^n\binom{n+j}{2j} t^{j-1}$.

### Critical values

Suppose $f$ is monic of degree $d\ge2$ with distinct zeros in $(-4,0)$.
Let $e_k(s)$ be the $k$th largest zero of $(T_s f)'$, and let $e_k=e_k(0)$.
We claim that the zeros of $T_s f$ remain simple and real and
$$
 (-1)^k (T_s f)(e_k(s))\ \ge\ |f(e_k)|+\frac{s}{4}|f''(e_k)|.
 \tag{1}
$$

To see this, approximate $T_s$ by a polynomial in $D=\partial_t$,
$$
 B_b(sD^2),\qquad B_b(u)=\frac{L_b^{(1)}(u/b)}{b+1}
  =\sum_{j=0}^b\frac{(-u)^j}{j!(j+1)!}
    \prod_{i=0}^{j-1}(1-i/b),
$$
where $L_b^{(1)}$ is the generalized Laguerre polynomial. Its zeros are
positive by orthogonality with weight $x e^{-x}$ on the positive ray.
The limit of $B_b(4)$ is negative, since the alternating series through
$j=4$ already gives $-1/45$ as an upper bound. For sufficiently large
$b$ we can therefore factor $B_b(u)=\prod_i(1-c_i u)$ with $c_i>0$ and
$c_1>1/4$.

Apply $1-c_1sD^2$ first. At each $e_k$ the sign stays the same and
the absolute value increases by $c_1s|f''(e_k)|$. The signs there and
at infinity give $d$ distinct real roots. The new extremum in each gap
has at least the absolute value at the old one. The other factors
can only increase these bounds. Taking $b\to\infty$ gives (1), since
the coefficients converge and the ordered roots are continuous.
The positive lower bounds at all extrema exclude coalescence.

### Crossing the line $t=1-s$

The equation $e_k(s)=1-s$ has a unique positive solution $s_k$ for
each $1\le k\le d-1$, with $s_1<\cdots<s_{d-1}$. Moreover
$$
 s_k\ge \tan^2\left(\frac{\pi k}{2d+1}\right).
 \tag{2}
$$

For the proof, the ordered zeros of $T_s f'$ are increasing in the
ordered zeros of $f'$ in the weak sense. Indeed, each factor
$1-c_i sD^2$ is a product of two operators $1+aD$ with real $a$.
For a polynomial $p$ with distinct zeros $r_i$ the zeros of
$p+a p'$ for $a\ne0$ solve $\sum_i 1/(t-r_i)=-1/a$. Implicit
differentiation gives nonnegative partial derivatives with respect
to every $r_i$. Continuity gives the result for repeated roots
and for the limit of the products.

Consequently $e_k(s)$ lies between the $k$th largest zeros of
$T_s(t+4)^{d-1}$ and $T_s t^{d-1}$. They are $-4+\sqrt s\,b_k$ and
$\sqrt s\,b_k$, with $b_k$ the $k$th largest root of $T_1 t^{d-1}$.
Thus $1-s$ crosses every continuous curve, starting above all of
them at $s=0$ and ending below. The polynomial $(T_s f')(1-s)$
has degree $d-1$ in $s$, so the crossings are unique and ordered.

Write $a=d-1$. In terms of the Jacobi polynomial $P_a^{(1,1)}$,
$$
 T_1 t^a=\frac{(t^2+4)^{a/2}}{a+1}
 P_a^{(1,1)}\left(\frac{t}{\sqrt{t^2+4}}\right).
$$
This follows by substituting the binomial expansion of the Jacobi
polynomial, or from the differential equation. In fact both sides are
monic and satisfy $(t^2+4)y''-(2a+1)ty'+a(a+2)y=0$.
Hence $b_k=2\cot\theta_k$, where $\cos\theta_k$ is the $k$th
largest Jacobi zero. The function
$v=(\sin\theta)^{3/2}P_a^{(1,1)}(\cos\theta)$ satisfies
$$
 v''+\left((a+3/2)^2-\frac{3}{4\sin^2\theta}\right)v=0.
$$
Integrating against $v$ between consecutive zeros, including the
first interval starting at zero, and using the Dirichlet Poincaré
inequality gives an interval length at least $\pi/(a+3/2)$.
The boundary term at zero vanishes since $v=O(\theta^{3/2})$ and
$v'=O(\theta^{1/2})$. Thus $\theta_k\ge k\pi/(a+3/2)$.
Now $1-s_k\le2\sqrt{s_k}\cot\theta_k$ implies (2).

The signs in (1), together with $f(1)>0$ at $s=0$ and the leading
term $(-s)^d$, prove that $(T_s f)(1-s)$ has $d$ simple positive zeros.
This also holds for degrees zero and one by inspection. Applying this
to $U_{n-1}(1+t/2)$ proves the root count for $G_n$.

### Interlacing of consecutive differences

For fixed $s$, the transforms of $U_n(1+t/2)$ and $U_{n-1}(1+t/2)$
strictly interlace as polynomials in $t$. Indeed the original two
polynomials strictly interlace, so every nonzero linear combination
has simple real roots, by evaluation at the roots of the lower degree
polynomial. The proof of (1) preserves this property without any
restriction on the location of the roots. In particular the transforms
cannot have a common root, since some nonzero linear combination would
then have a double root. The strict order at $s=0$ persists by continuity.

For either transformed polynomial every root curve starts below the
line $t=1-s$ at $s=0$ and ends above it as $s$ tends to infinity,
by the same comparison with the transforms of monomials as before.
Each curve therefore crosses the line exactly once, since the total
number of crossings is bounded by the degree. A higher curve crosses
first. Hence $G_n$ strictly interlaces $G_{n+1}$.

## Bounds for the partial sums

Write $N=2n+1$, $t=-4\sin^2 u$, $0<u<\pi/2$. Then
$$
 L_n(t)=\frac{\cos(Nu)}{\cos u}.
$$
The roots of $h$ occur alternately at $u=j\pi/(n+1)$ and
$u=j\pi/n$ for $j=1,2,\ldots$, keeping only points in this open
interval. Indeed $\cos(Nu)-\cos u=-2\sin((n+1)u)\sin(nu)$.
These are $n-1$ distinct roots, proving the assertion for $H_n$ by
the crossing argument.

It remains to show that the heights in (1) suffice after adding a
constant. We give uniform bounds for $n\ge37$. Take $f=h$, $d=n-1$.
Write $v=-e_k$ and let $u$ be the corresponding angle. By (2),
$$
 s_k\ge \left(\frac{\pi k}{2n}\right)^2 .
$$
The Chebyshev formula gives
$t(t+4)L_n''+(2t+2)L_n'-n(n+1)L_n=0$. Since $L_n=1+th$ and
$h'(e_k)=0$, it follows that
$$
 v^2(4-v)h''(e_k)
 =n(n+1)-\big(2+(n(n+1)-2)v\big)h(e_k). \tag{3}
$$

For odd $k$, $h(e_k)<0$, and $u<(k+1)\pi/(2n)$ by the root list.
Thus $v\le\pi^2(k+1)^2/n^2$. Equations (1) and (3) give
$$
 |H_n(-s_k)|\ge\frac{s_k}{4}|h''(e_k)|
 \ge\frac{n^4 k^2}{64\pi^2(k+1)^4}
 \ge\frac{n^4}{64\pi^2(n+1)^2}>1,
$$
where $(k+1)^2/k\le n+1$ for $1\le k\le n-2$.

For even $k$, the unique maximum is in
$k\pi/(2n)<u<(k+2)\pi/(2(n+1))$. At the point
$u_*=(k+1)\pi/N$ in this interval, $h$ takes the value
$$
 \frac{1+1/\cos u_*}{4\sin^2u_*}
 =\frac{1}{4\cos u_*(1-\cos u_*)}\ge1.
$$
If $u_*>\pi/3$, (2) gives $s_k>1$, so $s_kH_n(-s_k)>1$.

Suppose $u_*\le\pi/3$. We claim that $u\le u_*$ and
$L_n(e_k)<-3/4$. To see this, differentiate
$(1-\cos(Nu)/\cos u)/(4\sin^2 u)$ in $u$.
At $u_*$ the sign of its derivative is that of $1-2\cos u_*$,
which is nonpositive. At $u_0=(k+1/2)\pi/N$ in the same interval
the derivative is positive, since $N\sin u_0>6>2\cos^2u_0$.
Here $N\sin u\ge N\sin(\pi/n)>6$ throughout the interval, by
$k\ge2$ and $\sin y\ge y-y^3/6$ at $y=\pi/n$.
So $u_0<u\le u_*$ and $L=L_n(e_k)\le0$. At the maximum
$$
 N\sin(Nu)\sin u=L\sin^2u+2\cos^2u(1-L).
$$
If $L\ge-3/4$, the left side is at least $6\sqrt7/4$ and the
right side at most $7/2$, a contradiction.

Consequently $v\le\pi^2(k+1)^2/n^2$ and $v h(e_k)=1-L>7/4$.
By (3),
$$
 v^2(4-v)|h''(e_k)|\ge \frac34 n(n+1)-\frac72\ge\frac34 n^2.
$$
Using the value at $u_*$ gives $h(e_k)\ge2n^2/(\pi^2(k+1)^2)$.
Substitute both estimates into (1) to obtain
$$
 s_k H_n(-s_k)\ge \frac{k^2}{2(k+1)^2}
       +\frac{3n^2 k^4}{1024(k+1)^4}
 \ge\frac29+\frac{n^2}{1728}>1.
$$

At the $n-2$ crossings, $Q_n(-s_k)$ therefore has sign $(-1)^k$,
while $P_n(-s_k)$ has sign $(-1)^{k+1}$. Together with $s=0$ and
the leading term at infinity, this accounts for all $n-1$ zeros of
$Q_n$. To get the two additional sign changes for $P_n$ before the
first crossing take $s_0=n^{-4}<s_1$. Since $h$ has positive
coefficients, $0\le h^{(i)}(t)\le n^i h(1)$ on $[0,1]$. Thus
$$
 H_n(-s_0)\ge h(1)\left(1-ns_0-\sum_{j\ge1}n^{-2j}\right)
 >\tfrac12 h(1).
$$
We have $L_n(1)\ge2^n$ by the recursion
$L_n(1)=3L_{n-1}(1)-L_{n-2}(1)$ starting with $1,2$.
Hence $s_0 H_n(-s_0)>(2^n-1)/(2n^4)>1$.
This gives $P_n(0)>0$, $P_n(-s_0)<0$ and $P_n(-s_1)>0$,
completing the proof for $n\ge37$.

### Finite verification

For $1\le n\le36$ one only needs to check $\alpha=1$.
The [exact test](../tests/integration/schroeder_narayana.rs) generates the
rows by the catalog recurrences verified below. It checks positivity
of all coefficients and counts $n$ and $n-1$ distinct real zeros of
$P_n$ and $Q_n$, respectively, by a signed polynomial remainder sequence.
One can also check the binomial sums independently using the following
pseudocode, with rational arithmetic and zeros discarded when counting
variations.

```text
count(f):
    if degree(f) == 0: return 0
    S = [f, derivative(f)]
    while remainder(S[-2], S[-1]) != 0:
        append -remainder(S[-2], S[-1]) to S
    return variations([p(0) for p in S]) - variations([leading(p) for p in S])

for n in 1..36 inclusive:
    h = sum(binomial(n+j,2*j) * N_j(-s) for j in 1..n inclusive)
    assert count(1 - s*h) == n
    assert count(1 + h) == n-1
```

At $\alpha=0$, $H_n$ has simple negative zeros as proved above,
and $xH_n$ has one additional simple zero at zero. In either family,
the derivative with respect to $x$ is independent of $\alpha$.
At each critical point the signs for $\alpha=0,1$ agree by Rolle's
theorem and the positive leading coefficient. They persist throughout
the interval. The signs at infinity and at zero give simple negative
zeros for $0<\alpha\le1$, including the linear case directly.

## Recurrence recognition

For the catalog normalization, let
$$
 B=1-3(1+x)z+z^2,\quad V=(1-z)B z\partial_z
        -2x(1-x)z(1+z)\partial_x,\quad J=1-3z-3z^2+z^3.
$$
Implicit differentiation of $(1-z)^2G=z(1+G)(1+xG)$ gives
$(V+J)G=2z(1+z)$. Indeed multiply by
$1-(3+x)z+z^2-2xzG$ and use the defining quadratic to eliminate $G^2$.
For $\alpha=1$ we get
$$
 (V+J_P)P=(V+J_Q)Q=1-z^2,
 \quad J_P=1-2(1+x)z+(2+x)z^2,\quad J_Q=1-4z+3xz^2.
$$
Taking coefficients and applying the index shifts in the table gives
the catalog rules. For general $\alpha$, add
$(\alpha-1)(J_F+z B)/(1-z)$ to the right side for $F=P,Q$.

The checker uses the quadratic series with the branch $G(0)=0$.
It checks the seeds, the scalar differential recurrence as a series
identity beyond the prescribed prefix and nonvanishing of the original
denominator on the recurrence range. Nonzero geometric row factors
$Lr^n$ and a substitution $x\mapsto cx$ with $c>0$ preserve the conclusion.
