# A necessary parameter bound for real-rootedness

Let $P_n$ be the [Eulerian rows with negative lag](negative-euler-lag.md).
Thus $P_0=1$, $P_1=1+x$ and, with $\theta=x\,d/dx$,
$$
 P_n=\big[1+(1+m(n-1))x+m(1-x)\theta\big]P_{n-1}
      -mx(1+\theta)(n-1-\theta)P_{n-2}.
$$
The question is whether every row has only real zeros. The parameter
values $2,3,4,5$ give A157153 through A157156. We can rule out a whole
interval of smaller parameters by examining exponential growth on
the positive real axis.

**Theorem.** There is a constant $m_c$ with
$$
 1.7454219730979334078652998 < m_c < 1.7454219730979334078652999
$$
such that for each fixed $1\le m<m_c$,
$$
 \liminf_{n\to\infty}
 \frac{\#\{\text{nonreal zeros of }P_n\text{ counted with multiplicity}\}}{n}>0.
$$
In fact a positive fraction stay in a compact set disjoint from
the real line. For $0<m<1$, row 6 already has nonreal zeros.
At $m=0$ the rows are $(1+x)^n$.

The constant is defined below by an initial value problem.
The proof gives a necessary condition on positive parameters.
Whether this condition suffices in every degree remains open,
including for the four catalog cases. The rows are
[eventually real-rooted](negative-euler-eventual.md) for each fixed
real $m\ge2$ and real-rooted in [every degree](negative-euler-density.md)
for $m\ge10^{130}$. The range $m_c\le m<2$ is outside both results.
For $m\ge m_c$ the
[limiting moment test](negative-euler-moments.md) is satisfied.
For $m\ge3/2+\sqrt2$ there is also a [gamma positivity theorem](negative-euler-gamma.md)
valid at every degree.

## The obstruction from a subsequence of rows

For $m\ge1$ the rows are monic, reciprocal and have nonnegative
coefficients by the [positive recursion](negative-euler-lag.md#a-positive-recurrence).
Write $r=(m+\sqrt{m(m-1)})/2$. We use the growth law
$$
 g_n(t)=\frac1n\log\frac{e^{-nt}P_n(e^{2t})}{n!\,r^n}
 \longrightarrow \psi(t)
$$
locally uniformly for real $t$ near zero. For $m>1$ the
[proof by positive matrices](negative-euler-convergence.md)
gives $\psi(0)=0$ and
$$
 \psi(t)=-\log\frac{u(it)}{u(0)},\qquad
 a=\sqrt{1-1/m},\quad u(s)=w(s)+\cos s,\quad
 w'=2\sin s-\sqrt{a^2-w^2},\quad w(0)=-a. \tag{1}
$$
This specifies an analytic germ with the positive square root for
small positive $s$. For [$m=1$](negative-euler-one.md) the limit is
$\psi(t)=|t|-\log(1+|t|)$. Neither growth estimate assumes anything
about the zeros.

Suppose along a subsequence only $o(n)$ zeros are nonreal.
For each zero $\lambda$ write its contribution to the logarithm,
up to a constant independent of $t$, as
$$
 \ell_\lambda(t)=\log\frac{|e^t-\lambda e^{-t}|}{1+|\lambda|}.
$$
On any fixed bounded real interval these functions have uniformly
bounded $L^1$ norm. Indeed they are bounded above by $|t|$. For
$|\lambda|$ very large or very small the reverse triangle inequality
bounds the ratio away from zero uniformly. In the remaining compact
annulus the same inequality gives a lower bound for the ratio by
a positive constant times $\left|t-\tfrac12\log|\lambda|\right|$ by the mean
value theorem. The logarithmic singularity is integrable uniformly
in its location.

Consequently replacing each $\lambda$ by $-|\lambda|$ changes the
normalized logarithm by $o(1)$ in $L^1$. Put mass $1/n$ at
$b=4|\lambda|/(1+|\lambda|)^2$ for every zero to obtain $\mu_n$.
Pairing reciprocal moduli, including any unpaired modulus one, gives
$$
 g_n(t)=C_n+\tfrac12\int_0^1\log(1+b\sinh^2t)\,d\mu_n(b)+o_{L^1}(1).
$$
Pass to a further subsequence with weak limit $\mu$, a probability
measure on $[0,1]$. The integrals converge uniformly on compact
intervals by continuity of the kernel. Thus $C_n$ converges in
$L^1$ to a constant, necessarily zero by continuity and $\psi(0)=0$.
It follows that
$$
 \psi(t)=\tfrac12\int_0^1\log(1+b\sinh^2t)\,d\mu(b). \tag{2}
$$
In particular $\psi$ must be analytic near zero. This excludes
$m=1$, whose limit has a nonzero $|t|^3$ term.

For $m>1$, (1) and (2) give an analytic continuation along
$0\le s<\pi/2$ by
$$
 u(s)=(1-a)\exp\left(-\tfrac12\int_0^1
             \log(1-b\sin^2s)\,d\mu(b)\right).
$$
The integrands are analytic on a complex neighborhood of each
compact subinterval, uniformly in $b$. We have $u>0$ and
$0\le u'/u\le \tan s$. The identity
$$
 (u'-\sin s)^2+(u-\cos s)^2=a^2
$$
holds throughout by analytic continuation. Thus $w=u-\cos s$
is strictly increasing, bounded above by $a$, and cannot reach
$a$ before $\pi/2$. Consequently the sign in (1) cannot change in
the interior. A solution reaching $a$ earlier rules out the
subsequence, which proves the strict liminf bound.

## The critical parameter

Set $b=1/a$, $y=(w+a)/(2a)$ and use $t=1-\cos s$ in this section.
Continue past the first hit of $1$ by taking the positive part
inside the square root. In the two variables the equations are
$$
 \frac{dy}{ds}=b\sin s-\sqrt{[y(1-y)]_+},\qquad
 \frac{dy}{dt}=b-\sqrt{\frac{[y(1-y)]_+}{t(2-t)}},\qquad y(0)=0. \tag{3}
$$
Let $Y(b)$ denote the value at $s=\pi/2$, equivalently $t=1$.

For $b\ge1$ the first equation has a solution on the whole
interval by continuity and boundedness. It is positive for $s>0$
since on $y\le0$ the derivative is $b\sin s$. Near zero the right
side is nonincreasing in $y$, so the square of the difference of
two solutions cannot increase. This gives uniqueness at zero.
Away from zero the equation is locally Lipschitz until a hit of
$1$, where the derivative is positive and the continuation explicit.
The solution increases strictly in the interior. Before a hit of
$1$ a stationary point would have $y''(s)=b\cos s>0$, impossible
since a positive function starting at zero would then have an
earlier interior local maximum.

The endpoint depends continuously on $b$ by uniform boundedness
and equicontinuity on compact parameter intervals, passage to the
limit in the integral equation and uniqueness. It increases strictly.
For $b_2>b_1$ the difference $y_2-y_1$ cannot be negative near
zero, since wherever it is negative there its derivative is positive.
At any later equality the derivative of the difference is
$(b_2-b_1)\sin s>0$, ruling out contact from above, including at the
endpoint. Finally $Y(1)<1$ by integration and $Y(2)\ge2-\pi/4>1$.
Define
$$
 Y(b_c)=1,\qquad m_c=\frac{b_c^2}{b_c^2-1}.
$$
For $1<m<m_c$ we have $b>b_c$ and the forbidden early hit occurs.
For $m>m_c$ the solution instead stays below $1$ up to and including
the endpoint.

An equivalent form of the critical equation uses polar coordinates. Put
$R=1/(2u)$, $q=u'/(2u)$ and $\varphi=-s$. The squared identity
and the definition of $q$ give
$$
 R^2-mR\cos\varphi+2mRq\sin\varphi+m(1/4+q^2)=0,
 \qquad d\log R=2q\,d\varphi.
$$
At $m=m_c$ we have $w(\pi/2)=a$ and $u'(\pi/2)=1$, so
$R=q=1/(2a)$ there. The proof uses real exponential growth and
analytic continuation. It does not predict the first failing
row or assume that zeros leave the real axis at $-1$.

## Certifying the interval

The following check uses one polynomial path between the endpoints
of (3). Run the [integer checker](../scripts/check-negative-euler-threshold.py)
from the repository root.

~~~sh
python3 scripts/check-negative-euler-threshold.py
~~~

For $d=48$ and the positive integers $a_i$ in the script put
$$
 D=2\sum_{i=0}^d(d+1-i)a_i,\qquad
 V(z)=\frac{(d+1)(d+2)}D\sum_{i=0}^d a_i\binom di z^i(1-z)^{d-i}.
$$
Set $T(z)=\int_0^z 2(1-v)V(v)\,dv$, $U=T/z$. The normalization
gives $T(1)=1$. On the path $t=T(z)$, $y=z(2-z)$, $0\le z\le1$,
the derivative $dy/dt$ is $1/V$. The parameter making (3) hold
at that point is
$$
 B(z)=\frac1V+(1-z)\sqrt{\frac{2-z}{U(2-T)}}.
$$
All endpoint values are interpreted by continuity. If $b>\max B$
the solution of (3) ends above $1$. If $b<\min B$ it ends below $1$.
Indeed the comparison in the preceding paragraph applies verbatim
to the path with variable parameter $B(z(t))$.

Let $b_0=1/V(1)$, $W=(b_0V-1)/(1-z)$ and $\varepsilon=10^{-26}$.
The checker verifies $W-\varepsilon V>0$ and
$$
 (W-\varepsilon V)^2 U(2-T) < (2-z)V^2
 <(W+\varepsilon V)^2 U(2-T)
$$
on the entire closed unit interval. Hence
$|B(z)-b_0|\le(1-z)\varepsilon$, which puts $b_c$ between
$b_0-\varepsilon$ and $b_0+\varepsilon$. The final rational
comparisons give the displayed bounds on $m_c$.

To check positivity of a polynomial $p$ of degree at most $N$,
the script forms $(1+x)^N p(x/(1+x))$ after clearing denominators.
Positive coefficients suffice, including the constant and degree
$N$ terms. If necessary the script bisects the interval, applying
the same test to both halves. The polynomial was found by making
$B$ constant at $d+1$ Chebyshev–Lobatto points with $T(1)=1$,
then rounding the Bernstein coefficients. Only the integer
inequalities enter the proof.

## Separation from the real line

Here is a refinement of the subsequence argument. For $0<\delta<1$,
the number of zeros with $|\arg\lambda|\le\delta$ is at most
$16n\delta/\log 2$. Indeed, let $G(z)=e^{-nz}P_n(e^{2z})$ and
$L(t)=\log G(t)$ on the real axis. Then $|G(z)|\le G(\Re z)$,
and $L'$ is increasing with values in $[-n,n]$. For $c=j\delta$,
$j\in\mathbb Z$, apply Jensen's formula on the disk of radius $2\delta$
about $c$ to $G(z)\exp(-L(c)-L'(c)(z-c))$. Its log modulus is bounded
above by
$$
 2\delta\big(L'(c+2\delta)-L'(c-2\delta)\big)
$$
by integration on the real line. Every zero within radius $\delta$
contributes at least $\log 2$. Summing telescopes and these smaller
disks cover $|\Im z|\le\delta/2$, giving the bound.

Suppose no compact set off the real line captures a positive limiting
lower fraction. Exhaust the complement of the real line by
$K_j=\{|\lambda|\le j,\ |\Im\lambda|\ge1/j\}$. Take a subsequence
with the fraction in $K_j$ tending to zero as $j\to\infty$.
On a fixed bounded $t$ interval, replacing $\lambda$ by $-|\lambda|$
changes $\ell_\lambda$ by uniformly little when $|\lambda|$ is very
small or very large. On the remaining closed annulus outside the
sector $|\arg\lambda|\le\delta$ and outside $K_j$, the change tends
uniformly to zero as $j\to\infty$, since the only possible limit
points are negative real. In the sector or in $K_j$ use the uniform
$L^1$ bound. Letting $\delta$ decrease to zero shows again that the
average change tends to zero in $L^1$. This gives the same impossible
identity (2), proving the refinement.

## Small positive parameters

For $0<m<1$ direct substitution gives
$$
 -P_6(-1)=2m^2(m-1)(2m+1)(4m+5)<0.
$$
The coefficients of $P_6$ are positive. In increasing powers of $m$
the first four coefficient vectors are $(1)$, $(6,15,20,15,6,1)$,
$(15,40,80,112,86,26)$ and $(20,50,110,176,172,66)$, and the rest
follow by symmetry. A monic reciprocal polynomial of degree $2k$
with only negative roots must satisfy $(-1)^k P_{2k}(-1)\ge0$,
by pairing the roots. This rules out row 6. At $m=1$, the same
test gives $P_8(-1)=-96$.

## Reproducing finite obstructions

For rational parameters the [streaming iterator](library.md#eulerian-rows-with-negative-lag)
allows the same sign test in integer arithmetic. Here are the first
even indices at which $(-1)^{n/2}P_n(-1)<0$. Each is a certificate
of a nonreal pair at that index. Earlier rows can pass this test
without a proof of real-rootedness.

| $m$ | First negative sign |
|---|---:|
| $4/3$ | 14 |
| $8/5$ | 72 |
| $13/8$ | 94 |
| $5/3$ | 180 |
| $17/10$ | 412 |
| $171/100$ | 600 |
| $43/25$ | 988 |
| $173/100$ | 2100 |

~~~rust
use polytool::{BigRational, sequences::negative_lag_euler_scaled_rows_iter, vec_poly};
use num_bigint::{BigInt, Sign};

let m = BigRational::new(173.into(), 100.into());
let first = negative_lag_euler_scaled_rows_iter(&m)
    .take(2101).enumerate().step_by(2)
    .find_map(|(n, row)| {
        let v = vec_poly::evaluate(&row, &BigInt::from(-1));
        let signed = if n % 4 == 0 { v } else { -v };
        (signed.sign() == Sign::Minus).then_some(n)
    });
assert_eq!(first, Some(2100));
~~~
