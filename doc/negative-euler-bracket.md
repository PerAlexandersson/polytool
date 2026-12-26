# A polynomial certificate for three successive rows

Let $P_r(x)=(1+x)^r\Gamma_r(x/(1+x)^2)$ be the
[negative-lag rows](negative-euler-lag.md). Write
$p_r(z)=z^r\Gamma_r(-1/z^2)$. These are monic polynomials and
$P_r(-s)=s^{r/2}p_r((1-s)/\sqrt{s})$ for $s>0$.

For $n\ge2$ write $G,P,H$ for $\Gamma_{n-1},\Gamma_n,\Gamma_{n+1}$,
and $g,p,h$ for $p_{n-1},p_n,p_{n+1}$. Put $d=\lfloor(n-1)/2\rfloor$.
Subscripts on $G,L,M$ denote coefficients in increasing order.

## An identity with small squares

Find polynomials $L,M$ of degrees at most $d,d+1$ with $L_0=M_0=1$
satisfying
$$
 G(-t)H(t)=2L(-t)P(t)-M(-t)G(t).                         \tag{1}
$$
This is a square linear system. The following sign test uses only
the coefficients of its solution and the preceding row.
$$
 M_{d+1}>0,\qquad G_j>0,\qquad L_j>0,\qquad
 G_j M_j-L_j^2>0\quad (1\le j\le d).                       \tag{2}
$$

**Proposition.** Suppose $g,p$ have simple real zeros and strictly
interlace. Then (1) and (2) imply the [strict Turán inequality](negative-euler-turan.md)
at $n$. The successor $h$ has simple real zeros strictly interlacing
those of $p$. Moreover, writing $a_j,b_j,c_j$ for the squared
positive roots of $g,p,h$ respectively, in decreasing order,
$$
 c_{j+1}<a_j<b_j<c_j\qquad (1\le j\le d).                   \tag{3}
$$
Thus the non-overlap part of the [root criterion](negative-euler-trajectories.md)
holds. For even $n$ its additional padded comparison is equality at zero.

**Proof.** Set $Y=z^2$, $U(Y)=Y^d G(1/Y)$, $A(Y)=Y^d L(1/Y)$ and
$B(Y)=Y^{d+1}M(1/Y)$. Substituting $t=-1/Y$ into (1) and clearing
powers of $z$ gives $Uh=2Azp-Bg$. Hence
$$
 U(p^2-gh)=M_{d+1}g^2+
  \sum_{j=0}^d Y^{d-j}
  \left[G_j p^2-2L_j zpg+M_j z^2g^2\right].               \tag{4}
$$
The first bracket is $(p-zg)^2$. The others are positive definite
quadratic forms in $p,zg$ by (2). The first term outside the sum
is positive wherever $g\ne0$. At a zero of $g$, interlacing gives
$p\ne0$ and $U>0$ on $Y\ge0$, so $p^2-gh>0$ there as well.
This proves strict positivity on the whole real axis, including
$z=0$. The usual [sign induction](negative-euler-turan.md#the-induction)
now gives strict interlacing.

At $s=\sqrt{a_j}$, (1) gives
$$
 \frac{h(s)}{s p(s)}=2\frac{L(1/s^2)}{G(1/s^2)}>0.          \tag{5}
$$
There are $j$ positive zeros of $p$ above $s$, and either $j$ or
$j+1$ of $h$ by strict interlacing. Since the two polynomial values
have the same sign, there must be exactly $j$ zeros of $h$ above $s$.
This proves (3).

For the first step $p_0=1,p_1=z,p_2=z^2-m$, so
$p_1^2-p_0p_2=m$. At $n=2$ one gets $L=1,M=1+m(m+1)t$.
As a first nontrivial example, for $n=3,m=2$ one has
$$
 G=1+2t,\quad P=1+10t,\quad H=1+36t+20t^2,
 \quad L=1+4t,\quad M=1+24t+20t^2 .
$$
Equation (4) becomes
$$
 (z^2+2)(p^2-gh)=20g^2+z^2(p-zg)^2+2(p-2zg)^2+16z^2g^2.
$$

## The second difference and a quotient bound

At positive roots $s$ of $g$, consider the stronger condition
$$
 \frac{h(s)}{s p(s)}>2\tau,\qquad 0\le\tau\le1.               \tag{6}
$$
Under strict interlacing in adjacent degrees the case $\tau=0$
is equivalent to (3) by the root count above. For $\tau=1$ the
condition follows from (1), (2) and $L_j>G_j$ for $1\le j\le d$
by (5).

**Lemma.** Assume strict real interlacing of $g,p$, strict Turán
and (6). In the case $\tau=1$ the polynomial
$$
 J(t)=\frac{H(t)-2P(t)+G(t)}{t}
$$
has degree $d$ and strictly interlaces $G$. In decreasing order
the positive roots of $J(-1/Y)$ lie one each in
$(a_{j+1},a_j)$, where $a_{d+1}=0$ in this assertion.

**Proof.** For general $\tau$ put $Y=z^2$ and
$$
 W(Y)=\frac{p}{zg},\qquad
 R_\tau(Y)=\frac{-h+2\tau zp-\tau^2z^2g}{g}.
$$
By parity these are rational in $Y$. By interlacing,
$p(s)/g'(s)<0$ at every zero of $g$. Thus $W$ has negative
residues at each $a_j$, as well as a negative residue at zero
when $g$ is odd. It increases strictly between poles with limit
one at infinity. The poles of $R_\tau$ are the $a_j$ alone.
At $s=\sqrt{a_j}$ its residue in $Y$ is
$$
 -2s^2\frac{p(s)}{g'(s)}\left(\frac{h(s)}{s p(s)}-2\tau\right)>0.
$$
Its polynomial part is $-(1-\tau)^2Y$ plus a constant. Thus
$R_\tau$ is nonincreasing between poles, strictly so if $d>0$.
In particular
$$
 R_\tau(Y)>0\quad\text{wherever }Y>0,\ W(Y)\le\tau.           \tag{7}
$$
Indeed, move right to $W=\tau$ in the same interval. There
$R_\tau=(p^2-gh)/g^2>0$. If equality is reached only at infinity
then $\tau=1$ and the limit there is
$H_1-2P_1+G_1=m(1+m)^{n-1}>0$ by the
[gamma recurrence](negative-euler-homotopy.md#exact-calculation).
Also $R_\tau(0)>0$. For odd $g$ this follows from (7) and
monotonicity since $W(0+)=-\infty$. For even $g$ use
$p(0)=0$ and strict Turán at zero.

For $\tau=1$ we have $R_1=J(-1/Y)/G(-1/Y)$. Positive residues
and $R_1(0)>0$ now give exactly the claimed zeros, and the value
at zero ensures $\deg J=d$.

**Corollary.** Assume strict real interlacing of $g,p$, strict
Turán and (6) at $\tau=1$. Then
$$
 H-\lambda P+\mu G\quad\text{has only real nonpositive zeros
 whenever}\quad \mu\le1,\quad \lambda\le1+\mu.                  \tag{*}
$$
In particular this holds for $H-2\tau P+\tau^2G$ with $|\tau|\le1$.

Indeed set $h_1=h-2zp+z^2g$. At every nonzero root of $p$ we
have $h_1/g<0$ by (7) for $\tau=1$. At zero when $p$ is odd
use $R_1(0)>0$. Thus $-h_1=z^{n-1}J(-1/z^2)$ has a zero in
every bounded gap of $p$. This exhausts its degree $n-1$ and
proves strict interlacing.

More generally $h-\lambda zp+\mu z^2g$ has sign opposite
to $g$ at every zero of $p$, since there it equals
$h_1-(1-\mu)z^2g$. For $\lambda<1+\mu$ its positive leading
coefficient gives two more roots in the outside gaps. For
$\lambda=1+\mu$ its degree is at most $n-1$ by parity,
so the bounded gaps already exhaust the degree.
Returning to the gamma variable proves (*), with a single
zero at the origin precisely when $\lambda=1+\mu$.

The [finite criterion for a whole ray](negative-euler-pencil.md#a-finite-criterion-for-the-whole-ray)
also yields the conclusion about real nonpositive roots for
$\lambda\le2$ and $\mu\ge\lambda-1$, without an upper bound on $\mu$.

There is a useful sufficient test in the other direction.
Given just strict interlacing of $g,p$, if $-h_1$ has degree
$n-1$, positive leading coefficient and strictly interlaces $p$,
then $h$ strictly interlaces $p$. Indeed $h_1$ has sign opposite
to $g$ at every zero of $p$, and there $h=h_1-z^2g$. This test
requires no information about the zeros of $h$.

## What arbitrary multipliers certify

The choice of $G(-t)$ on the left in (1) keeps the computation
small. Allowing a different multiplier gives an exact criterion
in every degree.

**Theorem.** Assume only strict real interlacing of $g,p$. Then
$p^2-gh>0$ on the real axis if and only if for some integer
$K\ge1$ there are polynomials $L,M$ of degrees at most $K,K+1$
with
$$
 \begin{aligned}
 (1-t)^K H(t)&=2L(-t)P(t)-M(-t)G(t),\\
 L_0=M_0&=1,\qquad M_{K+1}>0,\qquad
 \binom Kj M_j>L_j^2\quad(1\le j\le K).
 \end{aligned}                                               \tag{8}
$$
For any fixed $0\le\tau\le1$, requiring in addition
$L_j>\tau\binom Kj$ for $1\le j\le K$ is equivalent to requiring
both strict Turán and (6). In each case a certificate exists for
every sufficiently large $K$ whenever one exists.

**Proof.** Sufficiency follows from (4) and (5) with $d$ replaced
by $K$ and $U(Y)=(1+Y)^K$. Formula (4) does not need a sign on $L_j$.

For necessity, assume strict Turán, hence strict interlacing of $p,h$.
Put $s=v/(1-v)$ for $0\le v<1$ and define the polynomials
$$
 A=(1-v)^dG(-s),\qquad B=(1-v)^{d+1}P(-s),\qquad
 C=(1-v)^{d+1}H(-s).
$$
The zeros of $A$ lie in $(0,1)$ and are disjoint from the zeros
of $B$. Write
$$
 D=B^2-(1-v)AC=(1-v)^{2d+2}
       \left(P(-s)^2-G(-s)H(-s)\right).
$$
Thus $D>0$ on $(0,1)$ and $D(0)=0$. Also
$D'(0)=H_1-2P_1+G_1=m(1+m)^{n-1}>0$ as above.

We seek polynomials $\lambda,\mu$ satisfying
$$
 C=2\lambda B-\mu A,\qquad \lambda(0)=\mu(0)=1,\qquad
 E=\mu-(1-v)\lambda^2>0\quad (0<v\le1).                    \tag{9}
$$
For the extra bound assume (6) and impose $\lambda>\tau$
for $0<v\le1$. By coprimality there is a polynomial solution
$\lambda_*,\mu_*$ of the equation. Adding a constant multiple
of $(A,2B)$ gives the desired normalization at zero.
Vary this solution by writing
$$
 (\lambda,\mu)=(\lambda_*,\mu_*)+v f(v)(A,2B).
$$
For each $v>0$ the allowed real values of $f(v)$ form an open
interval by concavity of $E$ in $f(v)$. To see nonemptiness,
first take $0<v<1$ and $A\ne0$. Use
$$
 D=\big(B-(1-v)\lambda A\big)^2+(1-v)A^2 E.
$$
Setting $\lambda=B/((1-v)A)=W(1/s)$ gives $E>0$. If the extra
bound is required and this choice is at most $\tau$, setting
$\lambda=\tau$ gives $E=vR_\tau(1/s)>0$ by (7). Thus one can
increase $\lambda$ slightly.

Where $A=0$, $\lambda=C/(2B)$ is forced and $\mu$ can be taken
arbitrarily large. This forced value exceeds $\tau$ under (6).
At $v=1$ we need only $\mu>0$. Without the extra bound take
$\lambda=0$ since $C(1)A(1)<0$ by the leading gamma signs.
With the bound use $R_\tau(0)>0$ and increase $\lambda$ slightly
from $\tau$.

Finally $E/v$ is polynomial in $v$ and $f$ with value $D'(0)>0$
at $v=0$, by the displayed identity for $D$ and normalization.
Thus impose $E/v>0$ on the whole closed interval. For $\tau=1$
also impose $(\lambda-1)/v>0$ there, which at zero requires just
$f(0)>-\lambda_*'(0)$. For $\tau<1$ the extra bound is strict
at zero already.

A constant choice of $f$ valid at one point remains valid in a
neighborhood. Take a finite such cover and average the local constants
with a continuous partition of unity. By convexity the resulting
continuous $f$ satisfies all strict inequalities. Uniform polynomial
approximation preserves them by compactness, giving (9).

It remains to pass from values to coefficients. Set
$$
 L(s)=(1+s)^K\lambda\left(\frac{s}{1+s}\right),\qquad
 M(s)=(1+s)^{K+1}\mu\left(\frac{s}{1+s}\right).
$$
The identity in (8) follows from (9). For a fixed polynomial $F$
write $F_{j,k}$ for its Bernstein coefficient in degree $k$.
Uniformly for $0\le j\le k$,
$$
 F_{j,k}=F(j/k)+O_F(j/k^2).
$$
Indeed, for $F(v)=v^r$ the coefficient is
$\binom jr/\binom kr$ and the estimate follows by expanding the
falling factorials, with equality for $r=0,1$.
Now $L_j=\binom Kj\lambda_{j,K}$ and
$M_j=\binom{K+1}j\mu_{j,K+1}$. Using $v_j=j/(K+1)$ gives
$$
 \mu_{j,K+1}-(1-v_j)\lambda_{j,K}^2
   =E(v_j)+O(j/K^2)>0\qquad(1\le j\le K)
$$
for all sufficiently large $K$, since $E(v)/v$ has positive minimum.
This is the determinant inequality in (8), and $M_{K+1}=\mu(1)>0$.
When the extra bound is required, $\lambda(v)-\tau$ is bounded
below by a positive constant times $v$, giving
$L_j>\tau\binom Kj$ for all $1\le j\le K$ as well.

## Interlacing of the second difference in large degree

**Theorem.** For each fixed real $m\ge2$ and all sufficiently large $n$,
$$
 J(t)=\frac{\Gamma_{n+1}(t)-2\Gamma_n(t)+\Gamma_{n-1}(t)}t
$$
has $d=\lfloor(n-1)/2\rfloor$ simple negative zeros strictly
interlacing those of $\Gamma_{n-1}$. Moreover (*) holds throughout the
stated two-parameter region, simultaneously for each such $n$. In (8) one can take
$L_j>\binom Kj$ for $1\le j\le K$ for all sufficiently large $K$
depending on the row.

Indeed, [strict interlacing](negative-euler-eventual.md) and
[strict Turán positivity](negative-euler-all-ranks.md) hold in this
range. By the lemma and the converse it remains to prove (6) at
$\tau=1$. At a positive zero $s$ of $g$ put $X=-\xi_{n-1,j}$ and
$x=-\tfrac12\log(-X)$ so that $s=2\sinh x$. We need
$$
 \frac{h(s)}{s p(s)}=\frac{P_{n+1}(X)}{(1+X)P_n(X)}>2.           \tag{10}
$$

We prove more. The minimum of the left hand side of (10)
over positive roots of $g$ tends to $m+2$ and is attained for
large $n$ at the largest positive root. Indeed (11) below gives
distinct increasing limits at fixed ranks starting with $m+2$,
and both estimates tend to infinity whenever the rank does.

### Near the ends

For $j\le\sqrt{n\log n}$ we have the more precise estimate
$$
 \frac{P_{n+1}(X)}{(1+X)P_n(X)}
     = 2+m(2j-1)+o(j).                                         \tag{11}
$$
Write $\lambda_j=(1+mj)/(1+m(j-1))$,
$t_i=\xi_{n,i}/\xi_{n-1,j}$ for $1\le i\le n$, and $L=\log n$.
The [exterior estimate](negative-euler-trajectories.md#second-differences)
and the [transition formula](negative-euler-transition.md) give
$$
 |X|\le \exp(-c\sqrt{n/L}),\qquad
 \log t_j=-\log\lambda_j+o(1/j).
$$
They also give the following bounds on the remaining terms.
For $j\le\delta\sqrt{n/L}$, take $\delta$ small enough that
$t_{j+1}>n^3$ and, for $j>1$, $t_{j-1}<n^{-3}$. Indeed the
ratios of successive moduli in row $n$ are asymptotic to
$1/D_{n,i}$ at $i=j-1,j$ by the four-term estimate. For $i$
tending to infinity $\log D_{n,i}\sim-n/i^2$ there, and for
bounded $i$ the decay is exponential by the column bounds.
For the remaining $j$ the logarithms of successive moduli in
row $n$ differ by at least $c/L$ within $\lceil L^3\rceil$ ranks
of $j$, by (2) in the transition formula. Its range allows the
extra ranks by decreasing the lower cutoff and using the upper
cutoff $1.2\sqrt{n\log n}$. Also $\log t_j=O(1/j)$
there. Therefore
$$
 \sum_{i<j}\frac{t_i}{1-t_i}+\sum_{i>j}\frac1{t_i-1}=o(j).
$$
Indeed in the second range the nearby terms cost $O(L^4)$ and
the others cost $O(n e^{-c'L^2})$. The same bounds apply with
the absolute values of the summands squared, with $O(L^5)$ for
the nearby terms.

With $\theta=X\partial_X$, we conclude that
$$
 \frac{\theta P_n(X)}{P_n(X)}
 =\sum_i\frac1{1-t_i}=j-1+(j+\eta)+o(j),\qquad \eta=1/m,
$$
since $1/(1-\lambda_j^{-1})=j+\eta$.
The lag term is negligible. To see this, write by interlacing
$$
 F(X)=\frac{P_{n-1}(X)}{P_n(X)}
     =\sum_i w_i\frac{\xi_{n,i}}{X+\xi_{n,i}},\qquad
 w_i>0,\quad\sum_i w_i=1.
$$
The sum of the weights follows by evaluation at zero. At our
point $F=0$ and $\theta F,\theta^2 F$ are polynomially bounded
in $n$, since $|1-t_i|^{-1}=O(n)$ for every $i$.
The product rule now gives a polynomial bound for
$(1+\theta)(n-\theta)P_{n-1}/P_n$. In the recurrence
$$
 P_{n+1}=[1+(1+mn)X]P_n+m(1-X)\theta P_n
             -mX(1+\theta)(n-\theta)P_{n-1}
$$
this last quotient is multiplied by $-mX$. Substitution proves
(11), hence (10) throughout the stated range.

### In the middle

For $j\ge\sqrt{n\log n}$ use the [smooth phase](negative-euler-smooth-phase.md).
At fixed $x$ put $\Delta_i=\Theta(n-1+i,x)-\Theta(n-1,x)$ for
$i=1,2$. By the two conjugate integrals there, the left hand
side of (10) is
$$
 \frac{n+1}{(1-e^{-2x})|\beta(x)|}
 (1+o(1))\frac{\sin\Delta_2+O(n^{-12})}
                   {\sin\Delta_1+O(n^{-12})}.
$$
Indeed the starting phase is $\pi(j-1/2)+O(n^{-12})$, and
the ratio of the two absolute integral factors $|I|$ in that
calculation tends to one by its compact estimate and (7).

On compact intervals $\Delta_i=i\phi(x)+O(n^{-1-\alpha})$,
where $\phi=\arg\beta$. For $x$ tending to a positive finite
limit the sine quotient tends to the corresponding positive
value of $2\cos\phi$. For $x\to0$ we have $x\gtrsim 1/n$
since the central root of $g$ is excluded. Thus the quotient is
asymptotic to $2|\phi'(0)|x$, which cancels the small factor
$1-e^{-2x}\sim 2x$ in the denominator. Finally if $x\to\infty$,
the degree derivative estimate gives
$\Delta_i\sim i\pi/(2x)$, so the quotient tends to two.
Here $|\beta(x)|\asymp x=O(\sqrt{n/\log n})$. In every case
the expression tends to positive infinity. This finishes (10).

## Exact checks

For every real $m\ge2$ the test (1)–(2) with the stronger bound
$L_j>G_j$ for $1\le j\le d$ succeeds for $2\le n\le30$.
For $m=2,3,4,5$ it succeeds for $2\le n\le128$.
In particular (3), (6) at $\tau=1$, and interlacing of the second
difference $J$ with $G$ follow on the same ranges. The signs in (2)
for general $n$ remain open. The
[forward determinant test](negative-euler-differences.md#a-coefficient-implication-for-the-short-certificate)
implies $L_j>G_j$ and the first block inequality. The
[kernel test](negative-euler-kernel.md) gives another way to
prove Turán positivity and the quotient bound together.

To reproduce the check run the [integer checker](../scripts/check-negative-euler-bracket.cpp)
with GMP. OpenMP is optional.

```sh
c++ -std=c++17 -O3 -fopenmp scripts/check-negative-euler-bracket.cpp -lgmpxx -lgmp -o /tmp/check-bracket
/tmp/check-bracket 30
for m in 2 3 4 5; do OMP_NUM_THREADS=1 /tmp/check-bracket 128 "$m"; done
```

Generate rows with the [gamma recurrence](negative-euler-homotopy.md#exact-calculation).
Use the matrix $T$ whose columns are the coefficients in degrees
$0,\ldots,2d$ of
$$
 G,P,tG,tP,\ldots,t^{d-1}G,t^{d-1}P,t^dG
$$
(with just $G$ at $d=0$). Let $R=\det T$. The system
$$
 Ty=[t^0,\ldots,t^{2d}]\frac{G(-t)H(t)-2P(t)+G(t)}{t}
$$
is (1) with
$y_{2j}=(-1)^j M_{j+1}$ and $y_{2j+1}=2(-1)^{j+1}L_{j+1}$
for the indices present.
The checker computes $R$ by the
[polynomial elimination formula](negative-euler-homotopy.md#exact-calculation)
for the leading Hurwitz minor of order $2d+1$. Its polynomials
$a,b$ at loop index $i$ are $R_{i+1},R_i$ in that formula.
It then finds an integer candidate for $Ry$ by reversing elimination
and verifies the scaled system by multiplication. At a fixed
parameter all remaining tests are integer signs.

For the whole parameter ray compute $R,Ry$ at successive integers
$m=2,3,\ldots$.
The entries of $Ry$ are Cramer determinants. The polynomials tested are
$$
 R,\quad RM_{d+1},\quad G_j,\quad 2R(L_j-G_j),\quad
 4R^2(G_j M_j-L_j^2)\qquad (1\le j\le d).
$$
Their degrees in $m$ are bounded respectively by
$$
 D,\quad D+n,\quad n-2,\quad D+n-1,\quad 2D+2n-2,
 \qquad D=(d+1)(n-2)+d(n-1).
$$
Indeed $\deg_m\Gamma_r\le r-1$ for $r\ge1$ and the right side
has degree at most $2n-2$. Replacing a column in $T$ therefore
increases the degree bound by $n$ for a $G$ column and $n-1$ for
a $P$ column. From one more value than each degree bound, use forward
differences to recover the polynomial in $u=m-2$ in the basis
$1,u,u(u-1),\ldots$. Conversion to powers of $u$ gives nonnegative
coefficients and strictly positive constant terms throughout.
