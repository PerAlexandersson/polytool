# The second difference at ranks of order $\sqrt n$

Fix a real $m\ge2$. Use the notation of the
[smooth phase estimate](negative-euler-smooth-phase.md).
Set $L=\log n$, $\eta=1/m$ and
$$
 J=j+\eta-\tfrac12,\qquad d=n/J^2,\qquad h_l=1+ml.
$$
We follow the same rank $j$ across the three rows $r=n-1,n,n+1$.
For any fixed $\delta>0$ assume
$$
 \delta\sqrt{n/L}\le j\le 1.2\sqrt{nL}.                         \tag{1}
$$
In particular $1/(2L)\le d\le C L$. Write $O(n^{-\infty})$ for an
error smaller than any fixed negative power, and allow the constant
$C$ in the exponent of $L$ to increase in successive estimates. Constants may depend on $m,\delta$.

**Proposition.** Put
$$
 V(D)=-2\sum_{k\ge1}\frac{kD}{e^{kD}-1}.
$$
For $D=r/J^2$ we have
$$
 \log u_{r,j}=
 r\log(h_j/h_{j-1})+\log(d_j/d_{j-1})-2C_m
 +\frac{V(D)+E_j(D)}{J}+O(n^{-\infty}),                          \tag{2}
$$
where $d_l$ are the normalized column limits. The same function
$E_j$ works for all three rows, with
$$
 |E_j^{(i)}(D)|\le C L^C e^{-d}/J\qquad (0\le i\le2)
$$
throughout the real interval $|D-d|\le J^{-2}$.
In particular
$$
 \log u_{n+1,j}-2\log u_{n,j}+\log u_{n-1,j}
     =\frac{V''(d)+O(L^C e^{-d}/J)}{J^5}<0.                     \tag{3}
$$

The first two terms of (2) are affine in $r$. The curvature comes
from the shift of a zero in an alternating Gaussian sum.

## The local sum

Evaluate $P_r(-\exp(2C_m-y))$ at
$$
 y=r\log(h_j/h_{j-1})+\log(d_j/d_{j-1})+v/J .
$$
For the term indexed by $l$ write $z=l-j+1/2$ and
$\sigma_z=(-1)^{z-1/2}$. Replace $[x^l]P_r(x)$ by
$h_l^r e^{-2C_m l}d_l$. Factor out $(-1)^j$ and the geometric mean
of the two unsigned model terms $h_l^r d_l e^{-ly}$ at $z=\pm1/2$,
using their explicit exponential expressions also for complex $v$.
Let $\mathcal R f$ denote $f$ minus its affine interpolant at
$\pm 1/2$. This gives the truncated model
$$
 F(D,v)=\sum_{\substack{z\in\mathbb Z+1/2\\ |z|\le L^2}}\sigma_z
 \exp\left(DJ^2\,\mathcal R\log(1+z/J)
 +\mathcal R\log d_l-vz/J\right).                              \tag{4}
$$
Here $h_l=m(J+z)$. The function (4) makes sense for complex $D$
near $d$.

For the three integer rows and $|v|\le L^8 e^{-d}$ the normalized
actual sum equals (4) up to $O(n^{-\infty})$. Indeed, summing
[the column bound (3)](negative-euler-edge.md#ratios-on-the-coefficient-lattice)
from $r+1$ to infinity costs $O(n^C e^{-c n/j})$ in each logarithm
inside the cutoff. By the
[difference bounds (3)](negative-euler-smooth-phase.md),
the exponent in (4) is
$$
 -D(z^2-1/4)/2+
 \frac{D(z^3-z/4)/3-vz}{J}+O(L^C/J^2).                        \tag{5}
$$
The last two terms are $o(1)$ uniformly, so all retained unsigned
terms are bounded. At either cutoff the terms are $O(e^{-cL^3})$,
and the outward ratio from the preceding term is $O(e^{-cL})$.
These estimates persist for the actual coefficients. Their strict
[log-concavity](negative-euler-edge.md#ratios-on-the-coefficient-lattice)
bounds both omitted tails by geometric series.

## Gaussian cancellation

For $\Re D>0$ the signed first moment is
$$
 M(D)=\sum_{z\in\mathbb Z+1/2}\sigma_z z e^{-D(z^2-1/4)/2}
     =\prod_{k\ge1}(1-e^{-kD})^3.                              \tag{6}
$$
For example, set $q=e^{-D}$ and expand
$\prod_{i=1}^N(1-Xq^i)(1-q^{i-1}/X)$ by the finite $q$-binomial
formula. The coefficient of $X^b$ is
$(-1)^b q^{b(b+1)/2}{2N\brack N+b}_q$.
Multiply by $\prod_{i\ge1}(1-q^i)$ and pass to the limit, using
absolute convergence locally uniformly for $X\ne0$.
Applying $X\partial_X+1/2$ at $X=1$ gives (6).

Uniformly on $|D-d|\le L^{-3}$, $|v|\le L^8 e^{-d}$ we claim
$$
 \frac{JF(D,v)}{M(D)}
   =V(D)-v+O(L^C e^{-d}/J).                                    \tag{7}
$$
The constant term in the expansion about the Gaussian cancels by
symmetry. The linear term after multiplication by $J$ is
$-2D M'(D)/3-vM(D)$, giving the stated main term by (6).
Extending such moments to all half-integers costs $O(n^{-\infty})$.

For $d\ge1$ the product is bounded away from zero. On $|z|\ge3/2$
the Gaussian weights have absolute sum $O(e^{-d})$,
so (5) suffices for (7). At $z=\pm1/2$ the exact exponent is
$-vz/J$, giving the required error there as well.

For $d<1$ the first moment can be very small. We use
$$
 |M(D)|\ge\exp\left(-\frac{\pi^2}{2\Re D}\right)\ge n^{-11}.
$$
Indeed, bound the sum of $-\log(1-e^{-k\Re D})$ by the integral
from zero to infinity. Every fixed positive order derivative of
$\log M$ is $O(L^C)$ by the absolutely convergent product expansion
of its logarithm, since $\Re D\ge (1-o(1))/(2L)$. Hence each fixed
even moment vanishes and each fixed odd moment is $O(L^C |M(D)|)$,
by differentiating (6).

Expand the exponential after removal of the Gaussian through
order $40$ in $J^{-1}$. To be explicit, expand the logarithm in
the first term of (4) through degree $42$. For $\log d_l$ use the
finite Newton polynomial through degree $40$ starting at the
leftmost retained index. Its term of degree $a$ in the binomial
basis is $\binom{l-l_0}a\Delta^a\log d_{l_0}$, with ordinary
polynomial coefficients in $z$ of size $O(L^C/J^a)$ for $a\ge1$.
Repeated summation bounds the remainder by
$\binom{l-l_0}{41}\max|\Delta^{41}\log d_l|=O(L^C/J^{41})$.
The operator $\mathcal R$ kills the affine terms.
Taylor expansion of the remaining exponential now gives, beyond
the constant and linear terms, a polynomial of bounded degree in
$z$ with coefficients $O(L^C/J^2)$ and a uniform remainder
$O(L^C/J^{41})$. Summing the polynomial uses the moment bounds.
Summing the remainder absolutely and dividing by $M$ costs at
most $O(L^C n^{11}/J^{41})=o(J^{-2})$. This proves (7).

## Identification of the root

On this disk $|V(D)|=O(L^3 e^{-d})$ by the series, and its fixed
order derivatives are $O(L^C e^{-d})$. Rouché's theorem applied
to (7) gives one simple zero
$$
 v=V(D)+E_j(D),\qquad |E_j(D)|=O(L^C e^{-d}/J).
$$
Indeed use a circle about $V(D)$ of radius twice the error bound
in (7). Uniqueness gives holomorphic dependence, and Cauchy's
estimates on the half disk give the required derivative bounds.
The zero is real for real $D$. At the three integer rows the
normalized actual sum has a real zero within $O(n^{-\infty})$ of
this one, by the same theorem on arbitrarily small inverse-power
circles. The derivative in $v$ of (7) is $-1+o(1)$ there by
Cauchy's estimate with radius $e^{-d}$, and $e^{-d}\ge n^{-C}$.

To check the index, the point found has $2x=y-2C_m$ with
$$
 y=r/J+O(L^C/J).
$$
For $j\le c\sqrt{nL}$ with $0<c<1/(\sqrt2\,\pi)$ it lies between
the [separating circles](negative-euler-edge.md#counting-the-zeros)
given by $y=r/(j+\eta)$ and $y=r/(j-1+\eta)$, using a constant
strictly between $c$ and $1/(\sqrt2\,\pi)$ in the count for the
adjacent rows. Indeed each distance
from $r/J$ is asymptotic to $d/2$. For larger ranks use the
[phase count](negative-euler-eventual.md#joining-the-counts)
starting at a smaller positive constant than $c$. The phase here
is $r\phi(x)-\psi(x)=\pi(j-1/2)+o(1)$ since $r/x^3=o(1)$ and
$\psi(x)\to\pi\eta$. In each case this identifies the unique zero
of rank $j$. Finally $\log(4\sinh^2 x)=2x+O(e^{-2x})$, proving (2).

## Signs

With $f(t)=t/(e^t-1)$ we have
$$
 f''(t)=\frac{e^t((t-2)e^t+t+2)}{(e^t-1)^3}\ge c e^{-t}
 \quad(t>0).
$$
The bracket and its first derivative vanish at zero and its
second derivative is $te^t>0$. The bound follows from continuity,
$f''(0)=1/6$ and the asymptotic at infinity. Thus
$V''(d)=-2\sum k^2 f''(kd)\le-2c e^{-d}$.
Taking the second difference in (2) with step $J^{-2}$ in $D$
proves (3) by integrating twice, using the bound on $V'''$.

The two successive first differences of $\log u$ are asymptotic
to $1/J$. Since (3) is $o(J^{-2})$, exponentiation gives
$$
 (u_{n+1,j}-2u_{n,j}+u_{n-1,j})/u_{n,j}\sim J^{-2}>0 .
$$
Also $\log u_{n,j}-\log u_{n,j+1}\sim d\gg 1/J$, by (2)
and $y=n/J+O(L^C/J)$. Thus $u_{n+1,j+1}<u_{n-1,j}$.
Here one may enlarge the range (1) slightly at either end for
the neighboring rank, since the argument uses only
$1/(2L)\le d\le CL$.
