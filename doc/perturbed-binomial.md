# Perturbed binomial and Legendre polynomials

Two families illustrate how to certify a perturbation by keeping track of
the signs at the zeros or extrema of an auxiliary polynomial. Both occur
in the Rust route `auxiliary_interlacing`. Write $u=cx$ with $c>0$.
Multiplication of every row by the same nonzero scalar is allowed.

## Even binomial sections

For $n\ge2$ let
$$
E_n(u)=\sum_{k=0}^n\binom{2n}{2k}u^k
       -\lambda n u(1+u)^{n-2},
\qquad E_0=1,\quad E_1=1+u.
$$
For $|\lambda|\le2$, all $n$ zeros of $E_n$ are negative. They are
simple except when $n=2$ and $\lambda=2$.

Indeed, set $u=-\tan^2\theta$, where $0\le\theta<\pi/2$. Taking the
real part of $(\cos\theta+i\sin\theta)^{2n}$ gives
$$
\cos^{2n}\theta\,E_n(-\tan^2\theta)
=\cos(2n\theta)+\frac{\lambda n}{4}
   \sin^2(2\theta)\cos^{n-2}(2\theta).
$$
For $n>2$, maximize $(1-v)v^{(n-2)/2}$ on $[0,1]$ with
$v=\cos^2(2\theta)$. Its maximum occurs at $v=1-2/n$.
The perturbation has absolute value at most
$$
\frac{|\lambda|}{2}\left(1-\frac2n\right)^{(n-2)/2}<1.
$$
Thus the signs alternate at $\theta=j\pi/(2n)$ for $0\le j\le n$,
using the continuous extension at the last point. Each open interval
contains a zero. For $n=2$ the polynomial is
$1+(6-2\lambda)u+u^2$. The middle coefficient lies in $[2,10]$,
giving a double root only at the lower end of that interval.

[A108558](https://oeis.org/A108558) has $c=1$ and $\lambda=2$.
The degree-two row is $(1+x)^2$. The first seed has degree zero,
whether its absolute rule index is zero or one.

## Shifted Legendre polynomials

Write $L_n(u)=P_n(1+2u)$ for the shifted Legendre polynomial, where
$P_n(1)=1$. Set $Q_0=1$ and
$$
Q_n(u)=L_n(u)-\lambda n\int_0^u L_{n-1}(t)\,dt
\qquad (n\ge1).
$$
For every $\lambda\le1$, all $n$ zeros lie in $[-1,0)$. They are
simple except when $n=2$ and $\lambda=1$.

For $n\ge2$, the Legendre derivative identity gives
$$
\int_0^u L_{n-1}(t)\,dt
=\frac{L_n(u)-L_{n-2}(u)}{2(2n-1)}.
$$
In particular the correction vanishes at both endpoints. At a root $r$
of $L_{n-1}$, the three-term recurrence gives
$(n-1)L_{n-2}(r)=-nL_n(r)$. Hence
$$
Q_n(r)=\left(1-\frac{\lambda n}{2(n-1)}\right)L_n(r).
$$
The factor is positive except at the indicated exceptional pair. By
strict interlacing of consecutive Legendre polynomials, $L_n$ alternates
in sign at the zeros of $L_{n-1}$ together with the endpoints.
The same is true of $Q_n$, so each intervening interval contains a
simple zero. At $n=2$, $\lambda=1$ we get $(1+2u)^2$.
Finally $Q_1=1+(2-\lambda)u$ has its root in $[-1,0)$.

Since $[u^k]L_n=\binom nk\binom{n+k}k$, integration gives
$$
[u^k]Q_n=\binom nk\left(\binom{n+k}k
   -\lambda\binom{n+k-2}{k-1}\right),\qquad 1\le k\le n.
$$
The constant term is one. This yields [A080721](https://oeis.org/A080721)
when $c=\lambda=1$. The stored seeds start at degree two. The CLI
also includes the two earlier rows.

## Discovery and verification

Let $R_n$ denote a supplied row of degree $n$ in $x$. Its constant
term gives the common multiplier. For $n\ge2$, compute
$$
a_n=\frac{[x]R_n}{nR_n(0)}
=\begin{cases}
c(2n-1-\lambda)&\text{for }E_n(cx),\\
c(n+1-\lambda)&\text{for }Q_n(cx).
\end{cases}
$$
Two consecutive values determine $c$ and $\lambda$ for each candidate.
The checker generates missing rows as needed and compares every
coefficient of every seed with the chosen formula. The first degree
plus the number of rows used for matching is at most 32.

To certify the entire recurrence, put $t=(1+u)z$. Summing the two
geometric series for the even binomial section and differentiating a
geometric series for the correction gives
$$
\sum_{n\ge0} E_n(u)z^n
=\frac{1-t}{1-2t+(1-u)^2z^2}
 -\frac{\lambda uz^2(2-t)}{(1-t)^2}.
$$
For the second family let $y=1+2u$ and $D=1-2yz+z^2$. The generating
function of $L_n$ is $1/\sqrt D$. Its integral from $0$ to $u$ is
$(1-z-\sqrt D)/(2z)$. Differentiating $z$ times this integral with
respect to $z$ gives the correction after multiplication by $\lambda z$.
Consequently
$$
\sum_{n\ge0} Q_n(u)z^n
=\frac{\lambda z}2+\frac{2-\lambda z(y-z)}{2\sqrt D}.
$$

Apply the [operator check](auxiliary-interlacing.md#certifying-the-operator)
to the corresponding series, with the first degree $m$ and the first
absolute index $s$ treated separately. The index operator is
$z\partial_z+s-m$. With $q$ seeds the residual must be a polynomial of
$z$-degree less than $m+q$. A nonzero scalar denominator at every rule
index then gives uniqueness. The common row multiplier cancels from
the homogeneous identity.
