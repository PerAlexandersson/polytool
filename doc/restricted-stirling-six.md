# The limiting test for blocks of size at most six

Let $p_{n,6}$ count partitions of $[n]$ into blocks of size at most six
by the number of blocks. Write $-\lambda_{n,i}$ for its $n$ zeros,
counted with multiplicity. We consider the limits
$$
 \mu_k=\lim_{n\to\infty} n^{-k-1}\sum_{i=1}^{n}\lambda_{n,i}^k
     =\frac1{k+1}[t^k]\left(\sum_{j=0}^5\frac{(-t)^j}{j!}\right)^{-k},
 \qquad k\ge1,
 \tag{1}
$$
derived in [the restricted Stirling note](restricted-stirling.md#a-positive-proportion-of-nonreal-zeros).
Set $\mu_0=1$. If every row has only nonpositive zeros, then all
$\lambda_{n,i}/n$ are nonnegative, so both $[\mu_{i+j}]_{i,j=0}^d$ and
$[\mu_{i+j+1}]_{i,j=0}^d$ must be positive semidefinite.

**Proposition.** The $\mu_k$ are moments of a positive measure
on a compact subinterval of $[0,\infty)$. In particular both the
ordinary and shifted Hankel matrices of every finite size are
positive definite. This removes one possible obstruction to
real-rootedness. It does not settle real-rootedness of the individual rows.

Write $E_j(t)=\sum_{k=0}^j t^k/k!$ and put
$$
 G(w)=w E_5(-w),\qquad J(w)=1-E_6(-w).
$$
Near zero let $w(z)$ be the inverse of $G$ taking zero to zero.
The generating function $M(z)$ of the limits in (1), with constant
term one, is
$$
 M(z)=J(w(z))/z.
$$
Indeed $J'(t)=E_5(-t)$, so Lagrange inversion gives
$[z^{k+1}]J(w(z))=[t^k]E_5(-t)^{-k}/(k+1)$ for every $k\ge0$.

## A branch of the inverse

Write $w=1-x+iy$, $s=y^2$ and set
$$
 H(x,s)=120\,\operatorname{Im} G(w)/y,\qquad
 K(x,s)=720\,\operatorname{Im} J(w)/y-H(x,s).
$$
Expansion gives
$$
\begin{aligned}
 H&=(6x-1)s^2+(-20x^3+10x^2-40x-10)s\\
   &\quad+6x^5-5x^4+40x^3+30x^2+50x-1,\\
 K&=s^2-10(x^2+2x+3)s+5x^4+20x^3+90x^2+220x+265.
\end{aligned}
$$
The polynomial $H(x,0)=120G'(1-x)$ has derivative
$x^2(30x^2-20x+120)+60x+50>0$ for $x\ge0$, with $H(0,0)<0<H(1,0)$.
Let $\alpha\in(0,1)$ be its unique positive zero.
For $x\ge0$ put $T=(x^2+2x+9)/3$. Then
$$
\begin{aligned}
 9H(x,T)&=-112x^4-112x^3+464x^2-240x-360<0,\\
 9K(x,T)&=16x^4+64x^3+352x^2+1296x+1656>0.
\end{aligned}
$$
For the first inequality use $x^2\le x$ on $[0,1]$ and expand in
$x-1$ for $x\ge1$, where all coefficients are negative.
Also $K$ decreases in $s$ on $[0,T]$.

For $x>\alpha$ the quadratic $H(x,s)$ has a unique simple zero
$s(x)\in(0,T)$, with $H_s(x,s(x))<0$. This also holds where the
quadratic becomes linear. The zero tends to zero as $x\downarrow\alpha$,
since the coefficient of $s$ at $x=\alpha$ is negative. The domain
$$
 \Omega=\{1-x+iy:x>\alpha,\ 0<y<\sqrt{s(x)}\}
$$
therefore has $\operatorname{Im}G>0$ and $\operatorname{Im}J>0$.
Its boundary maps to the real axis under $G$, and $\operatorname{Im}J$
remains strictly positive on the arc $y=\sqrt{s(x)}$ for $x>\alpha$.

Put $c=G(1-\alpha)>0$. The boundary segment on the real axis maps strictly
increasingly onto $(-\infty,c]$. On the upper boundary,
$\partial_y\operatorname{Im} G=2s H_s/120<0$, so $G'$ is nonzero
and the real value of $G$ increases with $x$ by the Cauchy–Riemann
equations. Indeed the derivative along this arc is
$-|G'|^2/(\partial_y\operatorname{Im}G)$. The modulus of $G(w)$ tends to
infinity as $x\to\infty$ since $G$ is a polynomial.
Consequently this arc maps onto $[c,\infty)$.

It follows that $G$ maps $\Omega$ bijectively to the upper half-plane.
Indeed, for any target in that half-plane the number of preimages in
$\Omega$, counted with multiplicity, is locally constant. No root
can cross the boundary or escape to infinity in a bounded set of targets.
For targets near zero in the upper half-plane there is just one
preimage, since the only preimage of zero in the closure is zero
and $G'(0)=1$. This proves the claim. Reflection gives an analytic
inverse $w(z)$ on $\mathbb C\setminus[c,\infty)$.

## The measure

For $t>c$, the boundary value $w(t+i0)$ exists because $G$ is
locally invertible at the unique preimage on the upper boundary.
The inverse is bounded at $c$, and $M(z)=1/6+O(|z|^{-1/6})$ at
infinity by the leading terms of $J,G$. Apply Cauchy's formula
to $M(z)-1/6$ around the cut. The contributions from the large
circle and the small circle about $c$ tend to zero. The two boundary
values are conjugate, so
$$
 M(z)=\frac16+\frac1\pi\int_c^\infty
 \frac{\operatorname{Im}J(w(t+i0))}{t^2}\frac{dt}{1-z/t}.
$$
The numerator is strictly positive on $t>c$ by the estimate on $K$
at the upper boundary. Thus the limits in (1) are moments of a
measure with mass $1/6$ at zero and a positive density on $(0,1/c)$,
by the change of variable $v=1/t$. Integrating $f(v)^2$ and $vf(v)^2$
for any nonzero real polynomial $f$ proves the two claims about Hankel
matrices.
