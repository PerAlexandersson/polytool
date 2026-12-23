# Interlacing near the two ends of the Eulerian rows

For the [Eulerian recurrence with a negative lag](negative-euler-lag.md)
write $h_j=1+mj$ and
$$
 T(i,j)=h_j T(i-1,j)+h_i T(i,j-1)-mijT(i-1,j-1),
 \qquad T(i,0)=T(0,j)=1.
$$
Thus $T(i,j)=T(j,i)$ and $a_{n,k}=[x^k]P_n=T(n-k,k)$.

**Theorem.** Fix a real $m>1$ and $0<c<1/(\sqrt2\,\pi)$.
Put $J=\lfloor c\sqrt{n\log n}\rfloor$. For all sufficiently large
$n$, the $J$ zeros of $P_n$ nearest zero, counted by modulus, are
simple and negative. Writing them as $-\xi_{n,j}$ in increasing order
of modulus, we have
$$
 0<\xi_{n+1,1}<\xi_{n,1}<\xi_{n+1,2}<\cdots
 <\xi_{n+1,J}<\xi_{n,J}.
$$
The reciprocal zeros give the corresponding result at the other end.
Uniformly for $1\le j\le J$ we also have
$$
 \frac{P_{n+1}(-\xi_{n,j})}{-\xi_{n,j} P_n'(-\xi_{n,j})}=m+o(1).
$$
A second result, valid for every $n$ and $m\ge1$, is strict
ultra-log-concavity of the coefficients, proved below.

The [earlier exterior-root argument](https://github.com/PerAlexandersson/RealRooted/issues/2506#issuecomment-7185253357)
uses dominance of a single monomial. Here a periodized Gaussian
controls the range where many monomials have comparable size.
The theorem gives no explicit starting index. For a fixed number of
zeros the [single-row test](negative-euler-finite.md) gives a starting
index by exact arithmetic. For $m=2$ or $m\ge3$ a
[separate argument](negative-euler-eventual.md) covers the middle
zeros for all sufficiently large degrees.

For $m\ge2$, a [weighted word proof](negative-euler-curvature.md)
improves the range to $0<c<1/\pi$ uniformly in $m$.
A [finite estimate](negative-euler-effective-edge.md) gives a
smaller range with an explicit starting degree.

## Ratios on the coefficient lattice

For $m\ge1$ put
$$
 R(i,j)=\frac{T(i,j)}{T(i-1,j)},\quad X(i,j)=\frac{R(i,j)}{h_j}
 \quad(i\ge1,\ j\ge0),\qquad b_i=h_i/h_{i-1}.
$$
The entries are positive by the [positive recursion](negative-euler-lag.md#a-positive-recurrence).
We have $X(i,0)=1$ and, for $i,j\ge1$,
$$
 X(i,j)=1+\frac{b_i}{b_j}
 \frac{X(i,j-1)-mij/(h_i h_{j-1})}{X(j,i-1)}. \tag{1}
$$
This follows by dividing the original recurrence by $h_j T(i-1,j)$
and using symmetry. Since $mi/h_i<1$ and $j/h_{j-1}\le1$,
induction gives $X(i,j)>1$ for $j>0$.

In fact $X$ is strictly increasing in $j$, and strictly decreasing
in $i$ for $j>0$. Induct on the sum of the indices of the larger
lattice point in each adjacent comparison. Increasing $i$ in (1)
decreases $b_i$, increases $i/h_i$, weakly decreases $X(i,j-1)$
and increases $X(j,i-1)$. Increasing $j$ increases $1/b_j$,
weakly decreases $j/h_{j-1}$, increases $X(i,j-1)$ and weakly
decreases $X(j,i-1)$. Comparisons with $j=0$ use the boundary values.

Consequently, for $i+j=n$ and $i,j\ge1$,
$$
 \frac{a_{n,j}^2}{a_{n,j-1}a_{n,j+1}}
 =\frac{R(i,j)}{R(i+1,j-1)}
  \frac{R(j,i)}{R(j+1,i-1)}
 > b_i b_j \ge \frac{(i+1)(j+1)}{ij}. \tag{2}
$$
This proves strict log-concavity after division by the binomial
coefficients.

We will use one more consequence. Write $L_{n,j}=\log(a_{n,j}/h_j^n)$.
For $i=n-j\ge j\ge1$,
$$
 0<L_{n,j}-L_{n-1,j}=\log X(i,j)
 \le \frac{h_i}{h_j} b_j^{-(i-j)}. \tag{3}
$$
Indeed $T(i-1,j)/T(i,j-1)$ starts at one when $i=j$ and is
multiplied by $R(i,j)/R(i+1,j-1)>b_j$ at each increment of $i$.
Drop the negative term in the original recurrence and use
$\log(1+x)\le x$.

## A uniform estimate for the coefficients

For the rest of the proof fix $m>1$. We prove that some real constant
$C_m$ satisfies
$$
 L_{n,j}=-2C_m j+O_m(\log(n+2))
 \qquad(0\le j\le n/(K\log n)) \tag{4}
$$
for a sufficiently large fixed $K$. We also obtain a uniform
estimate across the entire triangle. The shift $1/m$ in the
coordinates below is important for uniformity at the boundary.

### The real growth rate

Use the notation of the [growth law](negative-euler-convergence.md).
Put $a=\sqrt{1-1/m}$, $r=m(1+a)/2$. For $p$ near zero let
$H(p)=u(ip)$, $\psi(p)=-\log(2r H(p))$ and $z=\psi'(p)$.
Here $u$ is the analytic germ in that proof. With $\lambda(z,p)$
the larger root of
$$
 \lambda^2-m(\cosh p-z\sinh p)\lambda+\frac m4(1-z^2)=0,
$$
put $L(z,p)=\log(\lambda(z,p)/r)$. The local calculation gives
$\psi=L(z,p)$, $z'>0$ and $L_p(z,p)>z$ for small $p>0$.

We claim that $z$ increases from zero to one as $p$ goes from zero
to infinity. Differentiate the local equation to obtain
$$
 z'=(z-L_p)/L_z,\qquad
 L_p=\frac{\sinh p-z\cosh p}
 {\sqrt{(\sinh p-z\cosh p)^2+a^2(1-z^2)}}.
$$
For $0\le z<1$ the inequality $L_p>z$ is equivalent to
$z<Z(p)=\sinh p/(\cosh p+a)$. Throughout $0\le z\le Z(p)$,
$p>0$, we have $L_z<0$. Indeed its sign is that of
$z-2\lambda\sinh p$ and
$$
 2\lambda\ge m(\cosh p-z\sinh p)
 \ge m(1+a\cosh p)/(\cosh p+a)>1/(\cosh p+a).
$$
The solution cannot first touch $Z$ from below, since it would
have zero derivative while $Z'>0$. This gives continuation and
strict increase for all $p>0$. The relation $\psi=L(z,p)$ persists
by differentiation with $\psi'=z$. If $z$ tended to a limit
strictly below one, then $L(z,p)=p+O(1)$ would contradict that
limit for $\psi'$.

On this branch $H=e^{-\psi}/(2r)$ is positive and decreasing.
The squared characteristic identity is
$$
 (H'+\sinh p)^2=(\cosh p-H)^2-a^2.
$$
The sign on the left before squaring is positive for small positive
$p$ by the local expansion and remains so since $\cosh p-H>a$.
Rationalizing gives
$$
 (e^p H)'=1-\frac{a^2 e^p}
 {\cosh p-H+\sqrt{(\cosh p-H)^2-a^2}} .
$$
Thus $e^p H=O(1+p)$ and a second substitution shows that
$$
 e^p H=(p+C_m)/m+O((1+p)e^{-2p}). \tag{5}
$$
The error estimate holds after any fixed number of differentiations.
Indeed the right side of the derivative equation is analytic in
$e^{-2p}$ and $e^{-2p}(e^p H)$ near $(0,0)$, with value $1/m$ there.
Differentiation and induction give the assertion.

Define $I(z)=zp-\psi(p)$ with $p=p(z)$ the inverse of $\psi'$.
Then $I'=p$. Writing $q=1-z$, (5) gives
$q=1/(p+C_m)+O((1+p)e^{-2p})$ and
$$
 I(z)=-\log q-1+\log(2r/m)+C_m q+E(q). \tag{6}
$$
Here $E$ extends smoothly to $q=0$ with all derivatives zero.
In fact the inverse satisfies $p=1/q-C_m$ up to an error bounded
by a polynomial in $1/q$ times $e^{-2/q}$. Differentiation with
respect to $q$ costs only polynomial factors since
$dq/dp\sim-1/(p+C_m)^2$.

### Comparing with the positive recurrence

Write $i$ for the number of copies of $y$ and $j$ for the number
of copies of $x$. We work on $j\ge i$, using symmetry for the other
half. Put
$$
 \eta=1/m,\quad N=i+j+2\eta,\quad z=(j-i)/N,\quad
 q=1-z=2(i+\eta)/N,\quad
 B=N\big(\log(Nr)-1-I(z)\big).
$$
We will prove
$$
 \log T(i,j)= B+O_m(\log(N+2)). \tag{7}
$$
In these coordinates (6) is particularly simple,
$$
 B=N\log h_i-2C_m(i+\eta)-N E(q). \tag{8}
$$

Let $U(i,j)$ be the coefficient of $x^j y^i$ in the auxiliary row
of the positive recurrence. Put $X_{ij}=(T(i,j),U(i,j))^\top$.
For $i,j\ge1$ it satisfies
$$
 X_{ij}=(N M_++D_+)X_{i,j-1}+(N M_-+D_-)X_{i-1,j},
$$
where
$$
\begin{aligned}
 M_+&=\frac{1-z}{2}\begin{pmatrix}0&m\\0&m\end{pmatrix},
 &D_+&=\begin{pmatrix}1&-1\\1&-1\end{pmatrix},\\
 M_-&=\frac{1+z}{2}\begin{pmatrix}m&0\\m-1&0\end{pmatrix},
 &D_-&=\begin{pmatrix}0&0\\-(m-1)\eta&0\end{pmatrix}.
\end{aligned}
$$
Both full matrices are nonnegative. Let $V(z)$ be the positive
right eigenvector of $e^p M_++e^{-p}M_-$ for $\lambda(z,p)$ at
$p=p(z)$, normalized to first entry one. Subtracting the second
row of the eigenvector equation from the first gives
$$
 V_2=1-\frac{(1+z)e^{-p}}{2\lambda}.
$$
By (5) and (6), $V_2$ extends smoothly to $z=1$ with value one.
It is bounded away from zero throughout $[0,1]$.

Use the trial vector $Y_{ij}=e^{B}V(z)$. In each coordinate we claim
$$
 \frac{[(N M_++D_+)Y_{i,j-1}+(N M_-+D_-)Y_{i-1,j}]_\ell}
 {(Y_{ij})_\ell}=1+O_m(1/N) \quad(j>i\ge1). \tag{9}
$$
The partial derivatives of $B$ with respect to $j,i$ are respectively
$\log(N\lambda)-p$ and $\log(N\lambda)+p$, by $I'=p$ and
$-I+zp=\log(\lambda/r)$. Its Hessian is
$$
 \frac1N\left[
 \begin{pmatrix}1&1\\1&1\end{pmatrix}
 -I''(z)\binom{1-z}{-1-z}\begin{pmatrix}1-z&-1-z\end{pmatrix}
 \right]
$$
in that order. We have $0<I''(z)=O(q^{-2})$ by (6).
Thus the $j$ step has exponential ratio
$e^p/(N\lambda)$ times $1+O(1/N)$. For the $i$ step the ratio is
$e^{-p}/(N\lambda)$ times $e^\delta$, where
$-O(1/(Nq^2))\le\delta\le O(1/N)$.
Indeed $q$ along that unit step is comparable to its initial value
since $i\ge1$ and $\eta>0$. Hence $|e^\delta-1|=O(1/(Nq^2))$.
The factor $e^{-p}/\lambda$ vanishes faster than any power of $q$
as $q\to0$, absorbing this loss.

Both predecessor eigenvectors change by $O(1/N)$. Since
$e^p/\lambda=O(1/q)$, the factor $q$ in $M_+$ is essential.
For $D_+$ we use $1-V_2=O(q)$ at the predecessor, where
$1-z$ is again comparable to $q$. Thus its contribution is
$O(1/N)$ too. The leading sum in (9) is now the eigenvector
equation, proving the claim.

On $i=0$ both entries of $X$ equal one and (8) gives $B=O(1)$.
On $i=j$ the [local bounds (6) and (7)](negative-euler-convergence.md#bounds-for-the-rows)
give both entries within polynomial factors of $(i+j)!\, r^{i+j}$,
hence of $e^B$ by Stirling's formula and $I(0)=0$.
Choose $K_0$ large enough that multiplication by
$(1-1/N)^{K_0}$ makes the ratios in (9) at most one for large $N$,
and multiplication by $(1-1/N)^{-K_0}$ makes them at least one.
Increasing $K_0$ to include the boundary bounds and adjusting one
constant for small rows, positivity gives by induction
$$
 C^{-1} N^{-K_0}Y_{ij}\le X_{ij}\le C N^{K_0}Y_{ij}.
$$
This proves (7). For $i\le n/(K\log n)$, $n=i+j$, the exponentially
small error in (6) gives $NE(q)=O(1)$ for sufficiently large $K$.
Thus (8) gives (4), with $i$ as the smaller index.

## Smoothing the error by log-concavity

The key improvement over (4) is a bound for one difference. With
$K_1$ sufficiently large, uniformly for $n\ge K_1 j\log j$ as
$j\to\infty$,
$$
 L_{n,j}-L_{n,j-1}=-2C_m+O_m(\log j/\sqrt j). \tag{10}
$$
First take the shorter row $M=\lceil K_2 j\log j\rceil$ with
$K_2>4K$ sufficiently large. On $|k-j|\le 2\sqrt j$ the quantities
$D_k=L_{M,k}+2C_m k$ are $O(\log j)$ by (4). Since
$\log a_{M,k}$ is concave by (2),
$$
 D_{k+1}-2D_k+D_{k-1}
 \le -M\log(1-m^2/h_k^2)=O(\log j/j).
$$
Thus the slope $D_j-D_{j-1}$ is bounded above by the average of
the preceding $\lfloor\sqrt j\rfloor$ slopes plus $O(\log j/\sqrt j)$,
and below by the average of the following slopes minus the same
error. The averages telescope and are $O(\log j/\sqrt j)$.

To pass to any later row, sum (3) for $k=j,j-1$. Since
$\log b_k\ge1/(k+\eta)$, the sum from $M+1$ to infinity is
$O(j^{-2})$ for $K_2$ large enough, by summing a geometric series
with a linear weight. This proves (10).

## Counting the zeros

Take $0<c<1/(\sqrt2\,\pi)$ and for $0\le j\le J$ set
$$
 \rho_j=\exp(2C_m-n/(j+\eta)),\qquad
 d_j=n/(j+\eta)^2,\qquad
 W_{j,\ell}=\frac{a_{n,j+\ell}}{a_{n,j}}\rho_j^\ell
$$
with missing coefficients set to zero. On $|x|=\rho_j$ write
$x=\rho_j e^{i\theta}$. We will show that
$$
 \Re\frac{P_n(x)}{a_{n,j}x^j}
 =\Re\sum_\ell W_{j,\ell} e^{i\ell\theta}> n^{-1/4}. \tag{11}
$$
In particular the winding number of $P_n$ on this circle is $j$.

For $0\le k=j+\ell\le n/(K\log n)$, (4) gives
$$
 \log W_{j,\ell}=n\left[\log(1+v)-v\right]+O(\log n),
 \qquad v=\ell/(j+\eta). \tag{12}
$$
There is an absolute $b>0$ such that
$\log(1+v)-v\le-b\min(v^2,|v|)$ on $v>-1$.
For larger $k$, (7) and (8) with symmetry give
$\log a_{n,k}\le n\log h_k+O(n)$, so (12) holds with
$O(n)$ in place of $O(\log n)$. Here $v\to+\infty$ uniformly
and this larger error is harmless. It follows that the sum of
the terms with $|\ell|>(\log n)^2$ is smaller than every inverse
power of $n$, since $d_j\gg1/\log n$. If $j\le\sqrt n/\log n$,
the same holds for the sum of all terms except $\ell=0$.
This proves (11) in the latter range.

For the remaining $j$, let $|\ell|\le(\log n)^2$. Sum (10)
between $j$ and $j+\ell$ and use Taylor's formula in (12).
The result is
$$
 \log W_{j,\ell}
 =-\tfrac12 d_j\ell^2+
 O\left(\frac{n|\ell|^3}{j^3}+\frac{|\ell|\log j}{\sqrt j}\right).
$$
The error is $O(n^{-1/4}(\log n)^4)$ uniformly. The full
trigonometric sum therefore differs from
$$
 \sum_{\ell\in\mathbb Z} e^{-d_j\ell^2/2+i\ell\theta}
 =\sqrt{\frac{2\pi}{d_j}}
 \sum_{s\in\mathbb Z}\exp\left(-\frac{(\theta-2\pi s)^2}{2d_j}\right)
$$
by $O(n^{-1/4}(\log n)^6)$, including the Gaussian tails.
The equality follows by computing the Fourier coefficients on the
right. Keeping the nearest term gives a lower bound
$\sqrt{2\pi/d_j}\,\exp(-\pi^2/(2d_j))$.
Since $d_j\le(\log n)^2$ and $1/d_j\le(c^2+o(1))\log n$,
this is at least $n^{-\pi^2c^2/2-o(1)}$. Our choice of $c$
makes this dominate the error and proves (11).

Each annulus $\rho_{j-1}<|x|<\rho_j$, $1\le j\le J$,
contains exactly one zero counted with multiplicity. Conjugation
and positivity of the coefficients make it simple and negative.
The innermost disk contains no zero.

## Comparing consecutive rows

The original recurrence and $R(i,k)\ge h_k$ give the coefficientwise
bounds
$$
 0\le D(x)=P_{n+1}(x)-P_n(x)-mxP_n'(x)\le h_n xP_n(x).
$$
For the lower bound compare coefficients through degree $n$ and
use the positive leading coefficient in degree $n+1$. For the
upper bound drop the negative lag.

On the same circles, $\sum_\ell (1+|\ell|)W_{j,\ell}=O((\log n)^4)$
by the preceding estimates. Thus
$$
 \left|\frac{D(x)}{P_n(x)}\right|
 \le h_n\rho_J\,O(n^{1/4}(\log n)^4)
$$
is smaller than every inverse power of $n$. Also
$$
 \frac{P_{n+1}(x)}{a_{n,j}x^j}
 =h_j\frac{P_n(x)}{a_{n,j}x^j}
   +m\sum_\ell \ell W_{j,\ell}e^{i\ell\theta}
   +\frac{D(x)}{a_{n,j}x^j}.
$$
The real part remains positive. Indeed the middle sum is negligible
for $j\le\sqrt n/\log n$, and otherwise $h_j n^{-1/4}$ dominates
its polylogarithmic bound. The last term is negligible by the same
estimate on $D$. Hence $P_{n+1}$ also has exactly one simple
negative zero in each of these annuli.

Finally, integrate $D(x)/(xP_n(x))$ around the oriented boundary
of the $j$-th annulus and divide by $2\pi i$. The result is
$D(\zeta)/(\zeta P_n'(\zeta))$, where $\zeta=-\xi_{n,j}$.
Its absolute value is bounded by twice the maximum of
$|D/P_n|$ on the two circles. Thus
$$
 P_{n+1}(\zeta)/(\zeta P_n'(\zeta))=m+o(1)
$$
uniformly. At the inner endpoint $-\rho_{j-1}$ the sign of
$P_{n+1}$ is $(-1)^{j-1}$ by the count. At $\zeta$ its sign is
$(-1)^j$, since $P_n'(\zeta)$ has sign $(-1)^{j-1}$. This puts
the new zero closer to zero in the same annulus, as asserted.

## Locations and displacements of the zeros

Uniformly for $1\le j\le J$,
$$
 \log\frac{a_{n,j}\xi_{n,j}}{a_{n,j-1}}=o(1),\qquad
 \log\frac{\xi_{n,j}}{\xi_{n+1,j}}=\log b_j+o(1/j).
$$
In particular, for $j\to\infty$ in this range, (10) gives
$\xi_{n,j}\sim e^{2C_m} b_j^{-n}$.

Write $\langle\cdot\rangle$ for the mean over $\theta$ with
$x=\rho_j e^{i\theta}$. By Jensen's formula,
$$
 \left\langle \log\left|\frac{P_n(x)}{a_{n,j}x^j}\right|\right\rangle
 =-\log\left(a_{n,j}\prod_{\ell=1}^j \xi_{n,\ell}\right).
$$
For any $\pi^2 c^2/2<\alpha<1/4$, the proof of (11) gives the
stronger lower bound $n^{-\alpha}$. Both the normalized polynomial
and its Gaussian approximation have real part at least this large.
Their logarithms therefore differ by $o(1)$ uniformly, including
the range $j\le\sqrt n/\log n$ where both sums are $1+o(1)$.
Consecutive Gaussian sums differ by $O(n^{-1/2}(\log n)^9)$
when $j>\sqrt n/\log n$, since $|d_j-d_{j-1}|=O(n^{-1/2}(\log n)^3)$
and the sums can be truncated at $|\ell|\le(\log n)^2$.
Hence consecutive means differ by $o(1)$, proving the first assertion.

On the same circle write
$$
 \frac{P_{n+1}(x)}{h_j P_n(x)}=1+H(x)+\frac{D(x)}{h_j P_n(x)},\qquad
 H(x)=\frac{m}{h_j}\left(\frac{xP_n'(x)}{P_n(x)}-j\right).
$$
The mean of $H$ is zero by the winding count. For
$j>\sqrt n/\log n$ we have $|H|=O(j^{-1}n^\alpha(\log n)^4)$,
so $|H|^2=o(1/j)$. In the remaining range $H$ is smaller than every
inverse power of $n$. Expanding the logarithm and using Jensen again,
$$
 \sum_{\ell=1}^j\log\frac{\xi_{n,\ell}}{\xi_{n+1,\ell}}-\log h_j
 =\left\langle\log\left|\frac{P_{n+1}(x)}{h_j P_n(x)}\right|\right\rangle
 =o(1/j).
$$
Subtract consecutive identities to obtain the displacement estimate.

## Toeplitz minors near the ends

For every fixed integer $s\ge3$, let
$$
 J_n=o\!\left((n^{s-1}/\log n)^{2/(4s-5)}\right).
$$
For all sufficiently large $n$, every minor of order at most $s$
of $[a_{n,j-i}]_{0\le i,j\le J_n}$ is nonnegative, where we put
$a_{n,k}=0$ for $k<0$. In particular the order-three assertion
reaches $o(n^{4/7}/(\log n)^{2/7})$ columns. By symmetry the same
holds with the coefficients reversed. No positivity claim is made here
for the truncation viewed as a polynomial of degree $J_n$.

First consider a solid minor of order $d\le s$ with center coefficient
$a_{n,k}>0$. If $k$ is fixed, its normalized determinant tends to one.
Indeed, for each fixed $j$, the coefficient is asymptotic to a positive
constant times $h_j^n$, so every nonidentity permutation contributes
$o(a_{n,k}^d)$ by strict concavity of $\log h_j$.

Suppose along a subsequence $k\to\infty$ and put
$\beta=n/(k+1/m)^2$. When $\beta$ is bounded, divide the matrix by
$a_{n,k}$ and scale rows and columns to remove the exponential of
$(v-u)(n/(k+1/m)-2C_m)$ from entry $(u,v)$, $0\le u,v<d$.
The coefficient slope estimate and Taylor's formula give the matrix
$$
 G+O_d(\log(k)/\sqrt{k}+\beta/k),\qquad
 G_{u,v}=\exp(-\beta(v-u)^2/2).
$$
The matrix $G$ has positive determinant. Its inverse has norm
$O_d(\beta^{1-d})$ for bounded $\beta>0$, with constants also depending
on the upper bound. Indeed, diagonal scaling gives the Vandermonde
matrix on $e^{\beta u}$, whose inverse consists of Lagrange coefficients.
The nodes are bounded and at least $\beta$ apart.
Our range for $k$ makes the entrywise error $o(\beta^{d-1})$.
Thus the straight path from $G$ to the normalized minor stays invertible
and the determinant remains positive.

If $\beta\to\infty$, the same calculation in the logarithms gives
$-\beta(v-u)^2/2+O_d(\log(k)/\sqrt{k}+\beta/k)$, so after scaling
the minor tends to the identity. Subsequence extraction proves strict
positivity of all these solid minors simultaneously.

Replace negative-index entries $a_{n,k}$ by $\varepsilon^{k^2}$.
Solid minors with center $k<0$ have a unique lowest-order term,
the diagonal, by convexity of $x\mapsto\min(x,0)^2$ and strict
convexity at the negative mean $k$. Hence for small enough
$\varepsilon>0$ all solid minors of order at most $s$ are positive.
The solid-minor criterion then gives strict positivity of all minors
of these orders. Letting $\varepsilon\to0$ proves the assertion.

For completeness the criterion follows by induction on the order $d$.
Assume all lower-order minors positive. At order $d$ first keep the rows
consecutive and induct on the span of the columns. For a skipped column
$b$ between the extremes $a,c$, let $S$ be the interior chosen columns.
Write $D_{ij}$ for the determinant using columns $S\cup\{i,j\}$,
and $E_i$ for the determinant omitting the last row and using
$S\cup\{i\}$, always in increasing order. The three-term minor identity
$$
 D_{ac} E_b=D_{ab} E_c+D_{bc} E_a
$$
reduces the span, giving the desired sign. Indeed, this is the ordinary
two-dimensional determinant identity in the quotient by the span of
the columns $S$, with the functional defined by the smaller determinant.
Sorting columns gives the same sign factor in all three terms. Then
repeat on the transpose to allow arbitrary rows.
