# A Turán inequality in all sufficiently large degrees

For the [Eulerian rows with negative lag](negative-euler-lag.md) put
$$
 \mathcal T_n(x)=P_n(x)^2-P_{n-1}(x)P_{n+1}(x).
$$

**Theorem.** For each fixed $m=2$ or real $m\ge3$ there exists
$n_0(m)$ such that
$$
 \mathcal T_n(x)>0\qquad(n\ge n_0(m),\ x<0).
$$
The threshold is independent of $x$. This gives the inequality on
the entire negative axis for all sufficiently large degrees of
A157153 through A157156. The proof gives no explicit $n_0(m)$.
The [finite proof](negative-euler-turan.md) covers $n<100$ on the
whole parameter ray $m\ge2$.

We use the analytic estimates for
[eventual interlacing](negative-euler-eventual.md), without assuming
that all the zeros are real. Interlacing alone would give the
inequality at the zeros of $P_n$. To get the sign between them we
use two sums of squares. Near zero we remove one real linear factor.
In the middle we estimate a second difference in the row number.

Write $n=N+1$ and $x=-s$. Since
$\mathcal T_n(-s)=s^{2n}\mathcal T_n(-1/s)$, it suffices to take
$0<s\le1$.

## Removing one zero

Here is a local form of the Laguerre inequality. It allows all the
zeros beyond a given disk to be unknown.

**Lemma.** Let $A$ have degree $N$, nonnegative coefficients and
$A(0)>0$. Suppose
$$
 0=\rho_0<\rho_1<\cdots<\rho_J<\rho_{J+1}=r<R,
 \qquad 16N r\le R .
$$
Suppose all zeros of $A$ in the open disk of radius $R$ are
negative real. In the closed disk of radius $r$ require exactly
$J+1$ zeros, all simple, say $-\xi_i$ with
$\rho_{i-1}<\xi_i<\rho_i$ for $1\le i\le J+1$. Assume
$$
 |A(-\rho_j)|\ge\eta A(\rho_j)\qquad(0\le j\le J)
$$
with $\eta>0$. With $\theta=x\partial_x$ we have
$$
 \left((\theta A)^2-A\theta^2 A\right)(-s)
 \ \ge\ \frac{\eta^2 s}{8r}A(s)^2\qquad(0<s\le\rho_J).       \tag{1}
$$

**Proof.** Fix $\rho_{i-1}\le s\le\rho_i$, $1\le i\le J$.
A zero $-\lambda$ contributes $s\lambda/(\lambda-s)^2$ to
$-(s\partial_s)^2\log|A(-s)|$, taking real parts and counting
multiplicity. Each zero with $|\lambda|\ge R$ contributes at worst
$-2s/R$. The zero $-\xi_{J+1}$ alone contributes at least $s/r$.
All the other real zeros in the disk contribute nonnegatively.

Put $B(x)=A(x)/(1+x/\xi_i)$. Thus on this interval
$$
 -(s\partial_s)^2\log|B(-s)|\ge s/(2r).
$$
Also $B(s)>0$ for $s\ge0$. Every real zero $-\lambda$ inside
the disk other than the removed one contributes
$s\lambda/(\lambda+s)^2\ge0$ to $(s\partial_s)^2\log B(s)$.
The other zeros together contribute at worst $-2Ns/R$.
Hence $\log(|B(-s)|/B(s))$ is concave in $\log s$. Its endpoint
values are at least $\log\eta$, since
$|1-s/\xi_i|\le1+s/\xi_i$. For the endpoint zero take the limit
as $\log s\to-\infty$. We obtain $|B(-s)|\ge\eta B(s)$ throughout.

Restoring the removed factor now gives, first away from the zero
and then by continuity,
$$
 \frac{((\theta A)^2-A\theta^2 A)(-s)}{s A(s)^2}
 \ge\eta^2\left(
 \frac{\xi_i}{(s+\xi_i)^2}
 +\frac1{2r}\frac{(s-\xi_i)^2}{(s+\xi_i)^2}\right)
 \ge\frac{\eta^2}{8r}.
$$
For the last step use $s\le r$ and
$4s\xi_i+(s-\xi_i)^2=(s+\xi_i)^2$. This proves (1).

## Applying the lemma

Let $m\ge2$, $A=P_N$ and $H=1+m\theta$. Write
$$
 P_n=HA+D,\qquad P_{n+1}=H P_n+E .
$$
The [column bounds](negative-euler-edge.md#comparing-consecutive-rows)
give $0\le D\le mn x A$, $0\le E\le2mn x P_n$ coefficientwise.
For $s\le1$, we have $|HA(-s)|\le mn A(s)$,
$|HD(-s)|\le 2m^2 n^2 s A(s)$ and $P_n(s)\le2mn A(s)$.
Consequently
$$
 \begin{aligned}
 \mathcal T_n&=m^2\left((\theta A)^2-A\theta^2 A\right)
                    +2D(HA)+D^2-A(HD+E),\\
 |2D(HA)+D^2-A(HD+E)|_{x=-s}&\le9m^2 n^2s A(s)^2 .
 \end{aligned}
$$
Under the hypotheses of the lemma this proves
$$
 r\le\frac{\eta^2}{128n^2}
 \quad\Longrightarrow\quad
 \mathcal T_n(-s)\ge\frac{m^2\eta^2 s}{32r}A(s)^2>0
 \qquad (0<s\le\rho_J).                                      \tag{2}
$$

**An explicit range.** For $N\ge900$ and all $m\ge2$ put
$$
 K=\lfloor2\sqrt N/3\rfloor,\quad
 J=K-1-\lceil\log(16N)/\log(4.1)\rceil,\quad
 \rho_j=(S_{N,j} S_{N,j+1})^{-1/2}.
$$
Here $S_{N,j}=a_{N,j}/a_{N,j-1}$ with $a_{N,j}=[x^j]A$,
and we take $\rho_0=0$.
Then (2) holds with $r=\rho_{J+1}$ and $\eta=1/250$.
In fact the [explicit circle estimates](negative-euler-effective-edge.md#separation-and-interlacing)
give the roots and the endpoint bounds. Consecutive positive
radii grow by factors greater than $4.1$, so $R=\rho_K\ge16Nr$.
Also $r\le1/S_{N,K}\le\exp(2-1.5\sqrt N)$ by the
[lattice inequalities](negative-euler-edge.md#ratios-on-the-coefficient-lattice).
This is below $1/(128\cdot250^2(N+1)^2)$ at $N=900$ and the
inequality persists by logarithmic differentiation.

**Overlap with the middle.** For any fixed $0<c<c'<1/\pi$ we can
instead take
$$
 J=\lfloor c\sqrt{N\log N}\rfloor,\quad
 K=\lfloor c'\sqrt{N\log N}\rfloor,\quad
 \eta=1/N,\qquad r=\rho_{J+1},\quad R=\rho_K
$$
for all sufficiently large $N$, uniformly for $m\ge2$.
The [separating circles](negative-euler-curvature.md#separating-circles)
supply the hypotheses about roots and endpoint values.
Over $J\le j\le K$ we have
$\log(S_{N,j}/S_{N,j+1})\gg1/\log N$ there, so
$\log(R/r)\gg\sqrt{N/\log N}$. Also $r\le1/S_{N,J+2}$ is smaller
than every inverse power of $N$. Finally
$$
 \log(1/\rho_J)=O(N/J)=O(\sqrt{N/\log N}).
$$
Indeed, telescope the [upper bound](negative-euler-curvature.md#changing-a-single-letter)
$\log(S_{N,j}/S_{N,j+1})=O(N/j^2)$ up to the middle, where
$S_{N,(N+1)/2}=1$ for odd $N$ and the two middle ratios are
reciprocals for even $N$.

## A second difference in the middle

Fix $m=2$ or real $m\ge3$. Write $s=e^{-2u}$, $t=u+i\pi/2$, and
use the [uniform estimate](negative-euler-uniform.md#a-difference-of-consecutive-coefficients)
with its variables $x,s$ there equal to $u,-s$ here. In this
section $A(t)$ denotes the analytic amplitude in that estimate.
Put
$$
 \begin{aligned}
 \beta&=e^t/R(t),\qquad \lambda=1/\beta=a-id,\qquad d>0,\\
 M&=2C N^{\alpha-1}|A(t)|\,|\beta|^{-N},\qquad
 \varphi=N\arg\beta-\arg A(t),\\
 b_j&=P_{N+j}(-s)/(N+j)! \qquad (j=0,1,2).
 \end{aligned}
$$
For each fixed $L>0$, uniformly on $0\le u\le L\sqrt{N/\log N}$,
we claim
$$
 \frac{\mathcal T_{N+1}(-s)}{((N+1)!\,dM)^2}=1+o(1).          \tag{3}
$$

The [two estimates for the phase](negative-euler-eventual.md#the-estimates-used-in-the-count)
give
$$
 b_0/M=\cos\varphi+o(1),\qquad
 (b_1-a b_0)/(dM)=-\sin\varphi+o(1).
$$
We also need
$$
 e=b_2-2a b_1+|\lambda|^2 b_0=o(d^2M).                        \tag{4}
$$
For bounded $u$ this follows by combining the three leading terms,
since $\lambda,\bar\lambda$ solve the characteristic quadratic
and $d$ is bounded below. For $u\to\infty$ we give the details
because separate relative errors $o(1)$ on the amplitude scale
would be insufficient.

In the notation of the [contour estimate](negative-euler-uniform.md#a-contour-estimate-with-varying-radius),
$B=2(u+C_m)/m$, $\beta=B+i\pi/m+O(ue^{-2u})$ and $d\asymp B^{-2}$.
In the Cauchy integral for the remainder at index $N$, insert the
factor
$$
 (1/b-\lambda)(1/b-\bar\lambda).
$$
This takes exactly the second difference (4) of the remainder
coefficients. In the fixed bands including all indentations
both factors are $O(B^{-2})$, so those bounds become $o(d^2 M)$.
On the outer arc and vertical portions the product is $O(B^{-2})$.
After dividing by $d^2$ this costs $O(B^2)$. The relative estimate
on the vertical portions is now
$$
 O\left(B^3(N/B^2)^{-\alpha}\exp(-c_1 Y^2 N/B^2)\right)=o(1)
$$
by choosing the fixed height $Y$ sufficiently large, since
$N/B^2\gg\log N$. The short horizontal segments at height $\pm Y$
satisfy the same conclusion by the Gaussian bound there. The outer
arc still has exponential decay.

For the two subtracted singular terms, the coefficient at index $N$
is $O(M)$ and the ratios at the next two steps are
$\lambda(1+(\alpha-1)/(N+j))$ for $j=1,2$, or their conjugates.
Thus their contributions to (4) are $O(M|\lambda|^2/N)=o(d^2M)$
since $B^2/N=O(1/\log N)$. This proves (4).

Finally the exact identity
$$
 \frac{\mathcal T_{N+1}(-s)}{((N+1)!)^2}
 =(b_1-a b_0)^2+d^2b_0^2-b_0 e-\frac{b_0 b_2}{N+1}
$$
includes the correction from the factorials. We have
$b_2=O(|\lambda|^2 M)$ by (4) and the phase estimates.
Both error terms are $o(d^2M^2)$, whereas the two squares
sum to $d^2 M^2(1+o(1))$. This proves (3). Taking $L$ large enough
to reach $\rho_J$ in (2) proves the theorem.
