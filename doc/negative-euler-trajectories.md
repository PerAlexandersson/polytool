# A root criterion for the Turán inequalities

Write $P_r(x)=(1+x)^r\Gamma_r(x/(1+x)^2)$ for the
[negative-lag rows](negative-euler-lag.md) and
$p_r(z)=z^r\Gamma_r(-1/z^2)$. Recall that
$P_r(-s)=s^{r/2}p_r((1-s)/\sqrt{s})$ for $s>0$.
When the roots of $P_r$ are simple and negative, list their moduli
less than one as $\xi_{r,1}<\cdots<\xi_{r,\lfloor r/2\rfloor}$.
Then
$$
 u_{r,j}=\frac{(1-\xi_{r,j})^2}{\xi_{r,j}}
$$
are the squared positive roots of $p_r$, in decreasing order.

## An elementary criterion

Consider three successive rows $n-1,n,n+1$ with simple negative roots,
where $n\ge2$. Put $d=\lfloor n/2\rfloor$ and write
$$
 a_j=u_{n-1,j},\qquad b_j=u_{n,j},\qquad c_j=u_{n+1,j}.
$$
For even $n$ append $a_d=c_{d+1}=0$. Suppose for $1\le j\le d$
that
$$
 c_{j+1}\le a_j<b_j<c_j,\qquad
 2b_j\le a_j+c_j,\qquad b_j^2\ge a_jc_j.                 \tag{1}
$$
Thus each squared root, followed across three degrees at the
same rank from the outside, lies between the geometric and
arithmetic means of its two neighbors in degree.

**Proposition.** Conditions (1) imply
$P_n(x)^2>P_{n-1}(x)P_{n+1}(x)$ for every $x<0$.

Put $Y=z^2$. The factors of $p_n^2$ and $p_{n-1}p_{n+1}$ can be
paired as $(Y-b_j)^2$ and $(Y-a_j)(Y-c_j)$. For odd $n$ there is
one extra pair $Y$ and $Y-c_{d+1}$. Each difference
$$
 (Y-b_j)^2-(Y-a_j)(Y-c_j)
 =(a_j+c_j-2b_j)Y+b_j^2-a_jc_j
$$
is positive for $Y>0$, since the two coefficients cannot both vanish
when $a_j<c_j$. The intervals $(a_j,c_j)$ are disjoint, and in odd
degree they also avoid $(0,c_{d+1})$. Thus at most one factor of the
second product is negative. If it is negative the inequality follows
immediately. Otherwise the factorwise inequalities multiply. At
$Y=0$ the first product is positive and the second zero for even $n$,
while for odd $n$ the first is zero and the second negative.
The change of variables gives the assertion.

There is also a forward test which does not assume real-rootedness of
the successor. Given the first two strictly interlacing rows, put
$a_0=+\infty$ and interpret $b_d^2/a_d=+\infty$ when $a_d=0$.
It suffices to find a root of $Y^{\lfloor(n+1)/2\rfloor}\Gamma_{n+1}(-1/Y)$
in each interval
$$
 \left(2b_j-a_j,\ \min\{a_{j-1},b_j^2/a_j\}\right),
 \qquad 1\le j\le d,
$$
and for odd $n$ one more in $(0,a_d)$. These intervals are disjoint,
exhaust the degree by counting roots, and force (1). In particular
the successor strictly interlaces $P_n$. This is a sufficient test,
and the signs at its endpoints in general remain open.

## Convexity and log-concavity of the exterior roots

**Theorem.** There is an absolute $\delta>0$ such that, uniformly for
$m\ge2$ and all sufficiently large $n$, (1) holds strictly for
$1\le j\le\delta\sqrt{n/\log n}$. Here $u_{r,j}$ is defined using
only the exterior roots in these three rows. No hypothesis on their
other roots is needed.

Write $A_{r,j}=[x^j]P_r(x)$, $h_j=1+mj$, $\lambda_j=h_j/h_{j-1}$,
$B_j=\lambda_j/\lambda_{j+1}$ and $\eta=1/m$. Use
$$
 S_{r,j}=A_{r,j}/A_{r,j-1},\qquad
 D_{r,j}=S_{r,j+1}/S_{r,j},\qquad D_{r,0}=0.
$$
Write $N=n-1$ and $D_j=D_{N,j}$. We first establish the estimates
$$
 D_j=o(j^{-6}),\qquad
 \frac{n}{S_{N,j+1}}=o(j^{-6}),\qquad
 \frac{D_{j-1}}{D_j}\left(\frac{j+\eta}{j-1+\eta}\right)^4
 \le 1-\frac1{2j}\quad(j\ge2).                         \tag{2}
$$

For $j$ tending to infinity the uniform
[curvature estimate](negative-euler-curvature.md) gives
$\log D_j=-N\log B_j+O(\log j/j)$.
Now $\log B_j=-\log(1-(j+\eta)^{-2})\sim j^{-2}$
and $\log(B_{j-1}/B_j)\sim2j^{-3}$, uniformly in $\eta$.
Taking $\delta$ small makes $D_j\le j^{-12}$ and
$\log(D_{j-1}/D_j)\le-10\log j/j$ since
$N/j^2\ge (\log n)/(2\delta^2)$. This proves the first and third
estimates in this case. For all $j$ in range, the
[column bounds](negative-euler-finite.md#propagation-of-the-inequalities)
give $S_{N,j+1}\ge\lambda_{j+1}^{N-2j-1}$
with $\lambda_{j+1}\ge 1+1/(j+1)$, proving the second estimate.

For fixed $j$, start at $M=2j+2$. By the same column bounds the
increase of $\log(A_{r,k}/h_k^r)$ from $M$ onwards is between zero
and $M+1$ for $0\le k\le j+1$. Thus
$D_{N,k}\asymp_j D_{M,k}B_k^{-(N-M)}$ for $1\le k\le j$.
Here $D_{M,k}<1$ by strict log-concavity. For $j\ge2$, $D_{M,j}$
is also bounded below by a positive constant depending only on $j$.
Indeed all three coefficients $A_{M,j-1},A_{M,j},A_{M,j+1}$ have
degree $M-1$ in $m$ with positive leading coefficients. This follows
by starting with $E_2=xy$ and iterating the
[leading term recurrence](negative-euler-turan.md#the-leading-parameter-coefficient)
$E_{r+1}=xy(\partial_x+\partial_y)E_r$, which has positive coefficients
at every interior index. Hence $D_{M,j}$ is positive and continuous
for $m\ge2$ with positive limit at infinity. As $B_j$ and, for $j\ge2$,
$B_{j-1}/B_j$ are bounded away from one for fixed $j$, this proves (2)
in the remaining cases. The same estimates hold with $j$ replaced by
$j+1$ after shrinking $\delta$.

### A four-term estimate at a root

For $r=N,N+1,N+2$ the [column bounds](negative-euler-finite.md#propagation-of-the-inequalities)
give, for $1\le k\le j+1$,
$$
 A_{r,k}=A_{N,k}h_k^{r-N}(1+O(n/S_{N,j+1})).
$$
The zeroth coefficient is constant. In particular
$$
 D_{r,k}=D_k B_k^{-(r-N)}(1+O(n/S_{N,j+1}))\quad(1\le k\le j).
                                                               \tag{3}
$$
For $S_{r,j}$ itself the error is smaller, since only columns
$j-1,j$ occur. We have
$$
 S_{r,j}=S_{N,j}\lambda_j^{r-N}(1+O(n/S_{N,j})),\qquad
 \frac n{S_{N,j}}=D_j\frac n{S_{N,j+1}}.                      \tag{4}
$$
This extra factor $D_j$ matters for the second difference.

The [exterior root estimate](negative-euler-residues.md#separating-the-roots)
gives a simple root $-\xi_{r,j}$ with $1/2<y=\xi_{r,j}S_{r,j}<2$
in the indicated rank, since this range is eventually below
$\sqrt r/8$. Divide $P_r(-y/S_{r,j})$ by its term of degree $j-1$.
The terms of degrees $j-2$ through $j+1$ give
$$
 0=1-y-D_{r,j-1}/y+D_{r,j}y^2+O(D_j^2).
$$
Indeed, the two tails decrease outwards by ratios at most
$2D_{r,j-1}$ and $2D_{r,j}$ by log-concavity. Both are $O(D_j)$
by (2) and (3). Missing terms at the left are zero.
Consequently $y=1+O(D_j)$, and substituting this once back into the
equation gives
$$
 \log u_{r,j}
 =\log S_{r,j}+D_{r,j-1}-D_{r,j}
      +O(D_j^2+1/S_{N,j}).                                    \tag{5}
$$
Here $2\log(1-\xi_{r,j})=O(1/S_{N,j})$.

### Second differences

Take the second difference at $n$ in (5), using (3) and (4).
Since $(1-1/B_j)^2=(j+\eta)^{-4}$ exactly,
$$
 \log\frac{a_j c_j}{b_j^2}
 =\frac{D_{j-1}}{(j-1+\eta)^4}
  -\frac{D_j}{(j+\eta)^4}
  +O\left(D_j^2+D_j\frac n{S_{N,j+1}}\right).
$$
The first term is zero for $j=1$. By (2) the main terms are at
most $-D_j/(2j(j+\eta)^4)$, while the error is $o(D_j j^{-6})$.
This proves strict log-concavity.

For ordinary convexity, (4) and (5) give
$$
 \frac{a_j+c_j}{b_j}
  =(\lambda_j+\lambda_j^{-1})(1+o(j^{-6})).
$$
The relative margin above two is at least a constant times $j^{-2}$
because $\lambda_j\ge1+1/j$. This also gives $a_j<b_j<c_j$ by
using the two ratios separately. Finally
$c_{j+1}/a_j=(1+o(1))D_j\lambda_{j+1}^2=o(1)$ as
$\lambda_{j+1}\le2$. This proves all of (1) on the stated range.

## Finite checks

The full set of inequalities (1) holds for every $2\le n<100$
at $m=2,3,4,5$. It also holds for $2\le n<28$ at
$m=10,20,50,100,10^3,10^6,10^{12},10^{30}$.
All arithmetic and geometric mean comparisons were strict.
The only equalities in $c_{j+1}\le a_j$ came from padding.

Run the [integer checks](../scripts/check-negative-euler-trajectories.py)
from the repository root.

```sh
python3 scripts/check-negative-euler-trajectories.py 100
python3 scripts/check-negative-euler-trajectories.py 28 10 20 50 100 1000 1000000 1000000000000 1000000000000000000000000000000
```

Generate the gamma coefficients by the
[coefficient recurrence](negative-euler-homotopy.md#exact-calculation).
Put $U=2^{100}$ and let $g_j=[t^j]\Gamma_r(t)$, $e=\lfloor r/2\rfloor$.
Starting with an empty list in row one, isolate the roots in decreasing
order of
$$
 H_r(v)=\sum_{j=0}^e(-U)^j g_j v^{e-j}.
$$
For each row form the list consisting of $(g_1+1)U$, followed by
the lower endpoints from the preceding row in decreasing order,
followed by zero. Use the first $e$ adjacent pairs as brackets.
In bracket $j$ starting at one, check that the upper endpoint has
sign $(-1)^{j-1}$ and the lower endpoint the opposite sign.
These disjoint open brackets exhaust the degree. Bisect at integer
midpoints until width one, retaining an exact zero as the upper
endpoint if encountered. Divide by $U$ to enclose each $u_{r,j}$.
Check (1) with lower endpoints on the larger side and upper endpoints
on the smaller side of each comparison, taking the padding zeros
exactly. All endpoint sign checks and comparisons succeed in the
ranges stated.
