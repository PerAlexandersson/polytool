# Hurwitz minors with separated rows and columns

Consider the matrix with coefficient rows
$$
 P_{n-1},P_n,xP_{n-1},xP_n,\ldots
$$
for the [negative-lag Eulerian polynomials](negative-euler-lag.md).
Number the rows and columns starting at zero. Write $f\preceq g$
when $g-f$ has nonnegative coefficients in $m-1$.

**Theorem.** Select $k\ge2$ rows and $k$ columns. Let $p$ be the
smallest gap between selected row numbers and $g$ the smallest gap
between selected column numbers. Write $\epsilon_p=0$ for even $p$
and $\epsilon_p=1$ for odd $p$. Put
$$
 \Lambda_k=4\cos^2\!\left(\frac{\pi}{k+1}\right).
$$
The minor is nonnegative coefficientwise if $g\ge n$ or
$$
 \frac{g\big(p+\sqrt{p^2-\epsilon_p}\big)}{n+2-g}
 \ge \log\Lambda_k . \tag{1}
$$
In either case the minor is strictly positive for every real
$m\ge1$ whenever the diagonal is supported.

For example, for the Toeplitz matrix of $P_n$ alone, a smallest
shift gap $a$ means $p=2a$. It suffices in every order to have
$ag\ge(n+2-g)\log(4)/4$. The selected columns may run across
the entire support.

## An alternating expansion

The sharp constant $\Lambda_k$ for positive real matrices is due to
[Katkova and Vishnyakova](https://doi.org/10.1016/j.laa.2006.01.009).
Their condition compares the two products in each adjacent
two-by-two square. With positive scalar entries one can multiply
these comparisons and cancel factors to obtain (2) below.
For coefficientwise inequalities we impose the comparisons directly,
allow zero entries and use an expansion that avoids cancellation of
polynomial factors.

Let $M$ be a $k\times k$
matrix of polynomials with $M_{ij}\succeq0$, indexed from one.
Suppose $0<q<1/\Lambda_k$ and for all $i<j$, $c<d$,
$$
 M_{id} M_{jc}\preceq q^{j-i} M_{ic} M_{jd}. \tag{2}
$$
Then every square submatrix $H$ of size $l$ satisfies
$$
 c_l H_{11}\det H'\preceq\det H\preceq H_{11}\det H',
 \qquad
 c_1=1,\quad c_l=1-q/c_{l-1}, \tag{3}
$$
where $H'$ omits the first row and column of $H$ and the empty
determinant is one.

Indeed $c_1,\ldots,c_k>0$ and $c_1,\ldots,c_{k-1}>q$.
For $q\le1/4$ this follows from $c_l\ge1/2$. Otherwise write
$q=1/(4\cos^2\theta)$ with $0<\theta<\pi/(k+1)$, so
$$
 c_l=\sqrt q\,\frac{\sin((l+1)\theta)}{\sin(l\theta)} .
$$
Positivity and the recurrence give the bounds.

Condition (2) passes to submatrices after renumbering.
Induct on $l$. The case $l=1$ is immediate. Write
$$
 \det H=W_1-W_2+W_3-\cdots,\qquad
 W_j=H_{1j}\det H^{(j)}
$$
where $H^{(j)}$ omits row one and column $j$.
By induction $W_j\succeq0$. For $1\le j<l$, apply (3)
successively to the first $j$ rows of each of $H^{(j)}$ and
$H^{(j+1)}$. Both expansions leave the same trailing submatrix
on indices $j+2,\ldots,l$. Both sorted products have the common
factor $\prod_{i=2}^{j}H_{i,i-1}$. The remaining two factors,
including the first row, are $H_{1j}H_{j+1,j+1}$ and
$H_{1,j+1}H_{j+1,j}$. Thus by (2),
$$
 W_{j+1}\preceq
 \frac{q^j}{c_{l-1}c_{l-2}\cdots c_{l-j}} W_j
 \preceq W_j .
$$
The alternating sum lies between $W_1-W_2$ and $W_1$. For $j=1$
the sharper bound $W_2\preceq(q/c_{l-1})W_1$ proves (3).

In particular the determinant is bounded below by
$(\prod_{l=1}^k c_l)\prod_i M_{ii}$. At $q=1/\Lambda_k$
coefficientwise nonnegativity still holds. In the proof $c_k=0$
and $c_{k-1}=q$, with all denominators still positive.
The constant is sharp for (2). The tridiagonal matrix with diagonal
one and both off-diagonals $\sqrt q$ satisfies (2) and has
eigenvalues $1+2\sqrt q\cos(j\pi/(k+1))$ for $1\le j\le k$,
as seen using the sine vectors. Its determinant is negative for
$q$ just above the threshold.

## Applying the criterion

Take two rows $x^{b_A}P_{n_A},x^{b_B}P_{n_B}$ in positions
$u<v$ within the selection. Let $c<c+d$ be two selected columns.
When the inverted product is supported, put
$$
 r=b_B-b_A,\qquad s=n_B-n_A+r,\qquad
 I=c-b_B+1,\qquad J=n_A-c-d+b_A+1.
$$
Both $r,s$ are nonnegative, $|r-s|\le1$ and $I,J$ are positive.
The gap in original row numbers is
$h=r+s\ge(v-u)p$. We must have $d<n$ since the overlap of two
distinct row supports contains at most $n$ columns. In particular
if $g\ge n$ all inverted products vanish and the determinant is the
diagonal product.

By [switching](negative-euler-switch.md), the sorted product
dominates the inverted product times
$$
 \left(\left(1+\frac rI\right)
       \left(1+\frac sJ\right)\right)^d . \tag{4}
$$
This gives a direct test even when the gaps vary. It suffices that
(4) be at least $\Lambda_k^{v-u}$ for every such choice of rows and
columns. Strict inequalities yield strict positivity for a supported
diagonal by (3), taking a common $q<1/\Lambda_k$ over the finite
set of comparisons.

For a uniform bound, use $\log(1+t)\ge t/(1+t/2)$ for $t\ge0$
and Cauchy–Schwarz. The logarithmic inequality is strict for $t>0$
and $r+s>0$, so the logarithm of (4) strictly exceeds
$$
 \begin{aligned}
 d\left(\frac{r}{I+r/2}+\frac{s}{J+s/2}\right)
 &\ge d\,\frac{(\sqrt r+\sqrt s)^2}{I+J+(r+s)/2}\\
 &= d\,\frac{h+\sqrt{h^2-\epsilon_h}}{(n_A+n_B)/2+2-d}.
 \end{aligned}
$$
The numerator function $f(h)=h+\sqrt{h^2-\epsilon_h}$ is increasing
on the positive integers and $f(lp)\ge l f(p)$ for each integer
$l\ge1$. The latter follows from $\epsilon_{lp}\le l^2\epsilon_p$.
Consequently the last expression is at least
$(v-u)g f(p)/(n+2-g)$, proving the theorem.

## Arithmetic subsequences

**Corollary.** For $0\le r<g$ and $0\le r\le n$, consider
$$
 V(z)=\sum_{j\ge0}a_{n,r+gj} z^j .
$$
If $4g^2\ge(n+2-g)\log 4$, the Toeplitz matrix of $V$ is
coefficientwise totally nonnegative in $m-1$. For every real $m\ge1$
all the zeros of $V$ are simple and negative.

Indeed, take the rows of $P_n$ shifted by $0,g,2g,\ldots$ and
the columns $r,r+g,r+2g,\ldots$. Apply the theorem with
$p=2g$ as a lower bound for the row gaps.

For the root assertion let $b_j=[z^j]V$ and $D=\deg V$.
The conclusion is immediate if $D\le1$. Otherwise the same
two-row comparison (4) gives
$b_j^2>4b_{j-1}b_{j+1}$ for $1\le j<D$.
Put $t_j=\sqrt{b_{j-1}/b_{j+1}}$. The two terms adjacent to
$b_j t_j^j$ in $V(t_j)$ are each strictly smaller than half that
term. The terms on both sides decrease outwards by log-concavity.
Thus $(-1)^j V(-t_j)>0$ by alternating sums. The $t_j$ increase
strictly, and the endpoint signs at zero and negative infinity
complete the $D$ sign changes.
