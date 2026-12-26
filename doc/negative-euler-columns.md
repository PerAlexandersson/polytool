# Hurwitz minors in the first columns

Let $P_n(x)=\sum_j a_{n,j}x^j$ be the
[Eulerian polynomials with a negative lag](negative-euler-lag.md)
and define $\Gamma_n$ by $P_n(x)=(1+x)^n\Gamma_n(x/(1+x)^2)$.
Write $f\preceq g$ if $g-f$ has nonnegative coefficients in $m-2$.

**Theorem.** For $k\ge1$ and $n\ge4k^2$, every minor in columns
$0,\ldots,k-1$ of the matrix with coefficient rows
$$
 \Gamma_{n-1},\ \Gamma_n,\ x\Gamma_{n-1},\ x\Gamma_n,\ldots
$$
is nonnegative coefficientwise in $m-2$. In fact, a minor is either
identically zero for support reasons or has strictly positive
coefficients in every degree up to its degree. This also holds with
$P$ in place of $\Gamma$.

In particular the leading Hurwitz minor of **any fixed order** has
this property for all sufficiently large $n$. The full
[determinant conjecture](negative-euler-homotopy.md) requires order $n$.

## Growth in the first columns

Let $h_b=1+mb$. For $1\le j<k$ and $N\ge 3j$ we claim
$$
 a_{N,j}\succeq \frac{e^{N/j}}{200} a_{N,j-1}. \tag{1}
$$
Use the [word weights](negative-euler-switch.md) with $yx$ pairs.
In a word containing $j-1$ copies of $x$ change the $L$-th $y$
to $x$ for any $j+1\le L\le 2j$.

The old ordinary weight at this site was $h_b$ for $b\le j-1$,
while the new one is $h_{L-1}\succeq h_b$. Bound any old pair
touching the site above by ordinary weights. A possible new pair
with the preceding $y$ costs at most a factor three for $b\ge1$,
since
$$
 3K(b,L-1)=3+3mb(1+(m-1)(L-1))\succeq h_b h_{L-1}.
$$
For $b=0$ the joint weight one already equals the product of the
two old ordinary weights. In each case the new local weight is at
least a third of the old one.

Every later $y$ gains a factor at least $(2j+1)/(2j-1)$, since
its factor $1+\alpha b$ has $\alpha\succeq m\succeq2$ and $b\le j-1$,
and its argument increases by one. Every later $x$ retains at least
$j/(j+1)$ of its weight, since its earlier opposite count is at least
$j+1$ before decreasing by one. For a pair update one argument at a
time, using the same affine bounds while holding the other argument
fixed. There are at least $N-3j$ later $y$ and at most $j$ later $x$.
Since $\log((2j+1)/(2j-1))\ge1/j$, the total gain is at least
$e^{N/j}/(3e^4)$. Each input has $j$ choices and each output has
at most $j$ preimages. This proves (1).

## Separation of the coefficients

For $k\le2$ the theorem follows directly from
$a_{N,1}=\sum_{i=0}^{N-1}(1+m)^i$ and
$[x]\Gamma_N=a_{N,1}-N$. Indeed the first-column entries are zero
or one, and the difference of the two gamma coefficients of $x$ is
$m a_{n-1,1}$. Assume $k\ge3$. Put
$$
 t=k-1,\qquad L=3t^2-3t+1,\qquad M=n-1-L,\qquad
 A_j=a_{n-1,j},\qquad \sigma_N=200(n+1)e^{-N/t}.
$$
For $M\le N<n$ and $0\le j<k$ we have
$$
 h_j a_{N,j}\preceq a_{N+1,j}
 \preceq h_j a_{N,j}+h_{N+1-j}a_{N,j-1}
 \preceq (1+\sigma_N) h_j a_{N,j}.
$$
Append a $y$ for the lower bound. For the upper bound use the
recurrence, (1) and $h_{N+1-j}\preceq(n+1)h_j$ when $j\ge1$.
Take $a_{N,-1}=0$.

We use the estimates
$$
 \sum_{N\ge M}\sigma_N\le k\sigma_M<1/25,\qquad
 2\sigma_{n-1}<1/(200k^2).
$$
Indeed $1/(1-e^{-1/t})\le t+1$. The upper estimates are largest
at $n=4k^2$, where $k\sigma_M\le1000k^3 e^{-t-11-2/t}$
and $2k^2\sigma_{n-1}\le2000k^4 e^{-4t-8-3/t}$.
The right sides decrease for $t\ge3$, so it suffices to substitute $t=2,3$.

Iteration gives
$h_j^L a_{M,j}\preceq A_j\preceq e^{1/25}h_j^L a_{M,j}$.
For $0\le p<q-1<k-1$ this yields
$$
 A_p A_q\preceq 18^{-(q-p-1)} A_{p+1}A_{q-1}. \tag{2}
$$
Indeed $a_{M,p}a_{M,q}\preceq a_{M,p+1}a_{M,q-1}$ by
[coefficientwise log-concavity](negative-euler-switch.md), and
$$
 h_{p+1}h_{q-1}-h_p h_q=(q-p-1)m^2
 \succeq\frac{q-p-1}{(t-1/2)^2}h_{p+1}h_{q-1}
$$
since $h_{t-1}\preceq (t-1/2)m$. Use $L\ge3(t-1/2)^2$ and
$e^{2/25-3}<1/18$.

## A block expansion

Group selected rows by equal shift. Here is a lemma for any such
matrix with ordered row blocks of size one or two. Suppose the
determinants of individual blocks on any matching number of columns
are coefficientwise nonnegative. Assume the following exchange bound.
Take two blocks at distance $d$ in the list of blocks and assign
disjoint column sets to them, each in increasing order. Exchange
a column of the earlier block with a larger column of the later
block, preserving order inside both. The new product of block
determinants must be at most $4^{-d}$ times the old one in the
coefficientwise order.

**Lemma.** Under these assumptions the determinant lies between
$2^{-B}$ and one times the product of the $B$ block determinants
on the sorted assignment.

In fact, it lies between $1/2$ and one times the first sorted block
determinant multiplied by the determinant of the remaining matrix.
Induct on $B$, starting with a single block. Expand by the first
block, writing $W_J$ for its determinant on the set $J$ of column
positions times the complementary determinant. The $W_J$ are
nonnegative by induction.

Moving any one index in $J$ one position to the right into a vacant
position gives $W_{J'}\preceq W_J/2$. Indeed, in the two sorted
complements only one position differs, say in the $d$-th remaining
block. Apply the induction bounds successively through those first
$d$ blocks of each complement. The trailing determinants are identical,
so the cost is at most $2^d$ times the exchange factor $4^{-d}$.

For a singleton first block the alternating Laplace expansion is
therefore between $W_1/2$ and $W_1$. For a pair, the expansion is
$\sum_i\sum_{j>i}(-1)^{j-i-1}W_{ij}$. Each inner sum is between
$W_{i,i+1}/2$ and $W_{i,i+1}-W_{i,i+2}/2$, with missing terms
zero. Since $W_{i+1,i+2}\preceq W_{i,i+2}/2$, summing gives the
bounds $W_{12}/2$ and $W_{12}$. This proves the lemma.

## Checking the exchange bound

Put $F_j=[x^j]\Gamma_{n-1}$, $G_j=[x^j]\Gamma_n$ and
$\tau=1/(200k^2)$. We have
$$
 (1-\tau)A_j\preceq F_j\preceq(1+\tau)A_j,\qquad
 (1-\tau)h_j A_j\preceq G_j\preceq(1+\tau)h_j A_j. \tag{3}
$$
Indeed, for $N=n-1,n$ the identity
$$
 a_{N,j}=[x^j]\Gamma_N+
 \sum_{\ell=1}^j\binom{N-2j+2\ell}{\ell}[x^{j-\ell}]\Gamma_N
$$
gives $(1-2\sigma_N)a_{N,j}\preceq[x^j]\Gamma_N\preceq a_{N,j}$
by induction on $j$. The sum lies between zero and
$\sum_{\ell\ge1}\sigma_N^\ell a_{N,j}$ by (1). Together with the
one-step bound this proves (3), also valid for $P$.

For a row block of shift $b$, use offsets equal to column indices
minus $b$. Any negative offset gives determinant zero. Otherwise
each block determinant lies between $49/50$ and $51/50$ times
$$
 A_u,\qquad h_u A_u,\qquad m(v-u)A_u A_v
$$
for the first row alone, second row alone or both rows with $u<v$,
respectively. For two rows use $h_v-h_u=m(v-u)$ and note that
the error from (3) is bounded by
$3\tau(h_u+h_v)A_u A_v\preceq6k\tau m A_u A_v$ on either side.

Take two blocks of shifts $b<b'$ at distance $d$, exchanging columns
$c<c'$ as in the lemma. Suppose the new assignment is supported and put
$\Delta=c'-c$, $p=c-b'$, $q=c'-b$. The original offsets are obtained
from the new offsets $p,q$ by moving each inward by
$a=\min(b'-b,\Delta)$, up to order. By (2) the product of $A$ factors
after the exchange is at most the original product times
$$
 18^{-\sum_{i=0}^{a-1}(q-p-2i-1)}
 =18^{-(b'-b)\Delta}.
$$
Each remaining factor increases by at most $2^\Delta$. This follows
for a two-row block since its original gap is at least one. For a
singleton use $h_{u+1}\preceq2h_u$ for $u\ge1$, noting that the
offset increasing from $c-b$ starts at least at $b'-b\ge1$.
Thus the exchange factor is at most
$$
 (51/49)^2\,4^\Delta\,18^{-d\Delta}\le4^{-d}.
$$

The lemma proves the required nonnegativity. A negative sorted
offset forces zero since too few rows support the preceding columns
and that column together. Otherwise the determinant lies between
positive scalar multiples of the product of the displayed comparison
terms. Each $A_j$ has positive coefficients in every degree up to
its degree. Indeed $A_0=1$, and for $1\le j<k$ consider the word
$x y^{n-1-j}x^{j-1}$. Its first letter has weight one and all subsequent
ordinary steps and pairs have strictly positive coefficients in $m-2$
through degrees one and two, respectively. No word can exceed the
resulting degree $n-2$ since the first step, even when paired, has
earlier opposite count zero. The same positivity property for $m$ and
$h_j$ completes the proof.
