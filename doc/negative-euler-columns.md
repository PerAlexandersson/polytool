# Hurwitz minors in the first columns

Let $P_n(x)=\sum_j a_{n,j}x^j$ be the
[Eulerian polynomials with a negative lag](negative-euler-lag.md)
and define $\Gamma_n$ by $P_n(x)=(1+x)^n\Gamma_n(x/(1+x)^2)$.
Write $f\preceq g$ if $g-f$ has nonnegative coefficients in $m-2$.

**Theorem.** For $k\ge1$ and $n\ge256k^2$, every minor in columns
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

Let $h_b=1+mb$. For $1\le j\le k$ and $N\ge 3j$ we claim
$$
 a_{N,j}\succeq \frac{e^{N/j}}{300} a_{N,j-1}. \tag{1}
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

Put $M=\lfloor n/2\rfloor$, $A_j=a_{n-1,j}$ and
$\sigma=300(n+1)e^{-M/k}$. Then
$n\sigma<10^{-6}/k^2$. Indeed $t=n/(2k)\ge128k$,
$n\le t^2$, and $k^2n\sigma\le600e\,t^6 e^{-t}<10^{-6}$.

For $M\le N<n$ and $0\le j<k$ the positive recurrence and (1) give
$$
 h_j a_{N,j}\preceq a_{N+1,j}
 \preceq h_j a_{N,j}+h_{N+1-j}a_{N,j-1}
 \preceq (1+\sigma)h_j a_{N,j}.
$$
For the first inequality append a $y$ to a word. For the last use
$h_{N+1-j}\preceq(n+1)h_j$ if $j\ge1$ and take $a_{N,-1}=0$.
In particular for $L=n-1-M$,
$$
 h_j^L a_{M,j}\preceq A_j\preceq 2 h_j^L a_{M,j}.
$$
For $0\le p<q-1<k-1$ we obtain
$$
 A_p A_q\preceq\delta^{q-p-1} A_{p+1}A_{q-1},
 \qquad\delta=2^{-100}. \tag{2}
$$
Indeed $a_{M,p}a_{M,q}\preceq a_{M,p+1}a_{M,q-1}$ by
[coefficientwise log-concavity](negative-euler-switch.md), and
$$
 h_{p+1}h_{q-1}-h_p h_q=(q-p-1)m^2
 \succeq\frac{q-p-1}{k^2}h_{p+1}h_{q-1}.
$$
Use $4e^{-L(q-p-1)/k^2}\le\delta^{q-p-1}$.

## Grouping rows with the same shift

Write $F_j=[x^j]\Gamma_{n-1}$, $G_j=[x^j]\Gamma_n$.
For $0\le j<k$ and $\tau=1/(100k^2)$ we have
$$
 (1-\tau)A_j\preceq F_j\preceq(1+\tau)A_j,\qquad
 (1-\tau)h_j A_j\preceq G_j\preceq(1+\tau)h_j A_j. \tag{3}
$$
In fact, for $N=n-1,n$ the identity
$$
 a_{N,j}=[x^j]\Gamma_N+
 \sum_{\ell=1}^j\binom{N-2j+2\ell}{\ell}[x^{j-\ell}]\Gamma_N
$$
gives $(1-2\sigma)a_{N,j}\preceq[x^j]\Gamma_N\preceq a_{N,j}$
by induction on $j$. The sum lies between zero and
$\sum_{\ell\ge1}\sigma^\ell a_{N,j}$ by (1). Together with the
one-step bound this proves (3). The same comparison holds when
$F_j,G_j$ come from $P$.

Take any square minor and group rows of equal monomial shift into
blocks of size one or two. For a block of shift $b$ taking columns
$c<c'$ put $u=c-b,v=c'-b$. Its two-row determinant for $u\ge0$
satisfies
$$
 \tfrac12 m(v-u) A_u A_v
 \preceq F_uG_v-F_vG_u
 \preceq 2 m(v-u) A_u A_v. \tag{4}
$$
Indeed $h_v-h_u=m(v-u)$ and the error allowed by (3) is bounded
on both sides by $3\tau(h_u+h_v) A_u A_v\preceq
6k\tau m A_u A_v$. For one row use the corresponding bound in (3).
A negative offset gives a zero column in the block.

Let $b_1\le\cdots\le b_l$ be the shifts of the selected rows
and $c_1<\cdots<c_l$ the column indices. We may suppose
$c_i\ge b_i$ for all $i$, since otherwise the first $i$ columns
are supported in fewer than $i$ rows.

## The cost of permuting columns

Expand the determinant by assigning sets of columns to the blocks.
This gives a signed sum of products $W(\pi)$ of the block determinants,
where the permutation $\pi$ of the column positions is increasing
inside each block. Let $W_0=W(\mathrm{id})$. We may ignore assignments
with any $c_{\pi(i)}<b_i$.

Define
$$
 D=\sum_i b_i(c_i-c_{\pi(i)}),\qquad
 L_1=\sum_i|c_{\pi(i)}-c_i|.
$$
Then
$$
 \prod_i A_{c_{\pi(i)}-b_i}
 \preceq\delta^D\prod_i A_{c_i-b_i}. \tag{5}
$$
To see this, sort $\pi$ by adjacent inverted swaps. If shifts
$b\le b'$ receive columns $v>u$, both offsets stay nonnegative
when swapping. The old offsets $p=u-b',q=v-b$ move inward
by $a=\min(b'-b,v-u)$ each, up to order. By (2) this gains an
exponent of $\delta$ equal to
$$
 \sum_{j=0}^{a-1}(q-p-2j-1)=a(q-p-a)=(b'-b)(v-u).
$$
This is exactly the decrease in $D$.

We also have $L_1\le2D$. At a boundary after position $i$ let
$E_i=\sum_{j\le i}(c_{\pi(j)}-c_j)\ge0$. Summation by parts gives
$D=\sum_{i<l}(b_{i+1}-b_i)E_i$, at least the sum of $E_i$ over
block boundaries. For each integer $t$, let $e_i(t)$ be the count
of columns $\le t$ in the first $i$ sorted positions minus their
count in the first $i$ assigned positions. Then $e_i(t)\ge0$
and $\sum_t e_i(t)=E_i$. On a block of positions $h+1,\ldots,i$,
both orders are increasing. Thus the number of positions at which
the indicators of being $\le t$ differ equals
$|e_i(t)-e_h(t)|\le e_i(t)+e_h(t)$. Sum over $t$ and all blocks.

If a singleton row has sorted offset zero, it must keep its column.
All earlier columns require the earlier rows and later rows have
strictly larger shifts. At a positive sorted offset $u$, a new offset
$v$ satisfies $h_v\preceq2^{|v-u|}h_u$ since $h_{u+1}\preceq2h_u$
for $u\ge1$. The ratio of the new to the original gap in a two-row
block is at most two raised to the total displacement of the two
columns, since the original gap is at least one. Hence for $B$ blocks
(3)–(5) give
$$
 W(\pi)\preceq 4^B 2^{L_1}\delta^D W_0. \tag{6}
$$

## Connected intervals

A permutation is connected if no nonempty proper prefix of blocks
uses exactly its sorted set of columns. For a connected permutation on
$B\ge2$ blocks, each interior block boundary has $E_i\ge1$, so
$D\ge B-1$. There are at most
$$
 2^l\binom{2D+l}{l}\le2^{10D}
$$
such permutations of cost $D$. Indeed the integer vector
$(\pi(i)-i)_i$ determines $\pi$, has length $l\le2B\le4D$ and has
sum of absolute values at most $L_1\le2D$. Count the absolute values
by stars and bars, then choose signs. By (6), each corresponding product
is bounded above by $2^{2B+2D-100D}W_0\preceq2^{-94D}W_0$. Thus the
sum of all connected products for these blocks is bounded above by
$$
 \sum_{D\ge B-1}2^{-84D} W_0\preceq 2^{-5(B-1)} W_0.
$$

Apply this estimate to each interval of blocks $p,\ldots,q$ with its
sorted columns. Write $V_i$ for the individual block determinants at
the sorted assignment and $C_{p,q}$ for the signed sum of the connected
products on the interval. Then $C_{p,p}=V_p$ and, for $q>p$,
$$
 -2^{-5(q-p)}\prod_{i=p}^q V_i
 \preceq C_{p,q}\preceq
  2^{-5(q-p)}\prod_{i=p}^q V_i.
$$
Every permutation is uniquely a concatenation of connected intervals,
by splitting at all block boundaries with $E_i=0$. There are no
inversions between intervals, so signs multiply. Writing $\Delta_p$
for the determinant on blocks $p,\ldots,B$ with their sorted columns
and $\Delta_{B+1}=1$, we have
$$
 \Delta_p=V_p\Delta_{p+1}+\sum_{q=p+1}^{B}C_{p,q}\Delta_{q+1}.
$$
Backward induction now gives
$$
 0\preceq\tfrac12 V_p\Delta_{p+1}
 \preceq\Delta_p\preceq2 V_p\Delta_{p+1}.
$$
Indeed, the induction hypothesis implies
$(\prod_{i=p+1}^q V_i)\Delta_{q+1}\preceq2^{q-p}\Delta_{p+1}$.
Hence the error on either side of $V_p\Delta_{p+1}$ is bounded by
$\sum_{t\ge1}2^{-4t}V_p\Delta_{p+1}=V_p\Delta_{p+1}/15$.

In particular $\Delta_1$ is bounded above and below by positive
scalar multiples of the product of the comparison terms in (3) and
(4) for the sorted assignment. Each factor $A_j$ there has positive
coefficients in all degrees up to its degree. Indeed $A_0=1$. For
$1\le j<k$ consider the word
$x y^{n-1-j} x^{j-1}$. Its first letter has weight one and all
subsequent ordinary steps and pairs have strictly positive coefficients
in $m-2$ through degree one and two, respectively. No word can exceed
the resulting degree $n-2$ since the first step, even when paired, has earlier
opposite count zero. The same positivity property for $m$ and $h_j$
finishes the proof.
