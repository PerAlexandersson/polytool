# Arbitrary-order Hurwitz minors near the diagonal

Use the notation of [the first-columns theorem](negative-euler-columns.md),
including the coefficientwise order in $m-2$. In either Hurwitz matrix,
the offset of an entry is its column index minus the shift of its row.

**Theorem.** Let $K\ge1$ and $n\ge64K^2$. Every minor whose diagonal
offsets all lie in $[0,K]$ has strictly positive coefficients in every
degree through its degree. There is no restriction on its order or
its column span.

For instance, take any number of consecutive shifts of one polynomial,
starting at shift zero, and consecutive columns starting at $K$.
Their determinant has the stated positivity for every size, although
its entries can include coefficients from the entire polynomial.

## An envelope for the coefficients

Put $A_j=a_{n-1,j}$, $R=8n^2 e^{n/(2K)}$, and define
$$
 E_j=A_j\quad(0\le j\le2K),\qquad E_j=R E_{j-1}\quad(j>2K).
$$
We will use
$$
 A_j\preceq E_j,\qquad 8n E_{j-1}\preceq E_j\quad(j\ge1).
$$
The second bound follows from the
[first-columns growth estimate](negative-euler-columns.md#growth-in-the-first-columns),
since $e^{(n-1)/(2K)}\ge1600n$.
For the first, the [word model](negative-euler-switch.md)
with $yx$ pairs gives
$$
 a_{N,j}\preceq N^2 e^{N/(j-1)}a_{N,j-1}\qquad(2\le j\le N).
$$
Indeed, turn the last $x$ into $y$. Its old ordinary weight is
at most $N$ times its new one $h_{j-1}$. An old pair at that
letter can only decrease the old weight, and no new pair forms.
All subsequent letters are ordinary $y$ with
$h_j\preceq(j/(j-1)) h_{j-1}$. There are at most $N$ preimages.

With $\delta=1/1024$, the stronger separation
$$
 E_p E_q\preceq \delta^{q-p-1} E_{p+1} E_{q-1}
 \quad(0\le p<q-1,\ q\le 2K) \tag{1}
$$
follows by the [same iteration](negative-euler-columns.md#separation-of-the-coefficients)
with $t=2K$, $L=30K^2$ and $M=n-1-L\ge n/2$. Indeed
$$
 \sum_{N\ge M}\sigma_N
 \le 200(2K+1)(n+1)e^{-n/(4K)}<1/100,
 \qquad e^{2/100-L/t^2}<\delta .
$$
For $0\le p<K$ and $q>2K$ we still have
$$
 E_p E_q\preceq\delta E_{p+1} E_{q-1}, \tag{2}
$$
since $200 R e^{-(n-1)/K}<\delta$ by the choice of $n$.
The elementary exponential estimates above are weakest at
$K=1,n=64$, as is seen by first setting $n=64K^2$.

## Bounds for one block

Group equal shifts in the selected rows into blocks of size one
or two. Write $F_j,G_j$ for the two coefficient sequences. Through
offset $2K$ the first-columns estimates apply with $k=2K+1$.
For all $j\ge0$, using coefficientwise absolute values, we claim
$$
 |F_j|\preceq2 E_j,\qquad |G_j|\preceq 3h_j E_j,\qquad h_j=1+mj .
$$
For the original rows, $a_{n,j}\preceq 2h_j E_j$ by the recurrence
and $h_{n-j}\preceq(n+1)h_j$ for $1\le j\le n$.
For the gamma rows, use induction in the triangular identities
$$
 [x^j]\Gamma_N=a_{N,j}-
 \sum_{\ell=1}^j\binom{N-2j+2\ell}{\ell}[x^{j-\ell}]\Gamma_N
 \quad (2j\le N,\ N=n-1,n).
$$
The sums are bounded in absolute value by
$2 E_j/7$ and $3h_j E_j/7$, respectively, since
$\sum_{\ell\ge1} n^\ell E_{j-\ell}\preceq E_j/7$
with negative subscripts taken as zero.

For offsets $u$, or $u<v$, compare the block determinant with
$$
 Q=E_u,\qquad Q=h_u E_u,\qquad Q=m(v-u) E_u E_v
$$
for the first row alone, second row alone or both rows, respectively.
Write $z$ for the largest offset and $Q^*=8^{\max(0,z-K)}Q$.
For nonnegative offsets, the absolute value of the block determinant
is at most $(51/50)Q^*$. This follows through $z=2K$ from the
[first-columns block estimates](negative-euler-columns.md#checking-the-exchange-bound).
Beyond $2K$ use the absolute bounds just proved and
$12(z+1)\le8^{z-K}$. If $z\le K$ the block determinant is also at
least $(49/50)Q^*$.

## Cost of one exchange

Let an earlier block of shift $b$ exchange column $c$ with a later
block of shift $b'$ holding $c'>c$, preserving order inside both.
Assume the later block originally has offsets at most $K$, and that
all offsets stay nonnegative. Put
$$
 \Delta=c'-c,\quad p=c-b',\quad q=c'-b.
$$
The new offsets of the two entries are $p,q$, and the old ones
are $p+\Delta,q-\Delta$. We have
$$
 E_p E_q\preceq\delta^\Delta E_{p+\Delta}E_{q-\Delta}.
$$
For $q\le2K$ apply (1) as in the first-columns proof, gaining
the exponent $(b'-b)\Delta\ge\Delta$. Otherwise
$p+\Delta\le K$ gives $q-\Delta>K$. Move the two offsets
inward $\Delta$ times, each time using (1) or (2) to gain at
least one power of $\delta$.

The $h$ or gap factors can each increase by at most $2^\Delta$,
since the increasing offset starts at $c-b\ge b'-b\ge1$.
Only the earlier block can increase its extra factor in $Q^*$,
by at most $8^\Delta$. The product of the two new $Q^*$ terms
is therefore at most $(32\delta)^\Delta\le1/32$ times the old one.

## Expansion with a common tail

Induct on the number of blocks. Let $W_0$ be the determinant of
the first block on its sorted columns times the determinant of
the remaining matrix. We claim
$$
 \tfrac12 W_0\preceq\det H\preceq2W_0 . \tag{3}
$$
This holds for one block. Expand by the first block and consider
another unsigned Laplace term $W_J$ taking column positions $J$,
which has no assumed sign. The sorted offsets of its complementary
matrix are at most the corresponding original diagonal offsets,
thus at most $K$. If any is negative its determinant vanishes by
support. Otherwise all these offsets are nonnegative.

Move the first block's indices from their sorted positions to $J$
one position at a time, moving the rightmost index first. This
takes $s=\sum_{i=1}^{|J|}(J_i-i)$ exchanges with the complementary
columns, listed in sorted order. The latter only move left, so
their offsets stay in $[0,K]$. At most $s$ initial complementary
blocks are needed to include all exchanges. Indeed, moving the
$i$-th index past a column exchanges it with one of the first
$J_i-i$ complementary columns.

Apply (3) inductively to those initial complementary blocks in
$W_J$ and $W_0$, leaving the same nonnegative trailing determinant
in both. There are at most $s+1$ individual block determinants to
compare, including the first one. Use the bounds by $Q^*$ and the
cost per exchange to obtain
$$
 |W_J|\preceq
 4^s (51/49)^{s+1} 32^{-s} W_0
 \preceq 7^{-s} W_0\qquad (s\ge1).
$$
There are at most $s+1$ choices of $J$ for each $s$ since
$|J|\le2$. Thus the total absolute error is at most
$\sum_{s\ge1}(s+1)7^{-s}W_0=(13/36)W_0$, proving (3).

Iteration bounds the determinant on both sides by positive scalar
multiples of the product of the sorted $Q$ terms. Each such term
has strictly positive coefficients through its degree by the
first-columns theorem and its word argument for $A_j$.
