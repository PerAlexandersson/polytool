# Bordered minors for the Bézout signs

Let $G=\Gamma_n$, $A=\Gamma_{n-1}$, $d=\lfloor n/2\rfloor$,
$g_d=[t^d]G$ as in the [Bézout test](negative-euler-bezout.md).
For $0\le j\le l$, write
$$
 Y_{l,j}(F)=\det\big(t^j F,\ G,tG',\ tG,t^2G',\
 \ldots,\ t^{l-1}G,t^lG'\big)
$$
using coefficient rows and columns $0,\ldots,2l$.
Moving $t^jF$ past the first $j$ pairs does not change sign.
Thus all these determinants are minors of a single matrix with
successive triples $t^i(F,G,tG')$.

**Theorem.** For $d\ge3$, the two Bézout polynomials satisfy
$$
 X_j=2^{d-1}g_d\,Y_{d-1,j}(A)\qquad(j=0,1).
$$
It suffices for simple negative zeros throughout $m\ge m_0\ge2$ that
$$
 Y_{d-1,0}(A)>0,\qquad Y_{d-1,1}(A)\ge0
$$
on the entire ray. No assumption on $g_d$ is needed.

Indeed, at a degree drop the last column of $Y_{d-1,0}(A)$ vanishes.
At a repeated negative zero $r$ the $2d-2$ common rows all vanish at
$r$. If $Y_{d-1,0}(A)\ne0$, they span the hyperplane of polynomials
of degree at most $2d-2$ vanishing there. In particular $tA-rA$
lies in their span, so $Y_{d-1,1}(A)=rY_{d-1,0}(A)$. This excludes
both first failures in the [deformation proof](negative-euler-bezout.md#the-matrix).

## The identity, without roots

Use $D,b,B$ from the Bézout test and define
$$
 L(H)=\det\big(H,\ D,G,\ tD,tG,\ \ldots,\ t^{d-2}D,t^{d-2}G\big)
$$
on columns $0,\ldots,2d-2$. Since $D=2dG-2tG'$,
$L(t^jF)=2^{d-1}Y_{d-1,j}(F)$.

Let $B_i(t)$ be the polynomial in column $i$ of $B$ and
$P_{\le i},P_{>i}$ denote the parts of any polynomial $P$
in degrees at most $i$ and above $i$. The kernel identity gives
$$
 t^{i+1}B_i=D G_{>i}-G D_{>i}=G D_{\le i}-D G_{\le i}.
$$
Hence $L(t^j B_i)=0$ for $0\le i,j<d$ with $j\ne i$.
For $j<i$ use the first expression, and for $j>i$ use the second.
For $i=j$ the only surviving term is $g_d t^{d-1}D$.

To check the common value, take the determinant with rows
$B_0,\ldots,B_{d-1},G,\ldots,t^{d-2}G$.
By triangularity it is $g_d^{d-1}\det B$.
Alternatively the first expression for $B_i$ replaces its first
$d$ rows by $t^{d-1}D,\ldots,D$ at the cost of a factor $g_d^d$.
Reversing the last $d-1$ of these rows and interleaving them with
the $G$ rows each costs $\binom{d-1}{2}$ swaps. Thus
$\det B=g_d L(t^{d-1}D)$ by polynomial cancellation.

Consequently $L(t^j B_i)=\delta_{ij}\det B$, so Cramer's rule gives
$$
 X_j=L(t^j b)=2^{d-1}Y_{d-1,j}(b)\qquad (0\le j<d).
$$
All identities hold polynomially, as can also be seen by first
working with generic coefficients. For $j\le d-2$ the correction
$b-g_d A=-e(D+(n-2d)G)$ contributes zero. This proves the theorem.

## A partial sign theorem for all three rows

**Theorem.** For $k\ge1$ and $n\ge16k^2$, every minor in the
first $k$ columns of the matrix
$$
 A,\ G,\ tG',\ tA,\ tG,\ t^2G',\ldots
$$
is nonnegative coefficientwise in $m-2$. It has strictly positive
coefficients through its degree if its diagonal is supported, and
is otherwise zero. The same holds for $A=P_{n-1}, G=P_n$.

In particular $Y_{l,j}(A)$ has strictly positive coefficients
for all $0\le j\le l$ when $n\ge16(2l+1)^2$. Reaching $l=d-1$
in this sign statement remains open.

**Proof.** Write $C_i=[t^i]P_{n-1}$, $h_i=1+mi$ and use
$\preceq$ for coefficientwise comparison in $m-2$. Let $k\ge2$,
as the first column by itself is immediate.
The [first-columns estimates](negative-euler-columns.md#separation-of-the-coefficients)
give
$$
 C_p C_q\preceq 2000^{-(q-p-1)} C_{p+1} C_{q-1}
 \qquad(0\le p<q-1<k-1). \tag{1}
$$
In fact, in that proof take $r=k-1$, $L=8r^2$, $M=n-1-L\ge n/2$
and $\sigma_N=200(n+1)e^{-N/r}$. Then
$$
 \sum_{N\ge M}\sigma_N\le k\sigma_M<1/100,\qquad
 2\sigma_{n-1}<\tau:=1/(2000k^3).
$$
For example $\sigma_M\le200(n+1)e^{-n/(2r)}$ is largest at
$n=16k^2$ for fixed $k$, and $k^2/r=k+1+1/r$.
Thus (1) follows from $e^{2/100-L/r^2}<1/2000$. Also the entries
of column $u<k$ in the first triple lie between $1-\tau$ and
$1+\tau$ times, respectively,
$$
 C_u,\qquad h_u C_u,\qquad u h_u C_u,
$$
by the [triangular comparison](negative-euler-columns.md#checking-the-exchange-bound).

Group selected rows by their common shift $i$ and use offsets equal
to the column indices minus $i$. A block determinant with a negative
offset vanishes. For nonnegative offsets, the determinant of the
comparison entries above equals the product of the corresponding
$C$ factors times the following expression. Here $T=tG'$ and
$u<v<w$ are the offsets as needed.

| Rows | Factor |
|---|---|
| $A$ | $1$ |
| $G$ | $h_u$ |
| $T$ | $u h_u$ |
| $A,G$ | $m(v-u)$ |
| $A,T$ | $(v-u)(1+m(u+v))$ |
| $G,T$ | $(v-u) h_u h_v$ |
| $A,G,T$ | $m^2(v-u)(w-u)(w-v)$ |

The last formula is the Vandermonde determinant for
$1,1+mu,u+mu^2$. The actual block determinant lies between
$49/50$ and $51/50$ times the comparison determinant.
For $G,T$ the gap factor is exact. For either pair containing $A$
the error after removing the common $C$ factors is bounded on both
sides by $6\tau k^2 m$. For three rows, each of the six terms after
removing these factors is at most $k^3 m^2$ before perturbation and
changes by at most $4\tau$ times its comparison value. Hence the
error is bounded by $24\tau k^3 m^2$, as claimed. These estimates
mean multiplication by the common factors throughout, without any
division in the coefficientwise order.

Take two blocks at distance $a$ in the list of selected blocks.
Exchange a column $c$ of the earlier block with a larger column
$c'$ of the later one, preserving order inside both. The new
product of block determinants is at most $100^{-a}$ times the old.
Indeed, assume the new assignment is supported and put $h=c'-c$.
The shifts differ by at least $a$, so (1) gives a factor at most
$2000^{-ah}$ in the product of $C$ factors, by the
[exchange calculation](negative-euler-columns.md#checking-the-exchange-bound).
Each factor in the table increases by at most $4^h$ per block.
At most two linear factors can increase, each by at most $2^h$.
For the increasing offset this uses $u\ge1$ since column $c$ also
supports the later block. Thus the bound follows from
$(51/49)^2 16^h 2000^{-ah}\le100^{-a}$.

Induct on the number of blocks. We show that the full determinant
lies between $1/2$ and $2$ times the product $W_0$ of the first
block determinant on its sorted columns and the determinant of
the remaining matrix. The case of one block is immediate.
Expand by the first block, writing $W_J$ for its block determinant
on column positions $J$ times the complementary determinant.
These products are nonnegative by induction.

Moving one index in $J$ one position to the right into a vacant
position costs at most a factor $1/25$. Indeed only one position
in the two sorted complements differs, say in their $a$-th block.
Apply the induction bounds through the first $a$ blocks of each
complement. The trailing determinants are identical. Thus the
cost is at most $4^a 100^{-a}\le1/25$.

There are at most $\binom{s+2}{2}$ choices requiring $s$ moves
from the sorted assignment since each of at most three indices
has some nonnegative displacement. Move the rightmost index first.
The total of all terms other than $W_0$, ignoring their signs, is at
most
$$
 \sum_{s\ge1}\binom{s+2}{2}25^{-s}W_0
 =\big((25/24)^3-1\big)W_0\preceq W_0/2 .
$$
This proves the induction. In particular the determinant is bounded
on both sides by positive scalar multiples of the product of the
sorted comparison determinants. Their nonzero factors have strictly
positive coefficients through their degrees, by the table and
the word argument for $C_u$ in the first-columns proof.

## A positive subset expansion under backward interpolation

The same minors admit a Hankel form. For any $F$ set
$$
 \frac{F(-z)}{G(-z)}=\sum_{i\ge0}f_i z^i,\qquad
 \frac{zG'(-z)}{G(-z)}=\sum_{i\ge1}p_i z^i .
$$
Then $Y_{l,j}(F)$ equals $(-1)^j$ times the determinant of
the matrix on columns $k=0,\ldots,l$ with rows
$$
 (p_{i+k})_k\quad (1\le i\le l),\qquad (f_{l-j+k})_k.
$$
Indeed, dividing all rows by $G$ is a triangular column operation
with unit diagonal. The $l$ rows $t^iG$ give unit pivots on the first
$l$ columns. Expand there, reverse the remaining $l+1$ rows, then
remove the alternating signs from the coefficients. The pivot
expansion has sign $(-1)^{l^2+l(l-1)/2}$ and row reversal has
sign $(-1)^{l(l+1)/2}$, so their product is positive. Extracting the
signs $(-1)^{i+k-1}$ and $(-1)^{l-j+k}$ gives the claimed sign.

Suppose $G(t)=\prod_{i=1}^d(1+s_i t)$ with distinct $s_i>0$, and the
[backward interpolation condition](negative-euler-backward.md) holds,
so the residues at the two roots over $s_i$ are
$$
 c_i=c_*+\sum_h a_h\frac{s_i}{s_i+u_h},\qquad a_h,u_h>0 .
$$
Put $F=A-c_*(nG-2tG')$, so $b=g_d F$. Then for $0\le j\le l<d$
we have
$$
 Y_{l,j}(F)=2\sum_h a_h u_h^{l-j}
 \sum_{\substack{S\subseteq\{s_1,\ldots,s_d\}\\|S|=l+1}}
 \Delta(S)^2\prod_{s\in S}\frac{s}{s+u_h},
$$
where $\Delta$ is the Vandermonde product.
In particular, for each $l$ the sequence $Y_{l,j}(F)$,
$0\le j\le l$, is a moment sequence of a positive measure
supported on the same points $1/u_h$ for every $l$.
For $j<l$ we have $Y_{l,j}(F)=Y_{l,j}(A)$ since both correction
rows are present.

Indeed, $p_i=\sum_s s^i$. Partial fractions give
$A(-z)/G(-z)=c_*+2\sum_i c_i/(1-s_i z)$, with $c_*=0$
in even degree. Thus $f_k=2\sum_i(c_i-c_*)s_i^k$.
Apply Cauchy–Binet to the Hankel form, factoring $s$ from
each selected column of the left factor. The term from $S$ and
atom $h$ is
$$
 2(-1)^j a_h \Delta(S)^2
 \left(\prod_{s\in S}s\right)
 \left[x^{l-j}/(x+u_h)\right]_S
$$
where the last factor is the divided difference of order $l$.
By polynomial division this factor equals
$(-1)^j u_h^{l-j}/\prod_{s\in S}(s+u_h)$, proving the formula.

For higher Hankel minors the [three-row theorem](negative-euler-triples.md#exact-signs-in-the-eulerian-case)
gives an identity in terms of further minors of the same matrix.
