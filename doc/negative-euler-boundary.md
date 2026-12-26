# Order-three minors at a boundary

Let $A=P_{n-1}$, $B=P_n$ be the
[Eulerian polynomials with a negative lag](negative-euler-lag.md).
Consider the matrix with coefficient rows
$$
 A,\ B,\ xA,\ xB,\ x^2A,\ x^2B,\ldots
$$
and columns indexed by the exponents $0,1,\ldots$.
Write $f\preceq g$ if $g-f$ has nonnegative coefficients in $m-1$.

**Theorem.** Select three rows $x^{b_i}P_{d_i}$ and three columns
$c_i$, all in their original order. Suppose $c_1=b_1$ or
$c_3=b_3+d_3$. Then the minor has nonnegative coefficients in $m-1$.
It is positive for every real $m\ge1$ exactly when
$b_i\le c_i\le b_i+d_i$ for each $i$, and is otherwise identically
zero.

In particular, the first three rows have this property on any three
columns containing $0$ or $n$.

## Restricting the last step

Write $A_j=[x^j]A$ and similarly for the other polynomials.
For $n\ge2$ set $C=P_{n-2}$ and
$$
 U_j=A_j-(n-j)C_{j-1},\qquad 0\le j\le n-1.
$$
Take $U_j=0$ outside this range.
In the [word model with $xy$ pairs](negative-euler-switch.md#two-choices-of-orientation),
the last letter, if it is $x$, cannot be paired. Restrict its ordinary
weight $1+mb$ to $(m-1)b$, where $b=n-1-j$ is the number of earlier
$y$ letters. This removes $1+b=n-j$ times the sum over prefixes,
and therefore gives precisely $U_j$. In particular $U_j\succeq0$.

For $Z=x^a P_d$ with $a\ge1$, $d=n-1$ or $n$, we claim
$$
 j U_j Z_k \succeq k U_k Z_j\qquad(1\le j<k). \tag{1}
$$
It suffices to treat the case $k\le n-1$ and $Z_j\ne0$.
Apply the [switching argument](negative-euler-switch.md#the-cut)
to the product $Z_j U_k$, using $yx$ pairs on the first input
and $xy$ on the second. In the notation of that argument take
$$
 i=j-a,\qquad j_{\rm lat}=n-1-k,\qquad
 r=a,\qquad s=d-(n-1)+a,\qquad d_{\rm gap}=k-j .
$$
The output product is $U_j Z_k$. The restriction moves with its
suffix, since both suffixes have positive length. The sum over each
prefix is unchanged.

If present, the modified last factor $(m-1)b$ is always at an
argument gaining $s$. For a matched update with loss $D\mapsto D-s$
in a factor $\gamma D+\delta$, the product changes by
$$
 s(m-1)\big(\gamma(D-b-s)+\delta\big)\succeq0
$$
because $D-b\ge s+1$ and $\gamma,\delta\succeq0$.
For an unmatched update the factor can only increase. Each of the
$k-j$ unmatched steps in the other suffix still gives the gain
$(i+1+r)/(i+1)$. Thus
$$
 U_j Z_k \succeq
 \left(\frac{j+1}{j-a+1}\right)^{k-j} U_k Z_j
 \succeq \left(1+\frac{k-j}{j}\right) U_k Z_j,
$$
proving (1).

## Subtracting the first row

Both left and right endpoints of support are weakly increasing down
the rows. Thus any failure of $b_i\le c_i\le b_i+d_i$ forces zero.
Every supported order-two minor is positive for $m\ge1$ and
coefficientwise nonnegative in $m-1$ by
[the switching theorem](negative-euler-switch.md). Indeed when the
negative product is nonzero at least one of its two shift parameters
$r,s$ is positive, giving a factor strictly above one.

Reflection of the columns, followed by reversal of the three rows,
preserves the sign. By reciprocity this maps the right boundary
case to the left one. Explicitly, with $L=b_3+d_3$ replace a column
$c$ by $L-c$ and each shift $b_i$ by $L-b_i-d_i$, then put both
lists back into increasing order, taking degree $n-1$ before $n$
at equal shifts.

We can now assume $c_1=b_1$ and subtract the common shift $b_1$
from all columns and shifts. If the first column has only one
nonzero entry, expansion reduces to the order-two result. Otherwise
the rows are $A,B,Z$ with $Z$ as above. Write the columns as $0,j,k$.
The determinant equals
$$
 (B_j-A_j)Z_k-(B_k-A_k)Z_j.
$$
For $1\le j\le n$ the recurrence gives
$$
 B_j-A_j=mj U_j+h_{n-j}A_{j-1},\qquad h_i=1+mi .
$$
For $n=1$ the same formula holds with $U_1=0$.
If $k>n$, only the first product contributes and the claim follows
immediately. Otherwise the determinant is the sum
$$
 m(jU_j Z_k-k U_k Z_j)
 +h_{n-k}(A_{j-1}Z_k-A_{k-1}Z_j)
 +m(k-j)A_{j-1}Z_k .
$$
The first term is nonnegative by (1). The second uses the order-two
result for $xA,Z$, or vanishes if $Z=xA$. The final term is strictly
positive for $m\ge1$, proving the theorem.

## Order four with both boundary columns

**Corollary.** For any four rows and columns satisfying
$c_1=b_1$ and $c_4=b_4+d_4$, the same conclusion holds. The minor
has nonnegative coefficients in $m-1$ and is strictly positive on
$m\ge1$ exactly when the four diagonal entries are supported.

As before, we can assume the diagonal is supported. If an extreme
column has only one nonzero entry, expand there and use the theorem.
Otherwise subtract the first shift. The rows are
$A,B,x^a B,x^{a+1} A$ with $a\ge1$, and the columns are
$0,j,k,L$ with $L=n+a$. On subtracting the first and last rows
from their respective neighbors, the two outside columns become
unit vectors. The remaining determinant has rows
$$
 D_\ell=B_\ell-A_\ell,\qquad D_{L-\ell}
$$
on the two columns $\ell=j,k$. Both diagonal entries are positive.
If $j<a$ or $k>n$, the off-diagonal product vanishes, so we may
suppose $a\le j<k\le n$.

Write $D_\ell=m\ell U_\ell+h_{n-\ell} A_{\ell-1}$.
The term involving two copies of $A$ is strictly positive on $m\ge1$
and nonnegative coefficientwise. Indeed $(A_{L-\ell-1})_\ell$ is
the row $x^a A$ and $(A_{\ell-1})_\ell$ is the row $xA$, so apply
the order-two result or equality, together with
$$
 h_{n-j}h_{k-a}-h_{n-k}h_{j-a}
 =m(k-j)(h_{n-k}+h_{j-a}+m(k-j)).
$$
The two mixed terms are nonnegative by (1), applied directly with
$Z=x^a A$ and then after reflection. The factors $h_{n-\ell}$ and
$h_{\ell-a}$ only favor the diagonal.

For the remaining term we need
$$
 j(L-k)U_j U_{L-k}\succeq k(L-j)U_k U_{L-j}.
$$
If the right side is nonzero then $k\le n-1$ and $j\ge a+1$.
Use switching on the negative product with a restricted terminal
$y$ on the $yx$ word and a restricted terminal $x$ on the $xy$ word.
Indeed $U_{L-j}$, after exchanging the letters, counts words with
$j-a-1$ copies of $x$ and $L-j$ copies of $y$. The two shifts
$r,s$ are both $a+1$. The argument for a matched update is unchanged,
and the unmatched gain bounds apply also to a restricted factor since
$$
 (b+t)(w+1)-b(w+1+t)=t(w+1-b)\ge0\qquad (b\le w).
$$
Thus the gain is at least
$$
 \left(\frac{j+1}{j-a}\frac{L-k+1}{n-k}\right)^{k-j}
 \ge \frac{k}{j}\frac{L-j}{L-k},
$$
proving the desired inequality.
