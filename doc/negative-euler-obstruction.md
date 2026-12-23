# Limits of a two-column proof of gamma positivity

Take the [gamma column recurrence](negative-euler-gamma.md), with
$F_k(z)=\sum_{t\ge0}g_{k,t} z^t$. One can try to make its transfer
coefficientwise positive by a change of basis depending on $k$ and $z$.
We examine which changes of basis can preserve the full nonnegative cone.

Write $X_k=(F_k,F'_{k-1})^\top$ and $h_k=1+mk$. Then
$$
 X_k=A_k(z) X'_{k-1}+B_k(z)X_{k-1},\qquad
 A_k(z)=
 \begin{pmatrix}
 m(2-kz)/(1-h_kz)&-m/(1-h_kz)\\
 1&0
 \end{pmatrix},
 \qquad B_k(z)=-\frac{mk^2}{1-h_kz}E,
 \qquad E=\begin{pmatrix}1&0\\0&0\end{pmatrix}.
$$
Fix $m>1$. Let $T_k(z)$ be any invertible real formal series matrices
with common constant term $T$. Write $A=A_k(0)$,
$P=TAT^{-1}$ and $C_k=-T^{-1}T'_k(0)$.

**Proposition.** Suppose the induced transfer for $Y_k=T_k X_k$ sends
every pair of nonnegative series to a pair of nonnegative series for
all sufficiently large $k$.

1. If $C_k=\alpha k^2 I+o(k^2)$, then $m\ge3/2+\sqrt 2$.
   This bound is attained by the [gamma cone](negative-euler-gamma.md).
2. If every entry of $P$ is positive, no condition on $C_k$ is needed
   to exclude $m=2$. In fact, for
   $\lambda=m+\sqrt{m(m-1)}$ one must have
   $$
     (2\lambda-1)(\lambda-\sqrt m)\ge4\lambda.
   $$

3. For $m=2$, the second conclusion still holds for any $P$
   if $T$ takes both starting columns at zero to nonnegative
   vectors and the first row of $T^{-1}$ is nonnegative.

Thus the second obstruction also covers changes of basis whose two
columns have different leading slopes. These assertions leave room for a
proof using further inequalities satisfied only by the actual rows.

## Two coefficients of the transfer

Put $\widetilde E=TET^{-1}$ and $D_k=T A C_k T^{-1}$.
The product rule shows that the constant term of the zeroth order
matrix in the new transfer is
$$
 Z_k=D_{k-1}-mk^2\widetilde E .
$$
The first two coefficients of its derivative matrix are $P$ and
$$
 H_k=T A'_k(0)T^{-1}+D_{k-1}-P^{-1}D_k P,\qquad
 A'_k(0)=h_k E A-mkE.
$$
Apply the transfer to $z^j v$ for either coordinate vector $v$.
The coefficient of $z^{j-1}$ for $j>0$ is $jPv$, and the coefficient
of $z^j$ is $(Z_k+jH_k)v$. Taking $j=0$ and then arbitrarily large
$j$ proves that $P,Z_k,H_k$ are entrywise nonnegative.

## Common leading slope

Assume $C_k=\alpha k^2 I+o(k^2)$. Sum $\operatorname{tr} H_k\ge0$
from any sufficiently large fixed index to $n$. The $D_k$ terms
telescope, giving
$$
 2m\alpha n^2+o(n^2)\le
 \sum_{k=1}^n m(2h_k-k)+O(1)
 =\tfrac12 m(2m-1)n^2+O(n).
$$
Hence $\alpha\le(2m-1)/4$. On the other hand, $Z_k/k^2$ tends to a
nonnegative matrix similar to
$$
 \alpha A-mE=
 \begin{pmatrix} m(2\alpha-1)&-m\alpha\\ \alpha&0\end{pmatrix}.
$$
A nonnegative two by two matrix has real eigenvalues and nonnegative
trace. The discriminant inequality therefore gives
$m(2\alpha-1)\ge 2\sqrt m\,\alpha$, or
$\alpha\ge\sqrt m/(2(\sqrt m-1))$. Combining the bounds gives
$m\ge3/2+\sqrt2$.

## Arbitrary slopes

Suppose now that $P$ is strictly positive.
First we obtain a commuting matrix by averaging.
For any fixed sufficiently large $k_0$, the identity for $H_k$ gives
$$
 \operatorname{tr}(P D_n)+\sum_{k=k_0}^n\operatorname{tr}(P H_k)
 =O(n^2).
$$
The sum is nonnegative, and
$\operatorname{tr}(P D_n)=\operatorname{tr}(P Z_{n+1})+
m(n+1)^2\operatorname{tr}(AE)$ with $\operatorname{tr}(AE)=2m$.
Since every entry of $P$ is positive, each entry of $Z_{n+1}$ and
$\sum_{k=k_0}^n H_k$ is $O(n^2)$, as is each entry of $D_n$.
Along some subsequence
$$
 \frac{\sum_{k=k_0}^n D_k}{\sum_{k=k_0}^n k^2}\longrightarrow D.
$$
Sum the identities for $H_k$ and $Z_k$ and divide by the same
denominator. They give $DP=PD$ and $Z=D-m\widetilde E\ge0$
entrywise in the original coordinates.

Put $\mu=m-\sqrt{m(m-1)}$, so $\lambda>\mu>0$. The projection onto
the larger eigenspace is $\Pi=(P-\mu I)/(\lambda-\mu)$, entrywise
nonnegative since it is the limit of $(P/\lambda)^j$.
In the ordered eigenbasis the diagonal of $\widetilde E$ is
$(\lambda,-\mu)/(\lambda-\mu)$, as follows from its trace and
$\operatorname{tr}(P\widetilde E)=2m$. Write $d_1,d_2$ for the
diagonal entries of $D$ in this basis. Since
$\operatorname{tr}(\Pi H_k)\ge0$,
$$
 \operatorname{tr}(\Pi D_k)-\operatorname{tr}(\Pi D_{k-1})
 \le\frac{\lambda}{\lambda-\mu}(\lambda h_k-mk)
 =m(\lambda-\tfrac12)k+O(1).
$$
Sum over $k$ and then average, obtaining $d_1\le m(2\lambda-1)/4$.

For a lower bound denote the diagonal of $Z$ in the eigenbasis by
$$
 b_1=d_1-\frac{m\lambda}{\lambda-\mu},\qquad
 b_2=d_2+\frac{m\mu}{\lambda-\mu}.
$$
The product of its off-diagonal entries is $-m^3/(\lambda-\mu)^2$,
since $\widetilde E$ has rank one and $\lambda\mu=m$.
For $0\le t\le1$ the matrix $Z((1-t)\Pi+tI)$ is entrywise
nonnegative in the original coordinates. Its trace and discriminant
in the eigenbasis therefore satisfy
$$
 b_1+t b_2\ge0,\qquad
 (b_1-t b_2)^2\ge\frac{4m^3t}{(\lambda-\mu)^2}.
$$
At $t=0$ we obtain $b_1\ge0$, with equality impossible by the
second inequality for small $t>0$. Thus $b_1-t b_2>0$ throughout.
Using both inequalities at $t=1$ gives $b_1\ge m^{3/2}/(\lambda-\mu)$.
Equivalently,
$$
 d_1\ge\frac{m(\lambda+\sqrt m)}{\lambda-\mu}
 =\frac{m\lambda}{\lambda-\sqrt m}.
$$
Comparison with the upper bound proves the second claim. At $m=2$
the bounds are $2+\sqrt2\le d_1\le3/2+\sqrt2$, a contradiction.

## The two starting rows exclude the exceptional matrices

At $m=2$, we can drop strict positivity of $P$ under the natural
conditions
$$
 T\binom{1}{0}\ge0,\qquad T\binom{m}{1}\ge0,\qquad
 (1,0)T^{-1}\ge0 .
$$
These are necessary to start with nonnegative constant terms for
$Y_0,Y_1$ and to recover a nonnegative constant term of $F_k$ from
arbitrary nonnegative $Y_k$. Indeed $F_0(0)=F'_0(0)=1$ and $F_1(0)=m$.
The Perron eigenvector
$$
 T\binom{\lambda}{1}
 = T\binom{m}{1}+(\lambda-m)T\binom{1}{0}
$$
is strictly positive since the two nonnegative summands are independent.

If $P$ has a zero entry, its positive determinant and this strictly
positive eigenvector force, after swapping the two coordinates if
needed,
$$
 P=\begin{pmatrix}\mu&p\\0&\lambda\end{pmatrix},\qquad p>0 .
$$
Now $\widetilde E_{21}=(T e_1)_2(e_1^\top T^{-1})_1$ is strictly
positive. Indeed, both factors are nonnegative and neither can vanish.
Vanishing of the first would make $e_1$ a right eigenvector of $A$,
and vanishing of the second would make $e_1^\top$ a left eigenvector
of $A$.

The same trace estimate as above bounds $(D_n)_{21}$ and
$\sum_{k=k_0}^n(H_k)_{21}$ by $O(n^2)$, because $p>0$.
Taking the $(2,1)$ entry of the identity for $H_k$ and summing yields
$$
 (1-\mu/\lambda)\sum_{k=k_0}^n (D_k)_{21}=O(n^2).
$$
But $Z_{k+1}\ge0$ requires
$(D_k)_{21}\ge m(k+1)^2\widetilde E_{21}$, a contradiction.
