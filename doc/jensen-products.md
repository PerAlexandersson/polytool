# Jensen polynomials of products of Laguerre series

For $a>0$, write $(a)_j=a(a+1)\cdots(a+j-1)$ and put
$$
 L_a(z)=\sum_{j\ge0}\frac{z^j}{j!(a)_j}.
$$
Let $L$ be a nonempty finite product of these series. Define
$\gamma_j=j![z^j]L(z)$ and
$$
 J_M(y)=\sum_{j=0}^M\binom Mj\gamma_j y^j .
$$

**Proposition.** The polynomial $J_M$ has $M$ simple negative zeros,
and $J_M$ strictly interlaces $J_{M+1}$.

## Proof

Write $D=\partial_y$. Reversal gives
$$
 y^M J_M(1/y)=L(D)y^M.
$$
Only the first $M+1$ coefficients of $L$ enter this identity.
For one factor the unreversed row
$p_M(y)=\sum_j\binom Mj y^j/(a)_j$ satisfies
$$
 (M+a)p_{M+1}=(y+2M+a)p_M-Mp_{M-1},
 \qquad p_0=1,\quad p_1=1+y/a ,
$$
by coefficient comparison. At each zero of $p_M$ the sign of
$p_{M+1}$ is opposite to that of $p_{M-1}$. These signs alternate
by induction. Together with the signs at $-\infty$ and at zero
they give $M+1$ distinct negative zeros bracketing the zeros of $p_M$.

Every further factor $L_b(D)$ preserves real-rootedness. Indeed,
$p_N(z/N)$ for parameter $b$ converges coefficientwise to $L_b(z)$,
and $p_N(D/N)$ is a product of operators $1+cD$ with $c>0$.
Each preserves real-rootedness by the sign changes of the derivative
at consecutive simple roots and the sign at $-\infty$, followed by a
limit for repeated roots. The same holds for the limit operator in
each fixed degree. Moreover, $L_b(D)$ is triangular with unit diagonal.
Thus it maps an open neighborhood of any simple real-rooted polynomial
of full degree to an open set of real-rooted polynomials. A repeated
real root can be perturbed into a nonreal pair, so the image still
has simple roots. Its coefficients here are positive.

Finally, $D L(D)y^{M+1}=(M+1)L(D)y^M$. Rolle's theorem gives strict
interlacing. Reciprocation reverses the order on the negative axis
and preserves strict interlacing.

## Recovering two factors

For $L=L_aL_b$, Vandermonde's identity gives
$$
 \gamma_j=\sum_{\ell=0}^j\frac{\binom j\ell}{(a)_\ell(b)_{j-\ell}}
          =\frac{(a+b+j-1)_j}{(a)_j(b)_j}.
$$
Indeed, multiplying by $(a)_j(b)_j/j!$ turns the summands into
$\binom{a+j-1}{j-\ell}\binom{b+j-1}{\ell}$.
Write $\alpha=a-1$, $\beta=b-1$, $S=\alpha+\beta$. At a fixed scale
$c>0$, the ratio of successive coefficients of $J_M(cx)$ is
$$
 -4c\,\frac{(j-M-1)(j+(S-1)/2)(j+S/2)}
            {j(j+\alpha)(j+\beta)(j+S)} .
$$

The checker starts from the invariant system proving a coefficient
relation. It removes a fixed monomial $x^v$ and tries $M=n+m$.
A surviving constant numerator shift $u$ proposes $S=2u$ or $2u+1$.
A constant denominator shift proposes $\alpha$, hence also $\beta$.
Cross multiplication checks the complete multisets of affine factors,
including cancellations. The search requires $S,\alpha,\beta>-1$ and
checks the original denominators as well. Thus there are no poles at
positive integer $j$. Vanishing at $M+1$ forces the whole remaining
tail to vanish. The checker separately certifies the lower support,
the nonzero coefficient at $x^v$ and every earlier row.

## The Lah–Catalan triangle

For A390725, in the indexing of the full triangle, $P_0=1$ and
$$
 P_n(x)=\sum_{k=1}^n \frac{n!}{k!}\binom{n-1}{k-1}C_k x^k
       =n!x J_{n-1}(x),\qquad n\ge1 ,
$$
where $C_k=\binom{2k}k/(k+1)$. Here $a=b=2$ gives
$\gamma_j=C_{j+1}/(j+1)!$. A factor $j+1$ cancels, leaving
$4(n-j)(j+1/2)/(j(j+1)(j+2))$. Dividing consecutive nonconstant
rows by $x$ gives strict interlacing. The original rows have a common
simple zero at zero.

The program proves the coefficient relation from the recurrence
and seeds by a system of two annihilators. The displayed formula for
the triangle gives a separate direct application of the proposition.
