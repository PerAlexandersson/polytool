# The boundary parameter m = 1

Use the notation of the [growth law](negative-euler-convergence.md).
When $m=1$, the positive transfer becomes triangular to leading
order. We prove that, locally uniformly for real $t$ near zero,
$$
 \lim_{n\to\infty}\frac1n\log\frac{G_n(t)}{n!\,2^{-n}}
 = |t|-\log(1+|t|).
$$
The cubic term $-|t|^3/3$ prevents real analyticity. This will give
the [same obstruction](negative-euler-threshold.md) as for parameters
strictly between $1$ and the threshold.

## Upper bound

Write $r=1/2$. For $z=d/n$ set
$$
 I(z)=-|z|-\log(1-|z|).
$$
Take $J=I$ on $[-1/2,1/2]$ and extend by the two tangent lines
outside. Then $J'$ is Lipschitz. With $p=J'(z)$, the tilted matrix
$M(z,p)/r$ has the form
$$
 \begin{pmatrix}A&B\\0&B\end{pmatrix},\qquad
 A=(1+z)e^{-p},\qquad B=(1-z)e^p.
$$
We claim $\max(A,B)\le e^{-J+zp}$. For $0\le z\le1/2$ we have
$p=z/(1-z)\ge\operatorname{arctanh} z$, so $B\ge A$ and
$\log B=-I+zp$. For $1/2\le z\le1$ the bound is $e/2$,
while $B\le e/2$ and $A\le 2/e$. Symmetry gives the rest.

Fix $0<\delta<1$ and put $Y_n(d)=e^{-nJ(z)}(1,\delta)^\top$.
The tilted matrix applied to $(1,\delta)^\top$ is bounded above
entrywise by $(1+\delta)e^{-J+zp}(1,\delta)^\top$.
The Taylor estimate from the growth law applies with this constant
vector. Thus $\mathcal T_nY_{n-1}\le(1+\delta+O_\delta(1/n))Y_n$,
uniformly including the endpoints. Induction gives
$X_n\le C_\delta(1+2\delta)^n Y_n$. Multiply the first coordinate
by $e^{td}$ and sum. Letting $\delta$ decrease to zero gives the upper
exponent $\max_{|z|\le1}(tz-J(z))=|t|-\log(1+|t|)$ for $|t|<1$.

## Lower bound

First we show that the center of every even row $N$ satisfies
$$
 T_{N,N/2}\ \ge\ N!\,2^{-N}\exp(-o(N)).
$$
Follow a single path in the positive recurrence, starting with no
letters and appending equal runs of $y$ and $x$ alternately in pairs
$y^b x^b$, with $b=\lceil\sqrt N\rceil$ except possibly for the last
pair, which we shorten to fit. A $y$ step with $i$ existing copies of
$x$ multiplies the available first coordinate by at least $1+i$.
The first $x$ of a run copies at least the previous first coordinate
into both coordinates. Subsequent $x$ steps with $j$ existing copies
of $y$ multiply the available second coordinate by at least $1+j$,
since the first coordinate dominates it.

Compare step $\ell$ with the factor $\ell/2$. The first $4b$ steps
and the $O(N/b)$ starts of $x$ runs cost at most
$O((b+N/b)\log N)$ in the logarithm, since their multipliers are
at least one. At every other step both counts differ from
$(\ell-1)/2$ by at most $b/2$, so the logarithmic loss is
$O(b/\ell)$. This proves the center bound.

Now take $d\ge0$ of the correct parity with $z=d/n\le1/2$.
Append $d$ copies of $x$ to the center of row $N=n-d$.
The first costs at most one factor of $1+N/2$. Thus
$$
 T_{n,(n+d)/2}\ge T_{N,N/2}(1+N/2)^{\max(d-1,0)}.
$$
Stirling's formula gives
$\log(T_{n,(n+d)/2}/(n!\,2^{-n}))\ge n(z+\log(1-z))-o(n)$
uniformly in this range. Use symmetry and choose $z$ nearest
$t/(1+|t|)$ on the admissible grid. This matches the upper bound
uniformly on compact subintervals of $(-1,1)$.
