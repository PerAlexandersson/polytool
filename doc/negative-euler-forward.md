# All forward differences of the Eulerian rows

Write $s=x+y$, $p=xy$ and $A_n=s^n\Gamma_n(p/s^2)$ for the
[Eulerian rows with negative lag](negative-euler-lag.md).
With $\Delta$ the forward difference in $n$, put
$$
 B_{n,k}=s^{n+k}\Delta^k\Gamma_n(p/s^2)
      =\sum_{j=0}^k\binom kj(-s)^{k-j}A_{n+j}.
$$
In particular $B_{n-1,2}/p$ is the homogeneous lift of the
[second difference](negative-euler-bracket.md#the-second-difference-and-a-quotient-bound).

**Theorem.** For all $n,k\ge0$ the polynomials $B_{n,k}$ have
nonnegative coefficients in $x,y,m-2$. In addition, for
$m_0=3/2+\sqrt2$ every $\Delta^k\Gamma_n(t)$ has nonnegative
coefficients in $t,m-m_0$. For $1\le j\le(n+k)/2$ the coefficient
of $t^j$ is strictly positive at $m=m_0$.

## Ordinary coefficients

Use the [positive pair](negative-euler-turan.md#the-turán-polynomial-as-a-rayleigh-difference)
$V_n=(F_n,R_n)^\top$ on setting all pairs equal, so that $F_n=A_n$.
In this specialization $X=\partial_x$, $Y=\partial_y$. Then
$V_0=(1,0)^\top$ and $V_{n+1}=(sI+D)V_n$ with
$$
 \begin{aligned}
 D_{11}&=p(X+Y),\\
 D_{12}&=p,\\
 D_{21}&=(m-2)(1+xX+yY+pXY)+(2m-2)(xY+yX)\\
       &\quad +(m-1)p(X^2+Y^2),\\
 D_{22}&=(m-2)s+(m-1)p(X+Y).
 \end{aligned}
$$
In particular these entries have nonnegative coefficients in
$x,y,m-2,X,Y$ with all derivatives acting to the right.

For fixed $n$, form
$$
 U(z)=e^{-sz}\sum_{r\ge0} V_{n+r}\frac{z^r}{r!}.
$$
Its first component is $\sum_{k\ge0} B_{n,k}z^k/k!$. Differentiation
in $z$ cancels $sI$ and gives
$$
 U'(z)=D(x,y,X+z,Y+z)U(z).
$$
Indeed $e^{-sz}Xe^{sz}=X+z$ and similarly for $Y$.
Since $U(0)=V_n$ has nonnegative coefficients, induction in $k$
proves the ordinary coefficient assertion.

## Gamma coefficients

It suffices to treat the differences at zero since
$$
 \Delta^k\Gamma_n=\sum_{i=0}^n\binom ni\Delta^{k+i}\Gamma_0.
$$
Write $F_j$ for the column series in the
[gamma positivity proof](negative-euler-gamma.md#a-recurrence-for-each-column).
The binomial transform gives
$$
 R_j(w)=\sum_{k\ge2j}[t^j]\Delta^k\Gamma_0(t)w^{k-2j}
   =\frac{F_j(w/(1+w))}{(1+w)^{2j+1}}.                        \tag{1}
$$
We will prove that each $R_j$ has nonnegative coefficients in
$w,m-m_0$, strictly positive in every power of $w$ at $m=m_0$
when $j\ge1$. The first two columns are $R_0=1$, $R_1=m/(1-mw)$.

Use $q=1+1/\sqrt2$, $\alpha=(1+\sqrt2)/2$, $d_j=2+2\alpha j$,
$W_j=1-(j+1)z/2$ and $H_j,K_j$ as in the
[transfer formulas](negative-euler-gamma.md#two-auxiliary-series).
Write a tilde for substitution $z=w/(1+w)$.
First $F_1=m/((1-z)^2(1-(1+m)z))$, so
$$
 \widetilde H_1=\frac{m}{(1-mw)(1+w)^{\sqrt2}},\qquad
 \widetilde K_1=\frac{m-q+mqw}{(1-mw)(1+w)^{\sqrt2}} .
$$
The logarithm of the reciprocal of the common denominator has
coefficient $(m^r+\sqrt2(-1)^r)/r$ in degree $r\ge1$, positive
coefficientwise in $m-m_0$. This proves both starting signs.

We verify that the transfer preserves these signs for $k\ge2$.
Put $b=(k-1)/2$, $c=(k-2)/2$ and use the notation
$W=W_{k-1}$, $V=W_k$, $C=(1-(1+mk)z)/(VW)$,
$D=V^{d_k}/((1-(1+mk)z)W^{d_{k-1}})$. Then
$$
 \begin{aligned}
 1-\widetilde C&=\frac{(mk-1-b-c)w+(bc+mk)w^2}{(1-bw)(1-cw)},\\
 \widetilde{WD}
   &=\frac{(1-bw)^{d_k}}{(1-mkw)(1-cw)^{d_{k-1}-1}(1+w)^{2\alpha}} .
 \end{aligned}
$$
The first expression has nonnegative coefficients. For the second,
$r[w^r]\log\widetilde{WD}$ equals
$$
 (mk)^r-d_k b^r+(d_{k-1}-1)c^r+2\alpha(-1)^r.
$$
Only the constant coefficient in $m-m_0$ requires a check. Since
$m_0k-d_k b+(d_{k-1}-1)c=2\alpha$, the expression vanishes
at $r=1$. At $r\ge2$ and $k\ge3$ use the tangent to $x^r$ at
$b$ for both $m_0k$ and $c$. The lower bound is
$$
 2\alpha\big(r b^{r-1}+(r-1)b^r+(-1)^r\big)>0
$$
since $b\ge1$. For $k=2$ use $b=1/2$, $c=0$ and $2m_0>5$.
Thus $\widetilde{WD}$ and $\widetilde D=\widetilde{WD}(1+w)/(1-cw)$
have nonnegative coefficients.

Now repeat the proof of the lower bound following (3) of the transfer
formulas, using $1-\widetilde C\ge0$ in place of $1-C\ge0$.
Every derivative $H'(z)$ becomes $(1+w)^2\widetilde H'(w)$,
and likewise for $K$. All coefficients in this lower bound are
therefore nonnegative, giving the induction on $\widetilde H_k$
and $\widetilde K_k$. The term multiplying $\widetilde H_{k-1}$
gives $\widetilde H_k(0)>0$ at $m=m_0$.

For $j\ge3$ recover
$$
 R_j=\frac{(1+w)^{d_j-2j-1}}{(1-(j-1)w/2)^{d_j}}\,\widetilde H_j.
$$
The logarithm of the prefactor has strictly positive coefficients
in every positive degree, since $(j-1)/2\ge1$ and
$0<d_j-2j-1<d_j$. Finally the column recurrence gives
$$
 R_2=\frac{2m}{(1+w)(1-2mw)}
          \left(\frac{m^2+m}{(1-mw)^2}-1\right).
$$
The logarithm of $1/((1+w)(1-2mw))$ has positive coefficients in
every positive degree, coefficientwise in $m-m_0$. The factor in
parentheses has strictly positive coefficients in every degree at
$m=m_0$ and nonnegative coefficients in $m-m_0$. This completes the proof.

In particular, at every $m\ge m_0$ each nonconstant forward
difference with $k\ge1$ has a simple zero at zero and is strictly
positive for $t>0$. These signs do not yet establish interlacing.
