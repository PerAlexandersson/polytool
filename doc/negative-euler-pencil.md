# A sharp bound for combinations of three Eulerian rows

Use the [Eulerian recurrence with negative lag](negative-euler-lag.md).
Write $G=\Gamma_{n-1}$, $P=\Gamma_n$, $H=\Gamma_{n+1}$, where $n\ge3$.
For a real parameter $\lambda$ consider the property
$$
 H-\lambda P+\mu G\ \text{has only real nonpositive zeros
 for every }\mu\ge\lambda-1.                                   \tag{1}
$$

**Theorem.** For each fixed real $m\ge2$ the following hold.

* For every $\epsilon>0$, all sufficiently large $n$ satisfy (1)
  simultaneously for $\lambda\le m+2-\epsilon$.
* For **every** $n\ge3$, (1) fails for all $\lambda\ge m+2$.
  At $\lambda=m+2$ the choice
  $$
     \mu=m+1+\frac m{[t]G}
  $$
  gives a nonreal conjugate pair.
* For all sufficiently large $n$ the set of parameters satisfying
  (1) is exactly $(-\infty,\Lambda_n]$. If $t_1$ is the zero of
  $G$ closest to zero, then
  $$
    \Lambda_n=\frac{H(t_1)}{P(t_1)}
       =m+2-2m\frac{[x^2]P_{n-1}(x)}{([x]P_{n-1}(x))^2}
               (1+o(1)).                                       \tag{2}
  $$
  The subscripted polynomials $P_j(x)$ here are the original rows
  before the change of variable to gamma coefficients.

The dependence of $\mu$ on $n$ matters in the second assertion.
The result concerns the entire ray in (1). It does not assert
that each individual polynomial beyond the bound has nonreal zeros.

## An obstruction in every degree

Put $r=n-1$, $b=1+m$, $c=1+2m$, and let $A_r=[t]\Gamma_r$,
$B_r=[t^2]\Gamma_r$. Use forward differences in $r$ and set
$$
 X_r=\Delta A_r=b^r-1,\qquad
 D_r=\Delta B_r,\qquad M_r=D_{r+1}-bD_r.
$$
We will use $A_r>0$, $B_r\ge0$, and $M_r>2m A_r$ for $r\ge2$.

Indeed, by the [column recurrence](negative-euler-gamma.md#a-recurrence-for-each-column),
$$
 \begin{aligned}
 \sum_{r\ge2} A_r z^{r-2}&=\frac{m}{(1-z)^2(1-bz)},\\
 \sum_{r\ge2}(M_r-2m A_r)z^{r-2}
   &=\frac{2m\big(m^2-1+z+bz(1-z)\big)}
                 {(1-z)^2(1-bz)(1-cz)}.                         \tag{3}
 \end{aligned}
$$
For the second identity multiply the series $F_2$ there by
$(1-z)(1-bz)$ and subtract $2m F_1$. Both right sides have
strictly positive coefficients, even after multiplication by
$1-bz$. Thus $M_{r+1}>bM_r$. Since $B_2=B_3=0$ we obtain
$D_r\ge0$, $B_r\ge0$ and
$$
 D_r=\sum_{i=2}^{r-1}b^{r-1-i}M_i
 \le (r-2)M_r/b < X_r M_r/m.                                  \tag{4}
$$

Take $\lambda=m+2+\delta$, $\mu=\lambda-1+\alpha$ with
$\delta,\alpha\ge0$. The first three coefficients of the combination
are
$$
 \alpha,\qquad \alpha A_r+m-\delta X_r,\qquad
 \alpha B_r+M_r-\delta D_r.                                    \tag{5}
$$
Here $\Delta^2 A_r=m b^r$. If $\delta=0$, take $\alpha=m/A_r$.
The square of the linear coefficient is $4m^2$, strictly less than
twice the constant times the quadratic coefficient. This contradicts
real-rootedness, since for a real-rooted polynomial with nonzero
constant the difference divided by the squared constant is the sum
of the squared reciprocal roots.

More generally if $l=m-\delta X_r>0$, then
$M_r-\delta D_r\ge l M_r/m>2l A_r$ by (4), so $\alpha=l/A_r$
gives the same contradiction. If $l=0$ take $\alpha>0$ sufficiently
small and use $M_r-\delta D_r>0$. If $l<0$ a sufficiently small
positive $\alpha$ makes the linear coefficient negative, which
precludes having only real nonpositive roots.

The same calculation gives the stronger inequality
$$
 M_r>2m A_r+2m^2 B_r .
$$
For an explicit verification the series of the difference,
starting at $z^{r-2}$ for $r=2$, equals
$$
 \frac{2m}{(1-z)^3(1-bz)}
 \left(m^2-1+(2m^3-m+2)z+(2m^4+m-1)z^2+
       \frac{2m^4 b z^3}{1-bz}\right).
$$
This follows as in (3) using
$(1-z)(1-bz)-2m^2 z^2=(1-cz)(1+(m-1)z)$.

Therefore (1) fails even at $\lambda=m+2-m B_r/(2A_r^2)$.
To see this put $\delta=-mB_r/(2A_r^2)$ in (5).
Then $X_r=m(A_r+r)\le2mA_r$ for $r\ge3$ since
$A_r\ge m\binom r2\ge r$, and $B_2=0$. Hence
$$
 M_r-\delta D_r\ge M_r>2m A_r+2m^2B_r
    \ge 2(m-\delta X_r)A_r .
$$
As before take $\alpha=(m-\delta X_r)/A_r$. This quantitative
obstruction will also control the
[first block of the polynomial certificate](negative-euler-differences.md#the-first-block-in-every-degree-under-the-forward-test).

## A finite criterion for the whole ray

Write $g,p,h$ for the monic transforms
$z^j\Gamma_j(-1/z^2)$ in degrees $n-1,n,n+1$.
Assume $g,p$ have simple real roots and strictly interlace.
Put $d=\lfloor(n-1)/2\rfloor$ and let $a_1>\cdots>a_d>0$ be
the squared positive zeros of $g$. If $n$ is even, include $a_0=0$.
Define
$$
 L_i=H(-1/a_i)/P(-1/a_i)\quad(i>0),\qquad
 L_0=[t^{d+1}]H/[t^{d+1}]P\quad(n\text{ even}).
$$
For odd $n$ assume $[t^{d+1}]H>0$. Then (1) holds whenever
$\lambda\le\min_i L_i$. If $d\ge1$ and the minimum is attained at
$i=1$, the condition is also necessary.

For the proof put $\alpha=1-\lambda+\mu\ge0$. Interlacing gives
$(P-G)/G=\sum_i w_i t/(1+a_i t)$ with $w_i>0$, by the negative
residues of $p/g$ at the roots of $g$. Taking residues again gives
$$
 \frac{H-\lambda P+\mu G}{G}
    =\alpha+C t+\sum_i w_i(L_i-\lambda)\frac{t}{1+a_i t},       \tag{6}
$$
where $C=0$ for even $n$ and $C=[t^{d+1}]H/[t^d]G>0$ for
odd $n$. Below the minimum this expression is strictly increasing
between poles and has a positive linear term at infinity. It has
one zero in each interval cut out by the poles, including the two
unbounded intervals, with the rightmost zero at most zero. This
also proves simplicity. At equality take a limit from below with
$\alpha$ fixed. The conclusion applies to nonzero polynomials,
allowing a degree drop. For the Eulerian rows with $n\ge3$ the
combination cannot vanish identically, by (4) and (5).

For necessity let $\lambda>L_1$. On $I=(-1/a_1,0]$ the right side
of (6) tends to positive infinity at its left endpoint. Thus for
large $\alpha$ it has no zero there. If (1) held, the number of
zeros in $I$ would be constant for $\alpha>0$. Indeed no zero can
cross either endpoint. More explicitly the monic reciprocal polynomial
$t^{d+1}(H-\lambda P+\mu G)(1/t)/\alpha$ has continuously varying
real roots, and one counts those below $-a_1$.
It follows that the combination would have the form
$\alpha\prod_j(1+v_j t)$ with $0<v_j\le a_1$ and at most $d+1$
factors for every $\alpha>0$. As $\alpha\downarrow0$ this tends
coefficientwise to zero, impossible since the value at $-1/a_1$
is fixed and nonzero.

In particular, the [second difference criterion](negative-euler-bracket.md#the-second-difference-and-a-quotient-bound)
and the [forward determinant test](negative-euler-differences.md)
both give (1) for **every** $\lambda\le2$. Indeed they give
$L_i>2$ at the finite poles and $[t^d]\big((H-2P+G)/t\big)>0$ for the
leading coefficient of the second difference polynomial.
This removes the restriction $\mu\le1$ in the earlier bound.

## The endpoint in large degree

By [eventual strict interlacing](negative-euler-eventual.md)
the hypotheses hold in all sufficiently large degrees. At the
finite poles $L_i=h(\sqrt{a_i})/(\sqrt{a_i}p(\sqrt{a_i}))$.
The [quotient estimate](negative-euler-bracket.md#interlacing-of-the-second-difference-in-large-degree)
shows that their minimum occurs at $i=1$ and tends to $m+2$.
For even $n$ the ratio $L_0$ is the product of the squared positive
roots of $h$ divided by the corresponding product for $p$.
Every factor exceeds one by interlacing. The first two together
tend to $1+2m>m+2$ by the
[exterior root estimate](negative-euler-trajectories.md#convexity-and-log-concavity-of-the-exterior-roots),
since the two ratios tend to $b$ and $c/b$. Thus the finite
criterion gives the exact endpoint asserted in (2).

To compute the correction let $U_j=[x]P_j(x)=(b^j-1)/m$,
$V_j=[x^2]P_j(x)$, and $E=V_r/U_r^2$. The
[fixed column estimates](negative-euler-trajectories.md#convexity-and-log-concavity-of-the-exterior-roots)
give $V_r\sim C_m c^r$ with $C_m>0$. In particular $E\to0$ and
$1/U_r=o(E)$. Write $x_*$ for the first negative zero of $P_r$
from the origin. Then $t_1=x_* /(1+x_*)^2$. Uniformly for bounded
$u$ and $i=0,1,2$,
$$
 P_{r+i}(-u/U_r)=1-b^i u+c^i E u^2+o(E).
$$
Indeed the linear coefficient has error $O(1/U_r)$ and the ratio
of the quadratic coefficients tends to $c^i$. For the tail use
[log-concavity](negative-euler-edge.md#ratios-on-the-coefficient-lattice).
Past the quadratic term each absolute term is at most
$|u| V_{r+i}/(U_{r+i} U_r)=O(E)$ times its predecessor.
The first root therefore satisfies $-U_r x_*=1+E+o(E)$.

Finally
$$
 \frac{H(t_1)}{P(t_1)}
  =\frac{P_{r+2}(x_*)}{(1+x_*)P_{r+1}(x_*)}
  =\frac{1-b^2+(c^2-b^2)E+o(E)}
         {1-b+(c-b)E+o(E)}
  =m+2-2mE+o(E).
$$
This proves (2).
