# The two highest coefficients of the Hurwitz determinant

Use the [adjacent-row determinant](negative-euler-homotopy.md) $H_n$.

**Theorem.** For $n\ge2$,
$$
 D=\deg H_n=(n-1)(n-2)+\lfloor n/2\rfloor.
$$
The coefficients of $u^D$ and $u^{D-1}$ in $H_n(2+u)$ are strictly
positive. In fact the same holds for $H_n(c+u)$ for every $c\ge1/4$.

A [perturbation bound](negative-euler-disk.md) extends positivity at
$c=2$ to a growing number of coefficients.

We use the first variation at $v=1/m=0$, where ordinary Eulerian
polynomials occur. There are two ingredients. First the positive interior
zeros in the $z$ coordinate move towards zero. Second we can sum their
contributions to the logarithmic derivative of the resultant without
any lower estimate for their spacing.

## First variation

Write $p_j(z;v)=2(2v)^{j-1}q_j(z)$ in the
[one-step recurrence](negative-euler-lag.md#what-one-interlacing-step-requires).
Then $p_1=2z$, $p_2=z^2-1+4vz^2$ and
$$
 p_{j+1}=Dp_j+v(2zp_j-(z^2-1)C_{j-1}p_{j-1}),\qquad
 D=(z^2-1)\partial_z.
$$
Here $D$ denotes the differential operator only in this calculation.
Write $Q_j=p_j(z;0)$, $V_j=\partial_v p_j(z;0)$ and $U_j=V_j/Q_j$.
For $j\ge2$ we have $Q_{j+1}=DQ_j$. Hence $Q_j$ has simple roots
at $\pm1$ and $j-2$ simple interior roots, by Rolle's theorem.
Also $Q_j'(1)=2^{j-1}$. Since $p_j(1;v)=2^j v^{j-1}$, the function
$U_j$ is regular at $\pm1$ for $j\ge3$.
We have $U_3=3$ and $U_j(1)=j$ for $j\ge3$. Indeed differentiating
the recurrence in $z$ at one yields this last identity by induction,
using $C_{j-1}Q_{j-1}(1)=0$ for $j\ge3$.

For $j\ge2$ the rational function $Q_{j+2}/Q_j$, written in $Z=z^2$,
maps the open upper half-plane into itself. To see this,
$Q_4+cQ_2=(Z-1)(6Z-2+c)$ has only real zeros in $Z$ for all real $c$.
Applying $D$ alternately sends $f(Z)$ to $2z(Z-1)f'(Z)$ and $zf(Z)$
to $(Z-1)(1+2Z\partial_Z)f(Z)$. Both operations preserve
real-rootedness in $Z$ after removing the parity factor. For the
second, apply Rolle's theorem to $Z f(Z)^2$, whose derivative is
$f(Z)(1+2Z\partial_Z)f(Z)$. Thus the quotient takes no real value
in the upper half-plane, and the sign follows at imaginary infinity
from the positive leading coefficients. In particular its residues
are nonpositive and those of the inverse are nonnegative.
Passing back to $z$ preserves these signs at positive roots.

At any interior zero $r$ of $Q_j$ this gives
$$
 r>0\quad\Longrightarrow\quad
 \frac{Q_j''(r)}{Q_j'(r)}\le\frac{2r}{1-r^2}, \tag{1}
$$
by $Q_{j+2}=D^2Q_j$. At a positive interior zero $s$ of $Q_{j+1}$
for $j\ge3$ we obtain $Q_{j-1}(s)/Q_j(s)\ge0$, since
$Q_{j+1}'(s)/Q_j(s)>0$ at the critical point of $Q_j$.

For $j\ge3$ write
$$
 U_j(z)=L_j+\sum_r\frac{\lambda_r}{z-r},
$$
where $r$ runs over interior roots of $Q_j$. The residues satisfy
$\lambda_{-r}=-\lambda_r$ by parity. We claim $\lambda_r>0$ for
$r>0$. This holds vacuously for $j=3$. Assuming the claim gives
$U_j'(z)\le0$ on the positive axis away from poles by pairing terms.
Now
$$
 C_{j-1}Q_{j-1}
 =\chi_j Q_{j-1}+\tfrac{j-1}{2}z Q_j-\tfrac14 Q_{j+1},
 \qquad \chi_j=\frac{j^2+j+2-(j-1)(j-2)z^2}{4}>0
$$
on $(-1,1)$. At $s$ as above,
$$
 \frac{V_{j+1}(s)}{Q_j(s)}
 =(s^2-1)U_j'(s)+2s+(1-s^2)\frac{C_{j-1}Q_{j-1}(s)}{Q_j(s)}>0.
$$
This proves the claim by induction since $Q_{j+1}'(s)/Q_j(s)>0$.
In particular the implicit derivative of the root $r>0$ in $v$ is
$-\lambda_r<0$.

## Two bounds at infinity and at zero

For $j\ge3$ one has
$$
 L_j\ge(15-j)/4,\qquad U_j(0)\ge-2j. \tag{2}
$$
Indeed $L_j$ is the logarithmic derivative at zero of
$v^{j-1}P_j(1;1/v)$, whose value at zero is $(j-1)!$ by the leading
coefficient of $Q_j$. At $x=y=1$ the lag operator on homogeneous
degree $j-1$ multiplies each coefficient by at most $(j+1)^2/4$.
The limiting coefficients after scaling are nonnegative by the
positive recurrence. Hence, for $j\ge3$,
$$
 L_{j+1}-L_j\ge 2/j-\frac{(j+1)^2}{4j(j-1)}\ge-1/4.
$$
Use $L_3=3$.

For the other bound put $T_j(x)=i^{-j}Q_j(ix)$,
$W_j(x)=i^{-j}V_j(ix)$ and $B=1+x^2$. Then $T_2=B$ and
$T_{j+1}=BT_j'$. All inequalities here are coefficientwise.
Factoring $T_j$ into factors $x$ and $x^2+b^2$ with $0<b\le1$
and differentiating gives $T_{j+1}\ge jxT_j$.
We also have $T_{j+2}\ge j(j+1)T_j/3$ for $j\ge2$. In fact,
$$
 T_j=(j-1)![t^{j-1}]\tan(t+\arctan x)
 =(j-1)! B[t^{j-1}]\sum_{k\ge1}x^{k-1}\tan^k t.
$$
The coefficients $a_k=[t^{2k+1}]\tan t$ obey $a_{k+1}\ge a_k/3$.
This holds for $k=0$ and follows inductively for $k\ge1$ from
$(2k+3)a_{k+1}=\sum_{r=0}^k a_r a_{k-r}\ge(2k+1)a_k/3+a_k$.
Apply the inequality to one factor in each power of $\tan t$.

For $j\ge4$ the recurrence becomes
$$
 W_{j+2}=BW_{j+1}'+2xT_{j+1}
 -\frac B4\left[T_{j+2}-2jxT_{j+1}
 +(j(j-1)x^2+j^2+3j+4)T_j\right].
$$
The subtracted term is bounded above by $2T_{j+2}$. Indeed
$x^2T_{j+2}\le(j+1)xBT_{j+1}$ by degree. Thus the first two
terms after multiplication by $B$ give at most
$T_{j+2}-(j-1)xBT_{j+1}\le T_{j+2}-j(j-1)x^2 BT_j$.
Use $BT_j\le4T_{j+2}/(j(j+1))$ to bound the rest.
The resulting multiplier $1/4+(j^2+3j+4)/(j(j+1))$ is at most two.
As $W_3,W_4,W_5$ have nonnegative coefficients by direct substitution,
induction gives $W_j\ge-2jT_j$, proving (2), also when $j$ is odd.

## Differentiating the determinant

Up to a nonzero constant depending only on $n$, with $e=2\lfloor n/2\rfloor$,
$$
 H_n^2\propto [t^{e/2}]\Gamma_e\ \operatorname{Res}(q_{n-1},q_n).
$$
Indeed replacing $q$ by $P$ changes the resultant by a constant
by the invertible linear change of homogeneous coordinates.
At each reciprocal root pair $\rho,1/\rho$ of $P_e$,
the product of the values of the odd row of degree $2l+1$
is $t^{-2l-1}\Gamma_{2l+1}(t)^2$ at $t=\rho/(1+\rho)^2$.
Taking the product over the pairs gives, up to sign,
$[t^{e/2}]\Gamma_e$ times the squared resultant of the two gamma
rows. Use the last-column expansion of $H_n$.
These identities hold polynomially, since they hold for all
sufficiently large $m$ by the direct induction.
The factor $[t^{e/2}]\Gamma_e$ is a constant multiple of $q_e(0)$.

Take $n\ge4$ and $j=n-1$. The root of $p_d$ near $1$ is
$1-2v^{d-1}(1-dv+O(v^2))$ for $d=j,j+1$ by $U_d(1)=d$.
Thus the two corresponding roots differ by
$2v^{n-2}(1-nv+O(v^2))$ up to sign, and likewise at $-1$.
After dividing $p_d$ by the two moving monic linear factors at the
endpoints, the remaining polynomial has value $Q_d/(z^2-1)$
and first variation $V_d/(z^2-1)$ at $v=0$.
All the remaining factors of the resultant are nonzero there by
strict interlacing in the interior. Counting powers of $v$ gives
$$
 2\deg H_n=n(n-2)+(n-1)^2+e-1-2(n-2).
$$
The leading coefficient is positive by strict interlacing at large $m$
and the usual Hurwitz sign criterion. Equivalently, the Euclidean
steps of the determinant proof have positive pivots by forward
induction, since dividing a pair of monic strictly interlacing
polynomials of opposite parity produces a negative remainder
with positive leading magnitude and strictly interlacing zeros.

Let $b$ denote the ratio of the second highest to highest coefficients
in $m$. Taking the first logarithmic derivative after removing powers
of $v$ gives
$$
 2b=2(n-1)+U_e(0)+\sum_s U_j(s)+\sum_r U_{j+1}(r), \tag{3}
$$
where $s,r$ are the interior roots of $Q_{j+1},Q_j$ respectively.
Indeed the two coinciding endpoint pairs contribute $-2n$,
their cross terms with the interior polynomials contribute
$2U_j(1)+2U_{j+1}(1)=4n-2$, and the opposite endpoint pairs
contribute zero. For the interior resultant vary each polynomial
separately, evaluating its logarithmic derivative at the roots
of the other.

Since $s$ ranges over the roots of $Q_j'$, partial fractions and
(1) give
$$
 \sum_s U_j(s)=(j-1)L_j-\sum_r\lambda_r Q_j''(r)/Q_j'(r)
 \ge(j-1)L_j-2(j-L_j).
$$
Here $\sum_r r\lambda_r/(1-r^2)=U_j(1)-L_j=j-L_j$.
Also
$$
 U_{j+1}(r)=\frac{V_j'(r)}{Q_j'(r)}
 -\chi_j(r)\frac{Q_{j-1}(r)}{Q_j'(r)}+\frac{r^2-1}4.
$$
The ratios $Q_{j-1}(r)/Q_j'(r)$ are positive by interlacing
and sum to $1/(j-1)$ by leading coefficients. Finally,
$$
 \sum_r\frac{V_j'(r)}{Q_j'(r)}=(j-2)L_j-2(j-L_j).
$$
To see this expand $V_j=Q_j U_j$ at each $r$.
The finite part of $U_j$ contributes $L_j+\sum_{t\ne r}\lambda_t/(r-t)$,
and the other term is $\lambda_r Q_j''(r)/(2Q_j'(r))$.
After summing, interior pairs cancel, leaving only
$\sum_r 2r\lambda_r/(r^2-1)$.

Putting these inequalities in (3) and using (2) gives
$$
 2b\ge -2n-2j+(2j+1)(15-j)/4
 -\frac{j^2+j+2}{4(j-1)}-\frac{j-2}4 .
$$
Since $D\ge j(j-1)+j/2$, we obtain
$2b+D/2\ge(10j^2-3j-11)/(4(j-1))>0$.
This proves $b+cD>0$ for $c\ge1/4$. The cases $H_2=m$ and
$H_3=m^2(m+2)$ are immediate.
