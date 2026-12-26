# Eulerian rows with a binomial row removed

Let $E_{n+1}(x)$ count permutations of $n+1$ by descents, so $E_1=1$
and
$$
 E_{n+1}=R_n E_n,\qquad
 R_n=1+nx+x(1-x)\partial_x .
$$
Put $X_n=E_{n+1}-(1+x)^n$. These polynomials vanish for $n=0,1$.
The rows of [A290448](https://oeis.org/A290448) are $X_n/2$.

**Proposition.** For $n\ge2$ the polynomial $X_n$ has degree $n-1$
with a simple zero at zero. The remaining zeros are simple and
negative, and $X_n/x$ strictly interlaces $X_{n+1}/x$.

## Removing the endpoint coefficients

Write $y=x/(1+x)^2$ and $E_{n+1}(x)=(1+x)^n G_n(y)$.
The Eulerian recurrence gives $G_0=1$ and
$$
 G_{n+1}=(1+2ny)G_n+y(1-4y)G_n'.
$$
In particular $G_n(0)=1$. Its linear coefficient satisfies
$L_{n+1}=2L_n+2n$, so $L_n=2^{n+1}-2n-2$. For $n\ge2$ let
$$
 Q_n(y)=\frac{G_n(y)-1}{L_n y},\qquad \alpha_n=\frac{2n}{L_n}.
$$
Thus $Q_2=Q_3=1$, $Q_4=1+16y/22$ and
$$
 Q_{n+1}=\frac{(2+(2n-4)y)Q_n+y(1-4y)Q_n'+\alpha_n}{2+\alpha_n}.
$$
We will prove that $\deg Q_n=\lfloor n/2\rfloor-1$, its roots are
simple and negative, and the roots of $Q_n$ and $Q_{n+1}$ strictly
alternate whenever $Q_{n+1}$ is nonconstant. The rightmost zero then
belongs to the later row.

## Signed residues with a growing bound

Suppose $n\ge4$ and $Q_n$ has the asserted degree and roots $-a_i$.
Write
$$
 \frac1{Q_n(y)}=\sum_i\frac{a_i p_i}{y+a_i},
 \qquad p_i=\frac1{a_i Q_n'(-a_i)},\qquad M_n=\sum_i |p_i|.
$$
Since $\sum_i p_i=1$, we have $p_i\le (1+M_n)/2$.
The positive and negative parts have masses $(M_n+1)/2$ and
$(M_n-1)/2$, hence $\sum_i p_i^2\le(1+M_n^2)/2$.
The recurrence gives
$$
 F(y)=\frac{Q_{n+1}(y)}{Q_n(y)}
     =1+\beta y+\sum_i H_i\frac{y}{y+a_i},\qquad
 H_i=\frac{1+4a_i-\alpha_n p_i}{2+\alpha_n},\qquad
 \beta=\frac{2n-4-4\deg Q_n}{2+\alpha_n}.
$$
If $\alpha_n(1+M_n)/2<1$, then $H_i>0$.
Consequently $F$ increases strictly between its poles. It has a
zero between each consecutive pair of poles and one between the
rightmost pole and zero. Exactly when $n$ is odd, $\beta>0$ and
there is one additional zero to the left of the first pole.
This proves alternation and the degree claim for the new row.

We adapt the [signed residue argument](signed-residues.md) to
the steps of equal degree. At each zero $s$ of $F$, put
$$
 z_i(s)=\frac{s}{s+a_i},\qquad
 w_s=\frac1{-s F'(s)}.
$$
The vectors $\sqrt{w_s}(1,(\sqrt{H_i}z_i(s))_i)$ are orthonormal.
Indeed, subtracting $F(s)/s=F(t)/t=0$ at distinct zeros gives
$1+\sum_i H_i z_i(s) z_i(t)=0$. Differentiation gives
$1+\sum_i H_i z_i(s)^2=-sF'(s)$. Thus the matrix with these rows
is a contraction, even when it has fewer rows than columns.
Applying it to the first coordinate vector gives $\sum_s w_s\le1$.
Applied to $(1,(-p_i/\sqrt{H_i})_i)$ it gives entries
$\sqrt{w_s}/Q_n(s)$. The new signed weights are
$q_s=1/(-sQ_{n+1}'(s))=w_s/Q_n(s)$, so Cauchy–Schwarz gives
$$
 M_{n+1}^2\le\sum_s q_s^2/w_s
 \le 1+\sum_i p_i^2/H_i
 \le 1+\frac{(2+\alpha_n)(1+M_n^2)}
             {2(1-\alpha_n(1+M_n)/2)} .
$$

At $n=4$ we have $M_4=1$ and $\alpha_4=4/11$, giving $M_5<3$.
For $n\ge5$ we maintain $M_n\le K_n=3(3/2)^{n-5}$.
Since $L_{n+1}>2L_n$ for $n>0$, both $\alpha_n$ and $\alpha_n K_n$
are decreasing for $n\ge5$. They are at most $5/26$ and $15/26$
respectively. Hence $\alpha_n(1+M_n)/2\le10/26<1$, and
$$
 M_{n+1}^2\le 1+\frac{57}{32}(1+K_n^2)
      \le \frac94 K_n^2=K_{n+1}^2 ,
$$
where the last inequality uses $K_n\ge3$. This completes the induction.

Finally,
$$
 X_n(x)=L_n x(1+x)^{n-2} Q_n\left(\frac{x}{(1+x)^2}\right).
$$
Each negative zero of $Q_n$ gives one simple zero on each side of
$-1$ on the negative axis. The substitution is decreasing on
$(-\infty,-1)$ and increasing on $(-1,0)$. For odd $n$ there is
also a simple zero at $-1$. The order of the zeros on the two
branches therefore gives strict interlacing after division by $x$.

## Exact recognition

Since $X_n-R_n X_{n-1}=2(n-1)x(1+x)^{n-2}$ for $n\ge2$, we have
$$
 (n-2)(X_n-R_n X_{n-1})=(n-1)(1+x)(X_{n-1}-R_{n-1}X_{n-2})
 \qquad(n\ge3).
$$

The checker accepts shifted indices and rows
$P_{b+j}(x)=C r^j X_{N+j}(cx)$ with $C,r\ne0$, $c>0$.
Here $b$ indexes the first nonzero row and $N$ is its degree plus one.
One or both of the initial zero rows may precede $X_2$.
After dividing by the left-hand factor, the lag-one derivative
coefficient is $r x(1-cx)$, which determines $r$ and $c$.
The linear coefficient of the first nonzero row determines $C$.
The checker generates both the Eulerian and binomial rows independently
to verify all seeds, through degree parameter at most 64.

It compares all four terms of the lag-two identity as polynomials in
the index and $x$ after clearing denominators. The first computed
degree parameter exceeds two, and the input left-hand factor must
be nonzero for every computed index. This proves equality for the
entire range. The report excludes the initial zero rows and records
weak interlacing because all remaining rows share the zero at zero.

## Levels of the binomial Eulerian polynomials

Define $F_0=1$, $F_1=1+x$ and
$$
 F_{n+1}=R_{n+1} F_n-nxF_{n-1}\quad(n\ge1).
$$
These are the binomial Eulerian rows. Indeed, writing $E_0=1$,
we have $F_n=\sum_{j=0}^n\binom nj x^j E_j(1/x)$.
To check this, write $A_j=x^j E_j(1/x)$. Reversal of the Eulerian
recurrence gives $A_{j+1}=(j+1)xA_j+x(1-x)A_j'$.
Use Pascal's identity, followed by
$\sum_j (n-j)\binom nj A_j=n F_{n-1}$.

**Proposition.** For every real $m\ge1$ the polynomial
$$
 Y_n=m F_n-(m-1)(1+x)^n
$$
has $n$ simple negative zeros and strictly interlaces $Y_{n+1}$.
The case $m=1$ gives A046802, and $m=2,3,4,5$ give A168287 through A168290.

Write $F_n=(1+x)^n G_n(y)$, again with $y=x/(1+x)^2$. Here
$$
 G_{n+1}=(1+2ny)G_n+y(1-4y)G_n'-nyG_{n-1}.
$$
Fix $\theta=1-1/m$, let $\varepsilon=1-\theta>0$, and put
$f_n=G_n-\theta$. The recurrence acquires the term $n\theta y$.
We prove that $f_n$ has $\lfloor n/2\rfloor$ simple negative roots
alternating strictly with those of $f_{n+1}$, the rightmost root
belonging to the later row. The cases through $n=4$ follow from
$$
 f_0=f_1=\varepsilon,\quad f_2=\varepsilon+y,\quad
 f_3=\varepsilon+4y,\quad f_4=\varepsilon+11y+5y^2
$$
and $f_4(-\varepsilon/4)<0$.

### Evaluating at the zero of the derivative multiplier

At $y=1/4$ the derivative drops out. Write $U_n=G_n(1/4)$, so
$$
 U_{n+1}=(1+n/2)U_n-(n/4)U_{n-1}.
$$
Since $U_0=U_1=1$, induction gives $U_n/U_{n-1}>n/2$ for
$n\ge1$. Thus for $n\ge4$,
$n f_{n-1}(1/4)/f_n(1/4)<2$.

Assume the alternation through $f_n$ and denote its zeros by $-a_i$.
The partial fractions
$$
 \frac{f_{n-1}(y)}{f_n(y)}=b+\sum_i\frac{u_i}{y+a_i},
 \qquad \frac1{f_n(y)}=\sum_i\frac{v_i}{y+a_i}
$$
have $b\ge0$, $u_i>0$ by alternation, and $v_i=1/f_n'(-a_i)$.
Put $r_i=nu_i/(1+4a_i)$. Evaluation at $1/4$ gives
$nb+4\sum_i r_i<2$. The recurrence yields
$$
 \frac{f_{n+1}(y)}{f_n(y)}
 =1+\beta y+\sum_i H_i\frac{y}{y+a_i},\quad
 \beta=2n-4\deg f_n-nb,\quad H_i=(1+4a_i)(1-r_i)+n\theta v_i.
$$
For even $n$ we have $b=0$ and $\beta=0$. For odd $n$ we have
$\beta=2-nb>0$. Since $\deg f_n\ge2$, $\sum_i v_i=0$. Write
$\tau_n=\sum_{v_i<0}|v_i|=\sum_{v_i>0}v_i$.
As long as $n\tau_n<1/2$, we have $H_i>0$, giving the next
degree and alternation as in the first proof.

### A contraction for the residues

Use the orthonormal rows above for the ratio $f_{n+1}/f_n$ and
the column $(0,(v_i/\sqrt{H_i})_i)$. At a new zero $s$ the new
residue equals $-s w_s/f_n(s)=-w_s\sum_i v_i z_i(s)$.
Cauchy–Schwarz and $\sum_s w_s\le1$ imply
$$
 4\tau_{n+1}^2\le\sum_i\frac{v_i^2}{H_i}
 \le \tau_n^2\left(\frac1{1-r_+}
                   +\frac1{1-n\tau_n-r_-}\right)
 \le \tau_n^2\left(1+\frac1{1/2-n\tau_n}\right),
$$
where $r_+,r_-$ are the sums of $r_i$ over positive and negative
$v_i$. In the middle step we bounded the sum of squares in either
group by $\tau_n^2$. The last step maximizes a convex function
on $r_++r_-\le1/2$, $r_\pm\ge0$. The largest vertex value occurs at
$r_-=1/2$.

For $n\ge9$ maintain $n\tau_n\le1/25$. The right side gives
$\tau_{n+1}^2/\tau_n^2\le73/92<(9/10)^2$, which proves the
next bound.

### Initial bounds uniform in the level

For $4\le n\le9$ the table gives intervals $[l,u]$ for $a_i$
at each negative slope and lower bounds $B$ for $-G_n'(-a_i)$.
All decimals are exact.

| $n$ | $(l,u,B)$ |
| --- | --- |
| 4 | $(2,2.3,9)$ |
| 5 | $(0.55,0.61,20)$ |
| 6 | $(0.24,0.27,40)$ |
| 7 | $(0.12,0.14,64)$ |
| 8 | $(0.07,0.08,130)$, $(5.22,5.24,10000)$ |
| 9 | $(0.043,0.047,290)$, $(1.42,1.43,10000)$ |

Indeed $G_n(-l)<0$ and $G_n(-u)>1$ in each interval. For the
derivative bound, evaluate positive terms of $-G_n'(-a)$ at $l$
and negative ones at $u$. These finite calculations use the displayed
recurrence and are [checked over the rationals](../tests/integration/eulerian_residual.rs).
Once alternation is proved through row $n$, there are exactly
$\lfloor\deg f_n/2\rfloor$ negative slopes, so the intervals
account for all of them. In increasing order of $n$ the bounds
$n\tau_n\le n\sum 1/B<1/2$ prove the next alternation. At $n=9$
the bound is below $1/25$, starting the contraction.

Finally $Y_n=m(1+x)^n f_n(x/(1+x)^2)$. The same two branches
as before give strict interlacing. For even $n$ the two gamma rows
have equal degree and the later polynomial has an extra root at $-1$.
For odd $n$ the earlier polynomial has that root, while the later
gamma polynomial has one more root and brackets all the earlier ones.
The constant and linear cases follow directly.

### Recognizing the level

Let $V_n=Y_n-R_nY_{n-1}+(n-1)xY_{n-2}$. Then
$V_n=(m-1)(n-1)x(1+x)^{n-2}$, so
$(n-2)V_n=(n-1)(1+x)V_{n-1}$ for $n\ge3$.
The checker compares all three lags exactly. For $m=1$ it also accepts
the shorter defining recurrence of $F_n$. As before it allows
scales $C r^j$, substitution $cx$ and an arbitrary starting degree.
After normalizing the constant term to one and removing the argument
scale, the linear coefficient $n+m(2^n-n-1)$ determines $m$ in any degree
$n\ge2$. Every seed is checked against the two defining recurrences.
The same bound of 64 on the last seed's degree parameter applies.
