# The first twenty squared roots in every degree

**Theorem.** For $m=2,3,4,5$ and every $n\ge2$, all the
[three-row root inequalities](negative-euler-trajectories.md#an-elementary-criterion)
hold at every rank $1\le j\le\min(20,\lfloor n/2\rfloor)$.
The comparisons are strict apart from the two padded zeros at
$j=n/2$. This uses only the roots at the stated ranks and the
next rank of row $n+1$ when required. For $j=1$ the result holds
for [every real parameter $m\ge2$](negative-euler-trajectories.md#the-outermost-rank-in-every-degree).

The main point is a finite test for each rank. Once the coefficient
ratios in one row pass it, no further curvature calculations are
needed at that rank.

## Propagation from a single row

Use the [column notation](negative-euler-finite.md#propagation-of-the-inequalities)
$$
 S_{r,j}=\frac{[x^j]P_r}{[x^{j-1}]P_r},\qquad
 D_{r,j}=\frac{S_{r,j+1}}{S_{r,j}},\quad
 h_j=1+mj,\quad \lambda_j=h_j/h_{j-1},\quad
 B_j=\lambda_j/\lambda_{j+1},\quad \eta=1/m.
$$

**Lemma.** Take any real $m\ge2$, $j\ge2$, $N\ge2j+2$ and set
$D=D_{N,j}$ and $\epsilon=(N+1)/S_{N,j+1}$. Suppose
$$
 D+\epsilon\le\frac{1}{256(j+1)^5},\qquad
 \frac{D_{N,j-1}}{D}
 \left(\frac{j+\eta}{j-1+\eta}\right)^4\le\frac{j}{j+1}.         \tag{1}
$$
Suppose also $D_{N,i}\le1/8$ for $1\le i<j$.
Then for every $n>N$ the squared root of rank $j$ increases
strictly, is strictly convex, and is strictly log-concave across
rows $n-1,n,n+1$. The next root of row $n+1$, if present as a
negative real zero with modulus below one, satisfies $c_{j+1}<a_j$.

**Proof.** Write $r=N+t$, $t\ge0$, and put
$$
 q=D B_j^{-t},\qquad p=D_{N,j-1}B_{j-1}^{-t}.
$$
Thus $p\le q$ since $B_{j-1}>B_j>1$.
For $k\le j+1$ the total increase in the log of the $k$th
coefficient divided by $h_k^r$, starting in row $N$, is at most
$\epsilon$ by the column bounds. For $k\le j$ the bound improves
to $D\epsilon$, since $S_{N,k}\ge S_{N,j}$. Also
$S_{r,k}\ge S_{N,k}\lambda_k^t$. It follows that
$$
 \begin{aligned}
 &|\log(D_{r,j}/q)|,\ |\log(D_{r,j-1}/p)|\le 2\epsilon,\\
 &0\le \log(S_{r,j}/(S_{N,j}\lambda_j^t))
       \le D\epsilon,\qquad 1/S_{r,j}\le q\epsilon .
 \end{aligned}
$$
For the last inequality use $\lambda_j>B_j$.
All the $D_{r,i}$ for $1\le i\le j$ are at most
$e^{2\epsilon}/8<1/5$. Thus the
[separating circles](negative-euler-finite.md#the-separating-circles)
of radii $\rho_{r,i}=(S_{r,i}S_{r,i+1})^{-1/2}$ locate the
first $j$ simple negative zeros.

We claim that
$$
 \log u_{r,j}
   =\log S_{N,j}+t\log\lambda_j+p-q+E_r,\qquad
 |E_r|\le 50D(D+\epsilon).                                      \tag{2}
$$
For $|y-1|\le4q$, divide $P_r(-y/S_{r,j})$ by its term of degree
$j-1$. The normalized polynomial is
$$
 1-y-D_{r,j-1}/y+D_{r,j}y^2+R,\qquad |R|\le3q^2.
$$
Indeed the omitted tails alternate and decrease, with first
magnitudes bounded by $D_{r,j-1}^2/y^2$ and $D_{r,j}^2 y^3$
by log-concavity. Missing terms count as zero. The expression
has opposite signs at $1-4q$ and $1+4q$, both strictly in the
annulus for rank $j$ after division by $S_{r,j}$.
At the zero, $|\log y-y+1|\le9q^2$ and
$$
 |D_{r,j}y^2-q|+|D_{r,j-1}/y-p|
       \le16q^2+7q\epsilon.
$$
These estimates use $q,\epsilon<1/10000$ and
$e^{2\epsilon}-1\le3\epsilon$. Since
$\log u_{r,j}=\log S_{r,j}-\log y+2\log(1-y/S_{r,j})$
and the last term has absolute value at most $3q\epsilon$, the
claimed bound follows.

For the second difference at $n=r+1$ we need an error decaying
with $t$. Recenter the affine term at row $r$. In rows
$r,r+1,r+2$ replace it by $\log S_{r,j}+i\log\lambda_j$ for
$i=0,1,2$. The new column error is at most
$$
 (r+1)/S_{r,j}\le D\epsilon(1+t/(N+1))\lambda_j^{-t}
 \le q\epsilon
$$
because $\lambda_j/B_j=\lambda_{j+1}\ge1+1/(j+1)$.
All remaining errors in the calculation were bounded by
$28q^2+10q\epsilon$ or less, and the same bounds apply in the
other two rows. Thus the new errors are bounded by $50q(D+\epsilon)$.
Explicitly the correction in row $r+i$ is
$p B_{j-1}^{-i}-q B_j^{-i}$, using the original $p,q$ at row $r$.

Since $1-B_k^{-1}=(k+\eta)^{-2}$, this gives
$$
 \log\frac{u_{r,j}u_{r+2,j}}{u_{r+1,j}^2}
 \le\frac p{(j-1+\eta)^4}-\frac q{(j+\eta)^4}+200q(D+\epsilon)
 \le-\frac q{(j+1)^5}+200q(D+\epsilon)<0
$$
by (1) and $p/q\le D_{N,j-1}/D$. Also (2) bounds the error
from the affine term by $2D$. The roots increase in the squared
coordinate, and
$$
 \frac{u_{r,j}+u_{r+2,j}}{u_{r+1,j}}
 \ge e^{-4D}(\lambda_j+\lambda_j^{-1})>2
$$
since $\lambda_j\ge1+1/j$ and $\lambda_j+\lambda_j^{-1}\ge
2+1/(j(j+1))$. Finally
$$
 u_{r+2,j+1}<1/\rho_{r+2,j}
 =S_{r+2,j}\sqrt{D_{r+2,j}}
 \le 4 e^{3\epsilon} S_{r,j}\sqrt D < u_{r,j}
$$
whenever the next root exists as in the statement. Here
$\lambda_j\le2$ and the estimate at $y$ gives
$u_{r,j}>S_{r,j}/2$. This proves the lemma.

## Finite calculation

Use $N_j=20(j+1)^2$ for $2\le j\le20$.
The [integer check](../scripts/check-negative-euler-prefix.py)
verifies (1) in row $N_j$ and the desired root comparisons for
$2j\le n\le N_j$ at each rank. The auxiliary condition for $i<j$
follows inductively. At rank one we have $D_{r,1}<2/25$ for
$r\ge2$ by the outermost root proof. At each subsequent rank $i$
the bound $D_{r,i}\le D_{N_i,i}e^{2\epsilon_i}<1/8$ holds for
$r\ge N_i$ by (1) and the column estimate above.
The needed roots and interlacing through degree 1000 follow from
the [integer sign check](negative-euler-eventual.md#a-finite-check).
From degree 1000 use [explicit exterior interlacing](negative-euler-effective-edge.md),
which supplies at least 25 ranks. In particular all comparisons
two rows apart use roots known to exist.

Run from the repository root with Python 3.9 or later.

```sh
python3 scripts/check-negative-euler-prefix.py
```

Here are details of the exact root checks. Enclose each $\xi_{r,j}$
between two dyadics, using the previous row's intervals to stay
inside its strict interlacing gap. At the ends of the list use zero
or one when the corresponding previous zero is absent. Newton steps
only suggest intervals. The checker requires the correct signs at
both endpoints or uses bisection with the same sign checks. Thus
each interval identifies its rank by induction.

For speed evaluate $P_r(-w/2^e)$ for $0\le w\le1$ with a common
power of two scaling the coefficients, chosen to retain 200 bits
at index $j$. Floor each scaled coefficient. After the first zero
floor beyond $j$, the rest can be discarded since log-concavity
bounds each of them before flooring by one. Every multiplication
by $w$ in Horner evaluation is also rounded down. No existing error
is amplified, so $3(r+1)$ bounds the total absolute error. The
calculation retains coefficients through degree 90 and fails if
this cutoff is insufficient. Finally use monotonicity on $(0,1)$
and evaluate $\xi^{-1}-2+\xi$ in units of $2^{-90}$, flooring
the two positive terms separately and allowing two units for the
upper bound. All comparisons use the unfavorable endpoints.
