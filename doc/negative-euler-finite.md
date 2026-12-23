# Certifying exterior zeros from a single row

Fix $m\ge1$ in the [negative lag Eulerian recurrence](negative-euler-lag.md).
Write $a_{n,k}=[x^k]P_n(x)$, $h_k=1+mk$, $b_k=h_k/h_{k-1}$
and $S_{n,k}=a_{n,k}/a_{n,k-1}$ for $1\le k\le n$.

**Theorem.** Suppose $1\le J<N$ and the following two tests pass
in row $N$.
$$
 S_{N,J+1}\ge256(N+2/m),\qquad
 2a_{N,j}^2\ge9a_{N,j-1}a_{N,j+1}\quad(1\le j\le J).
$$
For **every** $n\ge N$, the $J$ zeros of $P_n$ nearest zero
are simple, negative, and interlace those of the next row strictly.
Writing their positive moduli as $\xi_{n,j}$ in increasing order,
$$
 0<\xi_{n+1,1}<\xi_{n,1}<\xi_{n+1,2}<\cdots
 <\xi_{n+1,J}<\xi_{n,J}<1 .
$$
Reciprocity gives the corresponding conclusion for the $J$ zeros
of largest modulus.

The Rust function [negative_lag_euler_interlacing_bound](library.md#eulerian-rows-with-negative-lag)
returns the largest such $J$, or zero if none passes. For example
the following entries are bounds **at each end**.

| First degree $N$ | $m=1$ | $m=2$ | $m=3$ | $m=4$ | $m=5$ |
|---:|---:|---:|---:|---:|---:|
| 60 | 4 | 4 | 5 | 5 | 5 |
| 100 | 7 | 7 | 7 | 7 | 7 |
| 460 | 16 | 16 | 17 | 17 | 17 |
| 1000 | 24 | 25 | 25 | 25 | 25 |

The [earlier computation](https://github.com/PerAlexandersson/RealRooted/issues/2506#issuecomment-7185253357)
covered ten at each end from degree 460 for $m=2,3,4,5$. The
[asymptotic theorem](negative-euler-edge.md) has a larger range for
large $n$ but does not specify a starting degree. Even $m=1$ passes
the finite test despite having [many nonreal zeros](negative-euler-threshold.md).

## Propagation of the inequalities

Use the [coefficient ratio inequalities](negative-euler-edge.md#ratios-on-the-coefficient-lattice).
The ratios $S_{n,k}$ decrease strictly in $k$, and
$$
 \frac{S_{n+1,k}}{S_{n,k}}
 =\frac{R(n+1-k,k)}{R(n+2-k,k-1)}> b_k.
$$
Since $b_k\ge 1+1/k$ and $k\le J+1\le N$, this gives
$S_{n,k}\ge256(n+2/m)$ for $n\ge N$, $1\le k\le J+1$.
For any $1\le k\le n$,
$$
 1\le\frac{a_{n+1,k}}{h_k a_{n,k}}
 \le 1+\frac{h_{n+1-k}}{h_k S_{n,k}}.
$$
The first inequality uses $R\ge h_k$ in column $k$ and the second
drops the subtracted term. For fixed $k\le J+1$ the total increase
of $\log(a_{n,k}/h_k^n)$ from row $N$ onwards is thus at most
$$
 \sum_{d\ge0}\frac{h_{N+d+1-k}}{h_k S_{N,k} b_k^d}
 =\frac{N+2/m}{S_{N,k}}\le\frac1{256}.
$$
Column zero has no increase. Since $h_j^2>h_{j-1}h_{j+1}$, the
second test implies
$$
 Q_{n,j}:=\frac{S_{n,j}}{S_{n,j+1}}
 \ge \tfrac92 e^{-2/256}>\tfrac{17}4\qquad (1\le j\le J).
$$

## The separating circles

For $1\le j\le J$ put
$\rho_{n,j}=1/\sqrt{S_{n,j}S_{n,j+1}}$ and $\rho_{n,0}=0$.
These radii are strictly increasing in $j$, decreasing in $n$,
and smaller than one. On $x=\rho_{n,j}e^{i\theta}$, divide $P_n(x)$
by $a_{n,j}x^j$. On each side of its constant term one, the
successive absolute terms $w_1,w_2,\ldots$ start at
$u=Q_{n,j}^{-1/2}\le2/\sqrt{17}$ and decrease by a factor at most
$u<1/2$ by log-concavity. Append zeros to either finite list.

For each list,
$$
 \sum_{\ell\ge1} w_\ell\cos(\ell\theta)\ge-u.
$$
Indeed, adjoining $w_0=2u$ makes the list convex. The trigonometric
polynomial $w_0+2\sum_{\ell\ge1}w_\ell\cos(\ell\theta)$ is the sum of
$$
 (w_s-2w_{s+1}+w_{s+2})
 \left|\sum_{\ell=0}^s e^{i\ell\theta}\right|^2
$$
over $s\ge0$, by telescoping. Thus the normalized polynomial has
real part at least $1-2u>0$ and modulus at most $(1+u)/(1-u)$.
In particular its winding number is zero and
$$
 \frac{P_n(\rho_{n,j})}{|P_n(x)|}
 \le\frac{1+u}{(1-u)(1-2u)}<100.
$$
The argument principle gives exactly $j$ zeros inside the circle.
Each successive annulus therefore contains one simple negative
zero, by conjugation and coefficient positivity.

## The direction of interlacing

As in the [asymptotic argument](negative-euler-edge.md#comparing-consecutive-rows),
$$
 0\le D=P_{n+1}-P_n-mxP_n'\le h_n xP_n
$$
coefficientwise. On every separating circle,
$|D/P_n|\le100 h_n\rho_{n,j}\le100m/256$. Apply the residue theorem
to $D/(xP_n)$ on the $j$-th annulus. At zero this quotient has a
removable singularity. For $\zeta=-\xi_{n,j}$ we get
$$
 \left|\frac{P_{n+1}(\zeta)}{\zeta P_n'(\zeta)}-m\right|
 \le200m/256<m.
$$
Thus $P_{n+1}(\zeta)$ has sign $(-1)^j$.

To identify the indices in the next row, observe that
$S_{n+1,k}/S_{n,k}\le b_k e^{1/256}$ by the total increase bound
for column $k$ and nondecrease for column $k-1$. For $2\le k\le J+1$
we have $b_k\le2$. Thus for $1\le j<J$,
$$
 \rho_{n+1,j+1}\ge \rho_{n,j+1}/(2e^{1/256})
 >\rho_{n,j}
$$
because $\rho_{n,j+1}/\rho_{n,j}=\sqrt{Q_{n,j}Q_{n,j+1}}>17/4$.
Consequently the number of zeros of $P_{n+1}$ closer to zero than
$\zeta$ is between $j-1$ and $j+1$ for $j<J$. All are real and
simple, so its parity forces exactly $j$. For $j=J$, all of the
first $J-1$ zeros of the next row lie inside $\rho_{n,J-1}$.
The sign at $\zeta$ forces at least one further real zero before
$\zeta$, so $\xi_{n+1,J}<\xi_{n,J}$. This proves the theorem.
