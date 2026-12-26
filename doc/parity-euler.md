# Eulerian recurrences with different even and odd steps

For $0<a\le1$, use falling factorials $u^{\underline j}$ and put
$$
 T_n(t)= t^{\underline{\lfloor n/2\rfloor}}
             (t+a)^{\underline{\lceil n/2\rceil}},\qquad
 F_n(x)=\sum_{t\ge0}T_n(t)x^t,\qquad
 p_n(x)=(1-x)^{n+1}F_n(x).
$$

**Proposition.** The polynomial $p_n$ has a zero of multiplicity
$\lfloor n/2\rfloor$ at the origin. Its remaining roots are simple
and negative. Consecutive rows interlace weakly. For $a=1$, the rows
starting at $n=1$ are [A136716](https://oeis.org/A136716).

## The two steps

Let $\theta=x\partial_x$. The factor gained by $T_n$ at step $n$
is $t+b_n$ with $b_{2h}=1-h$ and $b_{2h+1}=a-h$. Thus
$F_n=(\theta+b_n)F_{n-1}$. On passing to the numerator we get
$$
 p_0=1,\qquad
 p_n=(b_n+(n-b_n)x)p_{n-1}+x(1-x)p'_{n-1}.
$$
Writing $q_n=x^{-\lfloor n/2\rfloor}p_n$ gives $q_0=1$ and
$$
\begin{aligned}
 q_{2h}&=2h q_{2h-1}+(1-x)q'_{2h-1} &&(h\ge1),\\
 q_{2h+1}&=(a+(2h+1-a)x)q_{2h}+x(1-x)q'_{2h} &&(h\ge0).
\end{aligned}
$$
In particular $q_1=a+(1-a)x$. For $h\ge1$ the even step preserves
degree and the odd step increases it by one. Indeed,
$\deg q_{2h-1}\le h$ by induction. In the even step the leading
coefficient is multiplied by $2h-\deg q_{2h-1}>0$, and in the odd
step by $2h+1-a-\deg q_{2h}>0$.

Suppose the previous polynomial has simple negative zeros and positive
leading coefficient. In the even step, the new value at each old root
has the sign of the old derivative. Thus there is a new root in every
gap and one to the left of the smallest root for positive degree.
In the odd step the signs reverse, giving a root in every gap and one
on each side, since $q_{2h+1}(0)=a q_{2h}(0)>0$. For a constant
previous polynomial the conclusion follows directly. These roots
exhaust the degrees. Restoring powers of $x$ gives weak interlacing.
In an even step the extra zero at the origin lies to the right of
all roots of $q_{2h-1}$.

## Eliminating the parity dependence

Although $b_n$ depends on parity, the following recurrence does not.
For $n\ge2$ write
$$
 A_n=\frac{2+(n-1)(2a+4-n)}4,\qquad v_n=n-\tfrac12.
$$
Then
$$
 p_n=\frac{x}{2}p_{n-1}
 +x\big(A_n+((n-1)v_n-A_n)x\big)p_{n-2}
 +v_n x^2(1-x)p'_{n-2}.
$$

Indeed $T_n(0)=0$ for $n\ge2$ and
$T_n(t) = t(t+a)T_{n-2}(t-1)$ for $t\ge1$.
Consequently
$$
 F_n=x(\theta+1)(\theta+a+1)F_{n-2}
     =(\theta+b_n)(\theta+b_{n-1})F_{n-2}.
$$
Subtract $x$ times the second expression from the first. Since
$$
 (u+1)(u+a+1)-(u+b_n)(u+b_{n-1})
 =v_n u+A_n+\tfrac12(u+b_{n-1})
$$
for both parities, the result is
$(1-x)F_n=x(v_n\theta+A_n)F_{n-2}+(x/2)F_{n-1}$.
Multiplication by $(1-x)^n$ gives the displayed lag-two rule.

## Excedances on the odd letters

A permutation of $1,3,\ldots,2n-1$ has a nonexcedance at position $i$
if its letter $2j-1$ satisfies $2j-1\le i$. These allowed cells form a
Ferrers board. In order of decreasing $j$, the column heights are
$d_k=\max(0,2k-n)$ for $1\le k\le n$, and the sets of allowed rows
are nested.

Add $t$ full rows and place one rook in each column with no two in the
same row. Counting from the shortest column gives
$$
 \prod_{k=1}^n(t+d_k-k+1)
 =t^{\underline{\lfloor n/2\rfloor}}(t+1)^{\underline{\lceil n/2\rceil}}
 =\sum_j r_j t^{\underline{n-j}},
$$
where $r_j$ counts placements of $j$ rooks on the original board.
For the last equality, first choose the rooks in the original rows.
Summing in $t$ and multiplying by $(1-x)^{n+1}$ now gives
$$
 p_n(x)=\sum_j r_j(n-j)! x^{n-j}(1-x)^j
 \qquad(a=1).
$$
A placement on the original board extends to $(n-j)!$ permutations.
For each fixed permutation the sum over subsets of its nonexcedances
contributes a factor $x+(1-x)=1$ at every nonexcedance and $x$ at
every excedance. This proves the claimed identification.

## Recognition

The checker accepts $P_{i+j}(x)=L r^j p_{N+j}(cx)$ with $L,r\ne0$,
$c>0$ and $N\ge0$. The ratio of the cubic and quadratic coefficients
of the derivative multiplier gives $-c$. The first lag gives $cr/2$.
The quadratic coefficient of the derivative multiplier is then
$c r^2(N+j-1/2)$, determining $N$. The linear coefficient of the
other lag-two multiplier determines $a$. The checker compares all
three polynomial multipliers after clearing denominators and verifies
that the input denominator is nonzero throughout the rule range.
It generates every seed by the two first-order steps, recovering $L$
from the first row. The largest allowed seed order is 64.

```sh
polytool oeis info A136716 --json | jq .recurrence_data |
  polytool recurrence prove --explain
```
