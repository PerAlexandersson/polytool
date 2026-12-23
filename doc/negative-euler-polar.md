# Compatibility in the four-state argument

The [candidate proof for A157153](https://github.com/PerAlexandersson/RealRooted/issues/2967)
uses a four-state recurrence at $m=2$. Its implication from
compatibility to ordered interlacing in Section 6 fails on these
very rows. This leaves real-rootedness of the original family open.

## Why the distinction matters

Write $W(f,g)=f'g-fg'$. The argument in Section 3 asks whether
compatibility, $g(0)>f(0)>0$ and $g(1)=f(1)$ imply $W(f,g)\ge0$.
Already
$$
 f=9(x+1)(x+4),\qquad g=10(x+2)^2
$$
satisfy all three assumptions. Indeed $x+2$ is a common interlacer.
But $W(f,g)=90(x+2)(2-x)$ changes sign even on the positive axis.

## A reciprocal example from the recurrence

For the [negative-lag rows](negative-euler-lag.md) at $m=2$ set
$$
 X_n=P_n-x(n-x\partial_x)P_{n-1},\quad
 Y_n=x^{n-1}X_n(1/x),\qquad
 h=X_n',\quad k=x^{n-2}h(1/x).
$$
At $n=15$, the roots of $Y_n$ and $X_n$ strictly alternate,
starting with $Y_n$ on the left. Moreover $h,k$ are compatible.
In fact, both have alternating signs starting with a negative sign at
$$
 -3000,\ -200,\ -30,\ -9,\ -4,\ -2,\ -5/4
$$
followed by their reciprocals in reverse order. Thus every nonzero
nonnegative combination has all thirteen zeros negative and simple.
Also $k(0)>h(0)>0$ and $k(1)=h(1)$. Nevertheless
$$
 (h,h',k,k')(-1)=
 (14566086144,29968941022720,-14566086144,30158300142592),
$$
giving $W(h,k)(-1)=-875818574414997536636928$, whereas
$W(h,k)(0)>0$. This disproves (6.3).

Put $t=x/(1+x)^2$ and let $G_n$ denote the gamma polynomial of $P_n$.
In the notation of (4.6) and (4.7) the symmetric decomposition is
$$
 \frac{k-h}{1-x}=(1+x)^{n-3}\Delta_{n+1}(t),\qquad
 h-x\frac{k-h}{1-x}=(1+x)^{n-2}G_n'(t).
$$
At $n=15$, evaluation of the first identity at $x=-1$ after
clearing the substitution gives $[t^6]\Delta_{16}=-14566086144$.
This contradicts the asserted coefficient nonnegativity in Section 6.
The interlacing in (6.4) itself fails at $n=22$. At $t=-45$ the
signs of $(G'_{22},G''_{22},\Delta_{23},\Delta'_{23})$ are
$(+,-,+,+)$, so $W(G'_{22},\Delta_{23})(-45)<0$.

Run the [integer and rational checks](../scripts/check-negative-euler-polar.py)
from the repository root with Python 3.

```sh
python3 scripts/check-negative-euler-polar.py
```

## A weaker sign condition that would suffice

Adding the state decompositions gives exactly
$$
 G_{n+1}=(1+2nt)G_n+2t\big((1-2t)G_n'+t\Delta_{n+1}\big).
$$
Suppose $G_n$ has full degree and simple negative zeros. At its zeros
$r$ it would suffice to prove
$$
 \frac{\Delta_{n+1}(r)}{G_n'(r)}<2-1/r.
$$
This gives $G_{n+1}(r)/G_n'(r)<0$. Together with $G_{n+1}(0)=1$
it puts one root in each gap up to zero. When $n$ is odd, one
also needs the leading coefficient $[t^{(n+1)/2}]G_{n+1}$ to be
positive to get the last root to the left. These conditions give
strict interlacing of the original rows by the
[change of variable](negative-euler-homotopy.md#the-determinant).
The counterexamples above do not decide these weaker inequalities.
