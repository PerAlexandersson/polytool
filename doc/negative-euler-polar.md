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

## A different pair for the induction

There is a way to ask for a weaker conclusion than interlacing
of consecutive rows. It avoids any assertion about the individual
zeros of $\Delta_{n+1}$. Write
$$
 C_n=nG_n-2tG_n',\qquad
 K_n=\frac{G_{n+1}-G_n-tG_n'}{t}.
$$
At $m=2$, the last identity of the preceding section becomes
$$
 K_n=2C_n+G_n'+2t\Delta_{n+1}.
$$
The following implication works for arbitrary sequences of gamma
polynomials with constant coefficient one.

**Proposition.** Let $n\ge1$. Suppose $G_n$ has degree $\lfloor n/2\rfloor$
and simple negative zeros. Suppose $K_n$ has degree $\deg C_n$,
positive leading coefficient and
$$
 K_n(c)/C_n'(c)\ge0\qquad(C_n(c)=0).
$$
Then $G_{n+1}$ has degree $\lfloor(n+1)/2\rfloor$ and simple
negative zeros. In particular $P_{n+1}$ is real-rooted.

**Proof.** Put $d=\deg G_n$. The partial fractions
$$
 C_n/G_n=n-2d+\sum_{G_n(r)=0}\frac{-2r}{t-r}
$$
show that $C_n$ has simple negative zeros, positive leading
coefficient and degree $\lfloor(n-1)/2\rfloor$.
Indeed the quotient decreases from positive to negative infinity
between the poles, and there is one further zero to their left
exactly when $n$ is odd. At a zero $c$ we have $C_n'(c)/G_n(c)<0$.
Hence
$$
 \frac{G_{n+1}(c)}{C_n'(c)}
 =\frac{n+2}{2}\frac{G_n(c)}{C_n'(c)}
    +c\frac{K_n(c)}{C_n'(c)}<0 .
$$
Since $G_{n+1}=G_n+tG_n'+tK_n$ has positive leading coefficient,
degree $\deg C_n+1$ and constant term one, these signs give one
simple root in each gap, with the final root between the last
zero and zero. If $C_n$ is constant the conclusion follows directly.

At $m=2$, the [checker](../scripts/check-negative-euler-polar.py)
also verifies the strict residue signs for $4\le n\le100$ using
signed Euclidean remainders. Run it with the optional argument
`100`. A [differential inequality](negative-euler-differential.md)
propagates the signs through $n=121$. The residue signs alone
cannot propagate on arbitrary input pairs, even with
[many initial coefficients prescribed](negative-euler-seeds.md).

Here is why the remainder test proves the strict inequalities. First
subtract the constant part of $K_n/C_n$, retaining a positive
multiple of the numerator of the proper fraction. Starting with
$C_n$ and this new numerator, take negative remainders up to positive
scaling. The test requires a drop by exactly one in the degree at
each step and positive leading coefficients down to a constant.
At each zero of an intermediate row its two neighbors have opposite
signs. Starting with the linear and constant rows and working
backwards gives strict interlacing with positive residues, including
for the original quotient since the constant part has no residues.
