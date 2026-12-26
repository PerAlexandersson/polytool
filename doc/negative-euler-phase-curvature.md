# Curvature of the limiting squared roots

Let $m\ge2$ be real. Use the [phase](negative-euler-eventual.md#the-estimates-used-in-the-count)
$$
 p=\phi(t)=\arg\beta(t)=\frac{\pi}{2}-\arg u(\pi/2+it)
 \qquad(t>0).
$$
Thus $p$ decreases strictly from $\pi/2$ to $0$.
Consider the squared root coordinate and its logarithm as functions of $p$,
$$
 y(p)=4\sinh^2 t,\qquad h(p)=\log y(p).
$$

**Theorem.** On $0<p<\pi/2$,
$$
 2h'(p)+p h''(p)<0,\qquad 2y'(p)+p y''(p)>0.
$$
Equivalently, on following a fixed phase index $j>0$, the function
$x\mapsto y(j/x)$ is strictly log-concave and strictly convex for
$x>2j/\pi$. These inequalities give the continuous counterpart of the
[three-row root criterion](negative-euler-trajectories.md).

## The cotangent of the phase

Use the [equations on the cut](negative-euler-moments.md#analytic-continuation-into-a-strip).
Write
$$
 \begin{aligned}
 a^2&=1-1/m,\qquad S=\sinh t,\quad T=\cosh t,\quad
 A+iB=u(\pi/2+it),\\
 U&=B+S,\qquad C-iD=\sqrt{a^2-(A+iU)^2},\qquad q=U/C,\\
 E&=C^2-U^2=a^2-A^2(1-q^2),\qquad R=B/A=\cot\phi .
 \end{aligned}
$$
In this section primes denote derivatives in $t$.
We have $A>0$, $B>0$, $A'=-qA$, $B'=T-C$, $0<E<a^2$.
Thus $1>q\ge S/T$ by $U\ge S$, giving $AT\le A_0=A(0)$.
Put $\eta=1/m$. We first give a short elementary proof of
$$
 A_0\le 1.06\eta.                                                \tag{1}
$$
On $[0,\pi/2]$ the equation $u'=\sin s-\sqrt{1-\eta-(u-\cos s)^2}$
has right side convex in $(\eta,u)$. The solution at $\eta=0$ is
zero. For $0<\eta<1/2$, the convex combination $2\eta u_{1/2}$
is a supersolution strictly above $u_\eta$ at zero by strict
convexity of $u_\eta(0)=1-\sqrt{1-\eta}$. It remains above by
comparison, since the right side is strictly convex along the
segment between the two parameter values and the radicand is
positive for $s>0$. Thus it suffices to show $u_{1/2}(\pi/2)<0.53$.

For $\eta=1/2$ write $x=1-\cos s$, $H=u_{1/2}(s)-\cos s+1/\sqrt2$.
Then $H(0)=0$ and $H'=2-\sqrt{H(\sqrt2-H)/(x(2-x))}$,
with differentiation in $x$. An upper solution is $xv(x)$ with
$$
 v(x)=\frac{106-59x}{95-57x}.
$$
Indeed $0<v\le47/38$ and $2-v-xv'>0$ on $[0,1]$ by monotonicity.
The polynomial
$$
 G=(95-57x)^4\big[v(707/500-xv)-(2-x)(2-v-xv')^2\big]
$$
is positive there. To check this, for $i=0,1$ expand
$(1+y)^5G((i+(i+1)y)/(2+2y))$, which has all coefficients
positive in both cases. Since $707/500<\sqrt2$, this proves the
upper solution claim. Near zero the right hand side is decreasing
in $H$, so the common initial value suffices for comparison.
Thereafter strictness excludes any crossing. Thus
$u_{1/2}(\pi/2)\le47/38-1/\sqrt2<0.53$.

We prove
$$
 2/\pi\le R'\le 1.01,\qquad -0.63<ST R''<0.                  \tag{2}
$$
Put $g=A^2/C^2$. Direct differentiation gives
$$
 R''=\frac{2(1-q^2)A}{C(1+q^2g)}
 \left[R(R'-qR)-q\frac{qB+T}{C}\right].                      \tag{3}
$$
Indeed, differentiate $E=C^2-U^2=a^2/(1+g)$ and use $U'=2T-C$
to get $C'=2qT(1+g)/(1+q^2g)-qC$ and
$q'=(1-q^2)(2T/(C(1+q^2g))-1)$. Now use
$A R''=S-C'+2q(T-C)+(q'+q^2)B$ and $R'-qR=(T-C)/A$.

### Concavity

Take $d=1.01$ for $2\le m<3$ and $d=1$ for $m\ge3$.
The initial bounds imply
$$
 R'(0)=\frac{1-\sqrt{a^2-A_0^2}}{A_0}<d .
$$
For $m\ge3$ use $2A_0(1-A_0)>\eta$. Indeed, (1) gives $A_0<1/2$
and the energy estimate below gives $A_0\ge\pi\eta/4$, so
$2A_0(1-A_0)\ge(\pi\eta/2)(1-\pi/12)>\eta$. For $2\le m<3$ we need
$\eta<2dA_0-(1+d^2)A_0^2$. If $1/2\le A_0\le0.53$,
the right side exceeds $1/2$ at both endpoints and is concave.
For $A_0\le1/2$ the [energy estimate](negative-euler-distribution.md#failure-of-the-bound-at-two)
with general $\eta$ gives
$$
 \frac\pi4\eta\le A_0-\frac{A_0^2}2\tanh(\pi/2).
$$
Indeed, integrate $2(u\sin s)'=\eta+u^2+(u')^2$ and use
$\int_0^{\pi/2}(u'-u\tanh s)^2\,ds\ge0$.
Now $\eta/A_0\le1.28(1-0.45A_0)<2d-(1+d^2)A_0$.
Suppose $R'\le d$ up to a time $t>0$. Then $0<R\le dt$,
and we show $R''(t)<0$, proving the bound on $R'$ by continuity.

If $T\le C$ the bracket in (3) is negative. Otherwise its subtracted
term is at least $q$. For $q\ge0.51$ we have
$R(R'-qR)\le d^2/(4q)<q$. For $q<0.51$ we have
$t\le\operatorname{arctanh}q<0.57$ and $qt<1/2$. Consequently
$$
 R(R'-qR)\le d^2 t(1-qt)\le d^2\tanh t\le d^2q.
$$
Here maximize $r(d-qr)$ on $0\le r\le dt$, then use
$t\cosh t\le(1+t^2)\sinh t$. For $m\ge3$ this suffices.
For $2\le m<3$ we have $C^2\le a^2/(1-q^2)<0.91$, so $T/C>d^2$.
This proves strict concavity. We have $R(t)\sim2t/\pi$ by
$e^t B\sim\eta t$ from the [strip expansion](negative-euler-moments.md#behavior-at-infinity-and-the-cut)
and $e^t A\to\pi\eta/2$. For the latter, the same expansion gives
$\partial_s(e^{-is}u)=-i\eta+O(te^{-2t})$ on the horizontal segment
from $it$ to $\pi/2+it$, and $e^{-is}u$ starts real. Hence
$R'$ decreases to $2/\pi$.

### A bound for the second derivative

Set $v=q^2$ and $z=S/C\le q$. Then
$$
 \frac TC\le G(v):=\sqrt{v+\frac{1-v}{a^2-A_0^2(1-v)}}.
$$
Here $G\ge1$ and it is decreasing, as follows by writing
$G^2=1+(1-v)((a^2-A_0^2(1-v))^{-1}-1)$.
In (3) use $R(R'-qR)\ge -q R^2$ and
$(qB+T)/C=q(q-z)+T/C$.
The function $z\mapsto z(q(q-z)+G(v))$ is increasing on $[0,q]$.
Using $AT\le A_0$ and $R\le dt$ gives
$$
 -ST R''\le 2A_0 v(1-v)\big[d^2 t^2+G(v)\big].                \tag{4}
$$

For the first term use
$$
 t^2\le\frac{3S^2}{1+2T}\le\frac{S^2}{T^{2/3}},\qquad
 S^2\le\frac{a^2v}{1-v}.
$$
The first inequality follows by expanding in powers of $t$, since
$3\cdot 2^{2k-1}\ge 2(2k)(2k-1)$ for $k\ge2$.
The second is the arithmetic-geometric mean inequality. The last
uses $C^2=E/(1-v)$. Thus the first term of (4) is bounded by
$$
 2A_0 d^2 a^2 v^2\left(\frac{1-v}{1-(1-a^2)v}\right)^{1/3}
 \le 2A_0d^2 a^{4/3}\left(\frac{6^6}{7^7}\right)^{1/3},
$$
where $v^6(1-v)$ is maximal at $6/7$.

The first term is less than $0.262$ and also bounded by $0.541v^2$.
Indeed $A_0 a^{2p}\le1.06\eta(1-\eta)^p$ for $p=1,2/3$, and the
right side is greatest at $\eta=1/2$ in both cases.
For the second term use $2A_0v(1-v)\le0.265$ and the upper bound
for $G$ at the left endpoint in the table, using $a^2\ge1/2$
and $A_0\le0.53$. All bounds follow by squaring or cubing positive
numbers.

| $v$ | First term at most | Second term at most |
|---|---:|---:|
| $[0,1/3]$ | $0.061$ | $0.567$ |
| $[1/3,1/2]$ | $0.136$ | $0.417$ |
| $[1/2,1]$ | $0.262$ | $0.365$ |

This proves (2).

## The two signs

Write $\Omega=-\phi'=R'/(1+R^2)$ and
$$
 F=\frac{2\Omega}{p}+\frac{\Omega'}{\Omega}+\frac1{ST}
   =2\Omega(1/p-R)+\frac{R''}{R'}+\frac1{ST}.
$$
The factor $1/p-\cot p$ increases from zero to $2/\pi$ since
$\sin p<p$. By (2), $0.63<2/\pi\le R'$, so
$$
 0<F<4\cdot1.01/\pi+1/(ST)<2\coth t
$$
using $2\coth t-1/(ST)=\coth t+\tanh t\ge2$.
Returning to derivatives in $p$, we obtain
$$
 \begin{aligned}
 2h'+p h''&=-\frac{2p\coth t}{\Omega^2}F,\\
 2y'+p y''&=y\,\frac{2p\coth t}{\Omega^2}(2\coth t-F),
 \end{aligned}
$$
which proves both inequalities. At infinity
$F\sim\pi^2/(6t^3)$ by (2), $R'\to 2/\pi$ and
$1/p-\cot p\sim p/3$.
