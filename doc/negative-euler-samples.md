# A finite sign test for the middle zeros

The idea of counting exterior zeros separately and sampling at successive
phase values comes from [Torres](https://arxiv.org/abs/2611.22110) and the
[effective BKW zero count](https://github.com/PerAlexandersson/RealRooted/blob/main/RealRooted/EffectiveBKW/ZeroCount.lean).
For the [Eulerian recurrence](negative-euler-lag.md) the following
test uses just one real function of $x$ for each parameter.
It has an explicit starting degree and allows an interval of sample
positions for each index.

**Theorem.** Take $m=2,3,4,5$, $n\ge1000$ and $\eta=1/m$. Put
$$
 \tau(x)=\frac\pi2-\arg u(\pi/2+ix),\qquad
 f_n(x)=\frac{n+2\eta}{\pi}\tau(x)-\eta,\qquad x\ge0,
$$
where $u$ is given by the [moment equation](negative-euler-moments.md).
Take either of the following pairs.
$$
 (J,\epsilon)=
 (\lfloor 2\sqrt n/3\rfloor,1/4)\quad\text{or}\quad
 (\lfloor 4\sqrt n/5\rfloor,0).
$$
Suppose that for each $J<j\le\lfloor n/2\rfloor$ there is some $x\ge0$
with
$$
 |f_n(x)-j|\le\epsilon,\qquad (-1)^j P_n(-e^{-2x})>0. \tag{1}
$$
Then $P_n$ has $n$ simple negative zeros.

The unresolved part is the sign in (1) uniformly in $n$.
The test requires no estimate for the amplitude or its derivative,
and the sign at a zero of a preceding row is irrelevant here.
Strict interlacing would require a further argument.

## A phase bound

The [cut formula](negative-euler-moments.md#behavior-at-infinity-and-the-cut)
shows that $\tau$ decreases strictly from $\pi/2$ to zero.
We prove the elementary estimate
$$
 \tau(x)\le\frac{\pi}{2(x-0.001)}\qquad(x\ge18). \tag{2}
$$

Write $a=\sqrt{1-\eta}$ and $H(x)=u(ix)$. The
[real equation](negative-euler-moments.md#analytic-continuation-into-a-strip)
gives $H'+\sinh x=\sqrt{(\cosh x-H)^2-a^2}$. Compare with
$H_0(x)=\eta x/(2\sinh x)$. At zero $H(0)=1-a>H_0(0)$.
For $x>0$ we have $|H_0'|<H_0$ since $0<\coth x-1/x<1$, and
$$
 (H_0'+\sinh x)^2-(\cosh x-H_0)^2+a^2
 = (H_0')^2-H_0^2<0 .
$$
Here $2(H_0\sinh x)'=\eta$. Thus $H_0'<H'$ at a first contact,
which rules out contact. In particular $e^x H(x)\ge\eta x$.

For $s=p+ix$ with $0\le p\le\pi/2$ use $w=u-\cos s$,
$S=\sqrt{a^2-w^2}$ and $L=S+iw$. The cut calculation gives
$|L|\le a$, $L(S-iw)=a^2$ and $u_x+u=e^{is}-iL$.
Since $0<u(p)\le u(\pi/2)<a$, integration gives $|u(s)|\le2$.
Hence
$$
 |S-iw-i e^{-is}|=|L-2iu+i e^{is}|\le6.
$$
For $R=e^{-is}u(s)$ this implies
$$
 |R_s+i\eta|=|e^{-is}L+ia^2|\le\frac{6}{e^x-6}.
$$
Integrate from $ix$ to $\pi/2+ix$. Writing $u(\pi/2+ix)=A+iB$,
we obtain $e^x B\ge\eta x-3\pi/(e^x-6)$ and
$e^x A\to\eta\pi/2$. Also $e^x A$ is increasing, since
$A'=-AU/C$ with $0\le U<C$ in the cut calculation.
Now $3\pi/(e^x-6)<0.001\eta$ for $x\ge18$.
Use $\tau=\arctan(A/B)\le A/B$ to get (2).

## Joining the counts

By the [explicit exterior estimate](negative-euler-effective-edge.md#locating-the-last-separating-point)
there is a point $-e^{-2x_*}$ of sign $(-1)^J$, with $J$ simple
negative zeros of smaller modulus and
$$
 x_*>\frac{n}{2v}-0.7,\qquad v=J+\eta.
$$
In both cases $x_*>18$. By (2),
$$
 f_n(x_*)-J < \frac{v(1+1.402v)}{n-1.402v}<1-\epsilon.
$$
For the last inequality replace $v$ by $c\sqrt n+1/2$ with
$c=2/3$ or $4/5$. After division by $n$ the numerator decreases
and the denominator increases. At $n=1000$ the two upper bounds
are less than $0.70$ and $0.996$, respectively.

Thus all samples in (1) have $x<x_*$ and are strictly ordered by
decreasing $x$. Existence of candidate positions follows from
$f_n(0)=n/2$ and continuity. The alternating signs give at least
$\lfloor n/2\rfloor-J$ further negative roots of modulus less than
one. Reciprocity supplies the same count including the exterior
roots on the other side of $-1$. In odd degree $-1$ is also a root.
This exhausts the degree and proves simplicity.

## Checking individual rows

The [row checker](../scripts/check-negative-euler-rows.cpp) has a
`--samples` mode. It proposes points for **all** $1\le j\le\lfloor n/2\rfloor$,
including the exterior range, and checks their order and the signs by
integer arithmetic. It proves simple negative zeros for the chosen
degree whenever these checks succeed. The phase only guides the search.
The checker does not certify the locations relative to the analytic
intervals in (1).

For the search, solve $f_n(x)=j$ approximately by integrating the
equations for $e^x A,e^x B$ on the vertical side. The initial values
of $A$ used in the code are numerical. Use $A'=-AU/C$,
$B'=\cosh x-C$, $U=B+\sinh x$ and
$C-U=a^2/((1+A^2/C^2)(C+U))$. Beyond $x=30$ extrapolate with
slopes zero and $1/m$ for the scaled variables. The check rounds
the moduli to dyadics and uses the
[integer Horner bound](negative-euler-eventual.md#a-finite-check).
It includes $-1$ exactly in even degree.

The following individual rows passed for each parameter.
The separate [consecutive-row check](negative-euler-eventual.md#a-finite-check)
covers the entire prefix through 1000.

```sh
c++ -std=c++17 -O3 scripts/check-negative-euler-rows.cpp -lgmpxx -lgmp -o /tmp/check-rows
for m in 2 3 4 5; do
    for n in 1001 1002 1500 2000 3000 4000; do
        /tmp/check-rows "$m" "$n" --samples || exit 1
    done
done
```
