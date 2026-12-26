# The limiting moment test for the negative Eulerian lag

Take $m>1$, $a=\sqrt{1-1/m}$ and let
$$
 w=u-\cos s,\qquad
 w'=2\sin s-\sqrt{a^2-w^2},\qquad w(0)=-a.
$$
We take the branch with $w(s)>-a$ and the positive square root for
small positive $s$.

**Theorem.** Suppose $-a<w(s)<a$ for $0<s\le\pi/2$.
Put $h=u'/u$ and $t=\sin^2 s$. The candidate limiting function
$$
 M(t)=\frac{h(s)}{\sin s\cos s}
$$
has the representation
$$
 M(t)=\int_0^1\frac{b}{1-bt}\,d\mu(b)
$$
for a probability measure with strictly positive density on $(0,1)$.

To see why this matters, suppose an individual reciprocal row $P_n$
has only negative roots $-r_j$. Put $b_j=4r_j/(1+r_j)^2\in(0,1]$.
Pairing the roots, or taking the modulus of the normalized row
$F_n(s)=e^{-ins}P_n(e^{2is})$, gives
$$
 \frac{F_n(s)^2}{F_n(0)^2}=\prod_{j=1}^n(1-b_j\sin^2 s)
 \qquad(0\le s<\pi/2).
$$
Thus $h_n=-F_n'/(nF_n)$ gives the same integral with the empirical
measure on the $b_j$. The theorem says that the limiting candidate
passes all the moment tests imposed by this representation. In
particular, writing $\mu_0=1$, $\mu_k=[t^{k-1}]M(t)$ for $k\ge1$,
both $[\mu_{i+j}]_{i,j=0}^d$ and $[\mu_{i+j+1}]_{i,j=0}^d$ are
positive definite for every $d$. Indeed they integrate $f^2$ and $bf^2$
for polynomials $f$ of degree at most $d$. The [growth law](negative-euler-convergence.md)
identifies this candidate near $s=0$ on the imaginary axis. Neither
result establishes real-rootedness of the individual rows.

## The real branch

The branch at zero is even and analytic, with
$w(s)=-a+\beta s^2+O(s^4)$ where $2\beta=2-\sqrt{2a\beta}$ and
$1/2<\beta<1$. Here is one way to justify the expansion.
Substitute $w=-a+s^2 v$. Then
$$
 sv'=G(s,v)=2\frac{\sin s}{s}-2v-\sqrt{2av-s^2v^2}.
$$
Near $(0,\beta)$ the right side is analytic, $G(0,\beta)=0$ and
$G_v(0,\beta)=-\lambda<0$. Put
$J(s,z)=G(s,\beta+z)+\lambda z$.
The equation for $z=v-\beta$ becomes
$$
 z(s)=\int_0^1 r^{\lambda-1}J(rs,z(rs))\,dr.
$$
On a small closed disk around zero in $s$, this is a contraction on
a small closed ball of analytic functions continuous up to the boundary,
in the supremum norm. In fact one can choose $|J_z|<\lambda/2$ on the
two disks and then make $|J(s,0)|$ smaller than half the ball radius
times $\lambda$. Uniqueness gives evenness and reality on the real axis.
Any two real solutions starting at $-a$ agree near zero. While both
are in $[-a,0]$, the square of their difference has nonpositive
derivative because $w\mapsto\sqrt{a^2-w^2}$ is increasing there.

On the real interval $u'=\sin s-\sqrt{a^2-w^2}$ starts positive
since $2\beta>1$. At a first zero of $u'$ one would have $w'=\sin s$
and $u''=\cos s+w=u>0$, impossible. Thus $u>0$ and $w'>0$ as long as
the branch stays in $(-a,a)$ for $0<s\le\pi/2$.

## A uniform bound at the middle

For $m\ge2$ the real branch reaches $\pi/2$ without hitting $a$.
Write $\eta=1/m$ and $A_0(\eta)=u(\pi/2)$. We have
$$
 A_0(\eta)<1.05\eta,\qquad A_0(\eta)/\eta
 \ \text{strictly increasing for }0<\eta\le1/2.
$$
This gives the hypothesis of the strip argument directly, independently
of the numerical enclosure of the critical parameter.

First take $\eta=1/2$, $x=1-\cos s$ and
$H=u(s)-\cos s+1/\sqrt2$. Then $H(0)=0$ and
$H'=2-\sqrt{H(\sqrt2-H)/(x(2-x))}$, with differentiation in $x$.
An upper solution is $xv(x)$ with
$$
 v=P/Q,\qquad P=453-489x+121x^2,\qquad Q=407-459x+121x^2.
$$
Indeed $P,Q,P'Q-PQ'$ and $Q^2(2-v-xv')$ have positive
coefficients in $1-x$, so $0<v\le85/69<\sqrt2$ and $2-v-xv'>0$.
Put
$$
 D=500Q^4\big[v(707/500-xv)-(2-x)(2-v-xv')^2\big].
$$
This polynomial is positive on $[0,1]$. For $i=0,1$ expand
$(2+2y)^8 D((i+(i+1)y)/(2+2y))$. The smallest coefficients are
$191175457335$ and $31578880$ respectively. Since $707/500<\sqrt2$,
this proves the strict upper solution inequality. Near zero the
right hand side of the equation for $H$ is decreasing in $H$, so
the common initial value suffices for comparison. Afterwards a
crossing is excluded by strictness. In particular $H<\sqrt2$
throughout, and $A_0(1/2)\le85/69-1/\sqrt2<0.525$.

For $0<\eta<\eta'\le1/2$ the solution $u_{\eta'}$, if defined
throughout, gives the upper solution $(\eta/\eta')u_{\eta'}$ at
$\eta$. Indeed $u'=\sin s-\sqrt{1-\eta-(u-\cos s)^2}$ has right
side strictly convex along this segment of $(\eta,u)$ for $s>0$,
and the solution at $\eta=0$ is zero. At $s=0$ strict comparison
follows from strict convexity of $1-\sqrt{1-\eta}$. Taking
$\eta'=1/2$ first, we get $w\le u<1.05\eta<a$ up to any
potential first hit. Thus all these solutions extend to $\pi/2$.
Comparison for arbitrary $\eta'$ gives the claimed monotonicity.
The endpoint depends continuously on $\eta$ by continuous dependence
in the contraction at zero and the ordinary equation elsewhere.

## Analytic continuation into a strip

Write $s=p+ix$ with $0\le p\le\pi/2$ and $x\ge0$.
Let $S(w)=\sqrt{a^2-w^2}$ with positive real part for
$\operatorname{Im} w>0$. It extends continuously to the real axis.
The boundary value is positive on $(-a,a)$, positive imaginary to the
left of $-a$, and negative imaginary to the right of $a$.
The equation to continue is $w'=2\sin s-S(w)$, with the prime
denoting the complex derivative. Locally at zero,
$S(w(s))=s\sqrt{2av(s)-s^2v(s)^2}$.

First consider the left vertical side. Here $W(x)=w(ix)$ is real,
starts below $-a$ for $x>0$ small and satisfies
$$
 W'=-2\sinh x+\sqrt{W^2-a^2}.
$$
As long as $W<-a$, integration gives
$W\ge-a-2(\cosh x-1)$. Hence
$$
 W^2-a^2\le4(\cosh x-1)(a+\cosh x-1)<4\sinh^2 x.
$$
Consequently $W'<0$ and this solution continues along the whole side.
Also $u(ix)=W+\cosh x>0$. At a first zero its derivative with respect
to $x$ would be $-\sinh x+\sqrt{\cosh^2 x-a^2}>0$.

On the right vertical side write
$$
 u(\pi/2+ix)=A+iB,\quad U=B+\sinh x,\quad
 w=A+iU,\qquad S=C-iD.
$$
Initially $0<A<a$ and $B=0$. The differential equations on this side
are
$$
 A'=-D=-AU/C,\qquad B'=\cosh x-C,
$$
where the primes now denote derivatives with respect to $x$.
When $0<A<a$ and $U\ge0$, squaring $S$ gives
$$
 E=C^2-U^2=a^2-A^2+D^2,\qquad 0<E\le a^2.
$$
Indeed $C^2\ge U^2+a^2-A^2>U^2$, hence $D=AU/C\le A$.
At $B=0$ we have $C^2\le\sinh^2 x+a^2<\cosh^2 x$.
Thus $B>0$ for $x>0$, and $A$ stays positive and decreasing
since $0\le U/C<1$. These bounds and $B'\le\cosh x$ give continuation
on the entire side.

We claim that the solution is analytic inside the strip with
$\operatorname{Im}w>0$. This holds on a strip of small height by
$w'(p)>0$ on $0<p\le\pi/2$ and the expansion at zero.
Near zero the imaginary part is $px(2\beta+O(|s|^2))$ by the even
real Taylor series. Suppose the maximal height were a finite $X>0$.
The differential equation and $|S(w)|\le a+|w|$ bound $w$ uniformly
up to that height by integration on vertical segments. The derivative
is then bounded as well. Hence $w$ extends continuously to the top
edge, and so does $w'$ by continuity of $S$ from above.

If $\operatorname{Im}w=0$ at an interior point of that edge,
there are two possibilities. For $|w|\ge a$ there,
$$
 \partial_x\operatorname{Im}w=2\sin p\cosh X>0,
$$
contradicting positivity just below the top edge. For $|w|<a$ there,
$$
 \partial_p\operatorname{Im}w=2\cos p\sinh X>0,
$$
contradicting a minimum on the edge. The right edge already has
positive imaginary part. On the left edge $W<-a$ and
$\partial_p\operatorname{Im}w=-W'>0$.
The differential equation therefore continues holomorphically past
the compact top edge, using local branches of $S$ away from $\pm a$.
Positivity persists by these same boundary properties, a contradiction.

## Behavior at infinity and the cut

Set $\eta=S+iw$. In the closed upper half-plane of $w$,
$|S-iw|\ge|S+iw|$ and $|S-iw|\ge|w|$ because the imaginary part of
$S$ has sign opposite to the real part of $w$, or is zero.
Since $(S-iw)\eta=a^2$, we have $|\eta|\le a$. The equation for $u$ gives
$$
 \partial_x u+u=e^{is}-i\eta.
$$
This first gives a uniform bound on $u$ by integration in $x$.
Thus $w=u-\cos s$ has magnitude comparable to $e^x$ for large $x$,
uniformly in $p$. Now $\eta=O(e^{-x})$ and the same equation gives
$u=O((1+x)e^{-x})$. Substitution in $\eta=a^2/(S-iw)$ gives
$$
 \eta=-ia^2 e^{is}+O((1+x)e^{-3x}),\qquad
 u=(1-a^2)x e^{is}+O(e^{-x}).
$$
For the second estimate, integrate the equation for $u$ once more.
Since $\operatorname{Re}u$ is positive on the three finite sides
and tends uniformly to zero at infinity, the minimum principle
on rectangles gives $\operatorname{Re}u>0$ in the strip.
In particular $h$ has no poles there, and $h=i+O(1/x)$ at infinity.

The map $t=\sin^2s$ takes the open strip bijectively to the upper
half-plane. This follows by composing $z=e^{2is}$, which gives the
upper half of the unit disk, with $t=(2-z-1/z)/4$. The two inverse
roots in $z$ are reciprocal and only one lies in the disk.
The function $M$ is real on the boundary $t<1$ and regular at zero
by evenness of $u$. Reflection extends it to
$\mathbb C\setminus[1,\infty)$. Near $1$ it is
$O(|1-t|^{-1/2})$ since $u$ is analytic and nonzero at $s=\pi/2$.
At infinity $M=O(1/|t|)$.

For $T=\cosh^2 x>1$, approaching the cut from above gives
$$
 \operatorname{Im}M(T+i0)
 =\frac{1}{\sinh x\cosh x}
   \frac{d}{dx}\arg u(\pi/2+ix).
$$
Using the right-side equations,
$$
 \frac{d}{dx}\arg u(\pi/2+ix)
 =\frac{A}{C|u|^2}\big(C\cosh x-U\sinh x-E\big)>0.
$$
Indeed $C\cosh x-U\sinh x\ge\sqrt{C^2-U^2}=\sqrt E>E$
because $0<E\le a^2<1$.

Cauchy's formula around the cut now gives
$$
 M(t)=\frac1\pi\int_1^\infty
 \frac{\operatorname{Im}M(T+i0)}{T-t}\,dT.
$$
The large circle and the small circle about $1$ contribute zero in
the limit by the bounds above. Substitute $b=1/T$ to obtain the
claimed measure with density
$$
 \frac{d\mu}{db}=\frac{\operatorname{Im}M(1/b+i0)}{\pi b^2}.
$$
Its total mass is the increase of $2\arg u(\pi/2+ix)/\pi$ from $x=0$
to infinity. The argument starts at zero and tends to $\pi/2$ by
the asymptotic formula for $u$. This proves the theorem.

## At the critical parameter

The representation by a probability measure also holds for
$m=m_c$. Take $m_j>m_c$ decreasing to $m_c$ and a weakly
convergent subsequence of the corresponding measures on $[0,1]$.
For any $0<s<\pi/2$, the real solutions $w_j$ and their first
derivatives converge there by the continuous dependence proved in
the [threshold argument](negative-euler-threshold.md#the-critical-parameter)
and the differential equation. Since $u$ starts positive and
increases up to this point, $h_j(s)$ converges to $h(s)$.
The kernel $b/(1-b\sin^2s)$ is continuous in $b$, so the limiting
measure represents $M$ throughout $0<t<1$ and hence as a germ at
zero. This argument alone gives no density formula at equality.
