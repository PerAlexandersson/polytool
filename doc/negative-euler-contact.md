# The strip estimate and continuation when $m=2$

For $m=2$ the [spectral radius bound](negative-euler-distribution.md#failure-of-the-bound-at-two)
fails at the center of the negative axis. Nevertheless the exponential
upper bound and the continuation statement both hold. We prove them
by following the characteristics of the generating function for a
finite distance.

Use the notation of the [two singularity calculation](negative-euler-waves.md)
and put
$$
 \mathcal F(s,b)=F(-is,2b),\qquad t=-is.
$$
Write $U(s)=|u(s)|$ in $|\Re s|\le\pi/2$ and extend $U$ periodically
with period $\pi$ in the real direction. Thus
$2U(s)=\exp(-\Phi(-is))$. We will show that
$$
 \frac1n\log\|Y_n(t)\|\le\Phi(t)+o(1)
$$
uniformly on compact sets. In particular $\mathcal F$ is holomorphic
for $|b|<U(s)$. At $s_0=\pi/2+ix$ it extends through every point
of $|b|=U(s_0)$ except possibly $b=u(s_0),-\overline{u(s_0)}$.

## Reduction to a boundary point

For $0<\sigma\le1$ let $\Omega_\sigma$ denote the domain
$|b|<\sigma U(s)$. It suffices to prove the following implication
for every $\sigma$.

**Continuation statement.** If the series defines a holomorphic
function on $\Omega_\sigma$, then at $s_0=\pi/2+ix$ it extends
across every point of $|b|=\sigma U(s_0)$ other than the two
possible exceptions above. Both exceptions require $\sigma=1$.

Indeed set
$$
 L_n(t)=\tfrac1n\log\|Y_n(t)\|-\Phi(t),
 \qquad \delta=\sup_{K}\limsup_{n\to\infty}\sup_{t\in K}L_n(t)
$$
over compact sets $K$. This is finite. The upper bound obtained by
dropping the subtracted term in the Eulerian recurrence, from the
[proof at large real part](negative-euler-distribution.md#an-upper-bound-for-the-polynomials),
applies unchanged. It gives a finite bound on compact sets by
substituting any sufficiently small fixed positive argument in the
generating function there. On the bands $X\le|\Re t|\le X+1$ it
gives an upper limit tending to at most zero as $X\to\infty$.
Here and below we use the periodicity of the norm in $\Im t$.

If $\delta>0$, then the power series converges locally uniformly on
$\Omega_\sigma$ for $\sigma=e^{-\delta}$. By the continuation statement
all points of its boundary circle at each point of the seam admit
holomorphic extension. Compactness of the circle gives a strictly
larger disk of convergence, uniformly in a neighborhood of that seam
point. Indeed, take small product neighborhoods with disks centered
on the circle. Overlaps agree by the identity theorem, since any
nonempty intersection of two such disks meets the original disk,
and one can shrink the common parameter neighborhood.
Cauchy's estimate then gives a strict upper limit below $\delta$
on every compact piece of the seam. Choose $X$ large enough that
the upper limits on the bands above are less than $\delta/2$, for
all $X$ beyond that choice. On the rectangle with $|\Re t|\le X$
and $|\Im t|\le\pi/2$, the maximum principle now gives an upper limit
strictly below $\delta$. Indeed $L_n$ is subharmonic in the interior
since $\Phi$ is harmonic there. Covering any additional compact set
by finitely many bands contradicts the definition of $\delta$.
This proves the upper bound. Apply the statement again at $\sigma=1$.

## Where a singularity could occur

It suffices to take $x\ge0$. Indeed the first component of $F$
is even in $t$ by reciprocity and has real coefficients in the
exponentials. If this component extends near a boundary point,
so does the second. The identity
$B_n=A_n-y(1+x\partial_x)A_{n-1}$ in homogeneous coordinates
expresses the derivative in $b$ of the second component by that
of the first, the first component and its $t$ derivative.
One integrates locally from a point of smaller modulus.
Reflection across $x=0$ therefore preserves the continuation question.
At a fixed point $(s_0,b_0)$ let $p-iv=R'(t)/R(t)$ for $t=-is_0$.
Here $u'(s_0)/u(s_0)=v+ip$, with $v>0$.
In these coordinates the [characteristic equation](negative-euler-waves.md#the-generating-function-and-its-characteristic-curves)
gives the slopes
$$
 f_\pm(s,b)=\sin s\pm\sqrt{1/2-(b-\cos s)^2}.
$$
At $s_0$ the two values differ since $|b_0|\le |u(s_0)|$ and
$|u(s_0)|^2<1/2+\sinh^2 x$ by the bounds below.
Indeed the real part of $u$ is at most $0.53$ and its imaginary
part is at most $\sinh x$ by integrating $B'\le\cosh x$.

By the [two inward directions argument](negative-euler-waves.md#continuation-at-the-ordinary-points-of-the-circle),
failure of continuation requires one of the slopes to satisfy
$$
 f_\pm(s_0,b_0)/b_0=h+ip,\qquad |h|\le v.
$$
Indeed the two defining inequalities of the domain near the point are
$|b|<\sigma|u(s)|,\ |b|<\sigma|u(\pi-s)|$. The constant factor
does not affect the logarithmic derivatives. Applied to a characteristic
direction $(w,f_\pm w)$ they give the two differentials
$\Re((f_\pm/b_0\mp v-ip)w)$, with the two choices of sign on $v$
independent of the chosen slope. Both are strictly negative for
some $w$ unless the displayed segment condition holds.
The characteristic equation then makes $1/(2b_0)$ an eigenvalue
of $M(t,p-ih)$ of modulus at least $|R|$.
The symmetry
$\mathcal F(\pi-\bar s,-\bar b)=\overline{\mathcal F(s,b)}$
allows us to take $h\ge0$.

The interval checks in the final sections prove
that away from the two possible exceptions it is enough to consider
$$
 0\le x\le0.12,\quad r=b_0/u(s_0),\quad
 0.9\le |r|=\sigma\le1,\quad \Re r\ge0.83,\quad
 -0.55\le\Im r\le0.34-2x,\quad r\ne1.
 \tag{1}
$$
In this range $f_-$ is the slope in question, using the square
root of positive real part. At the possible exception $b_0=u(s_0)$
only the principal characteristic can fail the immediate inward
test. Indeed, wherever the quadratic test below succeeds the strict
inequality except at the principal endpoints proves this, since
$R\ne-\bar R$. In the remaining range the verified bound
$p^2+v^2<2$ gives $|(h+ip)b_0|<1$ for either sign of $h$, so the
root of positive real part again forces $f_-$.
The other exceptional point is symmetric.

## Following the characteristics into the known domain

For (1) we use a complex direction pointing to the left of the seam.
In this section $\tau$ is real with $0\le\tau\le1$. Set
$$
 d=-0.35\mp0.30i,\qquad s=s_0+d\tau,
$$
taking the negative imaginary part for $\Im r>0$, and the positive
one for $\Im r<0$. Either sign works when $\Im r=0$. Let
$$
 b(0)=b_0,\qquad \dot b=d f_-(s,b),\qquad
 S(w)=\sqrt{1/2-w^2},\qquad w=b-\cos s.
$$
The dot denotes differentiation in $\tau$. We give the quantitative
checks needed for this curve below. The first is
$$
 |b(1)|<\sigma |u(s_0+d)|. \tag{2}
$$
The rest control trajectories that switch between the two
characteristic directions, as required by the coupled equations.

Take $\eta=0.015$ for $\Im r<-0.34$ and $0.010$ otherwise,
allowing either choice on boxes meeting this cutoff as specified
by the checker. The whole region
$|\widetilde b-b(\tau)|\le4\eta$ along the segment has distinct
slopes with $\Re S(\widetilde b-\cos s)>0$. Both $b$ and
$u(s)$ stay nonzero. Put
$$
 K(\tau,z)=d\,\frac{2w+z}{S(w)+S(w+z)}.
$$
Write $B,H$ for upper bounds on the integrals from $0$ to $\tau$
of the respective maxima of $|\Re K|,|\Im K|$ over $|z|\le4\eta$.
Put $E=1+B+3B^2/4$. For each $\tau$ take $c$ to be a lower bound
for
$$
 \min_{a}\frac{\Re(b(\tau)\bar a)}{|b(\tau)|}-H,
$$
where $a$ ranges over $b_0/|b_0|$ and
$-d S(w(v))/|d S(w(v))|$ for $0\le v\le\tau$.
The checker verifies throughout
$$
 B\le1/2,\qquad
 J=2|b|c/E-2\eta E^2>0,\qquad
 |b|^2-\sigma^2|u(s)|^2<\eta J. \tag{3}
$$
In particular $e^B\le E<2$.

Let $I(\tau)$ be piecewise constant, zero on arcs using $f_-$
and one on arcs using $f_+$. Start the switched trajectory
$\widetilde b$ at $b_0-\delta b_0/|b_0|$ for $0\le\delta\le\eta$.
Stop at $\tau=1$ or when the following integral first reaches
$\eta$, whichever comes first,
$$
 \mu(\tau)=\int_0^\tau 2 I(v)|d S(w(v))|\,dv.
$$
For $z=\widetilde b-b$ one has exactly
$$
 \dot z=(1-2I)K(\tau,z)z+2 I d S(w).
$$
Variation of constants multiplies each contribution to $-z$ by
a complex exponential of modulus between $1/E$ and $E$ and argument
bounded in absolute value by $H$. This applies also to the initial
contribution. Thus $|z|\le E(\delta+\mu)<4\eta$, excluding a first
exit from the region, and
$$
 -\Re(\bar b z)\ge |b|c(\delta+\mu)/E .
$$
Here a rotation by at most $H$ can lower a unit vector's projection
by at most $H$. Consequently
$$
 |\widetilde b|^2\le |b|^2-J(\delta+\mu).
$$
If $\mu=\eta$, (3) puts the stopping point in $\Omega_\sigma$.
If $\tau=1$ the same conclusion follows from (2). For $\delta=\eta$
the entire trajectory is in $\Omega_\sigma$ by (3). All these inclusions
have uniform positive margins for each fixed initial pair $(s_0,b_0)$,
independent of how many switches occur. For (2) we only need strictness
at that fixed pair.

## Holomorphic continuation by integration

Along these trajectories use the two components obtained by
diagonalizing the system in the characteristic directions.
The change of basis is holomorphic throughout a neighborhood of the
region just used. For example one can transport an eigenbasis along
the reference curve and extend it across each disk in $b$ by solving
$V'=[P',P]V$ for the spectral projection $P$ of one eigenvalue,
first along the curve and then radially in $b$. Indeed
$[[P',P],P]=P'$ by differentiating $P^2=P$. The reference curve
extends holomorphically to a neighborhood of the segment by its
ordinary differential equation. Holomorphic dependence of the linear
equations gives the required basis, using slightly enlarged disks.

For the resulting components $V_j$, $j=\pm$, the equations have form
$$
 (\partial_s+f_j\partial_b)V_j=\sum_{k=\pm} a_{jk}V_k
$$
with bounded holomorphic coefficients on a slightly smaller
neighborhood of the compact tube. Integrate along the corresponding
characteristic from the current point to its prescribed stopping
time. This expresses a component as the known terminal value
minus the integral of the right side multiplied by $d$.
Iterate in the integrals, retaining the accumulated $\mu$ and
following the component selected at each integration. This gives
a series over ordered times and component choices. A repetition of
the same component counts as an integration with no change of
direction.

Keep the stopping rule fixed while varying the initial pair in a
complex neighborhood of the entire radial segment
$(s_0,b_0-\delta b_0/|b_0|)$, $0\le\delta\le\eta$. In particular
$S(w(v))$ in $\mu$ is computed on the original reference curve.
All trajectories up to their stopping times depend holomorphically
on the initial pair, and all terminal values are defined by the
original function in $\Omega_\sigma$. A common neighborhood suffices
by the strict margins and the usual differential inequality for
dependence on initial data. Both vector fields have uniformly bounded
derivatives on a neighborhood of the tube, and the total time is at
most one regardless of the component choices.

Each term is therefore holomorphic and the total for $j$ integrations
is bounded by $C(2M)^j/j!$ with a common bound $C$ for terminal values
and $M$ for the coefficients times $d$, by the volume of the ordered
simplex. The sum agrees with the original solution near $\delta=\eta$
where all trajectories stay in the original domain. Indeed the
remainder after iteration tends to zero by the same estimate, using
a bound on that compact set of trajectories. By analytic continuation
along the radial segment the sum gives the required extension at
$\delta=0$. This proves the continuation statement subject to the
interval checks. The [next step](negative-euler-two.md) treats the
two remaining singularities.

## Checking the characteristic curves

The [curve checker](../scripts/check-negative-euler-rays.cpp) uses
only integer interval operations, with endpoints scaled by $2^{43}$.
Products and quotients use signed 128-bit intermediate values with
outward rounding. Square roots use integer square roots and round
up by one unit for upper bounds. The two Python checks need only
the standard library. From the repository root run

```sh
python3 scripts/check-negative-euler-initial.py
python3 scripts/check-negative-euler-localize.py
g++ -std=c++17 -O3 -Wall -Wextra -Werror scripts/check-negative-euler-rays.cpp -o /tmp/check-rays
/tmp/check-rays
```

The last program verifies 17,820 boxes. It divides $[0,0.12]$
into 80 equal intervals, and uses longest-side bisection in the
two real coordinates of $r$, splitting at $\Im r=0$ first.
It discards boxes disjoint from (1) and fails if a remaining
box cannot be certified by depth 15. Use $\eta=0.015$ when the
lower interval endpoint for $\Im r$ is below $-0.34$ and $0.010$
otherwise.

Here are the equations used for (2) and (3). Set
$g=(b/u-1)/(r-1)$, with $g(0)=1$. Put $T=\sin s$, $P=\cos s$,
$w_0=u-P$, $w_1=b-P$, $S_j=S(w_j)$ and
$$
 K_0=\frac{w_0+w_1}{S_0+S_1},\qquad F_0=\frac{T-S_0}u .
$$
Then $\dot u=d(T-S_0)$ and $\dot g=d(K_0-F_0)g$, by subtracting
the two differential equations. This works even for boxes touching
$r=1$ because there is no division by $r-1$. Differentiation for
the second derivatives uses $dw_j/ds=2T-S_j$ and
$dS_j/ds=-w_j(2T-S_j)/S_j$.

Both the integration from $\pi/2$ to $s_0$ for the initial $u$
and that along the segment in direction $d$ take 32 equal steps.
For the first use $r=1$ in the regular system with $d=ix$.
For each step of length $h$ the program encloses the linear
Taylor approximation on $[0,h]$ and pads each coordinate initially
by $h^2$. It evaluates the second derivative on that enlarged box.
The linear enclosure plus $[0,h^2/2]$ times this derivative must
lie strictly inside the box. This excludes a first exit and allows
Taylor's theorem to bound the new state at the endpoint. If needed
the padding is tripled before retrying. The sine and cosine series
about $\pi/2$ through degree 17 have error below $2^{-43}$ for
arguments of modulus at most one after shifting, by the absolute
tail bound.

For $Z=g-1$, $a=1-\Re r$, $y=\Im r$, and $V=2\Re Z+|Z|^2$,
$$
 |b/u|^2-|r|^2=a(aV-2\Re Z)+y(yV-2\Im Z).
$$
Strict negativity follows if $aV-2\Re Z<0$ and the coefficient
of $y$ has strict sign opposite to that allowed for $y$, since
$a\ge0$ and $r\ne1$. Otherwise the full expression is bounded
directly. The endpoint test (2) uses this sign. For (3) the
checker uses the upper bound on this expression throughout each
step. It sums bounds for $B,H$ over entire steps including the
current one, enclosing $z$ by the square of half-width $4\eta$.
A rectangular hull of the normalized directions up to the same
step gives the projection bound in (3).

## Initial value at the middle for $m=2$

For $a=1/\sqrt 2$ set $t=1-\cos s$ and
$H(t)=w(s)+a=u(s)-\cos s+a$. Then
$$
 H(0)=0,\qquad
 H'=2-\sqrt{\frac{H(2a-H)}{t(2-t)}}\qquad (0<t\le1).
$$
We already know $0<H<2a$ there. The [integer check](../scripts/check-negative-euler-initial.py)
gives
$$
 0.52422897820<u(\pi/2)<0.52422897835 .
$$
Here are details of the certificate. For $\sigma=\pm1$ the script
constructs a polynomial $v$ and sets $H_\sigma=tv$, $d=2-H_\sigma'$.
The rounded Taylor recurrence only proposes the coefficients.
The checks below are independent of its accuracy.
The program verifies that $v$ has positive coefficients,
$v(1)<2a$ and $d(1)>0$. Thus $0<H_\sigma<2a$ and $d>0$
on $(0,1]$. It then bounds
$$
 -\sigma\big((2-t)d^2-v(2a-tv)\big)
$$
from below by replacing $a$ by its lower or upper rational endpoint,
respectively for $\sigma=+1$ or $-1$. The endpoints have denominator
$10^{36}$ and are computed by integer square root. After clearing
denominators every prefix sum of the coefficients, in increasing
degree order, is strictly positive. This proves positivity on $[0,1]$,
since $\sum_{j=0}^N b_j t^j=(1-t)\sum_{j=0}^{N-1} B_j t^j+B_N t^N$
for $B_j=\sum_{i=0}^j b_i$.

Thus $H_+$ is a strict upper solution and $H_-$ a strict lower
solution. Near zero the right hand side is decreasing in $H$,
so the initial value zero suffices for comparison despite the
singular denominator. For instance, on any interval near zero
where $H-H_+>0$, its derivative is negative, which is impossible
starting from equality or a zero limit at the left endpoint.
A first crossing later is excluded by strictness.
The rational bounds on $H_\pm(1)-a$ give the claimed enclosure.

## The spectral estimate for large real part when $m=2$

Use the notation of the [edge bound](negative-euler-distribution.md#proof-of-the-edge-bound).
For $x\ge0$, $0<E\le1/2$ and $U\ge S$ imply $U/C\ge X$.
Thus $A'=-AU/C$ yields $A\le0.53/T$ and $0\le D\le A$.
As a function of $b\ge0$, $\sqrt{(S+b)^2+E}$ has derivative
between $X$ and one. Consequently
$$
 -B\le B'\le T-\sqrt{S^2+E}-XB\le 1/T-XB.
$$
Multiplication by $T$ gives $B\le x/T$, hence $|B'|\le x/T$ for
$x\ge1$. In particular, for $x\ge4$,
$$
 k,\ N_* \ \le\ \frac{2(0.53^2+x^2)}{\cosh^2 x}<0.045.
$$
Indeed the right hand side decreases there since $\tanh x>1/x$,
and $\cosh 4>27$ by the positive Taylor series.
The normalized quadratic has $|c|\le k+N_*<1$.
In (9) of the edge bound we have $0\le P^2\le N\le N_*$,
$Z^2\le k$ and $0<1-k-2N+P^2\le1$. Thus (9) is at least
$$
 (1-0.09)(1-0.18)-4(0.045)-2(0.045)(0.135)>0 .
$$
The same Schur inequality argument proves (4) of the edge bound, with strict inequality
between the endpoint gradients. Reflection gives $x\le-4$ as well.

## Localization of the exceptional eigenvalues for $m=2$

Take $s=\pi/2+ix$, $t=-is=x-i\pi/2$, $x\ge0$, and abbreviate
$u=u(s)$, $R(t)=1/(2u)$, $R'(t)/R(t)=p-iv$. Then $v>0$.
Suppose $\lambda$ is an eigenvalue of $M(t,p+iq)$ with
$|q|\le v$ and $|\lambda|\ge|R(t)|$. Exclude the principal endpoints
$(q,\lambda)=(-v,R(t)),(v,-\overline{R(t)})$. Replacing $q$ by $-q$
replaces the eigenvalues by their negative conjugates, so we
may assume $q=-h\le0$. Write $b=1/(2\lambda)$ and $r=b/u$.

**Lemma.** On $0\le x\le4$, we have $|u|<0.7$.
Any such exceptional eigenvalue in this range satisfies
$$
 x<0.12,\qquad
 |r|\ge0.9,\qquad \Re r\ge0.83,\qquad
 -0.55\le\Im r\le0.34-2x. \tag{4}
$$
Moreover
$$
 (h+ip)b=\sin s-\sqrt{1/2-(b-\cos s)^2}
$$
with the square root having positive real part.

The following describes the [integer certificate](../scripts/check-negative-euler-localize.py).
All interval endpoints are multiples of $2^{-84}$, rounded outwards.
The initial enclosure is
$0.52422897820<u(\pi/2)<0.52422897835$.

Write $u=A+iB$, $S=\sinh x$, $T=\cosh x$, $Z=B+S$, and
$C-iD=\sqrt{1/2-(A+iZ)^2}$ with $C>0$. The equations in $x$ are
$$
 A'=-D,\qquad B'=T-C,\qquad S'=T,\qquad T'=S.
$$
On each step of length $\delta$, a box around the initial state
is validated by checking that the initial state plus
$[0,\delta]$ times the vector field on that box lies strictly inside
the box. This excludes a first exit. Taylor coefficients through
order five are computed at the initial state and the order-six
coefficient is bounded on the box for the remainder. For $C,D$ the
recursion equates coefficients in
$C^2-D^2=1/2-A^2+Z^2$ and $CD=AZ$. The script encloses the
solution both at the end and throughout each step, bisecting the
step if needed. The enclosures verify $|u|<0.7$ and bound $p,v$
using $p-iv=-(A'+iB')/u$.

For a first test we use the [quadratic criterion](negative-euler-distribution.md#a-quadratic-in-the-eigenvalue).
Set $k=2|u|^2$, $y=q^2$, $V=v^2$, and define
$$
\begin{aligned}
 L(y)&=1-k^2\left((1-p^2)^2+2(1+p^2)y+y^2\right),\\
 F(y)&=(S-Tp)(1+k(1-p^2))+k(S+Tp)y,\\
 G(y)&=T(1-k(1+p^2))+2kSp-kTy,\\
 J(y)&=L(y)^2-8k\big(F(y)^2+y G(y)^2\big).
\end{aligned}
$$
The conditions $L>0$, $J\ge0$ imply that both eigenvalues have
modulus at most $|R|$, by the same quadratic criterion. At $y=V$
one normalized eigenvalue has modulus one, so $J(V)=0$ exactly.
It suffices to check $L(V)>0$ and $f=-J'>0$ on $[0,V]$.
Indeed this gives $J(y)>0$ for $y<V$, so both eigenvalues are
strictly smaller in modulus there. At $y=V$ the product of their
normalized moduli is strictly less than one by $L(V)>0$.
Only the excluded principal eigenvalue can have modulus $|R|$.
For the cubic $f$ the script checks positivity of its four Bernstein
coefficients
$$
 f(0),\quad f(0)+Vf'(0)/3,\quad f(V)-Vf'(V)/3,\quad f(V).
$$

All steps on which this test does not succeed lie in $x\le0.12$.
The step starting at $0.12$ passes, excluding equality at that point.
On the remaining steps the script also verifies $p^2+v^2<2$. It subdivides
$0\le h\le v$ and encloses both roots explicitly. Writing $Y=Tp-S$,
they are
$$
 \lambda=Th+iY\pm\sqrt{(T^2-1/2)h^2-Y^2-(1-p^2)/2
                      +ih(2TY-p)} .
$$
For each square root $M+iN$ of $f_0+ig_0$, the nonnegative
quantities $M^2,N^2$ are
$(\sqrt{f_0^2+g_0^2}\pm f_0)/2$. When $f_0$ has strict sign,
compute the larger component first and use $2MN=g_0$ for the
other. In intervals meeting $f_0=0$ the lower bounds for the
squares may be replaced by zero. The test discards
$|\lambda u|^2<1/4$. For the remaining possibilities it intersects
the enclosure of $|\lambda u|^2$ with $[1/4,\infty)$ and checks (4)
using $r=\overline{\lambda u}/(2|\lambda u|^2)$.

Finally the characteristic equation gives
$(\sin s-(h+ip)b)^2=1/2-(b-\cos s)^2$.
Since $\sin s=T\ge1$ and
$|(h+ip)b|<0.7\sqrt2<1$, this selects the indicated square root.
