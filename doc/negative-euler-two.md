# The two leading terms at parameter two

The [strip argument at two](negative-euler-contact.md) gives the same
exponential upper bound as for $m\ge3$ and the same continuation
through the ordinary points of the circle. The proof of the strong
interior estimate needs one more change. At $m=2$ the two eigenvalues
of $H$ can coincide. We first obtain the leading term near $t=0$,
then propagate the singular term of the generating function to the
edge. This only uses separation of the two **characteristic slopes**
there and along the path.

## Starting near zero

Use the notation of the [interior estimate](negative-euler-interior.md).
At zero $0<d(0)<1$, $-v'(0)>1$ and $-1<\kappa<0$ as before.
On a small square about zero, $|d|<1$ and $v$ points strictly
inward, since $v(t)=v'(0)t+O(t^2)$. The entire boundedness and
convergence argument on this square applies verbatim using the
exponential bound just cited. The positivity proof works too.
For $n\ge3$ its lower bound for $x_n$ given $x_{n-1}\ge1$ is now
$2-n/(2(n-1))>1$, and the small fixed point of the limiting
recursion is still less than one. Thus (1) of the interior estimate
holds on a neighborhood of zero with $C>0$. This also suffices for
the [lattice comparison](negative-euler-lattice.md), which uses
that formula only at zero and for derivatives there.

The amplitude $A$ defined near zero extends without zeros to the
whole strip and locally across the edges. Indeed in $(\kappa-c)/v$
multiply numerator and denominator by $1-d$. Then $(1-d)L$ is
analytic and
$$
 (1-d)v=im\sqrt{a^2-w(it)^2}/R
$$
does not vanish away from zero. The differential equation for $A$
therefore extends analytically, including where $d=1$. The first
component and reciprocity show $A(t)=A(-t)$ near zero and hence
everywhere. Formula (3) of the [uniform estimate](negative-euler-uniform.md)
depends only on this differential equation and the expansion at
infinity, so it remains valid.

## A direction inside the disk along the whole path

Use $s=it$ and $\mathcal F(s,b)=F(-is,2b)$. Put
$S=\sqrt{a^2-w^2}$ on the branch from the
[strip construction](negative-euler-moments.md#analytic-continuation-into-a-strip).
We follow $b=u(s)$ up to $s_*=\pi/2+ix$, $x\ge0$. Reflection
and periodicity give all other cases. The two slopes on this
curve are $\sin s\pm S$, distinct except at zero. Put
$\zeta=1-b/u(s)$. A local label constant on the family of
slope $\sin s-S$ has the form
$$
 \xi=h(s)\zeta+O(\zeta^2),\qquad h'/h=u'/u-w/S. \tag{1}
$$
This follows by linearizing $b'=\sin s-\sqrt{a^2-(b-\cos s)^2}$
at $b=u(s)$. Normalize the solution $h$ to be positive on
$0<s\le\pi/2$. Near zero it behaves as a positive constant times
$s^\tau(1+O(s^2))$, where
$$
 \tau=\frac{a}{1-c_0}=\frac{1-c_0}{1+c_0}>\frac12,\qquad c_0=u''(0).
$$
Indeed $S=\sin s-u'=(1-c_0)s+O(s^3)$ and $c_0<1/3$ follows from
$(1-c_0)^2=a(1+c_0)$ at $a=1/\sqrt2$. Use the branch $|\arg s|<\pi$.

On $s=\pi/2+iy$, use the notation $u=A_0+iB_0$, $w=A_0+iU$,
$S=C_0-iD_0$, $E=C_0^2-U^2$ of the edge equations, adding
subscripts to distinguish the amplitude. Then
$$
 \arg h(\pi/2+iy)=\arg u(\pi/2+iy)-\int_0^y\Re(w/S)\,dv,
$$
where the integrand is evaluated at $\pi/2+iv$. Both the argument
and the integral increase by less than $\pi/2$ on the finite segment
$0\le y\le x$. For the integral use
$$
 0<\Re(w/S)=\frac{A_0 E}{C_0(C_0^2+D_0^2)}
 \le\frac{A_0}{C_0}\le
 \frac{0.53}{\sqrt{1/2-0.53^2}}\operatorname{sech}^2 y.
$$
Here $A_0\le0.53/\cosh y$ by the [real branch bound](negative-euler-moments.md#a-uniform-bound-at-the-middle) and
$C_0^2\ge\sinh^2 y+1/2-0.53^2$. The integral of the upper bound
on the whole half line is less than $\pi/2$.

Let $\omega=\arg h(s_*)$. Thus $|\omega|<\pi/2$, and the
argument of $h$ along the entire real and vertical path differs
from $\omega$ by strictly less than $\pi/2$, with a positive margin
by compactness. Move the vertical part slightly inside the strip,
ending at the same $s_*$, keeping this margin positive. Start the
path on a sufficiently small circle about zero. We can prepend
either of two arcs on that circle, starting where
$\arg h=\omega\pm\epsilon$ for small $\epsilon>0$ and ending on
the positive radius. This is possible by $\tau>1/2$ and the expansion
near zero, and the margin stays positive. We now have a common ray
$\arg\xi=\omega$ pointing strictly into $|b|<|u(s)|$ along either
path in the linear approximation (1).

At the endpoint the ray must enter both circle inequalities when
we vary $\xi$ on the **transverse characteristic**. Along that
characteristic $ds/d\zeta=-u/(2S)$ at $\zeta=0$.
In particular $\Re(ds/d\zeta)<0$, since
$$
 \Re(u/S)=\frac{A_0(C_0^2-U B_0)}{C_0(C_0^2+D_0^2)}>0,\qquad
 C_0^2-U B_0=E+U\sinh x>0.
$$
Our ray has $d\zeta$ positive real at the endpoint. Thus we enter
the strip and $|b|<|u(s)|$ strictly, which also gives the other
inequality by the ordering of the two radii.

## Transport of the singular term

Cover each path by finitely many small characteristic charts as in
[the two singularity argument](negative-euler-waves.md#the-generating-function-and-its-characteristic-curves).
The two slopes stay distinct by $S\ne0$. In each chart normalize
$\xi$ by (1), with the same $h$ continued along the path, and take
$\eta=s$ on the principal characteristic. Thus successive labels
differ by $\xi\mapsto\xi+O(\xi^2)$, since both are constant on the
same characteristics. We explain how to propagate the expansion
$$
 \mathcal F(s,b)=
 C\Gamma(\alpha) A(-is)V(-is)\zeta^{-\alpha}+O(1). \tag{2}
$$

At either starting point the local interior formula gives (2)
on every closed subsector of $|\arg\zeta|<\pi/2$ by the summable
coefficient error. This gives on the starting transverse line
a sector in $\xi$ centered at $\omega\pm\epsilon$, of half width
arbitrarily close to $\pi/2$. The branch of $\zeta^{-\alpha}$ is
the one real on the positive ray. In particular it agrees on the
common ray with the continuous determination in the right half plane.

Use the integral construction (4) and (5) of that argument. The
first datum, $f$ on the transverse line at the beginning of each
step, comes from the current expansion. The other datum is $g$
on $\xi=\xi_*$ for a small nonzero $\xi_*$ on the common ray.
This datum is available in the original domain by the strict inward
condition uniformly on each short segment of the path. On the last
segment both inequalities follow by the transverse calculation at
the endpoint and continuity, taking that segment short enough.
Indeed the second inequality is weak on $\xi=0$ and its differential
strictly inward. Use thin tubes around the segments as before.
At intersections of the data lines the solutions agree with the
original function by uniqueness. They continue to agree along
the common ray by moving along these tubes and then varying the
radius of the ray inside the original domain.

In a chart the expansion on return to the original coordinates has
a holomorphic leading vector times $\zeta^{-\alpha}$ and bounded
error, by (5) there and $\alpha<1$. The vector equals the one in
(2) by the identity theorem, since it is already known on an open
piece of the preceding chart. The transformations of the sector
cost arbitrarily little angle by shrinking the radius, as the
linear part of every change of label is one. The number of charts
is finite, so the total loss may be kept less than $\epsilon/2$.
The two final sectors agree near the common ray and cover
$|\arg\zeta|\le\pi/2+\epsilon/4$ at the endpoint and on a smaller
neighborhood of it. As in the original edge argument, the strict
inward transverse ray connects to the radial approach at fixed $s$
inside both inequalities.

This proves (2) at the edge. For the other singularity use reflection.
For use in [the estimate at infinity](negative-euler-uniform.md)
one also needs (2) at an interior point with $t$ large real.
The same proof uses a path on the imaginary $s$ axis. On that
axis $\arg h$ is constant, since $u,w$ are real there, $S$ is
pure imaginary and $u'$ is pure imaginary. Its argument is
$\pm\tau\pi/2$ by the local expansion, so one can again begin
with two small arcs and use the central ray. Only one circle
inequality is needed along this path.

Together with the ordinary continuations, the edge expansions give
(1) of the two singularity calculation at $m=2$. The proof at infinity
and the subsequent [zero count](negative-euler-eventual.md) now
apply without change.
