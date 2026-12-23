# Two conjugate singularities on the negative axis

Fix $m\ge3$. Use the [interior asymptotic formula](negative-euler-interior.md)
and all its notation. Put $\alpha=1+\kappa$, so $0<\alpha<1$.
At $t=x+i\pi/2$ with $x$ real, uniformly on compact intervals we have
$$
 Y_n(t)=C n^{\alpha-1}\left[
 A(t)V(t)R(t)^n+(-1)^n\overline{A(t)V(t)R(t)^n}\right]
 +O(|R(t)|^n/n). \tag{1}
$$
This controls the sign when the two waves reinforce.
The [uniform argument at infinity](negative-euler-uniform.md)
extends the formula to a growing range of $x$.

## The generating function and its characteristic curves

For $F(t,b)=\sum_{n\ge0}Y_n(t)b^n$ the
[strip bound](negative-euler-distribution.md#an-upper-bound-for-the-polynomials)
gives joint analyticity for $|b|\exp\Phi(t)<1$. Summing the recurrence gives
$$
 (I-bM(t,0)) F_b=M_z(t)F_t+D(t)F. \tag{2}
$$
The slopes $l=db/dt$ of the characteristics are the eigenvalues of
$M_z^{-1}(bM(t,0)-I)$. Indeed $\det M_z=-m/4$. The equation is
$$
 0=\det(I-bM(t,0)+lM_z)
 =1-mb\cosh t-ml\sinh t+\tfrac m4(b^2-l^2). \tag{3}
$$
At an edge point with $|b|=1/|R(t)|$ the slopes are distinct.
Coincidence requires $b=2\cosh t\pm2a$ of modulus at least $2a$.
But $|b|=2|u(it)|\le 2/m$ by the bounds for $A,B$ in the
[real estimates](negative-euler-distribution.md#real-estimates)
there (use $\gamma<1$).

Where the slopes are distinct, diagonalize the coefficient of $\partial_b$
in the equation solved for $F_t$. For each slope integrate
$db/dt=l(t,b)$ with the starting value on a transverse line as label.
These two holomorphic labels $\xi,\eta$ are independent local
coordinates since the slopes differ. With a holomorphic change
of the dependent variables the equations take the form
$$
 f_\eta=p f+q g,\qquad g_\xi=r f+s g. \tag{4}
$$
Here $p,q,r,s$ are local holomorphic coefficients. The data are
$f(\xi,\eta_*)$ and $g(\xi_*,\eta)$. Integrate the two equations,
each in its indicated variable, from the corresponding data line.
On a small product of disks the resulting integral operator is a
contraction in supremum norm, giving a unique holomorphic solution.
The same reasoning applies to a sector in $\xi$ with vertex zero,
radius $d$ and opening less than $2\pi$, for data $f=O(|\xi|^{-\alpha})$
and bounded $g$. Use the norm
$$
 \max\big(\sup(|\xi|/d)^\alpha |f|,\ \sup |g|\big).
$$
Take $\xi_*$ on the positive ray inside the sector. Paths along radii
and a circular arc have integral of $(d/|\xi|)^\alpha|d\xi|$ at most
a constant times $d$, since $\alpha<1$. This proves contraction after
shrinking the two radii. In particular $g$ stays bounded, and
$$
 f(\xi,\eta)=f(\xi,\eta_*)\exp\!\left(\int_{\eta_*}^\eta p(\xi,v)\,dv\right)+O(1). \tag{5}
$$
One can use any positive base point inside the sector, since the
path estimate is uniform.

## Continuation at the ordinary points of the circle

Near $t_0=x_0+i\pi/2$ put $R_1=R(t)$ and $R_2=-R(t-i\pi)$,
both continued locally across the edge. For $b\ne0$ the two real
functions $\log|bR_j(t)|$ vanish on the edge circle,
and where both are negative $F$ is defined. Let $z_j=R_j'/R_j$.
For a characteristic direction $(dt,db)=(w,lw)$ the two differentials are
$$
 \Re((z_j+l/b)w),\qquad j=1,2.
$$
One can choose $w$ making both strictly negative unless
$-l/b$ lies on the segment from $z_1$ to $z_2$. In that case (3)
gives an eigenvalue $1/b$ for $M(t,-l/b)$. The
[edge inequality](negative-euler-distribution.md#a-quadratic-in-the-eigenvalue)
is strict inside that segment, and at its endpoints the second
eigenvalue is strictly smaller in modulus. Hence the only exceptions
are $b=1/R_j$.

At any other point take the two coordinates of (4), centered there.
Each coordinate direction has a complex multiple strictly inward for
both differentials. Take the two data lines by moving a distance
$\epsilon$ in those respective inward directions. From either line
one may vary the other coordinate from its inward value back to
zero while remaining in the domain, with a margin of order $\epsilon$,
by Taylor expansion. This remains true in thin open tubes about
the segments. Solve (4) on the product of those tubes, using the
same contraction on the convex tubes. The result agrees with $F$
near the intersection of the data lines by uniqueness and continues
it through the given point. To see the agreement with the original
germ, move along both segments toward zero in the same proportion.
This path remains inside both inequalities until its endpoint,
where the common sublevel set is locally connected (use the independent
real coordinates $\log|bR_1|,\log|bR_2|$).

## Continuation at an exceptional point

Near $b=1/R(t)$ put $\zeta=1-bR(t)$. In these coordinates (2) reads
$$
 B F_t+(I-(1-\zeta)H)F_\zeta=-D F/R.
$$
Here $B=M_z/R$ as in the interior argument. One family has
$d\zeta/dt=0$ at $\zeta=0$ and has slope
$\zeta/v(t)+O(\zeta^2)$ nearby. Indeed the eigenvalue equation is
$\det(I-(1-\zeta)H-l B)=0$ and its first order equation at the
simple zero is $\zeta-l LBV=0$. Recall $v=LBV$ points strictly
inward, so in particular it is nonzero. We may choose the first
characteristic coordinate of (4) as
$$
 \xi=h(t)\zeta+O(\zeta^2),\qquad h(t_0)=1,\qquad h'/h=-1/v,
$$
and take $\eta=t$ along $\xi=0$. At $\xi=0$ the first column
of the change from $(f,g)$ back to $F$ may be chosen to be $V(t)$.

We need a sector slightly larger than a half plane. Choose two interior
points $t_\pm=t_0+\epsilon v(t_0)(1\pm i\delta)$ with fixed sufficiently
small $\delta>0$ and then sufficiently small $\epsilon>0$. The
arguments of $h(t_\pm)$ have opposite signs by the formula for $h'$.
On $\eta=t_\pm$ the variable $t$ is $t_\pm+O(\xi)$. On any closed
angular subsector of $|\arg(\xi/h(t_\pm))|<\pi/2$, for small $|\xi|$,
we are inside the strip and $|bR(t)|<1$. By the interior estimate,
$$
 F(t,b)=C\Gamma(\alpha) A(t)V(t)\zeta^{-\alpha}+O(1). \tag{6}
$$
Indeed the coefficients after removing $R^n$ differ from
$C\Gamma(\alpha)A V [w^n](1-w)^{-\alpha}$ by $O(n^{\alpha-2})$,
a summable error by the gamma ratio estimate. This gives
$f(\xi,t_\pm)=K_\pm \xi^{-\alpha}+O(1)$ on the two data lines,
with consistent branches near the positive ray.

For the other data line choose $\xi_*$ small along a direction of
the transverse characteristic pointing strictly inside both inequalities.
Such a direction exists by the ordinary point calculation applied to
the other slope. In particular $\Re\xi_*>0$ to first order, so this
ray belongs to both sectors for $\epsilon$ sufficiently small.
The integral construction also works with $\xi_*$ on this ray.
On $\xi=0$ the segments from $\eta=t_0$ to $t_\pm$ lie on
$|bR_1|=1$ with $|bR_2|\le1$, since they head into the strip
and the two gradients differ in the normal direction. Moving
a small distance in the chosen $\xi$ direction puts both segments
strictly in the domain, by continuity of the differentials. Thus
$g(\xi_*,\eta)$ is known and bounded in thin tubes around the segments.
Choose the sector radii first, then $\xi_*$ within them, then the
tube widths. This avoids any assumption of continuation across the
circle for the initial data.

Apply (5) on both sectors. The solutions agree near
$(\xi_*,t_0)$ by continuation through the original domain along
the data lines, and hence throughout the common sector near $t_0$.
They also agree with the original series for $t=t_0$, $\zeta>0$
small. Indeed first follow the chosen $\xi$ ray to a small radius
at $\eta=t_0$, then join to the radial direction $dt=0$, $d\zeta>0$
by a straight segment in the two coordinates. Both directions are
strictly inward for the two differentials, and their $\xi$ components
stay in the common sector. Taylor expansion justifies the segment for
sufficiently small radius.

Since $\alpha<1$, (5) gives a holomorphic amplitude times
$\zeta^{-\alpha}$ with bounded remainder. Replacing the amplitude
by its value at $\zeta=0$ costs $O(|\zeta|^{1-\alpha})$. Its value
is precisely the one in (6), by comparison for $t$ just inside
the strip and analytic continuation in $t$. We obtain (6) jointly
for $t$ near $t_0$ and
$$
 0<|\zeta|<d_0,\qquad |\arg\zeta|<\pi/2+\delta_0
$$
with some $d_0,\delta_0>0$, by taking slightly smaller sectors whose
union still has opening greater than $\pi$. The second singularity
has the conjugate expansion by $Y_n(t-i\pi)=(-1)^nY_n(t)$ and reality.

## Coefficients

Subtract the two terms in (6) and its reflected version from $F$,
each with its own singularity. They are distinct since $\Re u(it)>0$
on this edge. The difference is bounded in the two sectors and
continues across the remaining arcs. To estimate its coefficient,
deform the Cauchy circle outwards except for two indentations.
In either $\zeta$ coordinate follow the rays
$\arg\zeta=\pm(\pi/2+\delta_0/2)$ down to $|\zeta|=1/n$ and join
them by the inner arc through the positive ray. On each ray
$|1-\zeta|^{-n-1}\le\exp(-c n|\zeta|)$ for some $c>0$ at small
radius. The arc has length $O(1/n)$ with bounded weight. The
remaining contour can be chosen strictly outside the circle, by
the ordinary continuations and compactness. This proves the
$O(|R|^n/n)$ error. All choices work on neighborhoods of the edge
point, and a finite covering suffices on compact intervals.
The binomial coefficients of the two singular terms give (1).
