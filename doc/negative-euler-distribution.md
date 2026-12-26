# Limiting zeros of the negative Eulerian recurrence

Use the [Eulerian recurrence with negative lag](negative-euler-lag.md).
For real $m\ge2$, the empirical measures of its zeros converge
weakly to a probability measure supported on the closed negative real
axis. More precisely, for every bounded continuous $f$ on $\mathbb C$,
$$
 \lim_{n\to\infty}\frac1n\sum_{P_n(\lambda)=0} f(\lambda)
   =\frac1\pi\int_{\mathbb R}
    f(-e^{2x})\,\frac{d}{dx}\arg u(\pi/2+ix)\,dx. \tag{1}
$$
Zeros are counted with multiplicity. Here $u$ is the analytic function
of the [limiting moment test](negative-euler-moments.md), with
$a=\sqrt{1-1/m}$ and
$$
 u(0)=1-a,\qquad
 u'(s)=\sin s-\sqrt{a^2-(u(s)-\cos s)^2}
$$
on the real interval $0<s\le\pi/2$. We use the continuous argument
starting at zero. Its derivative in (1) is strictly positive.
In particular the number of zeros outside any fixed open neighborhood
of the closed negative axis is $o(n)$. Weak convergence alone would allow
nonreal pairs approaching the axis. The [zero count](negative-euler-eventual.md)
excludes them in every sufficiently large row.

The proof below treats $m\ge3$. For $2\le m\le3$ use the
[alternative upper bound](negative-euler-contact.md) with the
[parameter estimates](negative-euler-range.md) in place of
the spectral argument for (5). The passage from (5) to (1) is unchanged.

The proof bounds two polynomials simultaneously in the complex plane.
Their recurrence involves a derivative. For a smooth exponential
weight, Cauchy's estimates turn differentiation into multiplication
by the logarithmic derivative of the weight, up to a smaller error.
The main issue is a corner of the weight along the line representing
negative arguments.

## The two functions and the weight

Let $t=x+iy$, and let $G_n(t)=e^{-nt}P_n(e^{2t})$. Use $B_n$
from the [positive recursion](negative-euler-lag.md#a-positive-recurrence)
and put
$$
 Y_n(t)=\frac{e^{-nt}}{n!}\binom{P_n(e^{2t})}{B_n(e^{2t},1)}.
$$
Define the matrix
$$
 M(t,z)=\frac{e^t(1-z)}2\begin{pmatrix}0&m\\0&m\end{pmatrix}
       +\frac{e^{-t}(1+z)}2\begin{pmatrix}m&0\\m-1&0\end{pmatrix}.
$$
The [positive matrices](negative-euler-convergence.md#the-positive-matrices)
give, with derivatives acting only on the following vector,
$$
 Y_n=\left(M(t,\partial_t/n)+E_0(t)/n\right)Y_{n-1},\qquad
 E_0(t)=e^t D_++e^{-t}D_- -M(t,0). \tag{2}
$$
Indeed, a displacement $d$ at step $n-1$ contributes factors
$(n-1\mp d)/2$ on the two transitions, with $\partial_t$ acting
as multiplication by $d$.

On $|y|\le\pi/2$ set
$$
 R(t)=\frac1{2u(it)},\qquad \Phi(t)=\log |R(t)|.
$$
Extend $\Phi$ periodically in $y$ with period $\pi$. The argument in
[the strip](negative-euler-moments.md#analytic-continuation-into-a-strip)
and reflection, using the even real germ of $u$, show that $R$ is
analytic and nonzero up to either edge, locally across each edge.
The two values of $\Phi$ agree there. In the interior $\Phi$ is
harmonic, and $z=R'/R=\Phi_x-i\Phi_y$ satisfies
$$
 R^2-m(\cosh t-z\sinh t)R+\frac m4(1-z^2)=0. \tag{3}
$$
This follows from the differential equation for $u$ and is precisely
the characteristic equation of $M(t,z)$.

We will prove the following bound by real inequalities below.
Write $\rho$ for spectral radius. On the lower edge $t=x-i\pi/2$,
write $R'/R=p+iv$ with $p,v$ real. Then
$$
 \rho(M(t,p+iq))\le |R(t)|\qquad (-|v|\le q\le |v|). \tag{4}
$$
The other edge follows by conjugation. This includes both limiting
gradients of the periodic weight and every convex combination of them.
In the open strip, the same bound holds at $z=R'/R$. Indeed, the
other eigenvalue divided by $R$ equals $m(1-z^2)/(4R^2)$. This analytic
function tends uniformly to zero as $|x|\to\infty$ by the
[estimates at infinity](negative-euler-moments.md#behavior-at-infinity-and-the-cut).
Apply the maximum modulus principle on rectangles. Translations by
$i\pi$ only negate the matrix.

## An upper bound for the polynomials

We show that on every compact set, uniformly,
$$
 \frac1n\log\|Y_n(t)\|\le\Phi(t)+o(1), \tag{5}
$$
using the maximum norm. First consider the region $L\le |x|\le L+1$
for large fixed $L$. Nonnegativity and $B_n\le A_n$ coefficientwise
bound both components by $G_n(x)/n!$. Omitting the subtracted lag
in the original rule gives a coefficientwise upper bound by induction,
since the remaining operator is positive. For the centered rows
$\widehat G_n$ of this last recurrence one has
$$
 \widehat G_n=(2+m(n-1))\cosh x\,\widehat G_{n-1}
                     -m\sinh x\,\widehat G'_{n-1},\qquad
 \sum_{n\ge0}\frac{\widehat G_n(x)}{n!}b^n
 =\left(\frac{\sinh x}{\sinh(x-mb\sinh x)}\right)^{2/m}.
$$
The generating function follows by differentiation and its value at
$b=0$. For fixed $0<\delta<1$, substitute $b=(1-\delta)x/(m\sinh x)$,
inside its disk of convergence, and use nonnegative coefficients in
$b$. The upper exponent is at most
$\log(m\sinh x/((1-\delta)x))+O_{\delta,L}(1/n)$.
Since $\Phi(t)=\log(m e^{|x|}/(2|x|))+O(1/|x|)$ uniformly, given
$\epsilon>0$ we may first take $\delta$ small and then $L$ large so
the upper exponent on this region is at most $\Phi+\epsilon$ for
large $n$.

On $|x|\le L+1$ choose a smooth periodic $\phi$ such that
$$
 \Phi+\epsilon\le\phi\le\Phi+3\epsilon,\qquad
 \rho(M(t,\phi_x-i\phi_y))\le e^{\phi-\epsilon/2}.
$$
Indeed convolve $\Phi$ locally with a nonnegative smooth approximate
identity and add $2\epsilon$. The gradients are weighted averages of
the piecewise smooth gradients since the values agree along the edges.
Any limit of gradients as the support shrinks and the evaluation point
converges is a gradient in the interior or belongs to the segment in
(4) at an edge. Compactness modulo the period and continuity of
spectral radius give the asserted uniform bound.

Put $z(t)=\phi_x-i\phi_y$. For some fixed integer $k$,
$$
 \sup_{|x|\le L}\|e^{-k\phi(t)}M(t,z(t))^k\|<1/2.
$$
For example, the normalized matrices are uniformly bounded and their
eigenvalues have modulus at most $e^{-\epsilon/2}$. Cayley–Hamilton
bounds their $k$-th powers by $O(k e^{-(k-1)\epsilon/2})$, also for
coincident eigenvalues.

Let $H_j=\sup_{|x|\le L+1}e^{-j\phi(t)}\|Y_j(t)\|$, finite by
periodicity of the norm. At $|x|\le L$ apply Cauchy's estimates
on $|\zeta|=n^{-2/3}$ to
$$
 e^{-(n-k)(\phi(t)+z(t)\zeta)}Y_{n-k}(t+\zeta).
$$
Its norm is at most $H_{n-k}\exp(O(n^{-1/3}))$ by Taylor's theorem
for $\phi$. Thus for $0\le j\le k$,
$$
 n^{-j}\partial_t^j Y_{n-k}(t)
 =z(t)^j Y_{n-k}(t)+
 O_k(n^{-1/3})e^{(n-k)\phi(t)}H_{n-k}.
$$
Indeed each derivative landing on the displayed analytic function
costs $O_k(n^{2/3})$ instead of $O(n)$ after restoring the exponential.

Compose (2) for $k$ steps. As a polynomial in $n^{-1}\partial_t$ with
matrix coefficients on the left, its coefficients are those of
$M(t,z)^k$ up to $O_k(1/n)$. Every derivative falling on an
intermediate coefficient costs a factor $1/n$, and replacing
$1/(n-j)$ by $1/n$ in a scaled derivative changes its multiplier
by $O_k(1/n)$. The preceding estimates give
$$
 e^{-n\phi(t)}\|Y_n(t)\|
 \le (1/2+O_k(n^{-1/3}))H_{n-k} \qquad (|x|\le L).
$$
On the outer bands the bound is at most one for large $n$. Consequently
$H_n\le\max(1,H_{n-k})$ eventually. Taking $\epsilon$ arbitrarily
small proves (5).

## From the upper bound to the limiting zeros

Set $g_n=n^{-1}\log|G_n/n!|$. The [real growth law](negative-euler-convergence.md)
gives $g_n(0)\to\Phi(0)$. On the open strip $g_n-\Phi$ is subharmonic
and locally bounded above by $o(1)$. It converges to zero in local
$L^1$. Indeed the submean inequality at zero proves this on every disk
centered there and compactly contained in the strip. To propagate to
a neighboring disk, choose points near its center where the difference
tends to zero, possible by the previous $L^1$ convergence if the center
is in the previous disk. The same submean inequality on slightly larger
disks about those points proves convergence on the new disk. A finite
chain of disks and compactness suffice. Periodicity gives the same
conclusion away from all the edges.

This convergence holds in local $L^1$ on the entire plane. To see it
directly, factor the monic polynomial and write
$$
 g_n(t)=c_n+\frac1n\sum_{P_n(\lambda)=0}
      \log\frac{|e^t-\lambda e^{-t}|}{1+|\lambda|}.
$$
The summands have uniformly bounded $L^2$ norm on compact sets.
For very large or very small $|\lambda|$ they are uniformly bounded.
In a fixed compact annulus the reverse triangle inequality gives a
lower bound on the ratio by a constant times
$|x-\tfrac12\log|\lambda||$ on any bounded rectangle, and the logarithmic
singularity is square integrable uniformly in its location. The upper
bound is $|x|$ for the logarithm. Convergence inside the strip now bounds
$c_n$, so $g_n$ is bounded in local $L^2$. Neighborhoods of the edges
of arbitrarily small area can therefore be discarded in local $L^1$.

The distributional Laplacian of $g_n$ divided by $2\pi$ counts the
zeros of $G_n$ with weight $1/n$. On the cylinder modulo $i\pi$ each
zero of $P_n$ occurs once under $t\mapsto e^{2t}$, since $P_n(0)=1$.
The limiting Laplacian is concentrated at the seam $y=-\pi/2$.
There the jump of $\Phi_y$ from below to above is
$2\,d\arg u(\pi/2+ix)/dx$ by the Cauchy–Riemann equations and
reflection. This gives (1) for compactly supported smooth tests on
the cylinder. The [boundary calculation](negative-euler-moments.md#behavior-at-infinity-and-the-cut)
shows that the argument is increasing from $-\pi/2$ to $\pi/2$.
Thus the limit has mass one. By cutting off at large $|x|$ one obtains
weak convergence of probability measures and (1).

## Proof of the edge bound

It remains to prove (4). It suffices to take $x\ge0$ by reflection
and evenness of $R$. Write $h=1/m\le1/3$, so $a^2=1-h$. Along the edge
use
$$
 u(\pi/2+ix)=A+iB,\quad S=\sinh x,\quad T=\cosh x,\quad
 X=S/T,\quad t_0=1-X^2,\quad U=B+S,
$$
and let $C-iD=\sqrt{a^2-(A+iU)^2}$. The
[edge equations](negative-euler-moments.md#analytic-continuation-into-a-strip)
give
$$
 A'=-D=-AU/C,\qquad B'=T-C,\qquad
 E=C^2-U^2=a^2-A^2+D^2,\quad 0<E\le a^2.
$$
Here primes on $A,B$ are derivatives in $x$, and $A>0$, $B\ge0$.

### Real estimates

First,
$$
 3h/4\le A(0)\le h.
$$
Indeed, the differential equation on the real interval yields
$2\sin s\,u'=h-2u\cos s+u^2+(u')^2$.
Integrating $(u\sin s)'\ge h/2$ gives the lower bound.
For the upper bound compare with $H=h/(1+a\cos s)$, with the
same initial value. Put $c=\cos s$ and $l=ah/(1+ac)^2<1$.
Then $H'=l\sin s$ and
$$
 (1-c^2)(2l-l^2)-h+2Hc-H^2
 =\frac{h(1-c)}{(1+ac)^4}
 \left[
   (a^4+2a-2)+(a^4+2a^3+4a^2-4a)c
   +(a^4+4a^3-2a^2)c^2+a^4 c^3
 \right].
$$
All four coefficients in brackets are positive for $a\ge\sqrt{2/3}$,
as seen at the left endpoint and by differentiation. Hence
$H'>\sin s-\sqrt{a^2-(H-\cos s)^2}$ for $s>0$.
Near zero the right side is decreasing in the dependent variable,
so $u$ cannot exceed $H$ there. A first crossing later is excluded
by the strict inequality.

Set $\gamma=153/200$. We next show
$$
 3h t_0/4\le A\le h\sqrt{t_0},\quad
 h x e^{-x}/2\le B\le\gamma h X,\quad
 X\le U/C\le V X,
$$
where
$$
 e=2/3-t_0^2/9,\qquad f=1+\gamma\sqrt{t_0}/3,\qquad
 V=\frac{f}{\sqrt{e t_0+f^2 X^2}} .
$$
Since $U\ge S$ and $E\le1$, we have $U/C\ge X$ and
$A\le h/T$. The function $b\mapsto\sqrt{E+(S+b)^2}$ has slopes
between $X$ and one on $b\ge0$. Therefore
$$
 h/(2T)-B\le B'\le T-\sqrt{S^2+E}-XB.
$$
Also $E\ge1-h-h^2$. Thus
$T-\sqrt{S^2+E}\le h(1+h)/(T(1+\sqrt{1-h-h^2}))\le\gamma h/T$.
Multiplying the two differential inequalities by $e^x$ and $T$,
respectively, gives $B\ge hxe^{-x}/2$ and $B\le\gamma h x/T\le\gamma hX$.
Now $E=1-h-A^2(1-U^2/C^2)\ge1-h-h^2 t_0^2\ge e$ and $U\le Sf$,
which proves the bound using $V$. Since $1\le V\le2$
by $e\ge5/9$ and $f\le1+\gamma/3$, integration gives
$A\ge A(0)/T^2$ as claimed.

The refined bound for $E$ and $XB\ge h X^2/(2T(1+X))$ give
$$
 B'\le h\sqrt{t_0}\,\beta,\qquad
 \beta=\frac{1+t_0^2/3}{1+\sqrt{1-t_0/3-t_0^3/9}}-\frac{X^2}{2(1+X)}>0.
$$
Finally $p=(AD-BB')/(A^2+B^2)\le V X$. Indeed for $B>0$,
$-B'/B\le1-h/(2TB)\le X$, since
$2\gamma T X(1-X)\le2X\sqrt{1-X}\le1$.

### A quadratic in the eigenvalue

Write
$$
 r=|R(t)|,\quad k=\frac{m}{4r^2}=m(A^2+B^2),\quad
 N_*=k(p^2+v^2)=m(D^2+(B')^2).
$$
The preceding bounds imply $k\le\mu$ and $N_*\le\nu$, where
$$
 \mu=\frac{t_0+\gamma^2 X^2}{3},\qquad
 \nu=\frac{t_0 V^2 X^2+
       \max(\sqrt{t_0}\beta,\gamma X-\sqrt{t_0}/2)^2}{3}.
$$
We record the univariate inequalities needed below. Put
$$
 L=(1-\mu-\nu)(1-\mu-3\nu),\qquad
 J=1+\mu+2V(1-\mu-2\nu)-V^2(2\mu+\nu).
$$
For $0\le X\le1$ we have
$$
 \mu+3\nu<1,\qquad L+2\mu X^2\min(0,J)>0. \tag{6}
$$
For $X\le4/5$ put $\alpha=(3t_0/4)^2$,
$\delta=\max(0,\gamma\sqrt{t_0}\beta-\alpha)$. Then
$$
 3L>2X^2\delta^2(2\mu+\nu)/\alpha+4X^2\delta. \tag{7}
$$
For $X\ge4/5$ we have
$$
 3L>2t_0\beta^2(2\mu+\nu)+4\gamma X^2\sqrt{t_0}\beta. \tag{8}
$$
These are finite rational interval checks. Run the
[standalone checker](../scripts/check-negative-euler-strip.py)
with Python 3. It splits $[0,1]$ into 500 equal parts and rounds
square roots outwards by integer square roots scaled by $10^{10}$.
For an upper bound on $V$ it uses the upper bound for $f$ in both
places, since $f/\sqrt{e t_0+f^2 X^2}$ increases with $f$. In (6)
the minimum of zero and $J$ is nonincreasing in $\mu,\nu,V$ for
$V\ge1$. For $V$ this follows by concavity in $V$ and positivity
at $V=0$. All other replacements use elementary interval bounds.

For $|q|\le |v|$, divide the eigenvalues of $M(x-i\pi/2,p+iq)$
by $-ir$. The normalized equation is $\lambda^2-b\lambda-c=0$, with
$$
 b=\frac{mT}{r}(X-p-iq),\qquad c=k(1-(p+iq)^2).
$$
In particular $|c|\le k+N_*<1$. Both roots have modulus at most one
if and only if $|b+\bar b c|\le 1-|c|^2$. Indeed the difference of the
squared right and left sides equals
$(1-|\lambda_1|^2)(1-|\lambda_2|^2)|1-\lambda_1\bar\lambda_2|^2$
and $|\lambda_1\lambda_2|<1$. At $q=v$ one root has modulus one
by (3), so equality holds. The right side decreases with $y=q^2$,
since $|c|^2=k^2((1-p^2)^2+2(1+p^2)y+y^2)$.

It suffices to show that the squared left side increases with $y$.
After dividing by $(mT/r)^2$ it equals
$$
 \left[(X-p)(1+k(1-p^2))+k(X+p)y\right]^2
 +y\left[1-k(1+p^2-2Xp+y)\right]^2.
$$
Put $Z=\sqrt k X$, $P=\sqrt k p$, $N=k(p^2+y)\le\nu$.
Differentiating and dropping the nonnegative term $2k^2(X+p)^2y$
gives a lower bound
$$
 (1-k-N)(1-k-3N)
 +2Z^2(1+k+P^2)+4ZP(1-k-2N+P^2)
 -2P^2(2k+N-P^2). \tag{9}
$$
For $P\ge0$, use $P\le V Z$. By concavity of
$1+k+2l(1-k-2N)-l^2(2k+N)$ on $0\le l\le V$, (9) is at least
$L+2\mu X^2\min(0,J)>0$. Here its value at $V$ is bounded below by
$J$ since $V\ge1$.

For $P<0$ the lower bound (9) is at least
$L-4|ZP|-2P^2(2\mu+\nu)$ because $1-k-2N+P^2\le1$.
If $X\le4/5$, then
$$
 0<BB'-AD\le h^2 X\delta,\qquad
 |ZP|=X(BB'-AD)/h\le h X^2\delta,\qquad
 P^2\le h X^2\delta^2/\alpha,
$$
using $A^2\ge h^2\alpha$. This gives positivity by (7).
For larger $X$, drop $AD$ and use
$|ZP|\le h\gamma X^2\sqrt{t_0}\beta$ and
$P^2\le (B')^2/h\le h t_0\beta^2$. Now (8) applies. This proves
(4) and completes the proof of (1).

## Failure of the bound at two

The bound (4) fails at $x=0$ for $m=2$, even at an endpoint
of the gradient segment. By the [real branch bound](negative-euler-moments.md#a-uniform-bound-at-the-middle)
the solution is defined through $s=L=\pi/2$. Write $A=u(L)$.
The identity for $(u\sin s)'$ above gives
$$
 A=\pi/8+\tfrac12\int_0^L (u^2+(u')^2)\,ds
 \ge \pi/8+\tfrac12 A^2\tanh L .
$$
For the inequality integrate $(u'-u\tanh s)^2\ge0$.
This forces $A>1/2$. Indeed $y-y^2\tanh L/2$ increases on
$[0,1/2]$, and its value at $1/2$ is smaller than $\pi/8$ since
$\pi+\tanh(\pi/2)>4$ (use $\pi>3.1$ and $e^3>19$).

At the endpoint $z=R'/R$ of (4), one eigenvalue is $R$.
By (3) the other eigenvalue divided by $R$ has modulus
$$
 m\left(A^2+\big(1-\sqrt{1/2-A^2}\big)^2\right)>1,
$$
since $A>1/2$. The [weight calculation](negative-euler-weight-bounds.md#the-minimum-of-the-limiting-weight)
identifies the exact parameter at which this modulus crosses one.
Thus at two the estimate used in (5) cannot follow from
domination by this eigenvalue on the whole strip. The [continuation argument](negative-euler-contact.md)
instead supplies (5) in this case.
