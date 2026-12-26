# A phase estimate that can be differentiated in the degree

We refine the [two singularity estimate](negative-euler-uniform.md)
for the [root inequalities](negative-euler-trajectories.md).
Fix a real $m\ge2$. Write
$$
 \eta=1/m,\quad h=2/m,\quad p=\pi/2,\quad T=x+C_m,\quad
 \beta=\beta(x),\quad \phi=\arg\beta,\quad \psi=\arg A(x+ip).
$$
Use the branches in the [zero count](negative-euler-eventual.md).
The exponent $\alpha$ in the uniform estimate belongs to $(0,1)$.
Define
$$
 x_{n,j}=-\tfrac12\log \xi_{n,j},\qquad u_{n,j}=4\sinh^2 x_{n,j}.
$$
Here $-\xi_{n,j}$ is the $j$th zero from zero. We allow
$x_{n,(n+1)/2}=0$ in odd degree.

For each fixed $j$, comparisons across three rows cancel quantities
much larger than the expected second difference. The required
accuracy comes from keeping a contour integral as a function of
the degree, without estimating successive errors separately.

**Lemma.** For $\sqrt{n\log n}\le j\le\lfloor n/2\rfloor$ there is
a smooth real interpolation $x=x(s)$, $n-1\le s\le n+1$, such that
$$
 x_{r,j}=x(r)+O(n^{-9}) \qquad (r=n-1,n,n+1).
$$
It is defined by a phase equation
$$
 \Theta(s,x(s))=\pi(j-1/2).
$$
On compact intervals of $x$ we have
$$
 \Theta(s,x)=s\phi(x)-\psi(x)+O(n^{-\alpha}),                    \tag{1}
$$
including derivatives of the error through order two in
$s\partial_s,\partial_x$. If $x\to\infty$ in the indicated range,
$$
 \Theta(s,x)=(s+\alpha)\arctan(p/T)-\pi\eta+o(n/x^3),             \tag{2}
$$
including derivatives of the error through order two in
$s\partial_s,x\partial_x$. The formulas are local. One choice of
phase works for all three rows in a given comparison.

We also need a consequence for the coefficients near the ends.
Put
$$
 d_l=e^{2C_m l}\lim_{n\to\infty}
       \frac{[z^l]P_n(z)}{(1+ml)^n}.
$$
The [lattice estimate](negative-euler-lattice.md) proves existence
and $d_l\asymp(l+1)^{\alpha-1}$. With $\Delta$ the forward
difference in $l$, for each fixed $a\ge1$ we have
$$
 \Delta^a\log d_l=O_a(l^{-a}).                                    \tag{3}
$$

## The limit of the singularity at infinity

Use the [continuation in a bounded band](negative-euler-uniform.md#transport-in-a-bounded-neighborhood-of-the-last-part-of-the-circle).
Write
$$
 W(x,b)= e^{-b}\sum_{l\ge0}P_l(-e^{-2x}) b^l/l!
$$
for its first component. On the fixed sector at the upper singularity,
write $b=\beta+v$ with $v$ small and $|\arg(-v)|<\pi/2+\epsilon$.
We claim that there is a function $G(v)$ with
$$
 \begin{aligned}
 W(x,\beta+v)&=G(v)+O((1+x)e^{-2x}|v|^{-\alpha}),\\
 G(v)&=D(-v)^{-\alpha}+O(1),\qquad D>0,\\
 G(v)&=\sum_{l\ge0}d_l e^{mlv} \quad(\Re v<0).
 \end{aligned}                                                    \tag{4}
$$
The first estimate is uniform also in a fixed small complex
neighborhood of each large real $x$, with real parts in the bound.

Here are details. In the characteristic coordinates of equations
(7) and (8) of the continuation proof, $u$ labels the characteristics
and $u=i\pi/m$ at the upper tip. At fixed $u$, the first diagonal
component $f$ satisfies
$$
 f_y=O((1+\Re y)e^{-2\Re y})(|f|+|g|).
$$
There $f=O(|u-i\pi/m|^{-\alpha})$ and $g$ is bounded.
Integration to infinity gives convergence with the stated error.
The limit is independent of the bounded imaginary part of $y$
by the same estimate on vertical segments. The first row of the
change back from the diagonal components is $(1,0)+O((1+x)e^{-2x})$.
Also $u-i\pi/m=v(1+O((1+x)e^{-2x}))$ by the derivative bound on
the change of variables, centered at the exact tip. Thus Cauchy's
derivative estimate on a slightly smaller sector gives the first
line of (4). The same proof gives convergence on the intervening
arcs, away from the tips. The coefficient of $(-v)^{-\alpha}$ in
the uniform estimate has a nonzero limit by its formulas (1), (3)
and (6).

To identify the limit take $x$ real, $\Re v<0$, and first replace
$\beta$ by $hT+i\pi/m$, which has the same limit after centering.
For fixed $l$ divide the $l$th column by $(1+ml)^n$. These terms
tend to $e^{-2C_m l}d_l$ and are bounded by that limit.
In the exponential generating function this gives the $l$th
limit $d_l e^{mlv}$, since the phase $e^{i\pi l}$ cancels the
alternating sign. Explicitly, the absolute exponential sum for
that column is bounded by
$$
 e^{|b|-\Re b}d_l\exp\big(ml(\Re v+|b|-\Re b)\big)
$$
and $|b|-\Re b=O(1/x)$ on compact sets. For each fixed $l$ the contribution
from finitely many initial indices of the exponential series tends
to zero. After index $N$ the error in replacing the normalized
column by its limit is bounded by the displayed majorant times
the largest relative error from $N$ onwards. This tends to zero
as $N$ increases. Summability now justifies both limits. They also show
$D>0$ on taking $v$ negative real.

Consequently $g(z)=\sum d_l z^l$ continues through the unit circle
away from $1$ and to a sector $|\arg(1-z)|<\pi/2+\epsilon'$ at $1$,
by $z=e^{mv}$. Indeed the bands between the upper and lower tips
in the continuation proof cover a period and overlap the original
domain on the left. Also $g(z)=O(|1-z|^{-\alpha})$ there.
The coefficient of $z^{l+a}$ in $(1-z)^a g(z)$ is $\Delta^a d_l$.
Indent the coefficient contour at distance $1/l$ from $1$ and
use rays with $|\arg(1-z)|=\pi/2+\epsilon'/2$. The small arc costs
$O(l^{\alpha-1-a})$ and the rays have the same bound by integrating
$r^{a-\alpha}e^{-clr}$ in $r=|1-z|$. The rest is exponentially small.
This proves $\Delta^a d_l=O_a(l^{\alpha-1-a})$. It implies (3)
by the lower bound on $d_l$. For example, expand $d_{l+i}/d_l$
by the finite Newton formula for $0\le i\le a$, then expand
the logarithm. Each product of differences of total order $b$
is $O(l^{-b})$ times a polynomial of degree at most $b$ in $i$.
The $a$th difference kills all terms with $b<a$.

## Keeping the integral at each of the two main singularities

Use the [coefficient contour](negative-euler-uniform.md#a-contour-estimate-with-varying-radius).
For real $x$ and integer $n$ only the two main indentations are
needed to relative accuracy $O(n^{-12})$ on the scale of their
amplitudes when
$$
 0\le x\le 0.65\sqrt{n/\log n}.                                   \tag{5}
$$
In fact the compact part uses the
[two fixed singularities](negative-euler-waves.md#coefficients),
with the [modification at two](negative-euler-two.md) extended
to [the interval $2\le m\le3$](negative-euler-range.md).
For $x\to\infty$ the closest extra tip has height asymptotic to
$3\pi/m$ above or below the real axis. From the tip locations in
the contour proof its relative contribution is at most
$$
 O\left(\exp\left(-(\pi^2+o(1))n/T^2\right)\right)=O(n^{-15}).
$$
All other extra tips in the fixed bands have at least this decay.
Take the fixed height $Y$ in that proof large enough to gain
$n^{-15}$ on the vertical and horizontal portions too. The factor
$\exp(-c_2 n/(hT))$ on the remaining outer portions suffices.
These estimates apply to the original integrand, since the bounds
there include the singular terms away from their own tips.

The upper indentation contributes $e^\beta\beta^{-n} I(n,x)$ where
$$
 I(s,x)=\frac{1}{2\pi i\beta}\int
   e^v W(x,\beta+v)(1+v/\beta)^{-s-1}\,dv .                     \tag{6}
$$
Use the branch real for $1+v/\beta$ positive. For $x$ large the
path consists of two short rays of fixed length, coming in from
below and leaving above, with angles $\pm\gamma$ just below
$\pi/2$ in absolute value. The small arc can shrink to zero since
$\alpha<1$. For bounded $x$ take the rays in $v/\beta$ instead.
Changing the outer ends locally only costs an exponentially small
term as the ends are strictly outside the circle. The lower
contribution is the conjugate. These choices give a local
interpolation in $s$ near $n$.

On bounded $x$ intervals the local expansion at the upper singularity
yields
$$
 e^\beta I(s,x)= C A(x+ip)s^{\alpha-1}(1+O(n^{-\alpha})).
$$
The estimate is holomorphic on smaller fixed complex neighborhoods
of $x$ and on $|s-n|\le c n$ for small $c>0$.
Indeed substitute the leading term in the local expansion.
The integral of a bounded error is $O(n^{-1})$ by exponential
decay on the rays. The integral of the power is given by the
Hankel formula for $1/\Gamma(\alpha)$, with relative error
$O(1/n)$ on replacing $(1+v/\beta)^{-s-1}$ by $e^{-sv/\beta}$.
For clarity, the difference of these last two kernels is bounded by
$$
 C(|v/\beta|+n|v/\beta|^2)\exp(-c' n|v/\beta|)
$$
by Taylor expansion on the short rays. The Hankel integral here
also follows by taking the rays to the two sides of the positive
real axis in $v/\beta$ and using the gamma reflection formula.
Cauchy's estimates give the differentiated errors in (1).

For $x\to\infty$, replace $W$ in (6) by $G(v)$ and call the
result $I_*(s,\beta)$. Then
$$
 I_*(s,\beta)=
 \frac{D}{\Gamma(\alpha)}\beta^{-\alpha}s^{\alpha-1}
       \big(1+O((x/n)^\alpha)\big),\qquad
 I/I_*=1+O((1+x)e^{-2x}).                                       \tag{7}
$$
For the first estimate the same ray bounds now use scale $|\beta|/n$
and (4). It holds on complex disks of radii $c n$ about $n$ and
$c T$ about $hT$ in the two independent variables $s,\beta$.
Here $c$ is small enough that $\Re(sv/\beta)\ge c' n|v/\beta|$
on the rays. The second estimate follows by integrating the error
in (4), for $s$ on the same disk but $x$ on a **fixed** small disk
about its real value. This distinction matters for differentiation.

## Passing to the phase

Define
$$
 \Theta(s,x)=s\phi(x)-\arg(e^\beta I(s,x))
$$
for real $s,x$, taking the continuous phase near the leading term.
The preceding compact estimate proves (1). At infinity the logarithm
of the parenthesis in (7) is real for real positive $\beta,s$ by
conjugation on the rays. Its imaginary part at $\beta=h(T+ip)$
is therefore $O((x/n)^\alpha/x)$, by the derivative estimate on
the larger disk. This bound persists under two scaled derivatives
in $s$ and $x$, by differencing the values at $h(T+ip)$ and
$h(T-ip)$ and using Cauchy's estimates. Replacing $\beta$ by this
approximation costs only exponentially small errors by the
[expansion at infinity](negative-euler-uniform.md).
The second estimate in (7) costs at most $O(e^{-x})$ with two
scaled derivatives by the fixed disk bound. Thus
$$
 \Theta(s,x)=(s+\alpha)\arctan(p/T)-h p
        +O\left(n e^{-x}+(x/n)^\alpha/x\right)
$$
with the same differentiated errors, giving (2) by (5).
The phase agrees with the branch of the zero count since
$\psi(x)=hp-\alpha\arctan(p/T)+o(1)$ there.

Finally the [indexing in the zero count](negative-euler-eventual.md#joining-the-counts)
gives $n\phi(x_{n,j})-\psi(x_{n,j})=\pi(j-1/2)+o(1)$ for
the stated ranks, also at the central zero. In particular
$x_{n,j}\le (1/2+o(1))\sqrt{n/\log n}$, and the same holds
in the adjacent rows. By (5) and (6) the phase error at those
zeros for $\Theta$ is $O(n^{-12})$. Since
$-\Theta_x\asymp n/(1+x)^2$ and $\Theta_s=O(1/(1+x))$, the
implicit equation continues over $[n-1,n+1]$ within
$O((1+x)/n)$ of the starting point. Near zero use the same local
continuation across zero. The phase derivative and the mean
value theorem give the claimed root accuracy. The earlier indexed phases already place
the roots within $o((1+x)^2/n)=o(1)$ of each other, since
$-\phi'(x)\asymp(1+x)^{-2}$, so a single local chart suffices.
