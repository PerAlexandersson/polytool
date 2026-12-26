# Convexity and log-concavity at every rank in large degree

For the [Eulerian recurrence with a negative lag](negative-euler-lag.md)
write $-\xi_{r,j}$ for the $j$th zero of $P_r$ in order of increasing
modulus. Use the coordinates
$$
 x_{r,j}=-\tfrac12\log \xi_{r,j},\qquad
 u_{r,j}=4\sinh^2 x_{r,j}=(1-\xi_{r,j})^2/\xi_{r,j}.
$$
We take $j\le\lfloor r/2\rfloor$ and include the central value
$u_{r,(r+1)/2}=0$ for odd $r$. Thus these are the squares of the
nonnegative roots of $z^r\Gamma_r(-1/z^2)$ in decreasing order.

**Theorem.** Fix a real $m\ge2$. For all sufficiently large $n$
and every $1\le j\le\lfloor n/2\rfloor$ put
$$
 a_j=u_{n-1,j},\qquad b_j=u_{n,j},\qquad c_j=u_{n+1,j}.
$$
Then
$$
 c_{j+1}\le a_j<b_j<c_j,\qquad
 2b_j<a_j+c_j,\qquad b_j^2>a_j c_j.                            \tag{1}
$$
Equality in the first comparison occurs exactly at $j=n/2$ for
even $n$, when both sides are zero.

In particular, at every rank the squared root lies strictly between
the geometric and arithmetic means of its neighbors in degree.
The [product argument](negative-euler-trajectories.md#an-elementary-criterion)
now proves the Turán inequalities factor by factor. The same
bounds give a [coefficientwise inequality on each vertical line](negative-euler-kernel.md#a-coefficient-inequality-on-every-vertical-line)
in the open left half-plane. The proof of (1) uses
[eventual real-rootedness](negative-euler-eventual.md) to label the
zeros and gives no numerical starting degree. It leaves the
all-degree assertion open for the four catalog parameters.

## From the exterior to the middle

For $j\le\delta\sqrt{n/\log n}$ with $\delta$ sufficiently small,
use the [four-term estimate](negative-euler-trajectories.md#convexity-and-log-concavity-of-the-exterior-roots).
From there through $1.2\sqrt{n\log n}$ use the
[alternating Gaussian sum](negative-euler-transition.md). In that
range the small negative second difference of $\log u$ comes from
the strict convexity of $t/(e^t-1)$.

It remains to consider $\sqrt{n\log n}\le j\le\lfloor n/2\rfloor$.
Use the [smooth phase estimate](negative-euler-smooth-phase.md).
On $[n-1,n+1]$ let $x(s)$ solve
$$
 \Theta(s,x(s))=\pi(j-1/2),\qquad x(r)=x_{r,j}+O(n^{-9})
 \quad(r=n-1,n,n+1).
$$
We use $y(x)=4\sinh^2 x$, $h(x)=\log y(x)$ for $x>0$.
Strict interlacing gives $a_j<b_j<c_j$. To prove the remaining
inequalities, consider any subsequence along which $x(n)$ tends
to a limit in $[0,\infty]$. All derivative estimates below hold
uniformly for $s\in[n-1,n+1]$.

### Positive finite limit

Suppose $x(n)\to t\in(0,\infty)$ and put $p=\phi(t)$, where
$\phi=\arg\beta$ is the limiting phase. Write
$\widehat f(p)=f(\phi^{-1}(p))$. For $f=y,h$ we have
$$
 n^2\frac{d^2}{ds^2} f(x(s))
   \longrightarrow p\big(2\widehat f'(p)+p\widehat f''(p)\big).
$$
Indeed, after putting $s=nw$ and dividing by $n$ the left hand
side of the phase equation is $w\phi(x)+o(1)$ through two
derivatives and the right hand side tends to $p$. Implicit
differentiation gives the second derivative of $\widehat f(p/w)$
at $w=1$ since $\phi'(t)<0$.
The [curvature theorem](negative-euler-phase-curvature.md)
makes the limit strictly positive for $y$ and strictly negative
for $h$. Integrating with the weight $1-|s-n|$ gives the same
signs for the second differences, since the root errors are
$O(n^{-9})$.

For the comparison two rows apart, at $x=x_{n-1,j}$ the phase
of row $n+1$ has increased by $2p+o(1)<\pi$. Its zero with
index $j+1$ has phase larger by $\pi+o(1)$ than the starting
phase. The phase decreases with $x$, so $c_{j+1}<a_j$.

### Limit zero

Put $\Omega=-\phi'(0)>0$. The compact phase estimate gives
$$
 x'(s)\sim\frac{\pi}{2n\Omega},\qquad x''(s)=O(n^{-2}).
$$
Consequently $(y(x(s)))''\sim 8(x'(s))^2$ since $y'(0)=0$ and
$y''(0)=8$. If $a_j=0$ the geometric inequality is immediate.
Otherwise $x(s)\gtrsim 1/n$, since the phase at zero is
$s\pi/2+O(n^{-\alpha})$ and its excess over $\pi(j-1/2)$ is
at least $\pi/2+o(1)$. Now
$$
 (h(x(s)))''\sim -2(x'(s)/x(s))^2 .
$$
These signs again survive integration and the $O(n^{-9})$ root
errors, which change the logarithms by $O(n^{-8})$ at most.

To compare the two outer rows, keep the distance from the central
index fixed. Take $\tau=n/2-j$ and solve locally
$$
 \Theta(s,\bar x(s))=s\pi/2-\pi\tau.
$$
This compares precisely $(n-1,j)$ with $(n+1,j+1)$.
For $\tau=0$ both actual roots in this coordinate are zero.
For $\tau\ge1/2$, $\bar x(s)\asymp\tau/n=o(1)$ and
$$
 \Theta_s(s,\bar x(s))-\pi/2
   =\phi(\bar x(s))-\pi/2+O(n^{-1-\alpha})
   \sim-\Omega\bar x(s).
$$
Thus $\bar x'(s)\sim-\bar x(s)/n$, giving a strict decrease of
order at least $n^{-2}$, larger than the endpoint errors.

### Limit infinity

Write $P=\pi/2$, $J=j-1/2+1/m$. The model solution is
$$
 x_0(s)=P\cot\left(\frac{\pi J}{s+\alpha}\right)-C_m .
$$
With $X=x(n)$, equation (2) of the smooth phase estimate gives
$$
 (s\partial_s)^i(x(s)-x_0(s))=o(1/X)\qquad(0\le i\le2).
$$
Indeed rescale $x=Xz$, $s=nw$, dividing the phase equation
by $n/X$. The perturbation is $o(X^{-2})$ through two derivatives,
the model has bounded derivatives through order three near
$(w,z)=(1,1)$, and its derivative in $z$ is bounded away from zero.
Apply the mean value theorem and differentiate implicitly twice.

Expanding the cotangent at zero, including the term linear in
its argument, now gives
$$
 x'(s)\sim X/n,\qquad
 x''(s)\sim-\frac{2P^2}{3X n^2}.
$$
Since $h'=2\coth x$ and $h''=-2/\sinh^2 x$ as functions of $x$,
we obtain
$$
 (h(x(s)))''\sim-\frac{4P^2}{3X n^2},\qquad
 \frac{(y(x(s)))''}{y(x(s))}\sim 4X^2/n^2.
$$
Here $X=O(\sqrt{n/\log n})$ and $y(x(s))/y(X)\to1$. Hence the
integrated signs persist with the root errors, which are $O(n^{-9})$
in the logarithm and in relative value. For separation, the phase
change across two rows at $x_{n-1,j}$ is $O(1/X)=o(1)$ by the
degree derivative estimate. This gives $c_{j+1}<a_j$ as in the
positive finite case.

These three cases exclude every subsequence on which (1) fails.
