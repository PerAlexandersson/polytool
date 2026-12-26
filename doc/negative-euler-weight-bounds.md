# A threshold for propagating individual weight bounds

For the [Eulerian rows with negative lag](negative-euler-lag.md)
fix a real $m\ge2$. Consider an induction that assigns a lower
bound to each weight and substitutes these bounds in the formula
for the new weights. There is a unique $m_*$ with
$$
 2.0670054<m_*<2.0670945,\qquad
 u_{m_*}(\pi/2)^2=(m_*-1)/m_*^2 ,
$$
where $u_m$ is the [real branch](negative-euler-moments.md#a-uniform-bound-at-the-middle).
Below $m_*$ the bounds must eventually be exact. Above $m_*$
the constant $1/2$ works in all sufficiently large degrees. This
is a threshold for this particular induction, distinct from the
[necessary condition for real-rootedness](negative-euler-threshold.md).
At equality no constant works. We do not decide the case of
nonconstant bounds at equality or give a starting degree.

We use the [quotient notation](negative-euler-turan-induction.md#the-quotient-and-the-correction).
In particular $z=\tanh t$, $b=1-z^2$, $q_k(z)=P_k(-e^{-2t})/(1+e^{-2t})^k$,
and $t_{k,i}$ are its root positions in the $t$ coordinate.
We only need sufficiently large $k$, where
[real-rootedness and strict interlacing](negative-euler-eventual.md)
are known. Put
$$
 \begin{aligned}
 l_{k,i}(t)&=b+\operatorname{csch}^2(t-t_{k,i}),&
 L_k(t)&=\sum_i l_{k,i}(t),\\
 W_k&=-2q_{k+1}/(m q_k),&
 K_k&=-W_k'=2b/m+\sum_i w_{k,i} l_{k,i}(t),\\
 B_k&=\frac b{4m}\left((k+2)^2-H_k^2+S_k\right),&
 H_k&=\sum_i\coth(t-t_{k,i}),\qquad S_k=L_k-kb .
 \end{aligned}
$$
Primes here denote differentiation in $t$. The weight $w_{k,i}$
is the residue of $W_k$ at $t_{k,i}$. At a zero $v=t_{k+1,j}$,
the formula $V_{k+1}=B_k/W_k$ gives
$$
 w_{k+1,j}=1-B_k(v)/K_k(v).                                    \tag{1}
$$
This is where using lower bounds alone loses information.

**Theorem.** Let $2\le m<m_*$. Suppose numbers
$0\le c_{k,i}\le w_{k,i}$ are given in
every sufficiently large row. Suppose for each such step, whenever
$B_k(v)>0$, they satisfy
$$
 c_{k+1,j}\le 1-\frac{B_k(v)}
 {2b(v)/m+\sum_i c_{k,i} l_{k,i}(v)} .                          \tag{2}
$$
Then $c_{k,i}=w_{k,i}$ at **every root in every sufficiently large
row**. In fact it suffices to impose (2) at the new roots in one
fixed small interval specified below, while retaining
$0\le c_{k,i}\le w_{k,i}$ everywhere.

The proof uses the propagation of the differences $w_{k,i}-c_{k,i}$.
Near the middle these differences would grow exponentially in total
over a collection of neighboring roots. The total weight grows at
most linearly.

**Corollary.** Under the same assumptions, fix any nonempty open interval $I\subset (0,\infty)$.
The minimum total degree of a nonzero polynomial vanishing on
$$
 \{(\tanh t_{k,i},c_{k,i}):t_{k,i}\in I\}
$$
tends to infinity with $k$.

In particular (2) cannot propagate a single bound per row or any
fixed number of piecewise rational bounds of uniformly bounded
degree. The pieces and coefficients can change with the row.
Indeed, multiply their equations after clearing denominators.
The theorem concerns only the substitution in (2). It leaves open
arguments using relations among weights to estimate their weighted
sum or using a different recurrence.

For $m=2$, already at $t=0$ the lower bound $1/2$ from the
[large parameter proof](negative-euler-density.md) fails in row 15.
The recurrence gives
$$
 -\frac{P_{16}(-1)}{2\sum_j(15-2j)(-1)^j[x^j]P_{15}}
 =\frac{8361869705}{16780638184}<\frac12,
$$
which is the residue of $W_{15}$ at zero.

## The limiting weights

Use $\beta(t)$ and the amplitude from the
[phase estimate](negative-euler-eventual.md#the-estimates-used-in-the-count).
Put
$$
 \phi(t)=\arg\beta(t),\qquad \omega(t)=-\phi'(t)>0,\qquad
 w(t)=\frac{2\sin\phi(t)}{m(1+e^{-2t})|\beta(t)|\,\omega(t)} .
$$
For any sequence of zeros $v=t_{k+1,j}$ tending to a fixed $t\ge0$,
$$
 \begin{aligned}
 w_{k+1,j}&\longrightarrow w(t),&
 L_k(v)/k^2&\longrightarrow \omega(t)^2/\sin^2\phi(t),\\
 K_k(v)/L_k(v)&\longrightarrow w(t),&
 B_k(v)/L_k(v)&\longrightarrow w(t)(1-w(t)).
 \end{aligned}                                                    \tag{3}
$$
The phase estimate supplies such zeros in every sufficiently large
row, since its phase is strictly decreasing with derivative of order
$k$ on compact subintervals of $[0,\infty)$. Near zero the phase
estimate extends across zero by reciprocity, with
$\theta_n(-t)=n\pi-\theta_n(t)$ and $M_n(-t)=e^{2nt}M_n(t)$.

Here are details justifying the derivatives in (3). Write
$z_v=\tanh v$ and evaluate the polynomials at
$z=z_v+b(v)y/k$, so the hyperbolic coordinate is $v+y/k+O(k^{-2})$
for bounded $y$. For $r=k,k+1,k+2$ divide $q_r(z)$ by
$r! M_r(v)/(1+e^{-2v})^r$, where
$M_r(v)=2C r^{\alpha-1}|A(v+i\pi/2)|\,|\beta(v)|^{-r}$.
At $v$ the phase of row $k+1$ is $\pi/2+o(1)$ modulo $\pi$.
Hence after multiplying all three by a common sign the normalized
polynomials converge on bounded real intervals to
$$
 e^{\lambda y}\sin(\phi+\omega y),\qquad
 e^{\lambda y}\sin(\omega y),\qquad
 e^{\lambda y}\sin(-\phi+\omega y),                              \tag{4}
$$
respectively. Here $\phi,\omega$ are evaluated at $t$ and
$\lambda=-(\log((1+e^{-2t})|\beta(t)|))'$. This follows by Taylor
expansion of the smooth amplitude scale and phase in the uniform
estimate.

The convergence also holds for derivatives at zero. For the middle
polynomial divide out the known factor $y$. Take a small fixed $a>0$
so there are no other zeros on $[-2a,2a]$. Indeed the first limit
is nonzero there for small $a$, and strict interlacing then allows
only the known zero of the middle row. The third limit is nonzero
there as well. For any of the resulting real-rooted polynomials
$f$ with roots $\rho$ we have on $[-a,a]$
$$
 (\log|f|)''=-\sum_\rho(y-\rho)^{-2}.
$$
The midpoint difference of $\log|f|$ at $a/4,a/2,3a/4$ is bounded
by (4). Since each summand in the negative second derivative there
is at least $1/(4\rho^2)$, this bounds $\sum_\rho \rho^{-2}$.
The second and third derivatives of $\log|f|$ are now uniformly
bounded on $[-a,a]$. A secant and a value on $[a/4,3a/4]$ bound
the first derivative and the function itself. Compactness in $C^2$
and the given limits off zero prove convergence through two
derivatives at zero.

Consequently $L_k(v)/k^2$ tends to the negative logarithmic second
derivative of the first function in (4) at zero. The change from
$y$ to the hyperbolic coordinate adds only $O(1/k)$ after scaling.
Also $W_k/k$ in these coordinates tends near zero to
$$
 -\frac{2}{m(1+e^{-2t})|\beta(t)|}
     \frac{\sin(\omega y)}{\sin(\phi+\omega y)}.
$$
Differentiation gives the limit for $K_k/L_k$.
The ratio of the third value to the middle derivative, with the
same prefactor, gives the limit of the residue of $W_{k+1}$.
Equation (1) gives the last limit in (3).

## The minimum of the limiting weight

Let $\eta=1/m$ and $a^2=1-\eta$. Use the
[equations on the cut](negative-euler-moments.md#behavior-at-infinity-and-the-cut),
writing
$$
 u(\pi/2+it)=A+iB,\quad S=\sinh t,\quad T=\cosh t,\quad U=B+S,
 \qquad C-iD=\sqrt{a^2-(A+iU)^2},\quad E=C^2-U^2 .
$$
Here $A,B,C,D$ denote real functions on the cut, distinct from
the amplitude and row polynomials above. In particular
$C>0$ and $D=AU/C$. We have
$\beta=2i e^t\overline{u(\pi/2+it)}$.
Substitute the formula for $\omega=(\arg u(\pi/2+it))'$ in $w$ to get
$$
 \frac1{2mw(t)}
 =\frac{T}{C}\big(CT-US-E\big).                                \tag{5}
$$
This is real analytic. We claim that
$$
 w(t)>w(0)=\frac{1}{2m(1-r)}
 \quad(t>0),\qquad A_0=A(0),\qquad r=\sqrt{a^2-A_0^2}.
$$
Indeed $U/C\ge S/T$ by $U\ge S$ and $E<1$, so $A'=-AU/C$
gives $A\le A_0/T$ and $E=a^2-A^2+D^2\ge a^2-A_0^2/T^2\ge r^2$.
Convexity of $\sqrt{z^2+r^2}$ gives
$$
 B'=T-C\le T-\sqrt{S^2+r^2}-BS/T\le (1-r)/T-BS/T .
$$
The last inequality follows by rationalization using
$\sqrt{S^2+r^2}\ge rT$. Hence $0\le TB\le(1-r)t$. Now
$$
 \frac{T^2(SU+E)^2}{C^2}-(S^2+r)^2
   =T^2(S^2+E)-(S^2+r)^2-\frac{T^2 E B^2}{C^2}
   \ge (1+a^2-2r)S^2-(1-r)^2 S^2=A_0^2 S^2 .
$$
Thus $T(SU+E)/C>S^2+r$ for $t>0$, proving the claim by (5).

The sign of $w(0)-1/2$ is the sign of
$\eta(1-\eta)-A_0^2$. The
[real branch comparison](negative-euler-moments.md#a-uniform-bound-at-the-middle)
shows $A_0/\eta$ is continuous and strictly increasing in $\eta$,
while $\sqrt{(1-\eta)/\eta}$ strictly decreases. At $m=2$,
$A_0>1/2$ by the [energy inequality](negative-euler-distribution.md#failure-of-the-bound-at-two).
At $m=3$, $A_0/\eta<1.05<\sqrt2$. This gives the unique crossing
$m_*$ claimed above.

The same crossing controls two other quantities. At the middle of
the strip boundary the [other eigenvalue](negative-euler-distribution.md#failure-of-the-bound-at-two)
has normalized modulus
$$
 m\big(A_0^2+(1-r)^2\big)=2m(1-r)-1=\frac{1-w(0)}{w(0)} .
$$
The final ratio will also be the total amplification of small
errors in (7) at the middle. The eigenvalue test at this point
alone makes no assertion about the rest of the boundary.

For the numerical enclosure, the [integer barriers](negative-euler-range.md#checking-the-remaining-interval)
give the following bounds on $10^{11}A_0$ at $\eta=(24000-i)/48000$.

| $i$ | Lower bound | Upper bound |
|---|---:|---:|
| 778 | 49975299538 | 49975300339 |
| 779 | 49972219562 | 49972220363 |

These are obtained by calling the function
[bounds](../scripts/check-negative-euler-range.py) at the indicated
integers. Squaring gives $48000/23222<m_*<48000/23221$.

## A constant bound above the crossing

For fixed $m>m_*$ we claim that $c_{k,i}=1/2$ satisfies both
$0\le c_{k,i}\le w_{k,i}$ and (2) in all sufficiently large rows.
For roots $v$ in a fixed compact set this follows from (3) and
$w(t)\ge w(0)>1/2$, since $w(t)(1-w(t))<1/4$. Here and below it
suffices to prove $B_k(v)/L_k(v)\le1/4$ for (2).

It remains to show that $w_{n,j}\to1$ whenever $v=t_{n,j}\to+\infty$.
Negative $v$ follow by symmetry. For the first
$J=\lfloor\sqrt{n\log n}/5\rfloor$ roots this follows from
the [exterior residues](negative-euler-edge.md#comparing-consecutive-rows),
since at $x=-e^{-2v}$,
$$
 w_{n,j}=\frac{P_{n+1}(x)}{m(1-x)xP_n'(x)} .
$$
For the remaining roots $v=O(\sqrt{n/\log n})$ by the
[zero count](negative-euler-eventual.md#joining-the-counts).
We give the derivative argument since here $\phi(v)$ tends to zero.

Write $h=1/(n\omega(v))\asymp v^2/n=o(1)$ and
$\ell=nh(\log|\beta|)'(v)$. For bounded real $y$ put
$$
 f_n(y)=e^{\ell y}\frac{P_n(-e^{-2(v+hy)})}{n!M_n(v)} .
$$
Up to an overall sign, $f_n(y)\to\sin y$ locally uniformly on the
real axis. Indeed the [uniform estimate](negative-euler-uniform.md)
gives phase $\theta_n(v+hy)=\theta_n(v)-y+o(1)$ and
$e^{\ell y}M_n(v+hy)/M_n(v)=1+o(1)$. For the latter use
$(\log |\beta|)''=O(v^{-2})$, $nh^2/v^2=o(1)$ and
$(\log|A(v+i\pi/2)|)'=O(1)$ in the notation of that estimate.

Also $|f_n'(0)|\to1$. There is no other root on $[-1,1]$
for large $n$, by the unique root per phase interval in the count.
The function $\log|h f_n(y)/\sinh(hy)|$, with the removable
value at zero, is concave there. In fact each other root contributes
$\log|\sinh(v+hy-t_{n,i})|$ up to an affine function. Away from
zero the limit is $\log|\sin y/y|$. Concavity bounds the value
at zero from below by the chord at $\pm b$ and from above by
extrapolating the chord at $b,2b$ for $0<b<1/2$. Letting $b$
decrease to zero proves the derivative claim.

Use the second [phase estimate](negative-euler-eventual.md#the-estimates-used-in-the-count)
at $v$. The residue of $W_n$ now gives
$$
 w_{n,j}\sim
 \frac{2(n+1)h\sin\phi(v)}{m(1+e^{-2v})|\beta(v)|}\longrightarrow 1
$$
by $\phi(v)\sim\pi/(2v)$, $\omega(v)\sim\pi/(2v^2)$ and
$|\beta(v)|\sim2v/m$. Thus all the weights are uniformly bounded
for large $n$, by taking subsequences with a finite or infinite
limit of $|v|$. Hence $K_k/L_k$ stays bounded as well. At a new root tending
to infinity (1) gives $B_k/L_k=(1-w_{k+1,j})K_k/L_k\to0$.
This completes the proof of the constant bound. The same argument
for convergence of the weights applies to every fixed $m\ge2$,
so in fact $\min_i w_{k,i}\to w(0)$ since $w(0)<1$ by $r<a$
and each large row has a root tending to the center.

## Constant bounds at equality

Suppose $m=m_*$ and $c_{k,i}=c$ is constant. At a new central
root $v=0$ for even $k$, (2) requires
$$
 B_k(0)\le(1-c)(2/m+cL_k(0)).
$$
Dividing by $L_k(0)$ and using (3) gives $1/4\le c(1-c)$, so
$c=1/2$. By symmetry $H_k(0)=0$, so this is possible only if
$(m-1)L_k(0)\ge k^2+3k$. We show instead
$$
 (m-1)L_k(0)=k^2+(1-2/(m-1))k+o(k).
$$

Write $\psi(t)=\arg A(t+i\pi/2)$ for the phase of the amplitude
of the [interior formula](negative-euler-interior.md#the-leading-eigenvalue-and-transport-equation),
and $f(t)=\log((1+e^{-2t})|\beta(t)|)$. The
[compact contour formula](negative-euler-smooth-phase.md#keeping-the-integral-at-each-of-the-two-main-singularities)
writes $q_k(\tanh t)$ near zero as a positive constant times
$$
 e^{-kf(t)} |A(t+i\pi/2)|\,|1+\epsilon_k(t)|
 \cos\big(k\phi(t)-\psi(t)-\arg(1+\epsilon_k(t))\big),
$$
up to an exponentially small relative error at zero including
two derivatives. Here $\epsilon_k=O(k^{-\alpha})$ through two
derivatives by the holomorphic estimate there. Indeed the remaining
contour is strictly outside the circle, uniformly on a small
complex neighborhood after shrinking it, so its derivatives are
exponentially small relative to the scale at zero by Cauchy's
estimate. The angle at zero tends to zero modulo
$\pi$, since $k$ is even and $\psi(0)=0$. In fact its tangent
is $O(1/k)$, since $q_k(\tanh t)$ is even, $f'(0)=0$, and the
angle has derivative of order $k$. Taking the negative logarithmic
second derivative therefore gives
$$
 L_k(0)=k f''(0)+(k\omega(0)+\psi'(0))^2+o(k).
$$

Here $r=a^2=1-\eta$, $A_0^2=\eta r$ and
$\omega=\omega(0)=\eta/A_0$, so $\omega^2=1/(m-1)$.
Differentiating $f=\log(4T|u(\pi/2+it)|)$ using $B'(0)=\eta$
and $A''(0)=-(1+\eta)A_0/r$ in the cut notation gives
$f''(0)=-\omega^2$.

For $\psi'$ use the [transport equation through a coincident eigenvalue](negative-euler-two.md#starting-near-zero).
In the notation of the interior formula at $t=i\pi/2$ we have
$z=i\omega$, $z'=1+\omega^2$, $d=1$ and $V_2'=2\eta+2iA_0\omega^2$.
Substituting $(1-d)L=(-imA_0,1+imA_0)$ gives
$$
 (1-d)v=-2imrA_0,\qquad (1-d)c=2(\eta-r).
$$
Hence $\psi'(0)=\Im((\kappa-c)/v)=\omega(1-\eta/r)$ by cancellation.
This proves the claimed expansion and excludes a constant bound.

## Growth of the differences

Now take $2\le m<m_*$, so $w(0)<1/2$. Put
$e_{k,i}=w_{k,i}-c_{k,i}\ge0$. At a new root
$v=t_{k+1,j}$ with $B_k(v)>0$, subtract (2) from (1).
The denominator in (2) is positive and at most $K_k(v)$, so
$$
 e_{k+1,j}\ge \sum_i T_{ji}e_{k,i},\qquad
 T_{ji}=\frac{B_k(v)}{K_k(v)^2}l_{k,i}(v)>0.                    \tag{6}
$$
We study one column, fixing an old point $u=t_{k,i}$ near the
middle. For any fixed $N$ and each $r=-N,\ldots,N-1$ there is a new root $v_r$
with
$$
 k(v_r-u)=\frac{\phi(u)+r\pi}{\omega(u)}+o(1).
$$
Indeed the old phase at $u$ is $\pi/2$ modulo $\pi$ up to $o(1)$.
The new phase adds $\phi(u)$ and has derivative
$-k\omega(u)+O(1)$. At either side of each predicted position,
at distance $\varepsilon/k$ for any small fixed $\varepsilon>0$,
the phase estimate gives opposite signs. Choose a closest root.
These $2N$ roots are distinct for large $k$.

By (3), writing $v_r=t_{k+1,j_r}$, we have
$$
 T_{j_r i}=
 \frac{1-w(u)}{w(u)}
 \frac{\sin^2\phi(u)}{(\phi(u)+r\pi)^2}+o(1).                   \tag{7}
$$
All these estimates are uniform on compact subintervals of
$(0,\delta)$ for small enough $\delta>0$. This follows also by
taking convergent subsequences in (3). There $0<w<1/2$, so the
selected rows in (6) have $B_k(v_r)>0$ for large $k$.

At $u=0$ the limiting coefficients in (7) are symmetric in
opposite displacements. Their sum tends as $N\to\infty$ to
$$
 \frac{1-w(0)}{w(0)}\frac8{\pi^2}
       \sum_{j\ge0}\frac1{(2j+1)^2}=\frac{1-w(0)}{w(0)}>1 .
$$
Choose $N$ and $\lambda>1$ so the finite sum exceeds $\lambda$.
Thus for all sufficiently small fixed $a>0$, all sufficiently
large $k$ and every old point $u\in[a,3a]$, there are probabilities
$p_r$ satisfying
$$
 \sum_r p_r(v_r-u)=0,\qquad T_{j_r i}\ge\lambda p_r,\qquad
 |v_r-u|\le C/k .                                                \tag{8}
$$
To see this, start with the $2N$ limiting coefficients at zero
divided by their sum. For the limiting displacements at zero the
mean is zero and all inequalities have strict slack. For
nearby scaled displacements restore mean zero by transferring mass
between the two central choices $r=-1,0$. Their scaled displacements
stay separated, so the transfer tends to zero as the data approach
the limiting values. Continuity at zero followed by uniformity on
$[a,3a]$ proves (8). Take $a$ so small that all selected new roots
are in $(0,\delta)$ for large $k$. We need (2) only in this interval.

## A bounded second moment

Start at any point in $[3a/2,5a/2]$ in a sufficiently large row $k$.
Move to one of the selected points in the next row with the
probabilities (8), and repeat until leaving $[a,3a]$, then freeze the
position. Its conditional mean increment is zero, and at step $l$
the squared increment is at most $C^2/l^2$. Expanding the square
about the starting position, the mixed term has mean zero. Hence
at every later row the expected squared displacement is at most
$$
 C^2\sum_{l\ge k} l^{-2}<a^2/8
$$
for large $k$. Exiting would give displacement at least $a/2$ in
the frozen process. Thus the probability of still being inside is
at least $1/2$ at every later row.

If the starting difference is $e>0$, iterating (6) along just the
paths that stay inside gives
$$
 \sum_j e_{k+h,j}\ge e\,\lambda^h/2\qquad(h\ge0).
$$
Indeed all terms are nonnegative, so discarding other paths only
decreases the sum. But the [leading quotient coefficient](negative-euler-homotopy.md#a-direct-induction-for-large-parameters)
gives
$$
 1+\tfrac m2\sum_i w_{l,i}=P_{l+1}(1)/(2P_l(1))
 \le 1+ml/2
$$
by dropping the negative lag. Thus the total difference is at most
$k+h$, a contradiction. This proves equality at all points in
$[3a/2,5a/2]$ in sufficiently large rows. There is at least one such
point in every sufficiently large row by the phase estimate, and
its $B$ in (6) is positive. Since every coefficient in that row
of (6) is strictly positive, equality at that single point forces
equality at every point of the preceding row. This proves the theorem.

## The limiting function is not algebraic

In the notation of (5), again with $a^2=1-\eta$, let $s=e^{-2t}$, $p=T/C$ and $v=U/C$.
Rationalizing gives
$$
 \frac1{2mw(t)}=\frac{1+s}{2}
    +E\left(\frac{p^2\tanh t}{1+v}-p\right).                   \tag{9}
$$
Indeed $1-v=E/(C^2(1+v))$.
The expansion of $u$ on the cut gives
$A=O(e^{-t})$ and $B=(\eta t+O(1))e^{-t}$.
Since $E=a^2-A^2+D^2$, we have
$E=a^2/(1+A^2/C^2)=a^2+O(s^2)$.
Using $C^2=U^2+E$ gives
$$
 p=1-2\eta ts+O(s),\qquad v=\sqrt{1-E/C^2}=1-2a^2 s+O(ts^2).
$$
Hence $\tanh t/(1+v)=1/2+(a^2-2)s/2+O(ts^2)$.
Use $p^2/2-p=-1/2+(p-1)^2/2$ to obtain
$$
 \frac1{2mw(t)}=\frac\eta2+\frac{\eta^2s}2+2a^2\eta^2 t^2s^2+O(ts^2),
 \qquad
 w(t)=1-\eta s-4a^2\eta t^2s^2+O(ts^2).                        \tag{10}
$$

If $P(\tanh t,w(t))=0$ on any open interval for a nonzero polynomial
$P$, it holds for all positive $t$ by real analyticity.
Use $\tanh t=(1-s)/(1+s)$ and clear denominators to get a nonzero
polynomial equation in $s$ and $h=w-1+\eta s$.
Among its terms $a_{ij}s^ih^j$, minimize $i+2j$, then maximize $j$.
By (10) that term dominates all others, a contradiction.

Finally suppose that along infinitely many rows the points of the
corollary satisfy polynomial equations of uniformly bounded degree.
Normalize the coefficient vectors to norm one and pass to a
convergent subsequence with nonzero limit polynomial $P$.
For any $t\in I$ take roots of those rows tending to $t$.
The theorem gives $c_{k,i}=w_{k,i}$ there and (3) gives
$P(\tanh t,w(t))=0$. This contradicts (10) as just shown, proving
the corollary.
