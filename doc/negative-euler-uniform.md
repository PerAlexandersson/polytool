# Uniformity as the negative argument tends to zero

We extend the [two singularity calculation](negative-euler-waves.md)
to the region needed to count all the zeros. Fix a real $m\ge2$.
For $2\le m\le3$ use the [modified singularity argument](negative-euler-two.md)
and [parameter estimates](negative-euler-range.md).
Write $h=2/m$, $\lambda=\pi/m$, and $\alpha=1+\kappa\in(0,1)$ as
in that calculation. Put
$$
 t=x+i\pi/2,\quad s=-e^{-2x},\quad
 B=h(x+C_m),\qquad \beta=e^t/R(t).
$$
Here $x$ is real and large except during analytic continuation.
The [real expansion](negative-euler-edge.md#the-real-growth-rate)
gives
$$
 \beta=B+i\lambda+O(xe^{-2x}). \tag{1}
$$
Indeed the equation for $(e^t u(it))'$ used in that expansion is
analytic in $e^{-2t}$ and $e^{-2t}e^t u(it)$ near zero and has
constant term $1/m$. Integration over bounded vertical segments
gives the same expansion with the same $C_m$.

**Proposition.** As $x\to\infty$ with $n/x^2\ge c_0\log n$ for any fixed $c_0>0$,
$$
 \frac{P_n(s)}{n!}=2 C n^{\alpha-1}\Re(A(t)\beta^{-n})
       +o\big(n^{\alpha-1}|A(t)|\,|\beta|^{-n}\big). \tag{2}
$$
On compact intervals the [same conclusion](negative-euler-waves.md)
holds by reciprocity. The constants $C,A$ are exactly those of
the [interior formula](negative-euler-interior.md).

## The phase at infinity

Use the continuous logarithm of $A$ real at zero. In the notation
of the interior formula, as $\Re t\to+\infty$ in the closed strip,
$$
 v=-(t+C_m)+O((1+|t|)^3 e^{-2\Re t}),\qquad
 c=h(t+C_m)-1+O((1+|t|)^3 e^{-2\Re t}).
$$
Indeed $R=e^t/\beta$, $z=1-\beta'/\beta$, $d=O(|t|e^{-2\Re t})$,
$V_2=1+O(|t|e^{-2\Re t})$ and $L=(0,1)+O((1+|t|)^2e^{-2\Re t})$.
Substitute in $v,c$ using (1) with its differentiated expansion.
Integrating $A'/A=(\kappa-c)/v$ first on the real axis and then
vertically gives a real constant $a_0$ such that
$$
 \log A(t)=h t-\alpha\log(t+C_m)+a_0+o(1). \tag{3}
$$
In particular $|A(t)|\asymp e^B B^{-\alpha}$.

## A bound away from the singularities

Write
$$
 E(x,b)=\sum_{n\ge0}\binom{P_n(s)}{B_n(s,1)}\frac{b^n}{n!},
 \qquad W=e^{-b}E,
$$
where $B_n$ in the vector is the auxiliary polynomial. For each
fixed $d>0$, in the region $|b|\le 2B$, $\Re b\le B-d/B$ we have
analytic continuation and the bound
$$
 \|E(x,b)\|\le C_d e^{\max(\Re b,0)} B^\alpha. \tag{4}
$$
When $\Re b\le B-d$ the factor $B^\alpha$ may be omitted.

Here is a proof controlling the imaginary part of $b$. Regard $s$
as independent. With $D=1-msb$, the two positive recurrences give
$$
 E_b=K E+\begin{pmatrix}1+(m-1)/D&-ms/D\\
                    (m-1)/D&-ms/D\end{pmatrix}s E_s,\qquad
 K=\begin{pmatrix}1+s/D&0\\s/D&0\end{pmatrix}. \tag{5}
$$
Indeed $E_{1,b}-E_{2,b}=E_1+s E_{1,s}$ and the equation for $E_2$
contains $msb E_{2,b}$. At real $b=b_0\ge0$ use
$0\le [s^j]P_n(s)\le c_j(1+mj)^n$ from the
[column bounds](negative-euler-lattice.md), with the same bound on
the auxiliary polynomial. At radius $r=e^{-2x+\epsilon/B}$, with
$0<\epsilon<md/2$, the sum of absolute coefficients times $r^j$
is at most a constant times
$$
 e^{b_0}\sum_j c_j\exp((2C_m-m(B-b_0)+\epsilon/B)j)
 =O_d(e^{b_0}B^\alpha)
$$
if $b_0\le B-d/B$, and $O_d(e^{b_0})$ if $b_0\le B-d$.

For $\Re b\ge0$ start at $b_0=\Re b$ and move vertically. For
$\Re b<0$ start at zero and move along the straight segment to $b$.
The coefficient of $s^j$ evolves by a triangular equation whose
diagonal block is
$$
 K_j=\begin{pmatrix}1+mj&0\\ (m-1)j&0\end{pmatrix}.
$$
Use the Euclidean norm in the basis
$(1,(m-1)j/(1+mj))^\top,(0,1)^\top$, uniformly equivalent to the
usual norm. With arclength parameter the diagonal block does not
increase this norm, since the real part of the direction is
nonpositive. Let $N$ be the sum of the first $J+1$ weighted norms
and $N_1$ the same sum with extra factors $j$. For any decreasing
radius $r$ along the segment, (5) gives the upper derivative bound
$$
 N'\le C_1 B r(N+N_1)+(r'/r)N_1 .
$$
Indeed the positive powers in the two matrices have sums of
absolute coefficients at $r$ bounded by $C_1Br$, by the geometric
series for $1/D$. The change of bases costs only a bounded factor.
Choose $r'/r=-C_1Br$. Over length at most $2B$ the logarithmic
radius loss is $O(B^2 e^{-2x})$, far less than $\epsilon/B$.
Integration bounds $N$ uniformly in $J$. Each coefficient is entire
in $b$ by the triangular equations, so the extra radius proves
local normal convergence, and hence (4). This also works for
complex $x$ with bounded imaginary part, using $\Re x$ in the
radii and bounds.

## Transport in a bounded neighborhood of the last part of the circle

We establish the following uniform continuation. For some fixed
$\epsilon_0>0$ the first component of $W$ continues from the left
to
$$
 |\Re(b-B)|<\epsilon_0,\qquad |\Im b|<\lambda+\epsilon_0
$$
except for two cuts to the right, which can be taken to be narrow
cones at $\beta,\bar\beta$ with half angle strictly less than $\pi/2$.
It is bounded away from the tips in the sense of an upper bound on
each closed region separated from them. Near $\beta$ it has the form
$$
 W_1=e^{-\beta} C\Gamma(\alpha) A(t)\beta^\alpha
           (\beta-b)^{-\alpha}+O(1), \tag{6}
$$
and at the conjugate point the conjugate expansion holds. The error
is bounded uniformly in $x$ on a sector
$|\arg(\beta-b)|\le\pi/2+\epsilon_1$ of fixed small radius for some
$\epsilon_1>0$. Powers are continued from the left.

To prove this, use $s\partial_s=-\partial_x/2$ in (5). The equation
for $W$ is
$$
 W_b+J W_x=(K-I)W,\qquad
 J=\frac12\begin{pmatrix}1+(m-1)/D&-ms/D\\ (m-1)/D&-ms/D\end{pmatrix}.
$$
Work on $\Re x$ large, $|\Im x|<H+4$ for an arbitrary fixed $H>0$, $|b-B|<10+4\lambda$.
Below, estimates on slightly smaller domains also hold for first
derivatives of analytic error terms by Cauchy's formula.
Put $e_X=(1+X)e^{-2X}$ for $X=\Re x$.
The eigenvalues are $1/h+O(e_X)$ and $O(e_X)$.
A diagonalizing basis has columns $(1,1-1/m)^\top,(0,1)^\top$
up to $O(e_X)$. In the resulting components $f,g$ the equations are
$$
 f_x+l f_b=O(e_X)f+O(e_X)g,\qquad
 g_b+k g_x=O(1)f+O(1)g, \tag{7}
$$
where $l=h+O(e_X)$, $k=O(e_X)$ and the coefficients are holomorphic.
The first right hand side is small because the limiting first left
eigenvector is $(1,0)$ and the first row of $K-I$ tends to zero.

For $db/dx=l$ use the label
$$
 u=\lim_{X\to\infty}(b-B)
$$
along horizontal continuation of the characteristic. Then
$u=b-B+O(e_X)$ with the same error after differentiating the
difference. Indeed the equation for $b-B$ has right side $O(e_X)$
with integrable bound, giving normal convergence of the defining
integrals on smaller domains. The characteristic through any
nearby point of the same curve has the same limit, by uniqueness
and the vanishing change on bounded vertical segments at infinity.
The curves $b=\beta,\bar\beta$ for real $x$ have labels
$i\lambda,-i\lambda$. In fact $E=F(-t,e^{-t}b)$, so these are the
characteristics from the two edge singularities, and their slopes
are $h+O(e_X)$ by (1). For complex $x$ the second curve is continued
analytically from its real values.

To treat the upper tip, give the other characteristics the label
$y$ equal to $x$ at $u=i\lambda$. In $(x,u)$ they satisfy
$dx/du=k/(u_b+ku_x)=O(e_X)$. Integrating over bounded segments gives
$y=x+O(e_X)|u-i\lambda|$ (meaning $|y-x|\le C e_X|u-i\lambda|$).
These estimates and the inverse function theorem give product
coordinates on smaller fixed strips and disks, for instance for
$\Re y$ large, $|\Im y|<H+2$ and $|u|<3+2\lambda$. More explicitly,
one first solves for $b$ at fixed $x,u$ by contraction near $B+u$,
then solves the last differential equation with $x(i\lambda)=y$.
The equations become
$$
 f_y=p f+q g,\qquad g_u=r f+v g,\qquad
 |p|+|q|\le C e_{\Re y},\qquad |r|+|v|\le C. \tag{8}
$$

The data for $g$ on $u=-1$ are bounded for all such $y$ by (4),
using its fixed-gap version. We specify data for $f$ on two different
transverse lines, using a fixed sufficiently large $L$.

* Near $i\lambda$ take $y_*=L-i\pi/2$. At the tip we have
  $x=y_*$, $t=L$ and positive $s=e^{-2L}$. This choice puts the
  middle of the sector in exactly the desired direction. The
  [sector argument](negative-euler-waves.md#continuation-at-an-exceptional-point)
  applies also at the **interior** argument $-t=-L$ of $F$ with just one
  circle condition. Indeed the slopes are distinct by (3) there
  for large $L$, and $v(-L)\ne0$ in the notation of that argument.
  Both small rotations of the initial point stay inside the strip.
  The transverse line $y=y_*$ at $u=i\lambda$ is real in the
  coordinates $t,b$ for $u-i\lambda$ real, by uniqueness of the
  characteristic equations with real $s,b$. Moreover
  $1-b/\beta(x)$ has derivative $-(1+O(e_L))/\beta(y_*)$ in $u$
  there, negative real. Hence on this line the data for $f$ have
  the form $K_*(i\lambda-u)^{-\alpha}+O(1)$ in a sector of opening
  greater than $\pi$ centered to the left.
* For the intervening arc $u=ia$, $0\le a<\lambda$, take $y_*=L$
  real. The point on this data line is strictly inside the domain
  of convergence. Indeed $x=L+O(e_L)(\lambda-a)$ and
  $b=\beta(L)+i(a-\lambda)+O(e_L)(\lambda-a)$ by the derivative
  estimates above. At $x=L$ the difference of the squared radii
  $|\beta(L)|^2-|\beta(L)+i(a-\lambda)|^2$ is
  $(\lambda-a)(\lambda+a+O(e_L))$. Varying $x,b$ as above costs
  $O(L e_L)(\lambda-a)$, since the radius is given on either side
  by the analytic branches of modulus $|e^t/R(t)|$ or its reflected
  version with bounded derivatives by (1). This proves strict
  inclusion uniformly in the choice of sufficiently large $L$.

For either line these neighborhoods join to the base point $u=-1$
through the original domain. For the first take the segment from
$i\lambda$ to $-1+i\lambda$ and then to $-1$. Along the first part
$t,b$ are real and the difference between radius and $b$ increases
at rate $1+O(e_L)$, by the derivative bounds. For the second take
the segment from $ia$ to $-1+ia$ and then to $-1$. Again decreasing
$\Re u$ increases the margin at rate $1+O(1/L)+O(e_L)$. At
$\Re u=-1$ use the fixed gap. Thus thin open tubes about these
paths give bounded data except for the stated power at the tip.
Take a smaller sector about the tip and a finite covering of the
remaining compact arc. The neighborhoods can be taken simply
connected, with paths from $-1$ of bounded length and with uniformly
bounded integrals of $|u-i\lambda|^{-\alpha}|du|$, by the radial
and circular path construction in the two singularity calculation.

For clarity, (8) propagates these data uniformly over the entire
half strip. At fixed $y$ solve the second equation by an integrating
factor from $-1$. In supremum norm this gives
$\|g\|\le C(1+\|f\|_*)$ where $\|f\|_*=\sup |u-i\lambda|^\alpha|f|$
on a tip chart, and the ordinary supremum suffices elsewhere.
Substitute in the first equation and integrate from $y_*$. The
linear operator in this integral has norm at most $C e_{\Re y}$
at each point. On segments first vertical then horizontal the
integral of that bound is uniformly finite. Iteration converges
by the exponential series, giving the asserted bounds and a
holomorphic solution by uniqueness and path independence on the
simply connected half strip. Near $u=-1$ it agrees with the original
series by uniqueness, hence the continuations glue along the left
parts of the charts. More explicitly, on each horizontal segment
in $u$ from the left one first has agreement in $\Re u<-1/2$,
then uniqueness of analytic continuation applies along the segment.
For example use thin horizontal tubes about the segments
from $-1+ia$ to $ia$, joined to the vertical access tube at
$\Re u=-1$. Join the sector at $i\lambda$ to the same tube by a
horizontal tube through its left part. Shrink the region claimed
so that each overlap connects to the left along these horizontal
paths. On these fixed sets the inverse $b=B+u+O(e_X)$ tends to a
translation in the first derivative as well as in value. Thus
slightly smaller bands and sectors about the actual tips in $b$
are included for all large real $x$. The lower half follows by conjugation.

In a tip chart the formula (5) of the two singularity calculation
now holds uniformly, since the integral of $|q|$ is bounded and
$g$ stays bounded. The multiplier of the singular term is holomorphic
with bounded first derivative on smaller charts, by Cauchy's formula
applied to the integrating factor. Replacing it by its value at the
tip costs a bounded error since $\alpha<1$. Returning to $W_1$ and
$b$ therefore gives a constant times $(\beta-b)^{-\alpha}$ with
bounded remainder, uniformly for large $x$. For each fixed $x$
the coefficient is already determined by (6) of the two singularity
calculation, using $E=F(-t,e^{-t}b)$ and $A(-t)=A(t)$. The last
identity follows from reciprocity in the interior formula. This
proves (6) here and the claimed continuation.

## A contour estimate with varying radius

We need control over a longer arc, since the width in the $b$
coordinate is of order $B/\sqrt n$. The preceding construction
allows any **fixed** number of further singularities. Indeed, take
$x$ real and perform the same continuation at $x+i k\pi$ for
finitely many fixed integers $k$, using $H>\max |k|\pi+1$.
This leaves $s$ unchanged. The two data lines in the construction
of (8) stay exactly where they were. Only the evaluation point
changes, and all the bounds there are uniform on the enlarged
strip. Since $B$ changes by $2i k\lambda$, this gives successive
bands up to any fixed height, with tips at
$$
 b_j=B+i(2j+1)\lambda+O(xe^{-2x}).
$$
Coincident labels in neighboring bands give the same tip. Indeed,
translating $x$ by $i\pi$ preserves the characteristic equation
and changes the limit label by $-2i\lambda$. Uniqueness of the
inverse coordinates proves the assertion. The functions agree
by continuation from the left. At the extra tips we only use
$W=O(1+|b-b_j|^{-\alpha})$ on the same kind of sector, not the
leading constant in (6). In particular there is no need to identify
the continuation of the interior amplitude through further strips.

Write $r=|\beta|$ and subtract from $E_1$ the functions
$$
 C\Gamma(\alpha) A(t)(1-b/\beta)^{-\alpha}
 \quad\text{and its conjugate in the coefficients}.
$$
The remainder is $O(e^B)$ in the continuation bands away from
the extra tips, using (3), (6) and
$|e^{b-\beta}-1|=O(|b-\beta|)$ near a main tip. In the region of (4)
it is $O(e^B B^\alpha)$, since the main tips have distance at least
$d/(2B)$ from this region, by (1).

Take $Y$ a large fixed even multiple of $\lambda$ and $d=1$.
Use the vertical line $\Re b=B-1/B$ from heights $Y$ to $3B/2$
and $-Y$ to $-3B/2$, joined around the left by the longer circular
arc centered at zero with the same endpoint modulus. This modulus
is less than $2B$ and greater than $3B/2$. For the vertical portions,
$$
 |b|^2-r^2\ge(\Im b)^2/2,\qquad
 |b|^{-n-1}\le r^{-n-1}\exp(-c n(\Im b)^2/B^2)
$$
with an absolute $c>0$ for large $x$. Their total contribution to
the Cauchy integral for the remainder coefficient is at most
$$
 O\left(e^B B^\alpha r^{-n-1}
         \frac{B^2}{n}\exp(-c nY^2/B^2)\right)
$$
by integration of the Gaussian tail from $Y$. Relative to
$e^B B^{-\alpha}n^{\alpha-1}r^{-n}$ this is
$O(B(n/B^2)^{-\alpha}\exp(-cY^2 n/B^2))$.
Since $n/B^2\ge c_1\log n$ for fixed $c_1>0$, choose $Y$ so
$cY^2 c_1>2$. This gives a negligible contribution. The circular
arc gives an exponentially small relative error by (4).

Join the vertical endpoints at heights $\pm Y$ horizontally to a
line $\Re b=B+\epsilon$ for small fixed $\epsilon>0$. Use this
line between the two heights except for indentations at the finitely
many tips. The horizontal segments are negligible by the same
estimate at height $Y$, and the unindented pieces gain a factor
$O(\exp(-c_2 n/B))$ relative to $r^{-n}$. At a tip $b_j$ take rays
$$
 b=b_j+v e^{\pm i\theta},\qquad B/n\le v,\qquad
 0<\theta<\pi/2
$$
within the continuation sectors, joined by the arc on the left
at radius $B/n$. This is possible by choosing $\theta$ sufficiently
close to $\pi/2$ and then $\epsilon$ sufficiently small. The entire
contour is obtained by deformation from the original disk, using
(4) on the left and the bands on the right, with each tip remaining
outside. We indent at the exact tips. Their displacement
$O(xe^{-2x})$ from the approximations in (1) is small compared
with $1/B$ but need not be small compared with $B/n$. Along a ray
$$
 |b|^{-n-1}\le |b_j|^{-n-1}\exp(-c_3 n v/B),
$$
since $b_j/B\to1$. On the small arc the exponential is replaced
by a constant. For either main tip we get $O(e^B r^{-n}/n)$,
a relative error $O((B/n)^\alpha)$. For any other tip the additional
factor $O(v^{-\alpha})$ gives
$$
 O\left(e^B |b_j|^{-n} n^{\alpha-1} B^{-\alpha}\right).
$$
Here $|b_j|^2-r^2\to ((2j+1)^2-1)\lambda^2>0$, so this is negligible
as well. All contour estimates are uniform for the asserted range.
Finally the two subtracted terms give (2) by the binomial formula.

## A difference of consecutive coefficients

For the signs at zeros we need an error smaller than the phase
increment. Write
$$
 1/\beta=a-i d,\qquad d>0,\quad
 \theta=n\arg\beta-\arg A(t),\qquad
 M_n=2C n^{\alpha-1}|A(t)|\,|\beta|^{-n}.
$$
For $x\ge0$ the argument of $\beta$ lies in $(0,\pi/2]$
by the [edge equations](negative-euler-moments.md#analytic-continuation-into-a-strip).
Together with (2) we have
$$
 \frac{P_{n+1}(s)}{(n+1)!}-a\frac{P_n(s)}{n!}
       =d M_n(-\sin\theta+o(1)). \tag{9}
$$
This holds on compact intervals by the two separate estimates,
since $d$ is then bounded below. For $x\to\infty$ in the range of
(2), use the same Cauchy integral for the remainder with the extra
factor $1/b-a$. Throughout the fixed continuation bands its modulus
is $O(B^{-2})=O(d)$ by (1). On the vertical portions and the outer
arc it is $O(B^{-1})$. The extra factor $O(B)$ after division by $d$
is harmless with the choice $cY^2c_1>2$ above, since $B^2=O(n)$.
For the subtracted terms the exact consecutive coefficient ratio
is $(1+(\alpha-1)/(n+1))/\beta$ or its conjugate. Replacing this
by $1/\beta$ or its conjugate costs $O(1/(nB))=o(d)$. This proves
(9), including its sign.
