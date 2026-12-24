# Why propagating lower bounds for the weights fails at two

Consider the [Eulerian rows with negative lag](negative-euler-lag.md)
at $m=2$. One possible induction assigns a lower bound to the
weight at each zero, then substitutes these bounds in the formula
for the next weights. This works at large $m$.
At two, even a strict underestimate at one root of a sufficiently
large row prevents this argument from continuing indefinitely.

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

**Theorem.** Suppose numbers $0\le c_{k,i}\le w_{k,i}$ are given in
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

**Corollary.** Fix any nonempty open interval $I\subset (0,\infty)$.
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

Already at $t=0$ the lower bound $1/2$ from the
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
For any sequence of zeros $v=t_{k+1,j}$ tending to a fixed $t>0$,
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
$k$ on compact subintervals of $(0,\infty)$.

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

## Growth of the differences

First note that
$$
 w(0)=\frac{1}{4(1-\sqrt{1/2-A_0^2})}<0.48,\qquad A_0=u(\pi/2).
                                                                    \tag{5}
$$
Indeed at zero $\phi=\pi/2$, $|\beta|=2A_0$, and the
[equations on the cut](negative-euler-moments.md#behavior-at-infinity-and-the-cut)
give $\omega=(1-\sqrt{1/2-A_0^2})/A_0$. Use the
[initial enclosure](negative-euler-contact.md#initial-value-at-the-middle-for-m2)
$0.524<A_0<0.525$.

Put $e_{k,i}=w_{k,i}-c_{k,i}\ge0$. At a new root
$v=t_{k+1,j}$ with $B_k(v)>0$, subtract (2) from (1).
The denominator in (2) is positive and at most $K_k(v)$, so
$$
 e_{k+1,j}\ge \sum_i T_{ji}e_{k,i},\qquad
 T_{ji}=\frac{B_k(v)}{K_k(v)^2}l_{k,i}(v)>0.                    \tag{6}
$$
We study one column, fixing an old point $u=t_{k,i}$ near the
middle. For each $r=-4,-3,\ldots,3$ there is a new root $v_r$
with
$$
 k(v_r-u)=\frac{\phi(u)+r\pi}{\omega(u)}+o(1).
$$
Indeed the old phase at $u$ is $\pi/2$ modulo $\pi$ up to $o(1)$.
The new phase adds $\phi(u)$ and has derivative
$-k\omega(u)+O(1)$. At either side of each predicted position,
at distance $\varepsilon/k$ for any small fixed $\varepsilon>0$,
the phase estimate gives opposite signs. Choose a closest root.
These eight roots are distinct for large $k$.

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

At $u=0$ the eight limiting coefficients in (7) are symmetric in
opposite displacements. Their sum is
$$
 \frac{1-w(0)}{w(0)}\frac8{\pi^2}
       \left(1+\frac19+\frac1{25}+\frac1{49}\right)>1.02 .
$$
Thus for all sufficiently small fixed $a>0$, all sufficiently
large $k$ and every old point $u\in[a,3a]$, there are probabilities
$p_r$ satisfying
$$
 \sum_r p_r(v_r-u)=0,\qquad T_{j_r i}\ge1.01 p_r,\qquad
 |v_r-u|\le C/k .                                                \tag{8}
$$
To see this, start with the eight limiting coefficients at zero
divided by their sum. For the limiting displacements at zero the
mean is zero and all eight inequalities have strict slack. For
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
 \sum_j e_{k+h,j}\ge e\,(1.01)^h/2\qquad(h\ge0).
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

Use the [equations on the cut](negative-euler-moments.md#behavior-at-infinity-and-the-cut),
writing
$$
 u(\pi/2+it)=A+iB,\quad U=B+\sinh t,\quad
 C-iD=\sqrt{1/2-(A+iU)^2},\quad E=C^2-U^2 .
$$
Here $A,B,C,D$ denote real functions on the cut. In particular
$C>0$ and $D=AU/C$. We have
$\beta=2i e^t\overline{u(\pi/2+it)}$.
Substitute the formula for $\omega=(\arg u(\pi/2+it))'$ in $w$ to get
$$
 \frac1{2mw(t)}
 =\frac{\cosh t}{C}\big(C\cosh t-U\sinh t-E\big).              \tag{9}
$$
This is real analytic and also gives (5) at zero.

To exclude an algebraic equation, let $s=e^{-2t}$,
$p=\cosh t/C$ and $v=U/C$. Rationalizing in (9) gives
$$
 \frac1{2mw(t)}=\frac{1+s}{2}
    +E\left(\frac{p^2\tanh t}{1+v}-p\right).
$$
Indeed $1-v=E/(C^2(1+v))$.
The expansion of $u$ on the cut gives
$A=O(e^{-t})$ and $B=(t/2+O(1))e^{-t}$.
Since $E=1/2-A^2+D^2$, we have
$E=(1/2)/(1+A^2/C^2)=1/2+O(s^2)$.
Using $C^2=U^2+E$ gives
$$
 p=1-ts+O(s),\qquad v=\sqrt{1-E/C^2}=1-s+O(ts^2).
$$
Hence $\tanh t/(1+v)=1/2-3s/4+O(ts^2)$.
Use $p^2/2-p=-1/2+(p-1)^2/2$ to obtain
$$
 \frac1{2mw(t)}=\frac14+\frac s8+\frac{t^2s^2}{4}+O(ts^2),
 \qquad
 w(t)=1-\frac s2-t^2s^2+O(ts^2).                               \tag{10}
$$

If $P(\tanh t,w(t))=0$ on any open interval for a nonzero polynomial
$P$, it holds for all positive $t$ by real analyticity.
Use $\tanh t=(1-s)/(1+s)$ and clear denominators to get a nonzero
polynomial equation in $s$ and $h=w-1+s/2$.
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
