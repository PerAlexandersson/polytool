# A strong asymptotic formula inside the strip

Fix a real $m\ge3$. Use the notation $Y_n,M,R,\Phi$ of the
[limiting distribution](negative-euler-distribution.md). Put
$$
 z=R'/R,\quad H=M(t,z)/R,\quad B=M_z(t,z)/R,\quad
 D=e^t D_++e^{-t}D_-,\qquad d=\frac{m(1-z^2)}{4R^2}.
$$
With $a=\sqrt{1-1/m}$ and $r=R(0)=m(1+a)/2$, write
$\nu=z'(0)$ and
$$
 \kappa=\frac{(2-m)/r-d(0)(1-\nu)}{1-d(0)}.
$$
The [local calculation](negative-euler-convergence.md#the-local-exponent)
gives $1/3<\nu<1$. Since $d(0)=(1-a)/(1+a)$, we have
$-1<\kappa<0$. Indeed,
$1-2d(0)+(2-m)/r=(4/m-3(1-a))/(1+a)>0$.

**Theorem.** For a constant $C>0$ depending only on $m$,
$$
 \frac{Y_n(t)}{n^\kappa R(t)^n}= C A(t)V(t)+O(1/n) \tag{1}
$$
uniformly on compact subsets of $|\operatorname{Im}t|<\pi/2$.
The right eigenvector $V$ and scalar amplitude $A$ are given below.
Their first component and scalar value, respectively, never vanish,
even at the two edges. In particular every compact subset of
$\mathbb C\setminus(-\infty,0]$ is eventually free of zeros of $P_n$.

## The leading eigenvalue and transport equation

The eigenvalues of $H$ are $1,d$. We have $|d|<1$ throughout the
closed strip. This follows at each edge from the strict product
bound $|c|<1$ for the
[normalized quadratic](negative-euler-distribution.md#a-quadratic-in-the-eigenvalue)
and in the interior by the maximum principle, since $d\to0$ at infinity.
Put
$$
 V=\binom{1}{1-(1+z)e^{-t}/(2R)},\qquad
 L=e_1^\top\frac{H-dI}{1-d}.
$$
Then $HV=V$, $LH=L$ and $LV=1$, by the characteristic equation.
Define
$$
 v=LBV,\quad c=L\left[BV'+(D/R-H)V\right].
$$
Here $v$ is the logarithmic derivative of the eigenvalue $R$ of
$M(t,z)$ with respect to its second variable, with $t$ fixed.
Implicit differentiation gives
$$
 v=\frac{m(-\sinh t+z/(2R))}
 {2R-m(\cosh t-z\sinh t)}.
$$
The denominator is $R(1-d)$. With $w(s)=u(s)-\cos s$, the numerator
is $-im w'(it)-2m\sinh t=im\sqrt{a^2-w(it)^2}$ on the branch of
the [strip construction](negative-euler-moments.md#analytic-continuation-into-a-strip).
It vanishes only at $t=0$, since $w$ avoids $\pm a$ elsewhere.
From the local calculation cited above,
$$
 -v'(0)=\frac{1-\nu/(2r)}a
       =\frac{1+c_0}{1-c_0}>1,\qquad c_0=u''(0).
$$
Since $V(0)=(1,a)^\top$, $V_2'(0)=(1-\nu)/(2r)$ and
$L(0)=(1,1/a)/2$, substitution gives $c(0)=\kappa$.
Consequently
$$
 A(t)=\exp\left(\int_0^t\frac{\kappa-c(s)}{v(s)}\,ds\right)
$$
is analytic and nonzero throughout the strip and extends locally
past each edge.

The vector field $v$ points strictly into the strip along both
edges. To see this at the upper edge write $z=p+iq_0$. Here
$q_0>0$ by the [argument derivative](negative-euler-moments.md#behavior-at-infinity-and-the-cut)
and reflection. For $M(t,p+iq)$ the squared Schur inequality in
the normalized quadratic has strictly decreasing slack as a
function of $q^2$ at $q_0^2$, by (9) of the distribution proof.
The slack factors as
$$
 (1-|\lambda_1|^2)(1-|\lambda_2|^2)
 |1-\lambda_1\bar\lambda_2|^2
$$
for the eigenvalues divided by a fixed scalar of modulus $|R|$.
At $q=q_0$ the first eigenvalue has modulus one and the other
has modulus less than one. Thus the derivative of
$\log|\lambda_1|$ with respect to $q$ is strictly positive,
which means $-\operatorname{Im}v>0$. Conjugation gives the
opposite inequality at the lower edge.
Also $v=-x+o(x)$ uniformly as $x=\operatorname{Re}t\to+\infty$,
by the estimates at infinity for $u$, $z$ and $d$. Oddness gives
the corresponding estimate at the other end.

Every compact subset of the open strip therefore fits inside a
rectangle $|\operatorname{Re}t|\le X$, $|\operatorname{Im}t|\le Y$
strictly inside the strip, with $v$ pointing inward on all four
sides. Take $X$ large first and then take $Y$ close to $\pi/2$.

## Two scalar recurrences

Let $W=(-L_2,L_1)^\top$ and use the analytic basis $(A V,W)$.
It has determinant $A$, and $HW=dW$. For $n\ge1$ write
$$
 \frac{Y_n}{n^\kappa R^n}= A V f_n + W g_n.
$$
By the [matrix recursion](negative-euler-distribution.md#the-two-functions-and-the-weight)
the transfer for $Y_n/R^n$ is
$$
 H+\frac1n(B\partial_t+D/R-H).
$$
In the chosen basis the zeroth order coefficient of $1/n$
in the first diagonal entry is $vA'/A+c=\kappa$, cancelled on
multiplying by $(1-1/n)^\kappa$. Thus if $f=f_{n-1},g=g_{n-1}$,
we have for $n\ge2$
$$
\begin{aligned}
 f_n&=f+\frac{v}{n}f'
   +O\left(\frac{|f|+|f'|}{n^2}+\frac{|g|+|g'|}{n}\right),\\
 g_n&=d g+O\left(\frac{|f|+|f'|+|g|+|g'|}{n}\right). \tag{2}
\end{aligned}
$$
All constants here and below can be chosen uniformly on each
fixed rectangle. We know $|f_n|+|g_n|\le \exp(o(n))$ there by
the upper bound (5) in the distribution proof. The next step
improves this to a constant on compact subsets.

## A boundedness argument

Fix such a rectangle containing the desired compact set strictly
inside. Choose two thin outer bands in each direction where the
corresponding component of $v$ points strictly inward, bounded
away from zero. Denote by $s_1,s_2$ the distances into these
bands, from the interior towards the exterior. Explicitly, with
band width $\ell>0$ small enough,
$$
 s_1=\max(0,|\operatorname{Re}t|-X+\ell),\qquad
 s_2=\max(0,|\operatorname{Im}t|-Y+\ell),\quad s=\max(s_1,s_2).
$$
We take $\ell$ small enough that $s=0$ on the compact set.
For $0<\epsilon\le1$ let
$$
 \varphi=\epsilon(s_1^4+s_2^4),\quad
 q=\varphi_x-i\varphi_y,\quad
 h_n=\epsilon s^3+n^{-1/2}s+n^{-3/4}.
$$
Here $x=\operatorname{Re}t$, $y=\operatorname{Im}t$.
We have $|q|=O(\epsilon s^3)$ and
$\Re(vq)\le-b\epsilon s^3$ with $b>0$. All constants used to
choose $\epsilon$ below are independent of it.

We prove by induction the bounds
$$
 e^{-n\varphi}|f_n|\le M_n,\qquad
 e^{-n\varphi}|g_n|\le K h_n M_n, \tag{3}
$$
where $K$ is fixed and $M_n$ is bounded, nondecreasing and at
least one. On $s\ge\ell/2$ both inequalities follow for large
$n$ from the subexponential bound, for each fixed $\epsilon$.
Assume $s<\ell/2$ and let $M=M_{n-1}$. On the disk of radius
$$
 \rho=(n^{1/4}+\sqrt n\,s)^{-1}
$$
about $t$, the Taylor remainder for the weight satisfies
$$
 n|\varphi(t+\zeta)-\varphi(t)-\Re(q(t)\zeta)|
 \le Cn(s+\rho)^2\rho^2\le C'.
$$
On this disk $h_{n-1}(t+\zeta)=O(h_n(t))$, since
$\rho\le n^{-1/4}$. It follows from (3) and Cauchy's estimates,
applied after multiplication by
$\exp(-(n-1)(\varphi(t)+q(t)\zeta))$, that
$$
 e^{-(n-1)\varphi(t)}
 \left(|f|+\frac{|f'|}{n h_n}\right)=O(M),\qquad
 e^{-(n-1)\varphi(t)}\left(|g|+\frac{|g'|}{n h_n}\right)
   =O(K h_n M).
$$
We used $|q|+1/(n\rho)=O(h_n)$. Moreover, on the segment from
$t$ to $t+v(t)/n$ the second derivative of $f$ is bounded by
$O(M e^{(n-1)\varphi(t)}n^2h_n^2)$, by the same Cauchy estimate
on the half disk and the product rule. Hence the first two
terms of the first line of (2) may be replaced by $f(t+v(t)/n)$
with normalized error $O(M h_n^2)$.

Let $d_*=\max |d|<1$ on the rectangle. Since
$h_{n-1}(t)\le (1+O(1/n))h_n(t)$, the second line of (2) gives
$$
 e^{-n\varphi}|g_n|
 \le M h_n\left[d_*K(1+O(1/n))+C(1+K h_n)\right].
$$
First take $K$ sufficiently large. Then take $\epsilon$ small
and $n$ sufficiently large. This proves the second bound of (3).
For the first line of (2), after absorbing $K$ into the constants,
$$
 e^{-n\varphi(t)}|f_n(t)|
 \le M\left[\exp((n-1)\varphi(t+v(t)/n)-n\varphi(t))
              +O_K(h_n^2)\right].
$$
The exponent is at most
$-b\epsilon s^3/2+O(\epsilon s^2/n+n^{-3})$
by the Taylor estimate. Also
$h_n^2=O(\epsilon^2s^6+s^2/n+n^{-3/2})$.
After decreasing $\epsilon$ if necessary, the negative term
absorbs the term in $\epsilon^2s^6$. For every fixed $\epsilon>0$
the difference $C_K s^2/n-b\epsilon s^3/8$ is bounded above by
$O_{K,\epsilon}(n^{-3})$ by maximization over $s\ge0$. Thus the
first inequality holds with $M_n=M_{n-1}(1+C_1 n^{-3/2})$
for all sufficiently large $n$. The product converges.
A sufficiently large initial bound handles the finite prefix.
This proves local boundedness of both functions.

## Convergence to a constant

All derivatives of $f_n,g_n$ are now locally bounded by Cauchy's
estimates. The second line of (2) gives $g_n=O(1/n)$ on compact
sets by summing a geometric series, and hence $g_n'=O(1/n)$ too.
Thus
$$
 f_n(t)=f_{n-1}(t+v(t)/n)+E_n(t),\qquad E_n=O(n^{-2}) \tag{4}
$$
locally uniformly. Since $v(0)=0$, it follows that
$f_n(0)=C+O(1/n)$ for a real constant $C$.

For $1<\alpha<-v'(0)$ and $|t|$ small,
$|t+v(t)/n|\le(1-\alpha/n)|t|$ for large $n$.
Also $E_n(t)-E_n(0)=O(|t|/n^2)$. Subtract (4) at zero from (4)
at $t$. Taking the supremum of $|f_n(t)-f_n(0)|/|t|$ on a small
disk shows that it is $O(1/n)$ by induction, since $\alpha>1$.

To extend this estimate to a given compact set, again enclose it
strictly in an inward pointing rectangle. The flow of $\dot t=v(t)$
is defined there for all positive real times. The time-one map
is a holomorphic self-map of its interior, fixing zero with derivative
$e^{v'(0)}<1$. After conformally mapping the rectangle to the unit disk
with zero fixed, the Schwarz lemma implies convergence of its iterates
to zero uniformly on compact sets. Thus some fixed time $T>0$ sends
the compact set strictly inside the small disk just used.
The successive points $t\mapsto t+v(t)/j$ for
$j=n,n-1,\ldots,\lfloor ne^{-T}\rfloor+1$ approximate that flow
up to time $T$ with error $O_T(1/n)$. Indeed they stay inside the
rectangle by the inward condition and the error per step is $O(1/j^2)$
multiplied in later steps by at most $\prod(1+O(1/j))=O_T(1)$.
The total step length is $T+O_T(1/n)$. Iterating (4) now gives
$f_n(t)=C+O(1/n)$ uniformly on the compact set, proving (1).

## The constant is positive

Put $b_n=G_n(0)/n!>0$. The original differential recurrence gives
$$
 b_n=
 \left(m+\frac{2-m}{n}\right)b_{n-1}
 -\frac{mn}{4(n-1)} b_{n-2}
 +\frac{mG_{n-2}''(0)}{4n!},\qquad n\ge2.
$$
The last term is nonnegative by coefficient positivity.
Write $x_n=b_n/b_{n-1}$. Then $x_1=2$ and $x_n\ge1$ by induction.
Indeed for $x_{n-1}\ge1$ we get
$x_n\ge m((n-1)/n-n/(4(n-1)))+2/n$. This is one at $n=2$
and exceeds one for $n\ge3$ by using $m\ge3$.
If $l=\liminf x_n$ is finite, then $l\ge m-m/(4l)$, so $l\ge r$
since the smaller fixed point is less than one.

Set $y_n=x_n/r$, $d_0=d(0)$. Then
$$
 y_n\ge 1+d_0+\frac{2-m}{rn}-\frac{d_0 n}{(n-1)y_{n-1}}.
$$
Consequently
$$
 \limsup n(1-y_n)_+\le \frac{(m-2)/r+d_0}{1-d_0}
 =-\kappa+\frac{d_0\nu}{1-d_0}.
$$
Indeed, for $u_n=n(1-y_n)_+$ the displayed recursion gives
$u_n\le(m-2)/r+d_0 n/(n-1)+d_0(n/(n-1))^2 u_{n-1}/y_{n-1}$.
The multiplier has upper limit at most $d_0<1$, giving the
claimed bound by geometric summation.
Since $d_0\nu/(1-d_0)<1$, choose
$d_0\nu/(1-d_0)<\eta<1$. Multiplying the resulting lower bounds
$y_n\ge1+(\kappa-\eta)/n$ for large $n$ gives
$b_n\ge C_2 r^n n^{\kappa-\eta}$ with $C_2>0$.
On the other hand (1) at zero gives
$b_n=r^n n^\kappa(C+O(1/n))$. This forces $C>0$.
