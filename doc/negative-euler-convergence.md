# A growth law for the negative Eulerian lag

Fix $m>1$. Write
$$
 A_n(x,y)=\sum_{k=0}^n T_{n,k}x^ky^{n-k},\qquad
 P_n(x)=A_n(x,1),\qquad
 G_n(t)=e^{-nt}P_n(e^{2t})=\sum_{k=0}^n T_{n,k}e^{(2k-n)t}.
$$
We use the [catalog seeds and recurrence](negative-euler-lag.md).
Put
$$
 a=\sqrt{1-1/m},\qquad r=\frac{m+\sqrt{m(m-1)}}2.
$$
Near zero let $w$ be the even analytic solution of
$$
 w'=2\sin s-\sqrt{a^2-w^2},\qquad w(0)=-a,
$$
using the positive square root for small $s>0$. Put
$u=w+\cos s$, $R=1/(2u)$ and $h=u'/u$.

**Theorem.** For real $t$ in a neighborhood of zero,
$$
 \lim_{n\to\infty}\frac1n\log\frac{G_n(t)}{n!\,r^n}
 =\psi(t):=\log\frac{R(it)}{r},\qquad
 \lim_{n\to\infty}\frac{G_n'(t)}{nG_n(t)}
 =\psi'(t)=-i h(it).
$$
Both limits are locally uniform in real $t$. No condition on the zeros
of the rows is needed.

This identifies the only possible analytic limit along any infinite
subsequence of real-rooted rows. Indeed, on such a subsequence
$h_n(s)=-F_n'(s)/(nF_n(s))$, where $F_n(s)=G_n(is)$, is locally
bounded near the real interval $[0,\pi/2)$ by the
[reciprocal root formula](negative-euler-moments.md).
Since $h_n(it)=iG_n'(t)/(nG_n(t))$, every analytic subsequential
limit must agree near zero with $h$. This consequence requires only
the two real-variable limits above.

## The positive matrices

In the [positive recurrence](negative-euler-lag.md#a-positive-recurrence)
write $B_n=\sum_{k=0}^n U_{n,k}x^ky^{n-k}$. Then
$0\le U_{n,k}\le T_{n,k}$ and $U_{0,0}=T_{0,0}=1$.
All displacement bounds below concern $d=2k-n$ for $0\le k\le n$,
so $d$ and $n$ have the same parity. Put $z=d/n$ and
$$
 X_n(d)=\frac1{n!\,r^n}\binom{T_{n,k}}{U_{n,k}}.
$$
The recurrence at $n\ge1$ is $X_n=\mathcal T_n X_{n-1}$, where
$$
 (\mathcal T_n X)(d)=\frac1r\left[
 \left(M_+(z)+\frac{D_+}{n}\right)X(d-1)
 +\left(M_-(z)+\frac{D_-}{n}\right)X(d+1)\right],
$$
with missing entries taken to be zero and
$$
 M_+(z)=\frac{1-z}2\begin{pmatrix}0&m\\0&m\end{pmatrix},\qquad
 M_-(z)=\frac{1+z}2\begin{pmatrix}m&0\\m-1&0\end{pmatrix},
$$
$$
 D_+=\begin{pmatrix}1&0\\1&0\end{pmatrix},\qquad
 D_-=\begin{pmatrix}1&0\\0&0\end{pmatrix}.
$$
In fact the first term adds an $x$ with $n-k$ existing copies of $y$,
and the second adds a $y$ with $k$ existing copies of $x$.
Explicitly, before normalization,
$$
\begin{aligned}
 U_{n,k}&=T_{n-1,k-1}+m(n-k)U_{n-1,k-1}+(m-1)kT_{n-1,k},\\
 T_{n,k}&=U_{n,k}+(1+k)T_{n-1,k}.
\end{aligned}
$$
In particular $\mathcal T_n$ preserves entrywise inequalities.

Let $\lambda(z,p)$ be the larger eigenvalue of
$M(z,p)=e^p M_+(z)+e^{-p} M_-(z)$, and put $L=\log(\lambda/r)$.
The characteristic equation is
$$
 \lambda^2-m(\cosh p-z\sinh p)\lambda+\frac m4(1-z^2)=0. \tag{1}
$$
For $|z|\le1$ and real $p$, the trace is positive and the
discriminant is
$$
 \mathcal D=m^2(\sinh p-z\cosh p)^2+m(m-1)(1-z^2)>0.
$$
The larger eigenvalue has a positive right eigenvector $V(z,p)$
normalized to have first coordinate one. This follows by positivity
in the interior and directly at $z=\pm1$. The second coordinate is
$M_{21}/(\lambda-M_{22})$ in the interior, and the eigenvector
extends smoothly to both endpoints by simplicity of the eigenvalue.
It equals $(1,1)^\top$ at $z=-1$ and $(1,(m-1)/m)^\top$ at $z=1$.
The derivative
$$
 L_p(z,p)=\frac{m(\sinh p-z\cosh p)}{\sqrt{\mathcal D}}
$$
is increasing in $p$ for $|z|<1$, since $q\mapsto q/\sqrt{q^2+c}$
is increasing for $c>0$. Thus $L$ is convex in $p$.

## The local exponent

The [local analytic construction](negative-euler-moments.md#the-real-branch)
uses only $0<a<1$. Write $w=-a+\beta s^2+O(s^4)$ with
$2\beta=2-\sqrt{2a\beta}$ and $1/2<\beta<1$. Then
$u(0)=1-a=1/(2r)$, so $\psi(0)=0$ and $\psi$ is even and real
analytic near zero. For $c=2\beta-1\in(0,1)$ we have
$(1-c)^2=a(1+c)$. Consequently
$$
 v=\psi''(0)=\frac c{1-a}=\frac{1+c}{3-c}\in(1/3,1),\qquad
 \frac{1/v-1}{a}=\frac{2}{1-c}>2. \tag{2}
$$

The differential equation gives
$(u'-\sin s)^2+(u-\cos s)^2=a^2$. Substitute $s=it$ and use
$h(it)=i\psi'(t)$ to obtain (1) with
$z=\psi'(t)$, $p=t$, $\lambda=R(it)$. At zero the chosen eigenvalue
is $r$, the larger one. Hence
$$
 \psi(t)=L(\psi'(t),t)
$$
locally. Let $p=p(z)$ be the analytic inverse of $\psi'$ and define
$I(z)=zp(z)-\psi(p(z))$. Then
$$
 I'(z)=p(z),\quad I(z)=z^2/(2v)+O(z^4),\qquad
 -I(z)+zI'(z)-L(z,I'(z))=0. \tag{3}
$$
We use the following three inequalities for $0<z\le\sigma$, with
$\sigma\in(0,1)$ sufficiently small:
$$
 I'(z)>z,\qquad L_p(z,I'(z))>z,\qquad
 -I(z)+z^2-L(z,z)>0. \tag{4}
$$
The first two follow from (2) and
$L_p(z,I'(z))=((1/v-1)/a)z+O(z^3)$. For the third, at $p=z$
the trace and determinant in (1) are
$m(1-z^2/2)+O(z^4)$ and $m(1-z^2)/4$.
Thus $L(z,z)=-z^2/2+O(z^4)$ and the coefficient in the last
inequality is $(3-1/v)/2>0$. Shrink $\sigma$ so $I''>0$ on this
interval and its reflection.

## Bounds for the rows

For a smooth real function $J$ define
$$
 \Gamma_J(z)=-J(z)+zJ'(z)-L(z,J'(z)),\qquad
 Y_n^J(d)=e^{-nJ(z)}V(z,J'(z)).
$$
Uniformly on compact intervals where $J$ is defined and both
predecessors are available, in each coordinate separately,
$$
 \frac{(\mathcal T_n Y_{n-1}^J)(d)}{Y_n^J(d)}
 =e^{-\Gamma_J(z)}(1+O(1/n)). \tag{5}
$$
Indeed the predecessor arguments are
$z_\pm=z+(z\mp1)/(n-1)$. Taylor expansion gives
$$
 nJ(z)-(n-1)J(z_\pm)=J(z)-zJ'(z)\pm J'(z)+O(1/n).
$$
The eigenvectors change by $O(1/n)$ and the leading sum is the
eigenvector equation for $M(z,J'(z))$. Strict positivity and
compactness make the error relative. For $J$ on $[-1,1]$ formula
(5) holds also at the endpoints since the missing term has
$M_+=0$ or $M_-=0$ there.

**Upper bound.** Construct a smooth even $J$ on $[-1,1]$ with
$J=I$ near zero and $\Gamma_J\ge0$. Fix small $\varepsilon>0$ with
$2\varepsilon<\sigma$. Take $J(0)=0$ and choose $J'$ on $z\ge0$
equal to $I'$ through $\varepsilon$, equal to $z$ from
$2\varepsilon$ onwards, and between $z$ and $I'$ on the transition
interval by a smooth cutoff. Then $J\le I$ up to $\sigma$.
The function $p\mapsto -I+zp-L(z,p)$ is concave, so (3) and (4)
give $\Gamma_J\ge0$ up to $\sigma$.

Beyond $2\varepsilon$, $J(z)=z^2/2+C_\varepsilon$ with
$0\le C_\varepsilon=O(\varepsilon^2)$. Also $L(z,z)\le0$ on
$[0,1]$. To see this, $\cosh z-z\sinh z\le1-z^2/2$ by
differentiation. The characteristic polynomial (1) evaluated at
$r$ is at least $mz^2(r/2-1/4)\ge0$ and $r$ exceeds half the trace.
For $z\ge\sigma$ we thus have
$\Gamma_J\ge z^2/2-C_\varepsilon>0$ for small enough $\varepsilon$.
Reflection covers negative $z$ since $L(-z,-p)=L(z,p)$.

By (5) there are constants $C,K>0$ such that entrywise
$$
 X_n(d)\le C n^K Y_n^J(d) \qquad(|d|\le n). \tag{6}
$$
Indeed choose $K$ so that $(1-1/n)^K(1+O(1/n))\le1$ for large $n$.
One constant $C$ handles the initial finitely many rows. Induction
uses the positivity of $\mathcal T_n$.

**Lower bound.** We first need a coarse estimate for $|z|\le\sigma$.
There are $c_0,K_0>0$ such that each coordinate of $X_n(d)$ is at
least $c_0 e^{-K_0 n}$ there. For $n\ge1$ the final counts $k,n-k$
are both at least $n(1-\sigma)/2$. Choose a path with
$\lceil k\ell/n\rceil$ copies of $x$ at step $\ell$.
Its first step adds $x$. At each later step the unnormalized second
coordinate receives at least $1+mj$ times the previous second
coordinate for an $x$ step, where $j$ is the previous count of $y$,
and at least $(m-1)i$ times it for a $y$ step, where $i\ge1$ is
the previous count of $x$. Each multiplier is bounded below by
a fixed positive multiple of $\ell$, since both previous counts
are at least $(\ell-1)(1-\sigma)/2-1$ and the finitely many small
steps have positive multipliers. Divide by $n!\,r^n$ and use
$T_{n,k}\ge U_{n,k}$.

Now choose a smooth even function $J_+=I+J_0$ on $[-\sigma,\sigma]$.
Take $J_0=0$ near zero, nondecreasing for positive $z$, with
$J_0>K_0$ when $\sigma/2\le |z|\le\sigma$.
By convexity of $L$, (3) and (4),
$$
 \Gamma_{J_+}\le-J_0(z)+(z-L_p(z,I'(z)))J_0'(z)\le0.
$$
For some $c_1,K_1>0$ we obtain
$$
 X_n(d)\ge c_1 n^{-K_1}Y_n^{J_+}(d)\qquad (|z|\le\sigma). \tag{7}
$$
On the outer band this follows from the coarse estimate. In the
interior $|z|<\sigma/2$ both predecessor arguments belong to
$[-\sigma,\sigma]$ for large $n$. Use (5) and induction there,
choosing $K_1$ so that $(1-1/n)^{-K_1}(1-O(1/n))\ge1$.
The coarse estimate handles the initial finitely many rows after
decreasing $c_1$.

## Taking the limit

For $|t|$ sufficiently small, the maximum of $tz-J(z)$ on $[-1,1]$
is attained at $z=\psi'(t)$, where $J=J_+=I$.
Indeed $J$ is strictly positive off zero, and near zero $I$ is
strictly convex. The maximum is $\psi(t)$ by construction.
Summing the first coordinates in (6) multiplied by $e^{td}$ gives
an upper bound on $G_n(t)/(n!\,r^n)$ of $C(n+1)n^K e^{n\psi(t)}$.
For the lower bound take in (7) an admissible $d$ nearest
$n\psi'(t)$. The displacement error is at most one, so
$tz-I(z)=\psi(t)+O(1/n^2)$ there. The bounds are uniform on a
small closed interval about zero. This proves the first limit with
error $O(\log n/n)$.

The functions $n^{-1}\log(G_n(t)/(n!\,r^n))$ are convex, since
their second derivatives are variances divided by $n$.
Bounds by the two neighboring secant slopes give locally uniform
convergence of their derivatives to $\psi'$, proving the second limit.
