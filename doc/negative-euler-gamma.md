# Gamma positivity for the Eulerian recurrence with a negative lag

Consider the [two-variable recurrence](negative-euler-lag.md)
$$
 A_n=(x+y)A_{n-1}+mxy(\partial_x+\partial_y)A_{n-1}
 -mxy(1+x\partial_x)(1+y\partial_y)A_{n-2},
 \quad A_0=1,\quad A_1=x+y.
$$
Write $s=x+y$, $p=xy$. By symmetry and homogeneity there are unique
polynomials $g_{k,t}(m)$ such that
$$
 A_n=\sum_{2k+t=n} g_{k,t}(m) p^k s^t.
$$

**Theorem.** For all $k,t\ge0$, the polynomial $g_{k,t}(m_0+u)$
has nonnegative real coefficients and positive constant term, where
$m_0=3/2+\sqrt 2$. In particular $g_{k,t}(3+u)$ has nonnegative
integer coefficients and positive constant term. Thus the rows of
A157154, A157155 and A157156 are strictly gamma positive.
Their coefficients increase strictly up to the middle, with equality
between the two middle entries in odd degree.
This leaves the all-degree real-rootedness question open. A separate
[asymptotic argument](negative-euler-eventual.md) proves eventual
real-rootedness for all fixed real $m\ge2$. The same two auxiliary
series used below give [gamma positivity of all forward differences](negative-euler-forward.md#gamma-coefficients)
for $m\ge m_0$.

## A recurrence for each column

Put $F_k(z)=\sum_{t\ge0}g_{k,t}(m)z^t$ and $F_{-1}=0$.
Then $F_0=(1-z)^{-1}$ and for $k\ge1$
$$
 (1-(1+mk)z)F_k
 =m\left[(2-kz)F'_{k-1}-k^2 F_{k-1}-F''_{k-2}\right]. \tag{1}
$$
Indeed, the two operators in the recurrence act by
$$
\begin{aligned}
 p(\partial_x+\partial_y)p^ks^t
 &=k p^ks^{t+1}+2t p^{k+1}s^{t-1},\\
 (1+x\partial_x)(1+y\partial_y)p^ks^t
 &=(k+1)(k+t+1)p^ks^t+t(t-1)p^{k+1}s^{t-2}.
\end{aligned}
$$
The second identity follows by differentiating $p^{k+1}s^t$ in
$x$ and $y$. Extracting coefficients gives (1).

## Two auxiliary series

All inequalities below are coefficientwise in $u=m-m_0$ and $z$.
Use
$$
 q=1+\frac{1}{\sqrt2},\qquad \alpha=\frac{1+\sqrt2}{2},\qquad
 W_j=1-\frac{j+1}{2}z,\qquad d_j=2+2\alpha j.
$$
These choices satisfy $m_0=q^2=2\alpha+1/2$ and
$2\alpha(q-1)=q$. We prove nonnegativity simultaneously for
$$
 H_j=W_j^{d_j}F_j,\qquad
 K_j=W_j^{d_j}\left(F_j-\frac{q}{W_j}F'_{j-1}\right).
$$
All powers are formal binomial series at $z=0$. The initial pair is
$$
 H_0=K_0=\frac{(1-z/2)^2}{1-z}=1+\frac{z^2}{4(1-z)}.
$$

Fix $k\ge1$ and abbreviate
$$
 W=W_{k-1},\quad V=W_k,\quad h=1+mk,\quad
 a=\frac{k}{2}d_{k-1}=\alpha k^2+(1-\alpha)k,\quad
 D=\frac{V^{d_k}}{(1-hz) W^{d_{k-1}}}.
$$
Two useful inequalities are
$$
 WD\ge0,\qquad 1-\frac{1-hz}{VW}\ge0. \tag{2}
$$
For the second, the numerator over $VW$ is
$(h-k-1/2)z+k(k+1)z^2/4$. For the first, the coefficient of
$z^\ell$ in $\ell\log(WD)$ is
$$
 h^\ell-d_k b^\ell+(d_{k-1}-1)c^\ell,
 \qquad b=(k+1)/2,\quad c=k/2.
$$
The coefficients of positive powers of $u$ are nonnegative.
At $u=0$, write $h_0=1+m_0k$. We have
$$
 h_0-d_k b+(d_{k-1}-1)c=0.
$$
By convexity of $r\mapsto r^\ell$ on the nonnegative axis,
the tangent at $b$ bounds the expression at $u=0$ from below by
$$
 (\ell-1)(d_k-d_{k-1})b^\ell\ge0
 \qquad(\ell\ge1).
$$
Exponentiating gives (2). In particular $D=(WD)/W$ is nonnegative
and every coefficient of $D$ at $u=0$ is positive.

Now put $H=H_{k-1}$, $K=K_{k-1}$, $C=(1-hz)/(VW)$, $L=2-1/q$.
In terms of the two series, (1) becomes
$$
\begin{aligned}
 H_k &= mD\left[
    L W H'
    +\left(L a-k^2+\frac{k}{2q}\right)H
    +\frac1q W K'
    +\frac{a-k/2}{q}K
    \right],\\
 K_k &= H_k-qDC(WH'+aH). \tag{3}
\end{aligned}
$$
To check the first equality, differentiate
$qF'_{k-2}=W(F_{k-1}-W^{-d_{k-1}}K)$ and use
$W^{d_{k-1}}F'_{k-1}=H'+aH/W$. The second follows from
the definition of $K_k$.

By (2), the term $qD(1-C)(WH'+aH)$ is nonnegative by induction.
Consequently both $H_k$ and $K_k$ are bounded below by
$$
 D\left[
   (mL-q)WH'
   +\left((mL-q)a-mk^2+\frac{mk}{2q}\right)H
   +\frac mq WK'+\frac m q(a-k/2)K
 \right].
$$
Every summand is nonnegative. Indeed $a\ge k$ and $m_0 L-q=2q(q-1)$.
The coefficient multiplying $H$ inside the brackets equals
$$
 q(q-3/2)k+u\frac{q(q-3/2)k+qa}{m_0},
$$
which has positive coefficients. Since $H$ has positive constant term,
$H_k$ has strictly positive coefficients in $z$ at $u=0$.
This completes the induction. Multiplication by $W_k^{-d_k}$
recovers $F_k$, preserving these inequalities.
Shifting $u$ by $3-m_0>0$ preserves nonnegativity, and integrality
at the integer shift follows directly from (1).

The [obstruction for the two columns](negative-euler-obstruction.md)
shows why this proof stops at $m_0$. Here the normalizing matrix has
constant term with rows $(1,0)$ and $(1,-q)$ and
$-T_k(0)^{-1}T'_k(0)=\alpha k^2 I+O(k)$.
