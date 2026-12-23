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

**Theorem.** For all $k,t\ge0$, the polynomial $g_{k,t}(3+u)$ has
nonnegative integer coefficients and positive constant term.
Thus the rows of A157154, A157155 and A157156 are strictly gamma
positive. In particular their coefficients increase strictly up to
the middle, with equality between the two middle entries in odd degree.
This leaves the question of real-rootedness open.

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

All inequalities below are coefficientwise in $u=m-3$ and $z$.
Use the linear factors and exponents
$$
 W_j=1-\frac{j+1}{2}z,\qquad d_j=2+\frac{12j}{5}.
$$
We will prove nonnegativity simultaneously for
$$
 H_j=W_j^{d_j}F_j,\qquad
 K_j=W_j^{d_j}\left(F_j-\frac{2}{W_j}F'_{j-1}\right).
$$
All powers are formal binomial series at $z=0$. The initial pair is
$$
 H_0=K_0=\frac{(1-z/2)^2}{1-z}=1+\frac{z^2}{4(1-z)}.
$$

Fix $k\ge1$ and abbreviate
$$
 W=W_{k-1},\quad V=W_k,\quad h=1+mk,\quad
 a=\frac{k}{2}d_{k-1}=\frac{6k^2-k}{5},\quad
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
At $u=0$, write $h_0=1+3k$. We have
$$
 h_0-d_k b+(d_{k-1}-1)c=k/10>0.
$$
By convexity of $r\mapsto r^\ell$ on the nonnegative axis,
the tangent at $b$ bounds the expression at $u=0$ from below by
$$
 \ell b^{\ell-1}\frac{k}{10}
 +(\ell-1)(d_k-d_{k-1})b^\ell>0
 \qquad(\ell\ge1).
$$
Exponentiating gives (2). In particular $D=(WD)/W$ is nonnegative
and every coefficient of $D$ at $u=0$ is positive.

Now put $H=H_{k-1}$, $K=K_{k-1}$, and
$C=(1-hz)/(VW)$. In terms of the two series, (1) becomes
$$
\begin{aligned}
 H_k &= mD\left[
    \frac32 W H'
    +\left(\frac32 a-k^2+\frac k4\right)H
    +\frac12 W K'
    +\left(\frac a2-\frac k4\right)K
    \right],\\
 K_k &= H_k-2DC(WH'+aH). \tag{3}
\end{aligned}
$$
To check the first equality, differentiate
$2F'_{k-2}=W(F_{k-1}-W^{-d_{k-1}}K)$ and use
$W^{d_{k-1}}F'_{k-1}=H'+aH/W$. The second follows from
the definition of $K_k$.

By (2), the term $2D(1-C)(WH'+aH)$ is nonnegative by induction.
Consequently both $H_k$ and $K_k$ are bounded below by
$$
 D\left[
   (3m/2-2)WH'
   +\left((3m/2-2)a-mk^2+mk/4\right)H
   +\frac m2 WK'+m(a/2-k/4)K
 \right].
$$
Every summand is nonnegative. In particular the coefficient multiplying
$H$ inside the brackets equals
$$
 \frac k4+u\left(\frac45 k^2-\frac{k}{20}\right)>0,
$$
where positivity means a positive constant term and nonnegative
remaining coefficients. Since $H$ has positive constant term,
$H_k$ has strictly positive coefficients in $z$ at $u=0$.
This completes the induction. Multiplication by $W_k^{-d_k}$
recovers $F_k$, preserving these inequalities.
Integrality of $g_{k,t}(3+u)$ follows directly from (1).
