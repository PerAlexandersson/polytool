# Signed residues for two coupled recurrences

Let $P_0=B_0=1$, let $d,s>0$, $c\ge0$, and let $h,\lambda$ be real.
Consider
$$
\begin{aligned}
 P_j &= R_j P_{j-1}-h B_{j-1}, \\
 B_j &= \lambda B_{j-1}+(1-\lambda)P_{j-1}, \\
 R_j &= 1+h+(d+c(j-1))x+x(s-cx)\partial_x .
\end{aligned}
$$
Both polynomials take the value one at zero. Induction gives
$\deg B_j<j$ for $j>0$, while $P_j$ has degree $j$ and leading
coefficient $d^j$. The contribution of $B_{j-1}$ at the roots of
$P_{j-1}$ can have either sign.

**Proposition.** Suppose some $u>0$ satisfies
$$
 h^2u<s(s+h),\qquad
 D(u)=4h^2u^2-\bigl(4s(s+h)-\lambda^2(2s-h)\bigr)u+\lambda^2s\le0 .
$$
Every $P_j$ has simple negative zeros, and $P_{j-1}$ strictly
interlaces $P_j$.

In particular, **$h>0$ and $2s\ge\lambda^2$ suffice**, even when
the update for $B_j$ has a negative coefficient. Indeed, put
$b=4s(s+h)-\lambda^2(2s-h)$. Then
$$
 b-4h|\lambda|\sqrt s
 =2s(2s-\lambda^2)+h(2\sqrt s-|\lambda|)^2>0,
$$
and $b<8s(s+h)$ since $\lambda^2\le2s$. Thus the vertex
$u=b/(8h^2)$ satisfies both conditions.

For A157012 all five parameters equal one, so $B_j=1$.
The choice $u=7/8$ gives $D(u)=-33/16$. The first polynomials are
$1$, $1+x$ and $1+5x+x^2$. The full triangle starts with one
additional constant row. In the full indexing $n=j+1$, comparison
of coefficients gives Riordan's recurrence
$T(n,k)=(k+2)T(n-1,k)+(n-k)T(n-1,k-1)$ for $k\ge1$.
The subtraction of one keeps $T(n,0)=1$.

## The invariant

Write $u=t(1+t)$ with $t>0$. Then $s-ht$ and $s+h(1+t)$
are positive since their product is $s(s+h)-h^2u>0$ and at least
one is positive. For $P=P_{j-1}$ of positive degree with simple
zeros $-a_i<0$, write $B=B_{j-1}$ and
$$
 \frac{B(x)}{P(x)}=\sum_i\frac{a_i p_i}{x+a_i},
 \qquad p_i=\frac{B(-a_i)}{a_i P'(-a_i)},\qquad \sum_i p_i=1 .
$$
We prove by induction that $\sum_i |p_i|\le1+2t$. Equivalently,
the absolute sum of the negative terms is at most $t$. The first
polynomial $P_1=1+dx$ has $B_1=1$ and a single weight $p_1=1$.

For $Q=P_j$, the recurrence and the logarithmic derivative of $P$
give
$$
 F(x)=\frac{Q(x)}{P(x)}
   =1+dx+\sum_i H_i\frac{x}{x+a_i},
 \qquad H_i=s+ca_i+h p_i .
$$
Each $H_i$ is at least $\min(s-ht,s+h(1+t))>0$. Hence $F$ increases strictly
between consecutive poles, and at every pole its left and right
limits are respectively $+\infty$ and $-\infty$. Since $d>0$
and $F(0)=1$, there is also a zero to the left of the first pole
and one between the last pole and zero. These zeros $-b_k$
are simple and give the required strict interlacing.

## The next residues

Write
$$
 \frac1{F(x)}=\sum_k\frac{b_k w_k}{x+b_k},
 \qquad w_k=\frac1{b_k F'(-b_k)}>0,\qquad \sum_k w_k=1 .
$$
Using $B_j=\lambda B+(1-\lambda)P$, we obtain
$$
 q_k=\frac{B_j(-b_k)}{b_k Q'(-b_k)}
    =\frac{w_k B_j(-b_k)}{P(-b_k)}
    =w_k\left(1+\lambda\sum_i p_i\frac{b_k}{a_i-b_k}\right).
$$
Under the weights $w_k$, the functions $v_i(k)=b_k/(a_i-b_k)$
are orthogonal to the constant function and to one another, with
$$
 \sum_k w_k v_i(k)=0,\qquad
 \sum_k w_k v_i(k)v_l(k)=\frac{\delta_{il}}{H_i}.
$$
Indeed, the first identity is the vanishing of $1/F$ at $-a_i$.
For $i\ne l$ the product $v_i v_l$ is a linear combination of
$v_i,v_l$ by partial fractions. For the squared norm, differentiate
$1/F$ at $-a_i$. Its derivative is $-1/(a_i H_i)$, so
$\sum_k w_k b_k/(a_i-b_k)^2=1/(a_i H_i)$. Multiplying by $a_i$
and subtracting the first identity gives the result.

Cauchy–Schwarz and orthogonality now give
$$
 \left(\sum_k |q_k|\right)^2
 \le\sum_k \frac{q_k^2}{w_k}
 = 1+\lambda^2\sum_i\frac{p_i^2}{H_i}
 \le 1+\lambda^2\left(\frac{(1+t)^2}{s+h(1+t)}+\frac{t^2}{s-ht}\right).
$$
For the last inequality, the positive weights sum to at most
$1+t$ and the negative weights have absolute sum at most $t$.
Use $H_i\ge s+h p_i$ and the monotonicity of $z/(s+hz)$ and
$z/(s-hz)$ on the respective ranges. Subtracting $(1+2t)^2$
from the right-hand side gives $D(u)/(s(s+h)-h^2u)\le0$.
This proves the invariant and completes the induction.

The argument also allows $d,c,s,h,\lambda$ to depend on $j$ if the
hypotheses hold at each step with the same $u$. In particular, $d_j>0$
and $c_j\ge0$ may vary freely. The implemented test takes constant
parameters.

## Exact recognition

Eliminating $B$ gives
$$
 P_j=(R_j+\lambda)P_{j-1}
       -\bigl(\lambda R_{j-1}+h(1-\lambda)\bigr)P_{j-2}.
$$
With seeds $1,1+dx$ this determines the same $P_j$ uniquely.

The checker allows a shift of the first index and a nonzero row
factor $Lr^j$. The constant terms of the first two seeds determine
$L,r$, and the linear coefficient of the second seed then determines
$d$. After normalization, the two derivative terms give $s,c$ and
$\lambda$, and the lag-one constant gives $h$. If adaptive search supplies only
constant seeds, the rule computes the next row exactly. The denominator
check still starts at the index of that computed row. The checker compares
every coefficient of both lag operators in $\mathbb Q[n,x]$ after
clearing the scalar denominator. It proves the denominator nonzero
throughout the recurrence range and checks every prescribed row
against the two coupled recurrences. Earlier rows preceding $P_0$ must
be nonzero constants. Strict interlacing starts with $P_0,P_1$.

For $h\ne0$ the checker tries the vertex of $D$. This suffices because
$D$ is nonnegative at both endpoints $0$ and $s(s+h)/h^2$.
For $h=0$ the inequality is linear. All tests are rational, even when
$t$ is irrational. Failure of this sufficient bound leaves the question open.

The [worked example](cli-recurrence.md#recovering-a-second-polynomial)
recovers a nonconstant auxiliary polynomial with a negative coefficient
in its update.

## Several auxiliary polynomials

The same calculation gives a sufficient condition independent of the
number of auxiliary polynomials. Let $B_j$ now be a column with $m$
polynomial entries and write $\mathbf1$ for the column of ones. Take
$P_0=1$, $B_0=\mathbf1$, $w\ge0$, $h=w^\top\mathbf1$, and a real
$m\times m$ matrix $A$. With $R_j$ as above set
$$
 P_j=R_jP_{j-1}-w^\top B_{j-1},\qquad
 B_j=A B_{j-1}+(\mathbf1-A\mathbf1)P_{j-1}.
$$
Let $L=\max_r\sum_\ell |A_{r\ell}|$.

**Corollary.** All $P_j$ have simple negative roots and consecutive
rows strictly interlace if, for some $t>0$ and $u=t(1+t)$,
$$
 s>ht,\qquad L^2(1+2u)\le4u(s-ht).
$$

Indeed, write $p_{\ell i}$ for the normalized residues of the
$\ell$th component divided by $P$. They sum to one in each row.
Assume their absolute sum in each row is at most $1+2t$, as holds
for $B_1=\mathbf1$. Then
$$
 H_i=s+ca_i+\sum_\ell w_\ell p_{\ell i}\ge s-ht>0.
$$
This gives strict interlacing as before. Each row of $p$ has squared
Euclidean norm at most $(1+t)^2+t^2=1+2u$, by separating the positive
and negative parts. By the triangle inequality each row of $Ap$ has
norm at most $L\sqrt{1+2u}$. In the orthogonality identity for the
$r$th new row, replace $\lambda p_i$ by $(Ap)_{ri}$. Thus
$$
 \left(\sum_k |q_{rk}|\right)^2
 \le 1+\sum_i\frac{(Ap)_{ri}^2}{H_i}
 \le 1+\frac{L^2(1+2u)}{s-ht}
 \le (1+2t)^2 .
$$
This closes the induction.

For example, let $A$ have ones on the subdiagonal and zeros elsewhere.
Then $(B_{j-1})_\ell=P_{j-1-\ell}$, with $P_i=1$ for $i\le0$.
Taking $s=t=1$ proves strict interlacing after subtracting **any**
nonnegative combination of these older rows with total weight
$h\le3/8$, provided the constant coefficient in $R_j$ is $1+h$.
The bound is uniform in the delays. For one auxiliary polynomial the
Rust checker uses the sharper scalar bound above. For several it
[recovers a matrix and allows signed weights](auxiliary-systems.md).
