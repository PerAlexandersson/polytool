# Incoming and outgoing residues at the exterior zeros

Use the [monic polynomials and residue weights](negative-euler-bezout.md)
$p_n(z)=z^n\Gamma_n(-1/z^2)$. Fix any real $m\ge2$ and $n\ge256$,
and put $J=\lfloor\sqrt n/8\rfloor$. Write $-s_1,\ldots,-s_J$ for
the zeros of $P_n$ nearest zero, in increasing order of modulus.
These are simple and negative, as proved below. Put
$$
 t_j=(1-s_j)^2/s_j,\qquad r_j=\sqrt{t_j},\qquad
 c_j=\frac{p_{n-1}(r_j)}{p_n'(r_j)},\qquad
 w_j=-\frac{2p_{n+1}(r_j)}{m(4+t_j)p_n'(r_j)}.
$$

**Theorem.** On these $J$ squared zeros both sets of residues admit
[positive rational interpolation](negative-euler-backward.md).
In fact there are common poles $-u_i<0$ and positive numbers
$a_i,b_i,\omega$ such that
$$
 c_j=\sum_{i=1}^J a_i\frac{t_j}{t_j+u_i},\qquad
 w_j=\omega+\sum_{i=1}^J b_i\frac{t_j}{t_j+u_i},\qquad
 \omega+\sum_i b_i=1.
$$
Thus both sets are strictly increasing in $t_j$ and have alternating
divided differences of every positive order, starting with positive
first differences. No assumption on the remaining zeros is needed.

Write $h_k=1+mk$ and put
$$
 \delta_j=\frac{m}{h_{j-1}h_j},\qquad
 B=\frac{(m-1)(n+1/m)}m,\qquad D_j=t_j(1-w_j).
$$
The main estimates are
$$
 |2c_j-\delta_j|\le 10^{-5}\delta_j/j,\qquad
 |D_j-1/m-B\delta_j|\le10^{-5}B\delta_j/j.               \tag{1}
$$
In particular the drops $D_j-D_{j+1}$ and $2B(c_j-c_{j+1})$
are close even when $j$ grows with $n$.

## Separating the roots

Write $a_{n,k}=[x^k]P_n$, $S_{n,k}=a_{n,k}/a_{n,k-1}$,
$Q_{n,k}=S_{n,k}/S_{n,k+1}$ and $M=\lfloor n/2\rfloor$.
The [coefficient inequalities](negative-euler-finite.md#propagation-of-the-inequalities)
give $Q_{M,k}>1$ and $S_{l+1,k}/S_{l,k}>h_k/h_{k-1}\ge e^{1/k}$.
Starting at $S_{2k-1,k}=1$ we get
$$
 \log S_{M,J+1}\ge\frac{M-2J-1}{J+1}\ge 2.5\sqrt n
 >\log(512(M+1)).
$$
Thus the total increase of $\log(a_{l,k}/h_k^l)$ from row $M$
onwards is at most $1/512$ for $0\le k\le J+1$, by the same
coefficient inequalities. For $1\le j\le J$ this gives
$$
 \log Q_{n,j}\ge \frac n2\log\frac{h_j^2}{h_{j-1}h_{j+1}}-\frac1{256}.
$$
For $j\ge2$ the logarithm on the right is at least $(j+1/2)^{-2}$.
For $j=1$ the ratio is at least both $9/5$ and $m/2$.
Since $n\ge64j^2$ and $n\ge256$,
$$
 Q_{n,j}\ge10^8,\qquad Q_{n,1}\ge10^8 m^4.                \tag{2}
$$

There is exactly one root $-s_j$ with
$1/2<s_j S_{n,j}<2$. Indeed on the circles of these two radii
the terms of degrees $j-1$ and $j$ dominate, respectively.
The ratio of the smaller of the two to the larger is $1/2$.
On either side of the two terms the successive magnitudes decrease
by factors at most $\eta=2\cdot10^{-8}$ by (2) and log-concavity.
Rouché's theorem and conjugation prove the assertion, including
the ordering and simplicity. In particular
$$
 s_j\le 2\exp(2-8\sqrt n),\qquad
 t_j/t_{j+1}\ge R,\qquad t_1/t_2\ge R m^4,\qquad R=10^7, \tag{3}
$$
where the first inequality uses $S_{n,j}\ge\exp((n-2j+1)/j)$.

## The common first difference

Fix $j$ and abbreviate $s=s_j$. Normalize by the term of degree
$j-1$, putting
$$
 X=a_{n,j-1}s^{j-1},\qquad U_k=a_{n,k}s^k/X,\qquad
 \sigma_k=(-1)^{k-j+1},\qquad
 L=\frac{(-1)^{j-1}sP'_n(-s)}X.
$$
Thus
$$
 \sum_{k=0}^n \sigma_k U_k=0,\quad
 L=\sum_{k=0}^n(j-k)\sigma_k U_k,\quad
 U_{j-1}=1,\quad U_j\le2 .
$$
For $\ell\ge1$ we have $U_{j-1-\ell}\le\eta^\ell$ and
$U_{j+\ell}\le2\eta^\ell$, taking missing terms as zero.
Consequently $|L-1|<10\eta$. For $j\ge2$ the bound on $U_0$ improves
to $U_0\le m^{-4}\eta^{j-1}$ by the stronger first ratio in (2).

Let $v_k=a_{n-1,k}/a_{n,k}$, with $v_n=0$. The change
$z=(1-s)/\sqrt{s}$ and the original recurrence give
$$
 2c_j=\frac{1+s}{L}\sum_k\sigma_k v_k U_k,\qquad
 D_j=\frac{(1-s)^2}{(1+s)L}\sum_k\sigma_k(1+k)(n-k)v_k U_k.  \tag{4}
$$
Indeed $p_n(z)=s^{-n/2}P_n(-s)$ and at the root
$w_j=1-[(1+\theta)(n-\theta)P_{n-1}](-s)/((1+s)P_n'(-s))$
with $\theta=x\partial_x$.

We may replace $v_k$ by $1/h_k$ in either sum with absolute
error at most $32n^3\exp(2-8\sqrt n)/m$. To see this, the column
bounds give
$$
 0\le (h_k^{-1}-v_k)U_k\le
 \frac{h_{n-k}s}{h_k h_{k-1}} U_{k-1}
 \qquad(1\le k\le n).
$$
Indeed, drop the lag and use $a_{n-1,k-1}\le a_{n,k-1}/h_{k-1}$.
For $k\ge2$ the factor before $s U_{k-1}$ is at most $2n/m$.
For $k=1$ it is at most $2n$, but if $j\ge2$ we have
$U_0\le m^{-4}\eta^{j-1}$. If $j=1$ instead, use
$s_1\le 2/h_1^{n-1}\le 2\exp(2-8\sqrt n)/m$.
The $k=0$ term is exact and $\sum U_k<4$.

The two replacements are linked by the identity
$$
 \frac{(1+k)(n-k)}{h_k}= n-B-\frac{k}{m}+\frac B{h_k}.
$$
In either sum the constant term disappears and the affine part is
known from $L$. For the remaining term subtract the line through
the entries at $j-1,j$,
$$
 \frac1{h_k}-\frac1{h_j}-(j-k)\delta_j
 =\delta_j\frac m{h_k}(k-j)(k-j+1).
$$
When $k=j-1-\ell$ or $j+\ell$ with $\ell\ge1$ and $k\ge1$,
we have $m/h_k\le(\ell+2)/j$. For $k=0$ the extra factor $m^{-4}$
in $U_0$ suffices for the same estimate after weighting.
Consequently
$$
 \left|\sum_k\frac{\sigma_k U_k}{h_k}-\delta_j L\right|
 \le\frac{3\delta_j}j\sum_{\ell\ge1}\ell(\ell+1)(\ell+2)\eta^\ell
 <10^{-6}\delta_j/j .
$$
Now (4) gives (1). Indeed $B\ge n/2$,
$\delta_j\ge1/(4mj^2)$, $B\delta_j\ge8/m$, and by (3)
$32n^3\exp(2-8\sqrt n)/m\le10^{-8}\delta_j/j$.

## Positive interpolation on separated nodes

We construct an interpolant $\sum_i A_i t/(t+u_i)$ separately for
the data $z_j=2c_j$ and for $z_j=D_j/B$. Put $t_{J+1}=z_{J+1}=0$
and $y_j=z_j-z_{j+1}$. For $j<J$ let
$$
 g_j=\delta_j-\delta_{j+1}=\frac{2m^2}{h_{j-1}h_jh_{j+1}}.
$$
Since $\delta_j/g_j=h_{j+1}/(2m)\le1.25j$, (1) gives
$$
 0.99g_j\le y_j\le1.01g_j\quad(j<J),\qquad
 0.99\delta_J\le y_J\le1.13\delta_J .
$$
Here $1/(mB)\le\delta_J/8$ was used at the last node.

Choose
$$
 u_i=\sqrt{t_i t_{i+1}}\quad(i<J),\qquad
 u_J=t_J/(R J^2),\qquad
 K_{ji}=\frac{t_j}{t_j+u_i}-\frac{t_{j+1}}{t_{j+1}+u_i}.
$$
We solve $KA=y$. Each diagonal entry lies in $[1-2/\sqrt R,1]$
and the other entries are positive. For $i<j$ we have
$$
 K_{ji}\le t_j/u_i\le R^{1/2+i-j},\qquad
 y_i/y_j\le 2\cdot4^{j-i},
$$
where for $i=1$ the first upper bound in powers of $R$ gains a factor
$m^{-2}$ and the second must be multiplied by $m$. Indeed
$g_i/g_{i+1}=h_{i+2}/h_{i-1}$, at most $4$ for $i>1$ and at most
$4m$ for $i=1$, and $g_J:=\delta_J-\delta_{J+1}<\delta_J$.
For $j<i<J$ use
$$
 K_{ji}\le u_i/t_{j+1}\le R^{1/2+j-i},\qquad y_i/y_j\le2 .
$$
Finally $K_{jJ}\le J^{-2}R^{j-J}$ and $y_J/y_j\le2J$ for $j<J$.
Summing the geometric series gives
$$
 \max_j\sum_i |K_{ji}-\mathbf 1_{i=j}|\,y_i/y_j <0.005.
$$
In the norm $\|x\|=\max_i |x_i|/y_i$ the inverse series thus gives
$\|A-y\|<0.01$. In particular $0<A_i<2y_i$.
Summing the equations $KA=y$ from row $j$ to the end yields
the required interpolation of $z_j$.

For $2c_j$ this gives the first assertion by halving the coefficients.
For $D_j/B$ set $b_i=B A_i/u_i$.
Then $w_j=1-\sum_i b_i+\sum_i b_i t_j/(t_j+u_i)$.
We have $\sum_i b_i\le2 D_1/u_J<1$ since $D_1<2n$ by (1)
and $u_J>4n$ by (3). This proves the theorem.
