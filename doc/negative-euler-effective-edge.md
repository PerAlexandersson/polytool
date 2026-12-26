# An explicit range of exterior zeros for the negative Eulerian lag

**Theorem.** For every real $m\ge2$ and $n\ge900$ put
$J=\lfloor2\sqrt n/3\rfloor$. The $J$ zeros nearest zero of
the [negative lag Eulerian polynomial](negative-euler-lag.md) $P_n$
are simple and negative. Their moduli, in increasing order, satisfy
$$
 0<\xi_{n+1,1}<\xi_{n,1}<\xi_{n+1,2}<\cdots
 <\xi_{n+1,J}<\xi_{n,J}
 <\exp\left(1.4-\frac{n}{J+1/m}\right).
$$
Reciprocity gives the corresponding conclusion at the other end.

For $m=2,3,4,5$ and $n\ge1000$ the same conclusion holds with
$J=\lfloor4\sqrt n/5\rfloor$. The first bound needs no finite check.
The second uses just 127 coefficient comparisons per parameter.
The [phase test](negative-euler-samples.md) describes the remaining
signs needed for real-rootedness.

## A bound for the whole parameter ray

Use the [single-row notation](negative-euler-finite.md)
$a_{n,j}=[x^j]P_n$, $h_j=1+mj$, $b_j=h_j/h_{j-1}$,
$S_{n,j}=a_{n,j}/a_{n,j-1}$ and $Q_{n,j}=S_{n,j}/S_{n,j+1}$.
Set $M=\lfloor n/3\rfloor$. The [lattice inequalities](negative-euler-edge.md#ratios-on-the-coefficient-lattice)
give $Q_{M,j}>1$ and $S_{r+1,k}/S_{r,k}>b_k$.
Since $\log b_k\ge\log((k+1/2)/(k-1/2))\ge1/k$,
starting at $S_{2J+1,J+1}=1$ gives
$$
 \log S_{M,J+1}>\frac{M-2J-1}{J+1}
 \ge\frac{n}{2\sqrt n+3}-2>\log(512(M+1)).
$$
Indeed $y^2/(2y+3)-2>\log(512(y^2/3+1))$ at $y=30$,
and for $y\ge30$ the left derivative exceeds $0.49$ while the right
derivative is less than $2/y$.

Consequently $S_{n,J+1}>512(n+1)$, as $S_{r,J+1}/(r+1)$ increases
for $r\ge M$. For every $1\le k\le J+1$ the
[total increase](negative-euler-finite.md#propagation-of-the-inequalities)
of $\log(a_{r,k}/h_k^r)$ from row $M$ onwards is at most
$(M+2/m)/S_{M,k}<1/512$. Column zero is constant. Thus
for $1\le j\le J$,
$$
 \log Q_{n,j}>(n-M)\log\frac{h_j^2}{h_{j-1}h_{j+1}}-\frac1{256}
 \ge\frac{2n/3}{(2\sqrt n/3+1/2)^2}-\frac1{256}
 >1.42>\log(4.1).
$$
Here $-\log(1-(j+1/m)^{-2})\ge(j+1/2)^{-2}$, and the last
bound follows by putting $\sqrt n=30$.

## A larger range for the four catalog parameters

Now use $J=\lfloor4\sqrt n/5\rfloor$ with $n\ge1000$.
Instead of starting in one row for all columns, put
$$
 B_j=\frac{h_j^2}{h_{j-1}h_{j+1}},\qquad
 M=M(j)=\begin{cases}
 16(j+1)&1\le j\le127,\\
 \lfloor(j+1)^2/8\rfloor& j\ge128.
 \end{cases}
$$
For $1\le j\le J$ we have $M\le n$. By symmetry
$S_{2j+1,j+1}=1$. The [lattice inequalities](negative-euler-edge.md#ratios-on-the-coefficient-lattice)
give $Q_{M,j}>1$ and $S_{r+1,k}/S_{r,k}>b_k$, with
$\log b_k\ge\log((k+1/2)/(k-1/2))\ge1/k$. Hence
$$
 S_{M,j+1}\ge\exp\left(\frac{M-2j-1}{j+1}\right)>512(M+1).
$$
Indeed, for $j\le127$ use $e^{14}>512\cdot2049$. For $u=j+1\ge128$
in the second case use $e^{u/8-2}>512(u^2/8+1)$, which holds at
128 and persists by logarithmic differentiation.

Since $S_{r,k}/(r+1)$ increases in $r$, we get
$S_{n,J+1}>512(n+1)$. For any $k\le j+1$ the
[total increase bound](negative-euler-finite.md#propagation-of-the-inequalities)
for $\log(a_{r,k}/h_k^r)$ from row $M$ onwards is at most
$(M+2/m)/S_{M,k}<1/512$ for $k\ge1$, and zero for $k=0$. Thus
$$
 \log Q_{n,j}\ge\log Q_{M,j}+(n-M)\log B_j-1/256,
 \qquad \log B_j\ge\frac{1}{(j+1/2)^2}.
$$

For $j\ge128$ these bounds alone suffice. Using $n\ge25j^2/16$ gives
$$
 \log Q_{n,j}>
 \frac{25}{16}\left(\frac{128}{128.5}\right)^2
 -\frac18\left(\frac{129}{128.5}\right)^2-\frac1{256}>1.42.
$$
For $1\le j\le127$ we use $Q_{M,j}\ge B_j^{M-1}$.
The [integer checker](../scripts/check-negative-euler-effective-edge.py)
generates the first 129 entries through row 2048 and tests exactly
$$
 a_{M,j}^2(h_j^2-m^2)^{M-1}\ge a_{M,j-1}a_{M,j+1}h_j^{2M-2}
$$
at $M=16(j+1)$ for each of the four parameters. Run
`python3 scripts/check-negative-euler-effective-edge.py`.
This gives
$$
 \log Q_{n,j}\ge
 \frac{n-1}{(4\sqrt n/5+1/2)^2}-\frac1{256}>1.42
$$
by $n\ge1000$. In both ranges $Q_{n,j}>4.1$.

## Separation and interlacing

Take $\rho_{n,j}=(S_{n,j}S_{n,j+1})^{-1/2}$ and $\rho_{n,0}=0$.
On $|x|=\rho_{n,j}$ the
[trigonometric estimate](negative-euler-finite.md#the-separating-circles)
gives, with $v=Q_{n,j}^{-1/2}<1/\sqrt{4.1}$,
$$
 \Re\frac{P_n(x)}{a_{n,j}x^j}\ge1-2v>0,\qquad
 \frac{P_n(\rho_{n,j})}{|P_n(x)|}
 \le\frac{1+v}{(1-v)(1-2v)}<250.
$$
Thus the circles enclose exactly $j$ zeros, giving one simple
negative zero per successive annulus. For
$D=P_{n+1}-P_n-mxP_n'$ we have $0\le D\le h_n xP_n$ coefficientwise.
On each circle $|D/P_n|\le250 h_n\rho_{n,j}<250m/512$.
The [annular residue calculation](negative-euler-finite.md#the-direction-of-interlacing)
therefore gives
$$
 \left|\frac{P_{n+1}(\zeta)}{\zeta P_n'(\zeta)}-m\right|
 <500m/512<m\qquad(\zeta=-\xi_{n,j}).
$$
The indexing argument there also applies. Indeed for $2\le k\le J+1$
we have $S_{n+1,k}/S_{n,k}\le b_k e^{1/512}\le 2e^{1/512}$,
whereas consecutive positive radii in row $n$ grow by a factor
greater than $4.1$. This proves strict interlacing.

## Locating the last separating point

On the negative axis we may shrink the last radius by a factor
$\lambda=0.86$. The two tails of $P_n(x)/(a_{n,J}x^J)$ at
$x=-\lambda\rho_{n,J}$ are decreasing alternating sums by
log-concavity, with first magnitudes $v/\lambda$ and $v\lambda$.
Since $\lambda+1/\lambda<\sqrt{4.1}$, the normalized value is
positive. As $\lambda\rho_{n,J}>\rho_{n,J-1}$ we obtain
$\xi_{n,J}<\lambda\rho_{n,J}$.

To bound this radius use $X(i,k)=a_{i+k,k}/(h_k a_{i+k-1,k})$
from the [lattice calculation](negative-euler-edge.md#ratios-on-the-coefficient-lattice).
For either choice of $J$ and $k=J,J+1$ we have $k\ge20$. Starting with $S_{2k-1,k}=1$,
monotonicity of $X$ in its second index gives the telescoping bound
$$
 S_{n,k}=b_k^{n-2k+1}
 \prod_{i=k}^{n-k}\frac{X(i,k)}{X(i+1,k-1)}
 \ge b_k^{n-2k+1}\frac{X(k,k)}{X(n-k+1,k)}.
$$
Dropping the lag term gives
$X(n-k+1,k)\le1+h_{n-k+1}/(h_k S_{n,k})\le1+1/(512k)$.
At the other endpoint symmetry gives
$$
 X(k,k)=2-\frac{mk^2}{h_k h_{k-1}X(k,k-1)}<2 .
$$
Equation (1) of the lattice calculation, $X(k,k-2)\ge1$ and
$X(k-1,k-1)<2$ give
$$
 X(k,k-1)\ge1+\frac{b_k}{2b_{k-1}}
 \left(1-\frac{k-1}{2k-3}\right)>1.23,
$$
since $b_k/b_{k-1}>0.99$. Therefore $X(k,k)\ge
2-k/((2k-1)\cdot1.23)$ and $S_{n,k}>1.58\,b_k^{n-2k+1}$.
Finally $\tfrac12\log(b_Jb_{J+1})\ge1/(J+1/m)$ and
$b_J>b_{J+1}$, so
$$
 \log\frac{1}{\lambda\rho_{n,J}}>
 \frac{n-2J}{J+1/m}+\log(1.58/0.86)>
 \frac{n}{J+1/m}-1.4 .
$$
This proves the stated location bound.
