# Signed sums of binomial products

**Proposition.** For $0\le d\le1$ the degree-$N$ polynomial
$$
P_N(x)=\sum_{j=0}^N(-d)^{N-j}\sum_{k=0}^N
\binom jk\binom j{N-k}x^k
$$
has $N$ simple negative zeros. The case $d=1$ gives
[A176331](https://oeis.org/A176331).

## Reduction to the interval

Writing the inner sum as $[u^N](1+(1+x)u+xu^2)^j$ gives
$$
P_N(x)=\sum_k\binom{N-k}k S_{N,k}x^k(1+x)^{N-2k},
\qquad S_{N,k}=\sum_{i=0}^k(-d)^i\binom{N-i}{k-i}
=[v^k]\frac{(1+v)^{N+1}}{1+(1+d)v}.
$$
Put
$$
f_N(y)=\sum_k\binom{N-k}k S_{N,k}
\left(-\frac{1-y^2}4\right)^k y^{N-2k}.
$$
Then $f_N(\pm1)=(\pm1)^N$, and for $s>0$,
$$
P_N(-s^2)=(1+s^2)^N f_N\left(\frac{1-s^2}{1+s^2}\right).
$$
It suffices to find $N$ distinct zeros of $f_N$ in $(-1,1)$.

For the generating function, let $Q_N$ denote the same sum as $f_N$,
with $y$ and $-(1-y^2)/4$ replaced by arbitrary $A,B$. Put $t=Az$,
$q=Bz^2$ and $\Delta=\sqrt{(1-t)^2-4q}$ with constant coefficient one.
The [constant term calculation for the gamma expansion](gamma-identity.md#recovering-and-verifying-the-identity)
gives
$$
\begin{aligned}
\sum_N Q_N z^N
&=[v^0]\frac{1+v}{1+(1+d)v}
     \frac{1}{1-t(1+v)-q(1+v)^2/v}\\
&=\frac{T}{(1+d)T-d}\frac1\Delta
=\frac{2+d-dt+d\Delta}{2(1+d-dt+d^2q)\Delta},
\qquad T=\frac{2}{1+t+\Delta}.
\end{aligned}
$$
Indeed, the small root of $v-tv(1+v)-q(1+v)^2$ is $T-1$.
For sufficiently small $z$ take a circle of radius less than
$1/(1+d)$ enclosing that root to exclude the additional pole.
The formula also holds when $t+q=0$ by the power series identity.

## Signs at the Legendre extrema

For $f_N$ the radical becomes $\sqrt{1-2yz+z^2}$. Its reciprocal
generates the Legendre polynomials $p_j(y)$ normalized by $p_j(1)=1$.
Consequently
$$
f_N=\sum_{j=0}^N c_j p_{N-j}+b_N,\qquad
\sum_{j\ge0} c_j z^j=\frac{2+d-dyz}{H},\quad
\sum_{j\ge0} b_j z^j=\frac dH,
\qquad
H=2(1+d-dyz-d^2(1-y^2)z^2/4).
$$

Take $0\le y\le1$. The two coefficient sequences are nonnegative.
We have $c_0\ge3/4$, $c_1=yd/(2(1+d)^2)\le1/8$ and
$b_0\le1/4$. For $j\ge2$ either sequence satisfies
$$
a_j=u a_{j-1}+v a_{j-2},\qquad
u=\frac{dy}{1+d}\le\frac y2,\quad
v=\frac{d^2(1-y^2)}{4(1+d)}\le\frac{1-y^2}8.
$$
Since $b_1=u b_0$ and $2u+4v\le y+(1-y^2)/2\le1$,
we have $b_j\le2^{-j}/4$. For the other sequence,
$$
c_2=\frac{d^2y^2}{2(1+d)^3}+
     \frac{d^2(2+d)(1-y^2)}{8(1+d)^2}\le\frac3{32}.
$$
Both scalar coefficients are increasing in $d$ on $[0,1]$.
Induction from $c_1,c_2$ yields $c_j\le 3\cdot 2^{-j}/8$ for $j\ge1$.

Suppose $N\ge2$ and $y\in[0,1)$ is a zero of $p_N'$. Then
$p_{N-1}=y p_N$ by the Legendre derivative identity. To bound the
earlier values set
$$
E_k=p_k^2-2y p_k p_{k-1}+p_{k-1}^2
=(p_k-y p_{k-1})^2+(1-y^2)p_{k-1}^2.
$$
The three-term recurrence gives
$p_{k-2}-yp_{k-1}=-k(p_k-yp_{k-1})/(k-1)$ for $k\ge2$.
Hence $E_{k-1}\le(k/(k-1))^2 E_k$. Since
$E_N=(1-y^2)p_N^2$ and $E_1=1-y^2$, it follows that
$$
|p_{N-j}|\le\frac N{N-j}|p_N|\le(j+1)|p_N|\quad(0\le j<N),
\qquad 1\le N|p_N|.
$$
Here we used $E_k\ge(1-y^2)p_k^2$ as well.

The term $c_1p_{N-1}=c_1yp_N$ reinforces the leading term.
The remaining terms, divided in absolute value by $|p_N|$, total at most
$$
\frac38\sum_{j=2}^{N-1}(j+1)2^{-j}
+\frac58 N2^{-N}
=\frac34-\frac{N+12}{8}\,2^{-N}<\frac34.
$$
Thus $f_N$ has the sign of $p_N$ at every nonnegative interior
extremum. The same holds at negative extrema by parity, and the values
agree at both endpoints. These $N+1$ signs alternate because $p_N$
has $N$ simple roots in $(-1,1)$. This proves the proposition.
For $N=0,1$ the normalized polynomials are $1,y$ directly.

## Exact recognition

The proof checker sets $A=1+x$, $B=x$ in the generating function.
It recovers a positive argument scale from two consecutive leading
coefficients and a common nonzero row multiplier from the constant term.
After normalization, the linear coefficient in any degree $N\ge2$ is
$N^2-d(N-1)$, determining $d$. It checks the signed sum on every seed,
applies the differential recurrence to the algebraic series, and
requires zero radical part and a polynomial residual supported before
the first computed degree. It checks the left-hand factor for every
subsequent integer index. This branch takes $0<d\le1$. At $d=0$ the
rows are the ordinary binomial squares. The same size and starting-degree
limits apply as for the [positive shifts](gamma-identity.md).
The conclusion concerns the individual rows and gives no consecutive
interlacing assertion.
