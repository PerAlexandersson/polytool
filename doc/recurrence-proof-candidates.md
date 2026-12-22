# Odd binomial sections and Hermite squares

The Rust route `hypergeometric_row` covers the first example. The
second is a candidate for a future proof rule. In both
examples $n$ denotes the output index of the stored rule, which starts
its initial rows at `recurrence_first_index = 1`. The OEIS row indices
differ between the two examples.

## [A108759](https://oeis.org/A108759). Odd binomial sections and Euler operators

Write $N=n+1$ for the OEIS row index. Its coefficient formula is
$$
C(N,k)=\frac{\binom{3k}{k}\binom{N+k}{3k}}{2k+1}
=\frac{(N+k)!}{k!(2k+1)!(N-2k)!}
=\frac{1}{N+1}\binom{N+1}{2k+1}\binom{N+k}{k}
$$
for $0\le k\le\lfloor N/2\rfloor$, and zero elsewhere.
Let $P_N=\sum_k C(N,k)x^k$, $\theta=x\,d/dx$ and
$B_N=\sum_k\binom{N+1}{2k+1}x^k$. Then
$$
P_N=\frac{1}{(N+1)!}\prod_{j=1}^N(\theta+j) B_N.
$$

In fact, for **any** sequence $a_j>0$, the rows
$F_N=\prod_{j=1}^N(\theta+a_j) B_N$ have simple negative roots and
consecutive rows have strictly alternating zeros whenever the later row
is nonconstant, allowing equal degrees.

To see this, $B_N(-t^2)$ is the imaginary part of $(1+it)^{N+1}$
divided by $t$. Its roots in $x$ are
$-\tan^2(j\pi/(N+1))$ for $1\le j\le\lfloor N/2\rfloor$.
The angles show that $B_{N-1}$ strictly interlaces $B_N$, with the
rightmost root belonging to $B_N$. Coefficient comparison gives
$$
(\theta+a_N)B_N=(N/2+a_N)B_N-\tfrac{N+1}{2}B_{N-1}.
$$
Thus the signs at the roots of $B_{N-1}$, at zero and at negative
infinity are unchanged from those of $B_N$, proving the same interlacing
for $B_{N-1}$ and $(\theta+a_N)B_N$.

Each common factor $T=\theta+a$, $a>0$, preserves this strict
interlacing. Indeed, for an interlacing pair $g,f$ with positive leading
coefficients and the rightmost root in $f$, the residues of $g/f$ are
positive. Hence $(g/f)'<0$ off the poles. The function
$Tf/f=a+\sum_{f(r)=0}x/(x-r)$ has positive derivative, with one simple
zero between successive roots of $f$ and one between its largest root
and zero. At each such zero $s$,
$$
\frac{Tg(s)}{(Tf)'(s)}
=\frac{s(g/f)'(s)}{(Tf/f)'(s)}>0.
$$
This gives the same order of the roots after applying $T$. Applying
the first $N-1$ factors to both polynomials proves the claim.

### Recognition by coefficient ratios

The Rust matcher allows nonnegative integer affine functions $N,A$ of
the rule index. The adjacent coefficient ratio of
$\binom{A+k}{k}\binom{N+1}{2k+1}$ is

$$
\frac{(k-N/2-1)(k-N/2-1/2)(k+A)}{k^2(k+1/2)}.
$$

The all-index row relation and the nonzero constant coefficient
determine every coefficient because the denominator is nonzero at all
positive integers. The first numerator zero occurs at
$\lfloor N/2\rfloor+1$. A fixed positive multiplier in the ratio
rescales $x$. Applying the factors $\theta+j$ for $1\le j\le A$
to $B_N$ and dividing by $A!$ gives these coefficients. The argument
above proves simplicity for every such $A$ (including $A=0$). The
checker records weak interlacing when $A=N$ and $N$ increases by one.
In this convention equal degrees are allowed. The catalog example
uses $N=A=n+1$.

### Verification against the stored recurrence

The prefix rows $P_0,P_1$ both equal $1$. The two initial rows of the
rule are $P_2=1+x$ and $P_3=1+4x$. For $N\ge4$ multiply the stored
recurrence by $2(n+1)(n+2)$ and take the coefficient of $x^k$.
The right side is
$$
\begin{aligned}
&(-2n^2+8n+4+6k(3n+1))C(N-1,k)\\
&+3(3n+1)(N+1-2k)C(N-1,k-1)
+2n(2n-1)C(N-2,k).
\end{aligned}
$$
Dividing by $C(N,k)$ on its support gives
$$
\begin{aligned}
&(-2n^2+8n+4+6k(3n+1))\frac{N-2k}{N+k}\\
&+\frac{6(3n+1)k^2(2k+1)+2n(2n-1)(N-2k)(N-2k-1)}
{(N+k)(N+k-1)}
=2N(N+1),
\end{aligned}
$$
by substituting $n=N-1$. The possible extra coefficient at
$k=(N+1)/2$ for odd $N$ vanishes because of $N+1-2k$. This proves
the identity for every index, including degree plateaus.

## [A111595](https://oeis.org/A111595). Squares of Hermite polynomials

Here $m=n-1$ is the OEIS row index. The stored recurrence is the case
$\lambda=1$ of
$$
P_0=1,\quad P_1=x,\qquad
P_m=xP_{m-1}-2\lambda xP'_{m-1}+\lambda^2(m-1)^2P_{m-2}
\qquad(m\ge2).
$$
For $\lambda>0$, use the monic Hermite recurrence
$$
h_0=1,\quad h_1=z,\qquad h_m=zh_{m-1}-\lambda(m-1)h_{m-2}.
$$
Differentiation and induction give $h'_m=mh_{m-1}$. Parity makes
$h_m(z)^2$ a polynomial in $z^2$. Expanding the square of the recurrence
and using $zP'_{m-1}(z^2)=h_{m-1}(z)h'_{m-1}(z)$ proves by induction that
$P_m(z^2)=h_m(z)^2$. Equivalently, if $H_m$ denotes the physicists'
Hermite polynomial, then $h_m(z)=(\lambda/2)^{m/2}
H_m(z/\sqrt{2\lambda})$. Thus $P_m(x)=2^{-m}H_m(\sqrt{x/2})^2$ at
$\lambda=1$, exactly the catalog definition.

The three-term recurrence has positive subdiagonal parameters
$\lambda(m-1)$. Induction by signs at successive zeros gives simple
real zeros of $h_m$. By parity every nonzero pair $\pm r$ yields a
double root $r^2$ of $P_m$, and odd $m$ additionally gives a simple
zero at the origin. A proof route should certify nonnegative roots,
without requiring simplicity or negative roots.
