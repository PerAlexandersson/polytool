# Real-rootedness for partitions with blocks of size at most five

Let $p_{n,m}(x)=\sum_\pi x^{|\pi|}$, summed over partitions of
$[n]$ into blocks of size at most $m$. In particular $p_{0,m}=1$.
For fixed $m$ write $p_n=p_{n,m}$. Choosing the block containing
$n$ gives
$$
 p_n=x\sum_{j=0}^{\min(m,n)-1}\binom{n-1}{j}p_{n-1-j}.
 \tag{1}
$$
This polynomial is monic of degree $n$ and has a zero of multiplicity
$\lceil n/m\rceil$ at the origin. Both facts also follow by taking
the largest and smallest possible numbers of blocks.

**Theorem.** For $m=5$ the polynomial $p_{n,5}$ is real-rooted if and
only if $0\le n\le717$. The number of nonreal zeros grows at least
linearly with $n$. At $n=718$ there is exactly one conjugate pair of
nonreal zeros, 572 simple negative zeros and a zero of multiplicity
144 at the origin.
For $m=6$ all rows through $n=720$ have only real zeros.

The row at $n=718$ is a counterexample to Conjecture 6.4 of
[Moll, Ramírez and Villamizar (2017)](https://arxiv.org/pdf/1707.08138#page=14),
which asserts that the restricted Bell polynomials have only real
nonpositive zeros whenever $m\notin\{3,4\}$.

These are [A151509](https://oeis.org/A151509) and
[A151511](https://oeis.org/A151511), respectively. The catalog
recurrence index is $n+1$, so the counterexample has index 719.

## A short counterexample certificate

If $p$ has only real zeros $r_i$, repeated with their multiplicities,
then away from them
$$
 (p')^2-pp''=p^2\sum_i\frac1{(x-r_i)^2}\ge0.
$$
This inequality also holds at the zeros. For $p=p_{718,5}$ at
$x=-1855$, integer arithmetic gives
$$
 637pp''<1000(p')^2<638pp''.
$$
In particular $pp''>0$ and the inequality fails. The following
standalone calculation differentiates (1) twice at the chosen point.

```python
from math import comb

x = -1855
rows = [(1, 0, 0)]
for n in range(1, 719):
    a, b, c = (sum(comb(n-1, j) * rows[n-1-j][i]
                   for j in range(min(n, 5))) for i in range(3))
    rows.append((x*a, a+x*b, 2*b+x*c))

p, d, e = rows[-1]
assert 637*p*e < 1000*d*d < 638*p*e
```

## Verifying minimality and counting the remaining zeros

The [integer checker](../scripts/check-restricted-stirling.cpp)
evaluates (1) at negative dyadic rationals $-u/2^e$.
For each point it computes $z_n=2^{en}p_n(-u/2^e)$ by
$$
 z_0=1,\qquad
 z_n=-u\sum_{j=0}^{\min(m,n)-1}\binom{n-1}{j}2^{ej} z_{n-1-j}.
$$
The positive numbers $u/2^e$ are taken in increasing order.

| $m$ | Sample magnitudes |
| --- | --- |
| 5 | $k^5/2^{50}$ for $1\le k\le4506$, then $j/4$ for $6600\le j\le9000$ |
| 6 | $k^6/2^{64}$ for $1\le k\le5980$ |

Discard zero values and count sign changes for each row. Every change
gives a distinct negative root. The following counts are verified
separately for every $n$ in each indicated range.

| $m$ | $n$ | Number of changes |
| --- | --- | --- |
| 5 | $1\le n\le717$ | $n-\lceil n/5\rceil$ |
| 5 | $718$ | $572$ |
| 6 | $1\le n\le720$ | $n-\lceil n/6\rceil$ |

The negative roots and the prescribed zeros at the origin exhaust
the degree except in the middle row, where the preceding certificate
forces the two remaining roots to be nonreal. No all-order conclusion
for $m=6$ follows from the count.

To reproduce the counts, run from the project root with a C++17
compiler, a 64-bit `unsigned long` and the GMP C++ development library.

```sh
c++ -std=c++17 -O3 scripts/check-restricted-stirling.cpp -lgmpxx -lgmp -o /tmp/check-stirling
/tmp/check-stirling
```

## A certificate for every order starting at 718

Fix $m=5$ and write $-\lambda_{n,i}$ for the $n$ roots of $p_n$,
counted with multiplicity. We construct a polynomial $Q$ of degree 30
with integer coefficients such that
$$
 H(n)=n^{60}\sum_{i=1}^n Q(\lambda_{n,i}/n)^2 <0
 \qquad(n\ge718).
$$
All summands would be nonnegative for a real-rooted row.

**Degree bound.** For any fixed block bound $m$, the power sum
$s_{n,k}=\sum_i\lambda_{n,i}^k$ is a polynomial in $n$ of degree at most
$k+1$. For $k=0$ it equals $n$. To see polynomiality for $k>0$, write
$a_j(n)=[x^{n-j}]p_n=e_j(\lambda_{n,1},\ldots,\lambda_{n,n})$.
A partition with $n-j$ blocks has at most $2j$ elements in nonsingleton
blocks, since $b\le 2(b-1)$ for $b\ge2$. Choosing those elements gives
$$
 a_j(n)=\sum_{\ell=0}^{2j}\binom n\ell D_{\ell,j},
$$
where $D_{\ell,j}$ counts partitions of $[\ell]$ into $\ell-j$ blocks
of sizes between 2 and $m$. Newton's identities express each power sum as a polynomial in the $a_j(n)$.
The bound $|\lambda_{n,i}|<5n$ proved [below](#a-positive-proportion-of-nonreal-zeros)
gives $|s_{n,k}|\le 5^k n^{k+1}$, proving the degree bound.

**Finding a witness.** Set $N=718$ and $d=30$. At a real-rooted row
the Hankel matrix $[s_{N,i+j}]_{0\le i,j\le d}$ is positive semidefinite.
To find a negative direction, choose $u_d\ne0$ and solve
$$
 \sum_{j=0}^d u_j s_{N,i+j}=0,\qquad 0\le i<d.
$$
For the bilinear form $\langle f,g\rangle=\sum_i
f(\lambda_{N,i})g(\lambda_{N,i})$, this makes $\sum_j u_j t^j$
orthogonal to $1,t,\ldots,t^{d-1}$. The [integer checker](../scripts/check-stirling-tail.py) uses
fraction-free elimination and sets $Q(t)=\sum_j u_j N^j t^j$.
Once $Q$ is given, verification uses only its coefficients.

**Verifying the whole tail.** Write $Q(t)^2=\sum_{k=0}^{60} b_k t^k$.
Then
$$
 H(n)=\sum_{k=0}^{60} b_k n^{60-k}s_{n,k}
$$
has degree at most 61. The checker uses (1) and Newton's identities
to compute the power sums for rows $0,\ldots,61$. Since $s_{n,k}$
has degree at most $k+1$ in $n$, these values determine each moment
polynomial exactly. The checker evaluates their Newton interpolation
formulas at $n=718,\ldots,780$, as explained
[below](#reconstructing-moments-from-low-index-rows).
For the forward difference
$\Delta H(n)=H(n+1)-H(n)$, the exact calculation gives
$$
 \Delta^j H(718)<0\quad (0\le j\le61).
$$
It also checks the vanishing difference of order 62 as a consistency
check. Run the calculation from the project root with Python 3.

```sh
python3 scripts/check-stirling-tail.py
```

By Newton interpolation,
$$
 H(718+r)=\sum_{j=0}^{61}\binom rj\Delta^j H(718)<0
 \qquad(r\in\mathbb Z_{\ge0}).
$$
In fact the leading coefficient is negative. With
$M=\sum_j |[t^j]Q|5^j$, each nonreal root contributes at worst
$-M^2$ to the real part of the unscaled sum. Thus the number of
nonreal roots is at least $-H(n)/(n^{60}M^2)$, which grows linearly.

## A finite test for polynomials of binomial type

The degree bound has a version that uses only a formal power series.
Let $A(z)=\sum_{j\ge1} w_j z^j/j!$ with real coefficients and $w_1=1$.
Define the monic polynomials $P_n(x)=n![z^n]\exp(xA(z))$, and let
$-\lambda_{n,i}$ be their roots. Fix an integer $d\ge0$ and a real
polynomial $Q$ of degree at most $d$.

**Proposition.** The function
$$
 H_Q(n)=n^{2d}\sum_{i=1}^n Q(\lambda_{n,i}/n)^2\qquad(n\ge1)
$$
is a polynomial in $n$ of degree at most $2d+1$. It depends only on
$w_1,\ldots,w_{2d+1}$. If $H_Q(N)<0$ and
$\Delta^j H_Q(N)\le0$ for $1\le j\le2d+1$, every row $P_n$ with
$n\ge N$ has a nonreal pair.

**Proof.** Put $g_n(y)=y^nP_n(1/y)$ and $R_n(y)=g_n(y)/g_{n-1}(y)$.
Differentiating $\exp(xA(z))$ in $z$ gives
$$
 R_n(y)=1+\sum_{j=1}^{n-1}
 \binom{n-1}{j}w_{j+1}\frac{y^j}{R_{n-1}(y)\cdots R_{n-j}(y)}.
$$
For each $k\ge0$, the coefficient $[y^k]R_n$ is a polynomial in $n$
of degree at most $k$, using only $w_1,\ldots,w_{k+1}$. Indeed the
constant term is one. At degree $k>0$ the term with index $j\le k$
uses degree $k-j$ in a product of reciprocals. By induction every
product contributing to that coefficient has degree at most $k-j$
in $n$. The binomial coefficient adds at most $j$ and vanishes
for $1\le n\le j$, so the polynomial formula holds also for the
initial rows.

For $k\ge1$ it follows that
$$
 s_{n,k}=-k[y^k]\log g_n(-y)
        =-k\sum_{r=1}^n[y^k]\log R_r(-y)
$$
has degree at most $k+1$ by summing a polynomial of degree at most
$k$. The same bound holds for $s_{n,0}=n$. Expanding $Q^2$ proves
the assertions about $H_Q$. The difference conditions imply
$H_Q(n)<0$ by Newton interpolation as above.

In particular, the same certificate at $N=718$ works for every
$$
 A(z)=z+z^2/2!+z^3/3!+z^4/4!+z^5/5!+O(z^{62}).
$$
Allowing any collection of additional block sizes from 62 onwards
cannot restore real-rootedness at any order $n\ge718$.

### Reconstructing moments from low-index rows

Set $s_{0,k}=0$, the power sum of the empty collection of roots.
The degree bound in the proposition gives the exact identity
$$
 s_{n,k}=\sum_{\ell=0}^{k+1}\binom n\ell
 \left.\Delta^\ell s_{r,k}\right|_{r=0},\qquad k\ge0.
$$
Thus rows $P_0,\ldots,P_{2d+1}$ determine all the power sums needed
for a degree-$d$ witness at every index. Their values at a proposed
starting index $N$ give the Hankel matrix used to find $Q$. Evaluation
at $N,\ldots,N+2d+2$ then gives all the forward differences of $H_Q$
and the vanishing difference beyond its degree bound.

For $d=30$ the checker therefore generates rows only through 61,
independently of the starting index 718. The interpolation is valid
because the polynomial degree bound was proved for the entire
binomial-type family. All coefficients and evaluations use integers
when the block weights are integers.

## Identifying the differential recurrences in the catalog

Set $B_m(t)=\sum_{j=1}^m t^j/j!$ and $F=\sum_{n\ge0}p_n(x)t^n/n!$.
Equation (1) gives $F_t=x B_m' F$ and hence $F=\exp(xB_m)$.
For the following triples, direct multiplication gives $D B_m'=C+E B_m$.

| $m$ | $D$ | $C$ | $E$ |
| --- | --- | --- | --- |
| 5 | $1-t/2+t^2/2$ | $1+11t/2+t^2/2$ | $-5+5t/2$ |
| 6 | $1+2t-t^2/2+t^3/6$ | $1-8t+t^2/2$ | $11-4t+t^2$ |

Since $F_x=B_m F$, we obtain
$$
 D F_t=x(C F+E F_x).
$$
Taking the coefficient of $t^{n-1}/(n-1)!$ gives the respective
catalog operators at index $n+1$. In detail, if $D_j,C_j,E_j$ denote
ordinary coefficients of $t^j$, then
$$
 p_n=-\sum_{j\ge1}D_j(n-1)^{\underline j}p_{n-j}
 +x\sum_{j\ge0}(n-1)^{\underline j}
   (C_j p_{n-1-j}+E_j p'_{n-1-j}),
$$
where $u^{\underline j}$ denotes a falling factorial and terms with
$j>n-1$ are omitted. The seeds $1,x,x+x^2$ agree in both cases.

## A positive proportion of nonreal zeros

**Proposition.** Let $E(t)=\sum_{j=0}^{m-1}t^j/j!$ and $k\ge1$.
If $[t^k]E(-t)^{-k}<0$, then the number of nonreal zeros of $p_{n,m}$,
counted with multiplicity, grows at least linearly with $n$.
This applies to $m=5$ with $k=190$.

For a general block bound $m$, put
$$
 g_n(y)=y^n p_n(1/y)=\prod_{i=1}^n(1+\lambda_{n,i}y),
 \qquad R_n=g_n/g_{n-1}.
$$
By (1),
$$
 R_n(y)=\sum_{j=0}^{\min(m,n)-1}
   \frac{\binom{n-1}{j}y^j}{R_{n-1}(y)\cdots R_{n-j}(y)}.
 \tag{2}
$$
The series $R_n(z/n)$ converge coefficientwise to the unique series
$r(z)$ with constant coefficient one satisfying $r=E(z/r)$.
Indeed, for each positive degree the terms with $j\ge1$ require only
lower degrees of finitely many earlier ratios. Replacing $z/(n-i)$ by
$z/n$ for fixed $i$ leaves their limits unchanged, and
$\binom{n-1}{j}/n^j\to1/j!$.

Write $s_{n,k}=\sum_i\lambda_{n,i}^k$.
Since $-\log g_n(-y)=-\sum_{j=1}^n\log R_j(-y)$,
$$
 \lim_{n\to\infty}\frac{s_{n,k}}{n^{k+1}}
 =\frac{k}{k+1}[z^k]\big(-\log r(-z)\big)
 =\frac{1}{k+1}[t^k]E(-t)^{-k}.
 \tag{3}
$$
The first equality uses $\sum_{j=1}^n j^k\sim n^{k+1}/(k+1)$.
For the second, put $u=z/r(-z)$ and $\phi(t)=1/E(-t)$.
Then $u=z\phi(u)$ and $-\log r(-z)=\log\phi(u)$.
Lagrange inversion gives
$$
 [z^k]\log\phi(u)=\frac1k[t^{k-1}]\phi'(t)\phi(t)^{k-1}
 =\frac1k[t^k]\phi(t)^k.
$$

All roots satisfy $|\lambda_{n,i}|<5n$. In fact, for
$|y|\le1/(5n)$, induction in (2) gives
$|R_j(y)-1|\le\exp(2/5)-1<1/2$ for every $1\le j\le n$.
The denominator factors have absolute value at least $1/2$ at each
step, so $g_n$ does not vanish on this disk.
All real roots of $p_n$ are nonpositive because the coefficients are
nonnegative. If $b_n$ roots are nonreal, then $s_{n,k}\ge-b_n(5n)^k$.
It follows that
$$
 \liminf_{n\to\infty}\frac{b_n}{n}
 \ge -\frac{[t^k]E(-t)^{-k}}{(k+1)5^k}.
$$

For $m=5$ the following integer calculation verifies the sign.
Here $A(t)=E(-6t)$ and $B(t)=A(t)^{-k}$. Comparing coefficients in
$AB'=-kA'B$ generates $B$ without any power series approximations.

```python
k = 190
a = [1, -6, 18, -36, 54]
b = [1]
for i in range(1, k+1):
    v = sum(((1-k)*j-i)*a[j]*b[i-j] for j in range(1, min(4,i)+1))
    q, r = divmod(v, i)
    assert r == 0
    b.append(q)
assert b[k] < 0
```

This is a second proof of eventual failure. The [forward differences](#a-certificate-for-every-order-starting-at-718) give the exact threshold.

### Why a negative coefficient must occur

The sign obstruction can also be seen without computing the 190th
coefficient. If every limit in (3) were nonnegative, the series
$-\log r(-z)$ would have nonnegative coefficients. So would
$u(z)=z\exp(-\log r(-z))$. This series is the inverse at zero of
$G(t)=tE(-t)$. For $m=5$ we have
$$
 24G'(1+v)=(1-2v)^2+v^2(14+4v+5v^2)>0
$$
for all real $v$. Thus the real inverse continues analytically
along the whole positive real axis. On the other hand, $u$ cannot
be entire, since $G(u(z))=z$ would give $u(z)=O(|z|^{1/5})$ at
infinity and force $u$ to be constant by Cauchy's estimates.
Pringsheim's theorem says that a power series with nonnegative
coefficients and finite positive radius of convergence must be
singular at the positive radius. This is a contradiction.

For $m=6$, [the limiting moments](restricted-stirling-six.md)
satisfy all the Hankel positivity tests. The same obstruction
therefore cannot detect a nonreal pair for this block bound.
