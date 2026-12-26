# A curvature estimate for the Eulerian coefficients

For the [Eulerian recurrence with a negative lag](negative-euler-lag.md)
and all real $m\ge 2$ let $a_{n,j}=[x^j]P_n(x)$, $h_j=1+mj$,
$S_{n,j}=a_{n,j}/a_{n,j-1}$, $Q_{n,j}=S_{n,j}/S_{n,j+1}$ and
$B_j=h_j^2/(h_{j-1}h_{j+1})$.

**Theorem.** Uniformly for $m\ge2$ and $2j\le n$, as $j\to\infty$,
$$
 \log Q_{n,j}=n\log B_j+O(\log j/j).
$$
For each $0<c<1/\pi$, all sufficiently large $n$ and all $m\ge2$, the
first $\lfloor c\sqrt{n\log n}\rfloor$ zeros at each end are real,
negative and simple, and strictly interlace those of the next row.

The proof estimates second differences by changing two letters in
a word. It avoids estimating the coefficients themselves.
For explicit starting degrees see the [finite estimate](negative-euler-effective-edge.md).

## The words and the prefix

By the [word interpretation](negative-euler-lag.md#a-word-interpretation),
the weight $F$ of a word is the product over its letters of
$h_b$, where $b$ is the previous count of the opposite letter, times
a factor
$$
 g(X,Y)=1-\frac{mXY}{h_{X-1}h_Y}
$$
for each $yx$, where $X,Y$ are the counts of $x,y$ through the pair.
Different $yx$ pairs are disjoint, and the number of admissible choices
for each pair is $h_{X-1}h_Y-mXY$. Summation over words of length
$n$ containing $j$ letters $x$ gives $a_{n,j}$. This holds for real
$m$ by polynomial identity after cancelling the paired $h$ factors.
Each $g$ lies in $(0,1)$, and $g\ge1/3$ for $X\ge2$.

Choose a word with this weight, conditioned on its total of $j$
letters $x$. We claim that except with probability $O(e^{-c_0j})$
its prefix of length $L=\lfloor j/2\rfloor$ contains at least
$j/64$ of each letter, with an absolute $c_0>0$.

Reveal letters backwards. At remaining length $r>L$ suppose a designated
letter has remaining count $b\in[j/64,j/32]$, and put $a=r-b$.
For large $j$ both counts exceed 2. Conditional on the suffix the
prefix weights are modified by at most one boundary factor $g\in[1/3,1]$.
By dropping the last correction factor and using symmetry, the probability
of removing the designated letter at this step is at most
$$
 3\frac{h_a a_{r-1,b-1}}{a_{r,b}}
 \le \frac{3h_a}{h_b S_{r-1,b}}
 \le 3\frac ab e^{1-a/b}
 \le p_r:=3(32r/j)e^{2-32r/j}.
$$
The [lattice inequalities](negative-euler-edge.md#ratios-on-the-coefficient-lattice)
give $a_{r,b}\ge h_b a_{r-1,b}$ and
$S_{r-1,b}\ge(h_b/h_{b-1})^{r-2b}\ge e^{(r-2b)/b}$.
Both types begin with counts at least $j$. For either to have count
less than $j/64$ at length $L$ requires at least $d=\lfloor j/64\rfloor$
such removals. For prescribed $d$ times their joint probability is
at most the product of the $p_r$. The sum $\sum_{r>L}p_r<10^{-4}j$
for large $j$, by integral comparison. Summing over choices of times
gives the claimed bound by $(\sum p_r)^d/d!$.

## Changing a single letter

Fix a good prefix and let $k$ be the remaining number of $x$ letters.
Thus $j/2\le k\le j$. On the remaining sites write $F(S)$ for
the weight with $x$ precisely on $S$, keeping the prefix fixed, and
$F_i=\sum_{|S|=i}F(S)$. For $|S|=k-1$ and $t\notin S$ put
$R_t(S)=F(S\cup\{t\})/F(S)$ and $R=\sum_{t\notin S}R_t(S)$.

We use two bounds with absolute constants,
$$
 \max_t R_t(S)\le C R/j,\qquad
 R_t(S\cup\{s\})\ge R_t(S)e^{-Cn/j^2}
 \quad (s,t\notin S,\ |s-t|>1).                         \tag{1}
$$
All counts after the prefix are at least $j/64$. For a single change
at $t$, the ratio of the two letter weights at $t$ is $h_Y/h_X$
using counts just before $t$. Later $y$ letters give factors
$h_{X+1}/h_X$ and later $x$ letters give $h_{Y-1}/h_Y$.
Pairs touching $t$ cost a bounded factor. The product from all
other changed pair factors is bounded above and below by absolute
constants. In fact there are at most $j+1$ pairs, and the first
partial derivatives of
$$
 \log g=\log\left(1-\frac1m\frac{X}{X-1+1/m}\frac{Y}{Y+1/m}\right)
$$
are $O(1/j^2)$ here, as are the second derivatives.

Compare any $t$ with any free $y$ site $s\le 2j$ in this word.
There are at least $j/2$ such $s$. For $t\le 2j$ the ratio
$R_t/R_s$ is bounded, since after the later site ordinary letter
factors agree, and the intervening factors have logs $O(1/j)$.
For $t>2j$ the two site factors cost $O(t/j)$, intervening $x$
letters cost at most $e^{O(1)}$, and each intervening $y$
contributes at most $e^{-1/(j+1)}$ to $R_t/R_s$ since $X\le j-1$.
There are at least $t-3j-1$ such letters. Hence $R_t/R_s=O(1)$
in both cases. This proves the first bound of (1).

For the second bound take $s<t$ by symmetry of the mixed difference.
Each ordinary letter after $t$ contributes a second difference
of $\log h$ of size $O(1/j^2)$. At $t$ the factor $h_Y/h_X$ can
decrease by $e^{-O(1/j)}$, and before $t$ there is no contribution.
Pairs disjoint from the two sites have mixed log differences
$O(1/j^2)$. A pair touching one site cannot touch the other, so
even where it appears or disappears its mixed difference is bounded
by the first derivative estimate. This proves (1), since $n\ge2j$.

Double counting and Cauchy–Schwarz now give
$$
 \begin{aligned}
 k F_k &=\sum_{|S|=k-1}F(S)R,\\
 k(k+1) F_{k+1}
 &\ge e^{-Cn/j^2}\left(1-\frac{3C}{j}\right)
       \sum_{|S|=k-1} F(S)R^2\\
 &\ge e^{-Cn/j^2}\left(1-\frac{3C}{j}\right)\frac{k^2 F_k^2}{F_{k-1}}.
 \end{aligned}
$$
The omitted second choices are the first site and its two neighbors.
Thus $F_k\le e^{O(n/j^2)}\sqrt{F_{k-1}F_{k+1}}$.
Sum over good prefixes using Cauchy–Schwarz, and absorb the
exponentially small discarded fraction of the middle level.
We conclude
$$
 0<\log Q_{n,j}\le C_1 n/j^2\qquad(n\ge2j)
$$
by strict log-concavity.

## Passing to later rows

Put $M=\lceil10j\log j\rceil$. For $n\le M$ the curvature estimate
just proved gives the theorem since $\log B_j=O(1/j^2)$.
For $n\ge M$, use
$S_{M,j+1}\ge\exp((M-2j-1)/(j+1))\ge j^9$ for all large $j$.
The [single-row estimate](negative-euler-finite.md#propagation-of-the-inequalities)
bounds the growth of $\log(a_{r,i}/h_i^r)$ from row $M$ onwards
for each $i=j-1,j,j+1$ between zero and $(M+1)/j^9$.
Consequently
$$
 \log Q_{n,j}=\log Q_{M,j}+(n-M)\log B_j+O(j^{-7}),
$$
as required.

## Separating circles

Let $J=\lfloor c\sqrt{n\log n}\rfloor$ with $0<c<1/\pi$ and
$\rho_j=(S_{n,j} S_{n,j+1})^{-1/2}$, $\rho_0=0$.
Uniformly for $1\le j\le J+1$ we have
$\log Q_{n,j}\ge n/(3(j+1)^2)$ for large $n$. Indeed the preceding
transfer from $M=\lfloor n/2\rfloor$ gives this directly by
$Q_{M,j}>1$, $\log B_j\ge1/(j+1/2)^2$ and superpolynomial growth
of $S_{M,J+2}$.

For $1\le j\le \sqrt n/\log n$ the normalized trigonometric
polynomial $P_n(\rho_je^{i\theta})/(a_{n,j}\rho_j^j e^{ij\theta})$
is $1+o(1)$ by log-concavity, since its two adjacent coefficients
are $Q_{n,j}^{-1/2}$. For larger $j\le J$ put $d=n/(j+1/m)^2$.
For $|r|\le 2(\log n)^2$, the theorem and Taylor expansion give
$$
 \log Q_{n,j+r}
 =d+O(n^{-1/2}(\log n)^5).
$$
Summing twice and using the adjacent coefficients gives
$$
 \log\left(\frac{a_{n,j+\ell}}{a_{n,j}}\rho_j^\ell\right)
 =-d\ell^2/2+O(n^{-1/2}(\log n)^9)
 \quad (|\ell|\le (\log n)^2).
$$
The tails are smaller than every inverse power of $n$ by
log-concavity and the estimate at the cutoff, since
$d\gg1/\log n$. Thus the normalized polynomial equals
$$
 \sqrt{2\pi/d}\sum_{r\in\mathbb Z}
 e^{-(\theta-2\pi r)^2/(2d)}+O(n^{-1/2}(\log n)^{11})
$$
by Poisson summation. The main term is at least
$n^{-\pi^2c^2/2-o(1)}$ by keeping a nearest summand, so for
$c<1/\pi$ its real part dominates the error.

The winding number argument gives one simple negative zero per
annulus. Also $P_n(\rho_j)/|P_n(\rho_je^{i\theta})|\le n$
for large $n$, while $\rho_J\le1/S_{n,J+1}$ is superpolynomially
small. The [annular residue calculation](negative-euler-finite.md#the-direction-of-interlacing)
therefore gives $P_{n+1}(\zeta)/(\zeta P_n'(\zeta))=m(1+o(1))$
at all these zeros. For indexing, the bound for $\log Q_{n,j}$
gives $\log(\rho_{j+1}/\rho_j)\gg n/(j+2)^2$.
In changing from row $n$ to $n+1$ the log of radius $j+1$ falls
by at most $1/j+o(1/n)$ by the single-row estimate on columns
$j+1,j+2$. Thus radius $j+1$ in the next row exceeds radius $j$
in the present one. The same sign and parity argument as in the
residue calculation gives strict interlacing.
