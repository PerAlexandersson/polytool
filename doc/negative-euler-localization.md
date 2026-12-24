# The first Bézout coordinates in growing degrees

Let $G=\Gamma_n$, $d=\lfloor n/2\rfloor$, $g_d=[t^d]G$,
$Z=X/\det B$ in the [Bézout test](negative-euler-bezout.md).
Write $a_k=[x^k]P_n$, $h_k=1+mk$ and
$$
 \delta_i=\frac{m}{h_{i-1}h_i},\qquad
 b_i=\frac{\delta_i-\delta_{i+1}}2
    =\frac{m^2}{h_{i-1}h_i h_{i+1}},\qquad
 J=\lfloor\sqrt n/8\rfloor,\quad K=\lfloor J/2\rfloor .
$$

**Theorem.** For each fixed $m=2$ or real $m\ge3$, for all sufficiently
large $n$ and $1\le k\le K$,
$$
 0.98 b_k \ \le\ \frac{a_k Z_{k-1}}{g_d}\ \le\ 1.02 b_k .       \tag{1}
$$
In particular the first $K$ entries of $X$ are positive. Moreover
both Hankel matrices formed from $Z_0,\ldots,Z_{K-1}$ as in the
[three-row criterion](negative-euler-triples.md) are positive definite.

This proves both proposed signs $X_0>0$, $X_1>0$ eventually at
each of these fixed parameters. The argument uses the known eventual
interlacing theorem. It does not supply the uniform sign proof on a
whole parameter ray needed to exclude an earlier collision.

## Localizing a signed sum

For sufficiently large $n$ we have strict interlacing by the
[eventual theorem](negative-euler-eventual.md). Write $-s_i$ for
the zeros of $P_n$ with $0<s_1<\cdots<s_d<1$. Put
$t_i=-s_i/(1-s_i)^2$, so the $t_i$ are the roots of $G$.
Use $c_i$ for the incoming residues in the
[exterior calculation](negative-euler-residues.md).
All are positive, and each is at most one since the residues of
$p_{n-1}/p_n$ at the signed roots sum to one by monicity.

For $1\le k<d$, Lagrange interpolation gives
$\sum_i t_i^{k-1}/G'(t_i)=0$. Hence the formula for $Z$ gives
$$
 \frac{a_k Z_{k-1}}{g_d}
 =\sum_{i=1}^d (c_i-c_{k+1})L_{ik},\qquad
 L_{ik}=\frac{a_k t_i^{k-1}}{G'(t_i)}.                         \tag{2}
$$
The subtraction kills the term at $k+1$. The term at $k$ is positive.
All other terms are small in absolute value. We give bounds for the
two ranges separately.

## The first J roots

At root $i\le J$ use $U_l=a_l s_i^l/(a_{i-1}s_i^{i-1})$ and
$L=(-1)^{i-1}P_n'(-s_i)/(a_{i-1}s_i^{i-2})$ from the
[common first difference calculation](negative-euler-residues.md#the-common-first-difference).
Differentiating $P_n(x)=(1+x)^nG(x/(1+x)^2)$ gives
$$
 L_{ik}=(-1)^{k-i}(1-s_i)^{n-2k-1}(1+s_i)U_k/L .
$$
Here $|L-1|<10\eta$, $U_{i-1}=1$, $U_i\le2$, $\eta=2\cdot10^{-8}$.
Also $|U_i-1|\le3\eta/(1-\eta)$ by the root equation and the two
geometric tails. Since $ns_i\to0$ uniformly by the exterior bound,
for all sufficiently large $n$ we have
$$
 |L_{kk}-1|<10^{-5},\quad
 |L_{ik}|\le4\eta^{k-i}\ (i<k),\quad
 |L_{ik}|\le2\eta^{i-k-1}\ (k+1<i\le J).                      \tag{3}
$$
When $1=i<k$, the first step into the upper tail gains a further
factor $m^{-4}$ by the stronger first ratio in that bound.

Again by the exterior estimates,
$0.99 b_i\le c_i-c_{i+1}\le1.01 b_i$ for $i<J$.
For $i\ge2$ we have $b_i/b_{i+1}=h_{i+2}/h_{i-1}\le4$.
For $i=1$ the corresponding bound is $4m$, absorbed by the extra
factor in (3). Thus after division by $b_k$ the sum of absolute
errors from $i<k$ and $k+1<i\le J$ is at most
$$
 5\sum_{l\ge1}(l+1)(4\eta)^l+3\sum_{l\ge1}l\eta^l<10^{-5}.
$$

## Bounding the remaining terms by values between zeros

Take the separating points $r_j$ in the variable $s$ from the
[eventual count](negative-euler-eventual.md#joining-the-counts),
starting with $r_J$. In detail, use
$$
 r_j=\exp(2C_m-n/(j+1/m)),\qquad
 J\le j\le L_0=\lfloor\sqrt{n\log n}/5\rfloor .
$$
For $L_0<j\le d$ use $r_j=e^{-2x}$ at phase $\theta_n(x)=j\pi$.
Then $r_{i-1}<s_i<r_i$ for $i>J$. Uniformly for $k\le K$ and
$J\le j\le d$ we claim
$$
 |P_n(-r_j)|/(a_k r_j^k)\ge e^{0.1n}.                          \tag{4}
$$
For the first set of points use (11) and (4) of the
[exterior count](negative-euler-edge.md#counting-the-zeros).
The logarithm of the left side is at least
$$
 n(\log u-1+1/u)-O_m(\log n),\qquad
 u=(j+1/m)/(k+1/m)\ge 2-o(1).
$$
For the phase points, $x=O_m(\sqrt{n/\log n})$. The
[uniform estimate](negative-euler-uniform.md) gives
$|P_n(-r_j)|\ge n! n^{-C} (C(1+x))^{-n}$ with $C$ depending on $m$.
Indeed $|\beta|=O_m(1+x)$, the amplitude is bounded below away from
zero by continuity and its expansion at infinity, and the cosine at
the chosen phases has modulus one. In contrast
$a_k r_j^k\le a_k\le(C'\sqrt n)^n$ by the same coefficient estimate.
Stirling's bound now gives (4).

For $i>J$ the function
$$
 \log\left|\frac{P_n(-s)}{(s_i-s)a_k s^{k-1}}\right|
$$
is concave in $\log s$ on $[r_{i-1},r_i]$ after canceling the zero.
Indeed every remaining factor contributes a term
$\log|s-b|$ with second derivative $-bs/(s-b)^2$ in that variable.
By (4), at both endpoints the quantity inside the logarithm has
absolute value at least $e^{0.1n}r_J$, since $|s_i-s|\le1$.
This holds also at $s_i$. Thus
$|L_{ik}|\le2e^{-0.1n}/r_J$ by the differentiated change of variable.
Since $r_J=\exp(-O_m(\sqrt n))$ and $b_k\gg_m n^{-3/2}$, the remaining
sum in (2) is $o(b_k)$ uniformly. This proves (1).

## Hankel positivity

The ratios of $b_k$ are increasing. By (1) and the
[coefficient separation](negative-euler-residues.md#separating-the-roots),
$$
 Z_{j-1}Z_{j+1}/Z_j^2\ge(0.98/1.02)^2\,10^8>10^7
 \qquad(1\le j<K-1).
$$
Normalize a Hankel matrix $(Z_{i+j+e})$ by dividing each row and
the corresponding column by the square root of the diagonal entry.
The entry at distance $l>0$ from the diagonal is then at most
$10^{-7l^2/2}$, by summing the logarithmic second differences.
The off-diagonal row sum is less than one, proving positive
definiteness by strict diagonal dominance.
