# Localization of the backward and forward determinants

The same estimates control two different Bézout matrices. First
we treat the [backward test](negative-euler-bezout.md). Then we
reuse the bounds on the interpolation coefficients to obtain
[growing orders of the forward test](#the-forward-determinants-in-growing-orders).

Let $G=\Gamma_n$, $d=\lfloor n/2\rfloor$, $g_d=[t^d]G$,
$Z=X/\det B$ in the [Bézout test](negative-euler-bezout.md).
Write $a_k=[x^k]P_n$, $h_k=1+mk$ and
$$
 \delta_i=\frac{m}{h_{i-1}h_i},\qquad
 b_i=\frac{\delta_i-\delta_{i+1}}2
    =\frac{m^2}{h_{i-1}h_i h_{i+1}},\qquad
 J=\lfloor\sqrt n/8\rfloor,\quad K=\lfloor J/2\rfloor .
$$

**Theorem.** For each fixed real $m\ge2$, for all sufficiently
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

## The forward determinants in growing orders

Apply these estimates to the [forward test](negative-euler-differences.md)
at middle index $n+1$. Thus $G=\Gamma_n$, $P=\Gamma_{n+1}$,
$H=\Gamma_{n+2}$. Keep $d,J,K,a_k,t_i$ as above. Write
$F=(P-G)/t$, $J_f=(H-2P+G)/t$, $q_i=J_f(t_i)/F(t_i)$.
Let $B_j$ be the determinant using the single row $t^jJ_f$,
$\mathcal R=H_{n+1}(m)$ the positive
[adjacent determinant](negative-euler-homotopy.md#the-determinant)
and $S_j=B_j/\mathcal R$.

**Theorem.** For each fixed real $m\ge2$ and all sufficiently large $n$,
$$
 0.99m\le S_0\le1.01m,\qquad
 1.98m\le a_k S_k\le 2.02m \quad(1\le k\le K).                \tag{5}
$$
In particular all forward determinants $D_{l,e}$ with
$2l-2+e\le K$ are positive. These determinants reach column
$n-l$ with columns numbered from zero. The
[initial column bound](negative-euler-differences.md#arbitrarily-many-columns-in-large-degree)
reaches columns of order $\sqrt n$ and applies to arbitrary minors there.

**Proof.** By the [Bézout kernel identity](negative-euler-differences.md#a-linear-test-and-the-full-moment-test),
$S_j$ is the value on $t^j$ of a linear functional sending
$G(t)/(1-t/t_i)$ to $q_i$. For $0\le j<d$, expanding $t^j$ in
this basis by evaluation at $t_i$ gives
$$
 S_j=-\sum_{i=1}^d\frac{t_i^{j-1}q_i}{G'(t_i)}.                \tag{6}
$$
The extra basis element $G$, when present, has coefficient zero.
Thus $a_k S_k=\sum_i(q_{k+1}-q_i)L_{ik}$ for $1\le k\le K$
by the same cancellation as in (2). For $k=0$ we have
$S_0=-\sum_i q_i L_{i0}$, with $L_{i0}=1/(t_iG'(t_i))$.

We need a uniform estimate on **successive differences** of the
$q_i$. For $1\le i\le J$ we claim
$$
 \left|q_i-m(2i-1)\right|\le 10^{-5}m.                         \tag{7}
$$
At the root $-s_i$ use the [normalized terms](negative-euler-residues.md#the-common-first-difference)
$X,U_l,\sigma_l,L$ there with $j=i$. Thus
$\sum_l\sigma_l U_l=0$, $\sum_l(i-l)\sigma_l U_l=L$ and
$|L-1|<10\eta$. Up to the factor $(-1)^{i-1} X$, the values
$P_{n+h}(-s_i)$ for $h=1,2$ are
$$
 \sum_l\sigma_l h_l^h U_l+o_m(1),\qquad h_l=1+ml .
$$
Indeed $0\le a_{n+1,l}-h_l a_{n,l}\le(1+mn)a_{n,l-1}$ by the
[column bounds](negative-euler-columns.md#separation-of-the-coefficients).
Summing absolute errors once and then twice costs
$O_m(n^2s_i)\sum_l U_l=o_m(1)$ as $\sum_l U_l<4$ and
$s_i\le2\exp(2-8\sqrt n)$.

The first sum equals $-mL$. For the second, subtract the line
through $l=i-1,i$ from $h_l^2$. The sum equals
$$
 -m(h_{i-1}+h_i)L
   +m^2\sum_l(l-i)(l-i+1)\sigma_l U_l .
$$
The last sum has absolute value at most
$3\sum_{p\ge1}p(p+1)\eta^p<10^{-6}$. The errors above remain
$o_m(1)$ even after multiplication by $i$. Taking the ratio and
using
$$
 q_i+2=\frac{P_{n+2}(-s_i)}{(1-s_i)P_{n+1}(-s_i)}
$$
proves (7).

For $i>J$ the [quotient estimates](negative-euler-bracket.md#interlacing-of-the-second-difference-in-large-degree)
give $q_i=O_m(n)$ uniformly. Indeed (11) there covers the exterior
range. In the middle the sine quotient is bounded on compact
subintervals away from zero, is $O_m(x)$ at zero and tends to
two at infinity. This cancels the possible small factor $1-e^{-2x}$
at zero. Thus the bound following (4) makes the entire tail
$o_m(1)$ in the normalized sums, including for $k=0$ since
$a_1|t_i|\ge a_1s_1\ge1/2$.

For $1\le k\le K$ the term $i=k$ is within $10^{-4}m$ of $2m$,
and the term $i=k+1$ vanishes. By (3) and (7) the other exterior
terms have total absolute value at most
$18m\sum_{p\ge1}(p+1)\eta^p<10^{-5}m$.
For $k=0$ the formula before (3) gives $|L_{10}+1|<10^{-5}$
and $|L_{i0}|\le2\eta^{i-1}$ for $2\le i\le J$.
This proves (5).

Finally $S_{k-1}S_{k+1}/S_k^2>10^7$ for $1\le k<K$ by (5)
and the same coefficient separation, including the factor $1/2$
when $k=1$. The preceding diagonal dominance proof applies unchanged.
The identity $D_{l,e}=\mathcal R\det(S_{i+j+e})_{0\le i,j<l}$
gives the conclusion.

The proof uses eventual interlacing to establish the estimates.
In particular it gives the first two signs for each fixed $m$
eventually, with no numerical starting degree. To use the
[deformation argument](negative-euler-differences.md#two-signs-on-a-parameter-interval)
one needs those signs throughout the specified interval at the
degree under consideration.
