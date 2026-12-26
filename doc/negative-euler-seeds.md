# Modified successors with prescribed initial coefficients

We use the [differential test and notation](negative-euler-differential.md)
at $m=2$. In particular $G_n$ denotes the gamma polynomial.

## Matching a growing number of columns does not close the induction

Even strict residue signs together with many correct initial coefficients
cannot force the next leading sign on arbitrary pairs of rows.

**Proposition.** For every sufficiently large even $n$ and
$1\le k\le\sqrt n/32$, retain the genuine $G=G_n$ at $m=2$.
There exists an alternative successor $H$ such that

* $H\equiv G_{n+1}\pmod {t^{k+1}}$,
* $H$ has only simple negative zeros and strictly interlaces $G$,
* $K=(H-G-tG')/t$ has the same degree as $C=nG-2tG'$,
  positive leading coefficient and strictly positive residues of $K/C$,
* applying the genuine lag recurrence to $G,H$ gives a negative
  leading gamma coefficient in row $n+2$.

Thus even a pair satisfying these stronger hypotheses can fail after
one lag step. The construction modifies the input to the recurrence,
so it does not contradict real-rootedness of the genuine rows.

**Proof.** Write $g_i=[t^i]G$, $C_i=(n-2i)g_i$ and
$a_i=C_i/C_{i-1}$ when $1\le i\le n/2-1$. The genuine $G$ has
simple negative zeros by [eventual real-rootedness](negative-euler-eventual.md),
and hence so does $C$. We use the [first-column estimates](negative-euler-columns.md)
with $n+1,k+2$ in place of $n,k$. Uniformly for $1\le i\le k+1$
we have
$$
 a_i\ge n^2,\qquad a_{i+1}\le\eta a_i\quad(i\le k),
 \qquad \eta=10^{-20}. \tag{1}
$$
Here are details of the separation needed in this range. Put
$A_{N,i}=[x^i]P_N$, $h_i=2i+1$ and $M=\lfloor n/2\rfloor$.
The exponential column growth bound and the positive extension by
one letter give, uniformly in $M\le N\le n$ and $1\le i\le k+1$,
$$
  A_{N,i}/A_{N,i-1}\ge e^{N/i}/300,\qquad
  h_iA_{N,i}\le A_{N+1,i}\le h_i A_{N,i}+(2n+3)A_{N,i-1}.
$$
Hence $A_{n,i}/(h_i^{n-M}A_{M,i})=1+O(e^{-\sqrt n})$.
By log-concavity of row $M$,
$$
 \frac{A_{n,i-1} A_{n,i+1}}{A_{n,i}^2}
 \le (1+o(1))\exp\left(-\frac{4(n-M)}{(2i+1)^2}\right)
 \qquad(1\le i\le k).
$$
The exponent is at most $-2048/9$. The same growth bound and the
gamma expansion give $g_i/A_{n,i}=1+O(e^{-\sqrt n})$ through
$i=k+1$. Indeed the lower gamma coefficients are nonnegative and
the sum of lower terms divided by $A_{n,i}$ is bounded by the
geometric series with ratio $300n e^{-n/(k+1)}$ starting at power
one. These arguments also apply to row $n+1$. This proves (1),
since multiplication by $n-2i$ only improves separation.
The ratios $a_i$ are decreasing throughout by Newton's inequalities.
The same bounds hold for $g_i/g_{i-1}$.

Write $K^*=(G_{n+1}-G-tG')/t$. For $1\le i\le k$ we have
$$
 \left|[t^{i-1}]\left(K^*-\tfrac14 C-C'/n\right)\right|
    \le 0.02 C_i/n . \tag{2}
$$
In fact the same estimates give
$|[t^i]G_{n+1}/g_i-(2i+1)|=o(1)<0.008$.
Subtracting $(i+1)g_i+iC_i/n$ from $[t^i]G_{n+1}$
therefore costs at most $(0.008+2i^2/n)g_i$ in absolute value.
The remaining term $C_{i-1}/4$ is negligible by (1).

### The first poles

Order the zeros $c_i$ of $C$ and $r_i$ of $G$ by increasing
absolute value. Thus $|r_i|<|c_i|<|r_{i+1}|$ by the partial
fractions of $C/G$. Put $\lambda_i=1/|c_i|$.
For $1\le i\le k$ we have
$$
 \bigl|a_i\lvert c_i\rvert-1\bigr|\le 100\eta,\quad
 C(|c_i|)\le 3 C_i|c_i|^i,\quad
 |C'(c_i)|\ge 0.9 C_i|c_i|^{i-1}. \tag{3}
$$
To see this, on $1/2\le a_i|t|\le2$, divide $C$ by $C_i t^i$.
The two main terms give $1+1/(a_it)$ and all remaining terms
and their $t\partial_t$ derivatives sum in absolute value to at
most $40\eta$. Indeed, each term beyond the main two has ratio
at most $2\eta$ to its inward neighbor by (1) and monotonicity.
The terms of degrees $i-1$ and $i$ dominate on the inner and outer
circles respectively, locating $c_i$ in this annulus by Rouché.
Substitution yields (3). The same two-term argument for $G$ at
index $k$ gives $|r_{k+1}|>2/(g_k/g_{k-1})$. In fact
$|r_{k+1}|\ge1/(2(g_{k+1}/g_k))$ by dominance of the term of
degree $k$ on the latter circle. Thus $|r_{i+1}|>2|c_i|$
for $1\le i\le k$ by (1).

We also need
$$
 |c_k|\sum_{j>k}\lambda_j<0.01. \tag{4}
$$
At $x=1/a_k$, the same two terms give
$|xC'(x)/C(x)-k+1/2|\le100\eta$
by applying $t\partial_t$ to the normalized expression above.
On the other hand this logarithmic derivative is the sum of
$x\lambda_j/(1+x\lambda_j)$. By (3) the $k$-th summand differs
from $1/2$ by at most $100\eta$, and the deficits of the earlier
summands from one total at most $2\sum_{i<k}a_k/a_i\le4\eta$.
Thus the sum over $j>k$ is at most $204\eta$, proving (4).

### Interpolation

Factor $C=ST$ with
$T(t)=\prod_{j>k}(1+\lambda_jt)$ and define
$$
 L=\left[\frac{K^*-C/4}{T}\right]_{<k},\qquad
 K=C/4+TL.
$$
Here $[\cdot]_{<k}$ means Taylor truncation in degrees below $k$.
Then $K\equiv K^*\pmod {t^k}$ and $K/C=1/4+L/S$.

For $1\le i\le k$ the residues $\rho_i=L(c_i)/S'(c_i)$ satisfy
$$
 0<\rho_i<2/n. \tag{5}
$$
Indeed, $C'/T=S'+S T'/T$, and $S'$ has degree below $k$.
At $u=|c_i|$, the sum of absolute coefficients weighted by $u^j$
of $1/T$ is $1/T(-u)<2$ by (4). For $T'/T$ it is at most
$\sum_{j>k}\lambda_j/(1-u\lambda_j)<0.02/u$.
By (2) this gives
$$
 |nL(c_i)-S'(c_i)|
  \le (2\cdot0.02+0.02) C(u)/u
  \le 0.18 C_i u^{i-1}.
$$
But $|S'(c_i)|=|C'(c_i)|/T(c_i)\ge0.9 C_i u^{i-1}$,
proving (5).

Set $H=G+tG'+tK$. At $r_j$, those fractions
$\rho_i/(r_j-c_i)$ that are negative have $i<j$ and
$|r_j-c_i|>|r_j|/2$. Consequently
$$
 (K/C)(r_j)\ge1/4-4k/(n|r_j|)>1/(2r_j).
$$
Since $C(r_j)=-2r_jG'(r_j)$, this gives $H(r_j)/G'(r_j)<0$.
The signs and $H(0)=1$ prove strict interlacing.

So far the remaining poles have zero residues. Replace $K^*$ in the
formula for $L$ by $K^*-C\sum_{j>k}\epsilon_j/(t-c_j)$
and add $C\sum_{j>k}\epsilon_j/(t-c_j)$ back to $K$. With all
$\epsilon_j>0$ sufficiently small the first $k$ residues and the
interlacing signs remain strict by continuity. The prescribed
coefficients are unchanged. In particular $K/C$ still tends to
$1/4$ at infinity. This violates the even leading test
$r>1/2+(n^2-4)/(8s)$ strictly, as claimed.
