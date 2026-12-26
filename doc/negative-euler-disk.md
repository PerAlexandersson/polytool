# The highest coefficients of the shifted Hurwitz determinant

For some absolute $c_0>0$, the highest $1+\lfloor c_0 n/(1+\log n)\rfloor$
coefficients of the [determinant](negative-euler-homotopy.md)
$H_n(2+u)$ are strictly positive. We prove this at the end of the
note by estimating its logarithmic derivative.

We use the [first variation](negative-euler-leading.md) notation,
writing $\mathcal D=(z^2-1)\partial_z$ to distinguish this operator
from $D=\deg H_n$. All constants in this note are absolute.

**Proposition.** Put $L=1+\log n$, $R=c/(nL)$ with sufficiently
small absolute $c>0$, and $h_n=[m^D]H_n(m)$. There is a polynomial
$J_n(v)$ with
$$
 v^D H_n(1/v)/h_n\equiv J_n(v)\pmod {v^{n-2}},\qquad
 0<|J_n(v)|\le \exp(Cn/L)\quad(|v|\le R)
$$
for all sufficiently large $n$.

The point of the congruence is to remove the two common endpoint
zeros that appear when $v=0$. All the complex estimates below
are perturbations of ordinary Eulerian polynomials.

## Removing the endpoint terms

Put $F_d(v,t)=v^{d-1}(\Gamma_d(t;1/v)-1)/t$ and
$$
 f_d=p_d-2^dv^{d-1}z^d
    =2^{d-2}(z^2-1)z^{d-2} F_d\left(v,\frac{z^2-1}{4z^2}\right).
$$
Use the determinant $D_k$ of the
[adjacent-row criterion](negative-euler-homotopy.md). We take
$$
 h_n J_n(v)=\big((1+v)^{n-1}-v^{n-1}\big)
                D_{n-2}(F_{n-1},F_n).
$$
Indeed, in $H_n$ subtract the first row from the second and expand
in the first column. In the remaining rows of type $\Gamma_d$
take out $v^{1-d}$, giving the total power $v^{-D}$. The first
remaining row represents $F_n-vF_{n-1}$. Its constant coefficient is
$(1+v)^{n-1}-v^{n-1}$, since
$[t]\Gamma_d=((1+m)^d-1-dm)/m$ by the gamma recurrence.
Subsequent rows represent successive shifts of $v^{d-1}+tF_d$,
alternately $d=n-1,n$. Modulo $v^{n-2}$ we can drop $v^{d-1}$.
Expanding the new first column gives the asserted congruence.

As in the first variation proof, with $e=2\lfloor n/2\rfloor$,
$$
 D_{n-2}(F_{n-1},F_n)^2\propto
 f_e(0)\,\operatorname{Res}_z
 \left(\frac{f_{n-1}}{z^2-1},\frac{f_n}{z^2-1}\right). \tag{1}
$$
Here $f_e(0)$ evaluates at $z=0$, and the proportionality is by a
nonzero constant independent of $v$. The reciprocal-pair calculation
works without monicity. For an even row with gamma polynomial $a$
of degree $k$ one has $\prod t_i=(-1)^k a(0)/[t^k]a$.
The resulting denominator $a(0)^{2l+1}$ cancels the leading factor
in the resultant against an odd row of degree $2l+1$.

## Ordinary Eulerian nodes

Write $Q_2=z^2-1$, $Q_{j+1}=\mathcal D Q_j$ as before. Let $S_j$
be the set of interior roots of $Q_{j+1}$, and for $r\in(-1,1)$ put
$$
 x_r=\operatorname{arctanh}r,\qquad B_r=1-r^2,\qquad
 k_r=\frac{j}{1+|x_r|}.
$$
The index in $k_r$ can change by a bounded amount in comparisons
of neighboring rows. We need the following estimates.

* For $r\in S_j$, $|x_r|\le Cj$. The number of nodes with
  $|x_r|\ge X$ is at most $Cj/(1+X)$ for $X\ge0$.
* Distinct nodes of $S_j$ have separation at least
  $c_1(1+|x_r|)^2/j$ in the $x$ coordinate. For $r\in S_j$ and
  $s\in S_{j+1}$ the separation is at least $c_1/k_r$.
* At $r\in S_j$,
  $$
    |Q_j(r)|\ge c_1^j,\qquad
    0<W_r:=Q_j(r)/Q_{j+1}'(r)\le C B_r/k_r^2. \tag{2}
  $$

Here and below finitely many small indices may be included by
changing the constants, since adjacent interior roots strictly
interlace. We give details of the estimates to keep the size bound
independent of any assumption on the negative-lag rows.

### Nodes with $0\le x\le 1.1\sqrt j$

By symmetry it suffices to treat the right half of the line.
Write $T_d(x)=Q_d(\tanh x)$, $a=\pi/2$, $b=\sqrt{x^2+a^2}$
and $w_l=b/(x+ila)$ for positive odd $l$. For $d\ge2$,
$$
 A_d(x)=\frac{b^d T_d(x)}{2(d-1)!}
       =\Re\sum_{l\ge1\text{ odd}}w_l^d .
$$
This is the partial fraction expansion of the derivatives of
$\tanh x$. For $d=2$ the two-sided sum of the inverse squared
pole distances equals $-\operatorname{sech}^2 x$ by periodicity,
cancellation of the principal parts and decay at horizontal infinity.
In detail, their difference is entire and $i\pi$-periodic and tends
uniformly to zero at either end of a period strip by comparison with
$\sum_{l\in\mathbb Z}(x^2+l^2)^{-1}$ for real $x\to\pm\infty$.
Liouville's theorem gives the identity. Apply $-\partial_x$ repeatedly.

For $|d-j|\le4$ and large $j$,
$$
 \sum_{l\ge3\text{ odd}} l^2|w_l|^d<0.01.
$$
Indeed $|w_l|^d\le(1+1.9(l^2-1)/d)^{-d/2}$ here. These majorants
decrease with $d$ and the limiting weighted sum is less than $0.01$
by geometric comparison starting at $l=3$. If
$w_1=\exp(-i\theta)$, then $|A_d-\cos(d\theta)|<0.01$.
Furthermore both
$A_{d\pm1}-(x/b)A_d$ differ from
$\mp(a/b)\sin(d\theta)$ by at most $0.01a/b$, since
$|w_l^{\pm1}-x/b|\le la/b$.
Consequently at a zero of $T_d$ we have
$|A_{d\pm1}|\asymp 1/b$, and throughout this range
$|A_d'|\le Cj/b^2$ by $T_d'=-T_{d+1}$.
Here $\asymp$ denotes two bounds by positive absolute multiples.

Taking $d=j+1$ gives (2) by
$W_r/B_r=-T_j(x_r)/T_{j+2}(x_r)$ and the factorial lower bound.
Each window $|d\theta-(h+1/2)\pi|<0.02$ contains at most one zero,
since the derivative at every zero there has the same strict sign.
As $|\theta'|=a/b^2$, zeros in one row are separated by at least
$c_1 b^2/j$ in $x$. Zeros of adjacent rows are separated by
$c_1 b/j$ by the derivative bound and the lower bound for
$|A_{d\pm1}|$ at a zero of $A_d$. In these local comparisons one can
first restrict to distances at most a small multiple of $b$, so
the values of $b$ are comparable. The same central estimates work
across zero by using $0<\theta<\pi$.

### Nodes with $x\ge\sqrt j$

Now use the convergent expansion
$$
 T_d(x)=2^d\sum_{l\ge1}(-1)^l b_l,\qquad
 b_l=l^{d-1}e^{-2lx}.
$$
For $|d-j|\le4$ the maximal term is at an index at most
$1+(d-1)/(2x)$, by the ratio of successive terms. For all indices
$i\ge2$ up to three beyond this maximum, the ratio
$b_i^2/(b_{i-1}b_{i+1})\ge\exp((d-1)/i^2)>40$ for large $j$.

At a zero choose the largest two terms, necessarily neighbors
$b_l,b_{l+1}$. The two terms adjoining the maximum sum to at least
the maximum by the alternating series bound on each side.
If the maximum is first, a zero is impossible unless the first
two terms tie, by the same bound. The smaller of the two neighboring
terms is at most $1/\sqrt{40}$ times the maximum, so the second
largest term is at least $0.84$ times the maximum. The ratios
outwards from the pair are consequently at most $1/30$ by the
ratio bound and log-concavity. Thus
$$
 0.93<b_{l+1}/b_l<1.08,\qquad
 \left|x-\tfrac{d-1}{2}\log(1+1/l)\right|<0.05 .
$$
In particular $x\le Cj$ and $l\asymp j/(1+x)$.

At this zero, for $T_{d+1}$ replace the multipliers $i$ on the
terms $b_i$ by $i-l$. For $T_{d-1}$ multiply by $-l(l+1)$ and
replace the multipliers $-l(l+1)/i$ by $(l+1)(i-l)/i$.
In both sums the term $b_l$ vanishes and the multiplier on
$b_{l+1}$ is one. The total absolute contribution of all other
terms is less than $b_{l+1}/2$, since for the omitted left term
$i=l-h$ we have $(l+1)/(l-h)\le h+2$ and
$2\sum_{h\ge1}(h^2+3h+1)30^{-h}<1/2$.
Hence
$$
 |T_{d+1}|\asymp 2^{d+1}b_l,\qquad
 |T_{d-1}|\asymp 2^{d-1}b_l/l^2.
$$
This gives (2) since $2lx\le Cj$. In each window the sign of
$T_{d+1}$ at a zero is fixed, so at most one zero occurs.
The window centers for successive $l$ differ by at least
$(d-1)/(2(l+1)^2)$, proving the same-row bound.
For the adjacent row, on $|y-x|\le0.01$ the derivative in $y$
of $T_{d+1}(y)/(2^{d+1}b_l(y))$ is bounded by $C l$.
Indeed the $i$-th multiplier after differentiation is $-2i(i-l)$
and the geometric tails just obtained grow by at most
$\exp(0.02|i-l|)$. This proves the cross-row bound.

The two ranges overlap by $0.1\sqrt j$, which exceeds the required
local separation at the transition. The count beyond $X$ follows
by summing the same-row spacing bound on dyadic intervals
$1+|x|\in[2^h(1+X),2^{h+1}(1+X)]$ up to $Cj$.

## Interpolation and differentiation

For $h$ of degree at most $j$ vanishing at $\pm1$, define
$$
 \|h\|_j=\max_{r\in S_j}|h(r)/Q_j(r)|.
$$
Partial fractions give the interpolation identity
$$
 \frac{h(z)}{Q_{j+1}(z)}=\sum_{r\in S_j}\frac{W_r}{z-r}
                                  \frac{h(r)}{Q_j(r)}. \tag{3}
$$
In particular $\sum W_r=1/j$ by putting $h=Q_j$ and comparing
leading coefficients. Differentiate at $s\in S_{j+1}$, where
$Q_{j+1}'(s)=0$, and multiply by $s^2-1$. The resulting weights
are positive and sum to one since $\mathcal D Q_j=Q_{j+1}$. Thus
$$
 \|\mathcal D h\|_{j+1}\le\|h\|_j. \tag{4}
$$

Here is a pair of useful estimates for the interpolation sums.
At any $y\in(-1,1)$ with $|x_y|\le Cj$, sum over the nodes
$r\in S_j$ with $|x_y-x_r|\ge c_2/k_y$, where $c_2>0$ is fixed.
Then
$$
 \sum_r\frac{W_r}{|y-r|}\le\frac{C(1+\log j)}{k_y},
 \qquad \sum_r\frac{W_r}{|y-r|^2}\le\frac{C}{B_y}. \tag{5}
$$
Within distance one in $x$, the $B$ values and $k$ values are
comparable, $|y-r|\asymp B_y|x_y-x_r|$, and distances to the
successive nodes on each side are at least $c_3 h/k_y$ for
$h=1,2,\ldots$. Apply (2), summing $1/h$ or $1/h^2$.
For larger distances, the identity
$|y-r|=\sqrt{B_y B_r}|\sinh(x_y-x_r)|$ gives the second bound
since $\sum_r 1/k_r^2\le C$ by the dyadic count.
For the first bound $B_r/|y-r|\le
C\min(1,e^{2(|x_y|-|x_r|)})$. Summing $1/k_r^2$
up to $|x_r|\le X$ costs at most $C(1+X)/j$ by the same count.
Split the remainder into unit intervals beyond $|x_y|$ and use
the exponential factor.

At $s\in S_{j+1}$ we will also use
$$
 \left|\frac{Q_{j+1-h}(s)}{Q_{j+1}(s)}\right|\le C/k_s^h
 \quad(h=1,2),\qquad
 |Q_{j+4}(s)/Q_{j+3}(s)|\le C k_s. \tag{6a}
$$
In the central range both follow from $|A_{j+1}|\asymp |A_{j+3}|\asymp 1/b$ and
$|A_{j-1}|+|A_j|+|A_{j+4}|\le C/b$ at a zero of $A_{j+2}$, by the estimates
for $A_{d\pm1}-(x/b)A_d$. In the outer range use the geometric
tails for $d=j+2$ at a zero of $T_d$. We have
$|T_{d-1}|\asymp 2^{d-1}b_l/l^2$, $|T_{d+1}|\asymp 2^{d+1}b_l$
and $|T_{d-2}|\le C2^{d-2}b_l/l^3$. For the last bound subtract
$1/l^2$ from the multipliers $1/i^2$. The new absolute multiplier
for $i=l\pm h$ is at most $2h(h+1)^2/l^3$, absorbed by the geometric
decay. Similarly $|T_{d-3}|\le C2^{d-3}b_l/l^4$ by subtracting
$1/l^3$ from $1/i^3$, with bound $3h(h+1)^3/l^4$ on the difference.
Likewise $|T_{d+2}|\le C2^{d+2} l b_l$ by replacing $i^2$
by $i^2-l^2$. This proves both inequalities.

At $s\in S_{j+1}$ all nodes in (3) satisfy the distance cutoff
with a sufficiently small $c_2$. Hence
$$
 |h(s)/Q_{j+1}(s)|\le C(1+\log j)\|h\|_j/k_s . \tag{6}
$$
If $g$ has degree at most $j-1$ and vanishes at the endpoints, then
$$
 |g(s)/Q_{j+1}(s)|\le C(1+\log j)\|g\|_{j-1}/k_s^2. \tag{7}
$$
Indeed, interpolate $g/Q_j$ on $S_{j-1}$, then multiply by
$Q_j/Q_{j+1}$. Terms satisfying the distance cutoff give (7) by
(5) and (6a). At most one node $r$ can fail the cutoff.
For this term $Q_j(r)=0$, and $(Q_j/Q_{j+1})'$ has magnitude
at most $C/B_s$ along the segment from $r$ to $s$ by (3) and (5).
Here $c_2$ is chosen small enough that the segment stays a distance
at least $c_2/k_s$ in $x$ from every node in $S_j$.
Thus $|(Q_j/Q_{j+1})(s)/(s-r)|\le C/B_s$, with the limiting
interpretation if $r=s$. Its weight is at most $C B_s/k_s^2$ by (2).

To estimate the lag, expand
$$
 C_{j-1}g=\chi_j g+\frac{j-1}{2}z\mathcal D g
        -\frac14\mathcal D^2 g,\qquad
 \chi_j=\frac{j^2+j+2-(j-1)(j-2)z^2}{4}.
$$
Use (7) on $g$, (6) on $\mathcal D g$ and (4) twice on
$\mathcal D^2g$. Since $B_s (j/k_s)^2$ is bounded, this gives
$$
 \|(z^2-1)C_{j-1}g\|_{j+1}\le C(1+\log j)\|g\|_{j-1}.
$$
Also $\|zh\|_{j+1}\le C(1+\log j)\|h\|_j$ by (6).

For $h=Q_j$ and $g=Q_{j-1}$ the factor $1+\log j$ in both
bounds can be removed. Indeed $\mathcal D g=Q_j$ and
$\mathcal D^2 g=Q_{j+1}$, so (6a) applies directly.

## Perturbing the recurrence

For $j\ge3$ substitution in the recurrence gives
$$
 f_{j+1}=\mathcal D f_j+
 v\big(2zf_j-(z^2-1) C_{j-1}f_{j-1}\big)
 +v^{j-1}\big(2^j\mathcal D z^j-2^{j-1}(z^2-1) C_{j-1}z^{j-1}\big).
$$
The last parenthesis has norm at most $C_0^j$ by (2), since the
derivatives of the monomials cost at most a polynomial in $j$.
With $E_j=\|f_j-Q_j\|_j$, subtract the recurrence for $Q_{j+1}$ and
apply the sharper bounds to the terms containing $Q_j,Q_{j-1}$. This gives
$$
 E_{j+1}\le E_j+C |v|(1+L(E_j+E_{j-1}))+C_0^j |v|^{j-1}.
$$
Here $E_2=0$, $E_3=O(|v|)$. For $|v|\le c/(nL)$, summing
while the errors are at most $1/L$ gives
$$
 \max_{2\le j\le n} E_j\le Cc/L. \tag{8}
$$
Choosing $c$ small closes the induction.

For each interior root $r$ of $Q_j$ in rows $j=n-1,n$ draw a disk
of radius $\rho_r=\epsilon B_r/k_r$ about $r$. By the spacing
estimates these disks are disjoint across both rows, avoid $\pm1$,
and have radii at most a quarter of the distance to the nearest
node of $S_j$, for sufficiently small absolute $\epsilon$.
Indeed for nearby nodes use $|r-s|\asymp B_r |x_r-x_s|$,
and at larger distances $|r-s|\ge c_4\max(B_r,B_s)$.
On each boundary
$$
 |Q_j(z)/Q_{j+1}(z)|\ge\rho_r/(2B_r),\qquad
 |(f_j-Q_j)(z)/Q_{j+1}(z)|\le Cc/k_r .
$$
For the first inequality subtract the partial fractions (3) at $r$
from those at $z$. The linear term has modulus $\rho_r/B_r$
since $(Q_j/Q_{j+1})'(r)=-1/B_r$. Each term in the linear
coefficient has the same sign, and replacing one denominator
$r-s$ by $z-s$ costs relative error at most $1/3$.
For the second use (3), (5) at $r$ and (8).
Choose $c$ sufficiently small after fixing $\epsilon$.
Rouché's theorem supplies one root of $f_j$ in each disk.
This accounts for all interior roots after removing $z^2-1$.
Moreover the leading coefficient of $f_j$ divided by that of $Q_j$
differs from one by at most $E_j$ from (3).

## Summing the root displacements

Write $\delta_r$ for the displacement of an interior root $r$ of
$Q_j$ in row $j=n-1,n$ and $a_r=k_r|\delta_r|/B_r$.
We claim
$$
 \sum_r a_r^2\le Cn/L^2. \tag{9}
$$
Put $g=(f_j-Q_j)/Q_{j+1}$. On the disk of radius $\rho_r$,
$|g'|\le 2E_j/B_r$ by (3), since the denominator factors change
by at most a quarter and
$\sum_{s\in S_j}W_s/(r-s)^2=1/B_r$.
The bound $|Q_j(z)/Q_{j+1}(z)|\ge |z-r|/(2B_r)$ holds on
the entire disk by the same subtraction as before. Evaluating at
$z=r+\delta_r$ gives $a_r\le 4k_r|g(r)|$ by (8).

The rectangular matrix
$$
 M_{rs}=\frac{\sqrt{B_r W_s}}{r-s},\qquad r\in S_{j-1},\ s\in S_j,
$$
has orthonormal rows. The diagonal identity was just given and
the off-diagonal identity follows by differencing $Q_j/Q_{j+1}$
at two roots of $Q_j$ in (3).
Partition the $x$ axis into unit intervals. For $x_r$ in one such
interval $I$, retain in (3) the terms for $x_s$ in $I$ and its two
neighboring intervals, denoted together by $I^+$. The omitted terms
have sum in modulus at most $CE_j/k_r$ by the far-distance part
of (5). For the retained sum one has
$$
 k_r g_{\rm near}(r)=\frac{k_r}{\sqrt{B_r}}
 \sum_{x_s\in I^+}M_{rs}\sqrt{W_s}
                   \frac{(f_j-Q_j)(s)}{Q_j(s)} .
$$
On $I^+$ the $B$ and $k$ values vary by at most absolute factors.
Use (2) to cancel the outer weight against $\sqrt{W_s}$ in the
operator norm bound. The sum of squares over $x_r\in I$ is therefore
at most $CE_j^2$ times the number of $x_s\in I^+$.
Summing in $I$ and using (8) proves (9).

Thus the resultant in (1) is nonzero. Its ratio to the value at zero
has logarithmic modulus at most $Cn/L$ in absolute value. Indeed the
leading coefficient ratios cost $O(n/L)$ in the logarithm by (8).
Use $r,s$ for interior roots of $Q_{n-1},Q_n$, respectively.
Up to an error bounded by
$$
 C\sum_{r,s}\frac{|\delta_r|^2+|\delta_s|^2}{|r-s|^2},
$$
the change in the logarithm of the product of the distances is
$\Re\sum_{r,s}(\delta_r-\delta_s)/(r-s)$ by Taylor's formula.
The error is $O(n/L^2)$. For pairs with $|x_r-x_s|\le1$,
the part from $r$ costs at most $C a_r^2/h^2$ for the $h$-th
neighbor on each side, and likewise for $s$. Sum using (9).
For more distant pairs the part from $r$ costs at most
$C a_r^2/k_r^2$ per pair. Multiplying the unit-interval proof of
(9) by $1/k_r^2$, which is comparable within each $I^+$, gives
$\sum_r a_r^2/k_r^2\le C/L^2$ since $\sum_r1/k_r^2\le C$.
The linear terms sum to $O(n/L)$. Indeed
$$
 \sum_r\frac{1}{s-r}=\frac{2s}{B_s},\qquad
 \sum_s\frac{1}{r-s}=\frac{2r}{B_r}-
 \frac{Q_{n+1}(r)}{B_r Q_n(r)}.
$$
The last term is $O(k_r/B_r)$ by (6a) with $j=n-3$.
Thus summing after multiplication by the displacements costs at most $C(\sum_r a_r+\sum_s a_s)=O(n/L)$ by (9).
Finally $f_e(0)/Q_e(0)$ differs from one by at most $E_e$
because $0\in S_e$. The factor $(1+v)^{n-1}-v^{n-1}$ is bounded
and bounded away from zero. This proves the proposition.

## Positive coefficients after the shift

**Theorem.** There is an absolute $c_0>0$ such that
$$
 [u^{D-j}]H_n(2+u)>0
 \qquad(0\le j\le c_0 n/(1+\log n),\ n\ge2).
$$

Normalize the reversed polynomials by
$$
 F(v)=v^D H_n(1/v)/h_n,\qquad
 G(w)=w^D H_n(2+1/w)/h_n
     =(1+2w)^D F(w/(1+2w)).
$$
Both constant terms are one. Write $G=\sum g_j w^j$ and
$\log G=\sum_{p\ge1} b_p w^p$. By the
[first variation](negative-euler-leading.md), $b_1>7D/4$.
Through order $n-3$, we may replace $F$ by $J_n$ and thus use
the analytic logarithm of
$$
 (1+2w)^D J_n(w/(1+2w))
$$
on $|w|\le R/2$ that vanishes at zero. Its real part is at most
$C n/L$, since $D R=O(n/L)$. Taking Fourier coefficients of
$C n/L$ minus this real part on the circle, a nonnegative function
with mean $C n/L$, gives
$$
 |b_p|\le (2 C n/L)(2/R)^p,\qquad 1\le p<n-2.
$$

We show inductively that $g_j\ge D g_{j-1}/j$ in the stated range,
for large $n$. The logarithmic derivative gives
$$
 jg_j=b_1g_{j-1}+\sum_{p=2}^j p b_p g_{j-p}.
$$
By induction $0< g_{j-p}\le (j/D)^{p-1}g_{j-1}$.
For $j\le c_0 n/L$, the ratio $2j/(DR)$ is at most $1/2$
if $c_0$ is small enough. The absolute value of the sum is then at most
$$
 C'\frac nL\frac{j}{D R^2}\,g_{j-1}
 \le C'' c_0 D g_{j-1}.
$$
Taking $C'' c_0<3/4$ proves the induction. Decreasing $c_0$
to include the finitely many smaller $n$ finishes the proof.
