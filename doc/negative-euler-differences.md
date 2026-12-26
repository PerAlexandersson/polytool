# A determinant test using forward differences

For the [Eulerian recurrence with negative lag](negative-euler-lag.md)
fix $n\ge2$ and use
$$
 G=\Gamma_{n-1},\quad P=\Gamma_n,\quad H=\Gamma_{n+1},
 \qquad T=P-G=tF,\qquad J=\frac{H-2P+G}{t}.
$$
Set $d=\lfloor(n-1)/2\rfloor$ and $r=\lfloor n/2\rfloor$. Assume
the monic polynomials $g(z)=z^{n-1}G(-1/z^2)$ and
$p(z)=z^nP(-1/z^2)$ have simple real zeros and strictly interlace.

Write $J_a,G_a,T_a$ for the rows of coefficients of $t^a J,t^a G,t^a T$
in ascending order. Form the infinite matrix
$$
 \mathcal D=(J_0,G_0,T_0,J_1,G_1,T_1,\ldots)
$$
with this list specifying the row order. For $k\ge1$, $e=0,1$,
$2k+e\le r+1$, take the determinant $D_{k,e}$ on the first $n-k$
columns of the following rows **in matrix order**,
$$
 J_e,\ldots,J_{e+k-1},\qquad G_0,\ldots,G_{d-k},\qquad
 T_0,\ldots,T_{r-k-1}.                                         \tag{1}
$$
An empty range contributes no rows.

**Theorem.** Suppose
$$
 [t^d]J>0,\qquad D_{k,e}>0\quad(2k+e\le r+1).                   \tag{2}
$$
These $r+1$ signs give the following conclusions.

* Every finite minor of $\mathcal D$ is nonnegative. The same
  holds for the repeating coefficient rows
  $G,P,H,tG,tP,tH,\ldots$.
* $J$ has $d$ simple negative zeros strictly interlacing $G$.
  The polynomial $z^{n-1}J(-1/z^2)$ has $n-1$ simple real zeros
  strictly interlacing $p$.
* For every $\lambda\le2$ and $\mu\ge\lambda-1$, all the zeros of
  $H-\lambda P+\mu G$ are real and nonpositive. In particular
  $z^{n+1}H(-1/z^2)$ has $n+1$ simple real zeros strictly
  interlacing $p$.

This gives a forward induction using just determinants of the
original gamma coefficients and their first and second differences.
There is no sign assumption on the successor at the roots of $p$.
The [quadratic form criterion](negative-euler-bracket.md)
gives a separate way to prove the interlacing conclusions.
We show below that (2) forces all its signs $L_j>G_j$ for
$j>0$ and its first block determinant. The
[forward differences](negative-euler-forward.md) also have a
coefficient positivity property in every degree.

## From determinants to interpolation

Write $a_1>\cdots>a_d$ for the positive squared zeros of $g$. If $n$ is
even include also $a_0=0$ in sums over $i$. There are weights
$w_i>0$ with
$$
 \frac{p(z)}{zg(z)}=1-\sum_i\frac{w_i}{z^2-a_i},
 \qquad \frac{F(t)}{G(t)}=\sum_i\frac{w_i}{1+a_i t}.              \tag{3}
$$
Indeed $p/g$ has polynomial part $z$ and negative residues by strict
interlacing. Pair opposite poles and put $t=-1/z^2$.

Let $\widehat G=G$ for odd $n$ and
$\widehat G=(1+t/R)G$ for even $n$, with $R$ sufficiently large.
Then $\widehat G$ has $r$ distinct roots $-y_i$ with $y_i>0$,
and (3) gives
$$
 \frac{T(t)}{\widehat G(t)}=\sum_i v_i\frac{t}{t+y_i},\qquad
 \frac{J(t)}{\widehat G(t)}=c+\sum_i\frac{v_i f_i}{1+t/y_i},
 \qquad c\ge0,\quad v_i>0 .
$$
For the extra pole at $-R$, the residue of $F/\widehat G$ is
$RF(-R)/G(-R)\sim Rw_0>0$. The other residues stay positive.
The constant $c$ is zero for even $n$ and positive for odd $n$
by (2). The values $f_i$ obey
$$
 y_i f_i=J(-y_i)/F(-y_i).
$$
All the determinants in (1) with $\widehat G$ substituted for $G$
are strictly positive by continuity for sufficiently large $R$.

To apply the [criterion for three repeating rows](negative-euler-triples.md)
take the triple $J,\widehat G,T$ in that order. With
$W(y)=\prod_i(y-y_i)$, put
$$
 \nu_j=(-1)^{r-1+j}\sum_i\frac{y_i^j f_i}{W'(y_i)}
 \qquad (0\le j<r).
$$
The determinant in (1) with the substitution has the sign of
$$
 \det(\nu_{i+j+e})_{0\le i,j<k}.                              \tag{4}
$$
Indeed extend (1) by the remaining rows of $\widehat G$ through
shift $r-1$ and add columns through $2r-1$. These new rows are
at the end, because $e+k-1\le r-k$ and $d\ge r-1$.
All the old rows have degree at most $n-k-1$,
using $e+2k\le r+1$ for the $J$ rows. Thus the enlarged determinant
is the old one times $([t^r]\widehat G)^{2r-n+k}>0$. These are exactly the rows in the
[extraction of the moment minors](negative-euler-triples.md#extracting-the-moment-minors)
with consecutive indices $e,\ldots,e+k-1$. That elimination uses
no sign hypothesis on the other minors and proves (4).

By Sylvester's criterion both Hankel matrices in the three-row
theorem are positive definite when nonempty. The theorem gives
total nonnegativity and an interpolation
$$
 f_i=b+\frac{c_0}{y_i}+\sum_h\frac{\beta_h}{y_i+s_h},
 \qquad b,c_0\ge0,\quad \beta_h,s_h>0.                         \tag{5}
$$
At least one term is nonzero by $\nu_0>0$. Thus $y_i f_i$ is
positive and nondecreasing with $y_i$.
Taking the limit as $R\to\infty$ when necessary proves total
nonnegativity of $\mathcal D$. Starting at the second row gives
repeated triples $G,T,tJ$. Within each triple multiply on the
left by the totally nonnegative matrix
$$
 \begin{pmatrix}1&0&0\\1&1&0\\1&2&1\end{pmatrix}.
$$
The resulting triples are $G,P,H$, so Cauchy–Binet proves the first
conclusion.

## Signs at the previous two sets of roots

For $a_i>0$ set $q_i=J(-1/a_i)/F(-1/a_i)$. When $n$ is even put
$q_0=[t^d]J/[t^d]F>0$. By (5), the $q_i$ are positive and
nonincreasing as functions of $a_i$. For the zero node this uses
$J(-R)/F(-R)\to q_0$.
Taking residues at the finite poles gives
$$
 \frac{J(t)}{G(t)}=c_*+\sum_i\frac{w_i q_i}{1+a_i t},
$$
where $c_*=0$ for even $n$ and $c_*=[t^d]J/[t^d]G>0$ for odd
$n$. Every finite residue is positive and the value at infinity
is positive. The ratio decreases strictly between poles when
$d>0$, so $J$ strictly interlaces $G$.

If $z\ne0$ is a root of $p$, set $Y=z^2$. By (3),
$\sum_i w_i/(Y-a_i)=1$. Choose a positive nonincreasing extension
$q(Y)$ of the values $q_i$. Then
$$
 \frac{J(-1/Y)}{G(-1/Y)}
   =c_*+Y\sum_i\frac{w_i q_i}{Y-a_i}
   \ \ge\ c_*+Yq(Y)>0 .
$$
Each difference $(q_i-q(Y))/(Y-a_i)$ is nonnegative. At $z=0$
when $p$ is odd use the positive leading coefficient ratio. Thus
$z^{n-1}J(-1/z^2)$ has the sign of $g$ at every zero of $p$.
This proves strict interlacing. At these zeros the monic lift of $H$
is $-z^{n-1}J(-1/z^2)-z^2g$, so the
[same sign argument](negative-euler-bracket.md#the-second-difference-and-a-quotient-bound)
proves strict interlacing for the successor. For the other combinations
use $H-\lambda P+\mu G=(1-\lambda+\mu)G+(2-\lambda)T+tJ$.
After dividing by $G$, (3) and the displayed expansion of $J/G$
give a strictly increasing function between its poles, with
positive slope at infinity. It has one zero in each gap including
the two unbounded intervals when poles are present, and none on $(0,\infty)$. See also
the [sharp parameter bound](negative-euler-pencil.md).

## A coefficient implication for the short certificate

The determinants in (2) imply one entire set of signs in the
[short polynomial certificate](negative-euler-bracket.md).
In the notation of those two tests, with $G_j,L_j,M_j$ now denoting
coefficients,
$$
 L_j>G_j\qquad (1\le j\le d).
$$

Indeed $A=L-G$ is uniquely determined by $A(0)=0$, $\deg A\le d$
and
$$
 \frac{A(1/a_i)}{G(1/a_i)}
    =\frac{J(-1/a_i)}{2F(-1/a_i)}=\frac{y_i f_i}2,\qquad
 y_i=1/a_i ,
$$
for the positive squared roots $a_i$. This follows from the
certificate identity at $t=-1/a_i$. Conversely the interpolation
makes $2L(-t)P(t)-G(-t)H(t)$ divisible by $G(t)$, giving the
unique $M(-t)$ in that identity.
The [Stieltjes interpolation](negative-euler-differences.md#from-determinants-to-interpolation)
expresses the values on the right as a nonnegative combination
of the functions $1/(a_i+y)$ for $y>0$ and their endpoint versions
$1/a_i$ and $1$. One may insist that at least one summand has
$0<y<\infty$. To see this, fix any $y>0$ and subtract a small
positive multiple of $2/(y_i^{-1}+y)$ divided by $y_i$ from $f_i$.
Both moment matrices remain positive definite by openness and
linearity, so the residual data retain an interpolation. When $n$
is even perform this argument at a fixed sufficiently large $R$
in the enlarged system. The original positive nodes and their
values are unchanged there.

For one summand $1/(a_i+y)$, put
$$
 \gamma(y)=\prod_i\frac{y-a_i}{y+a_i},\qquad
 A^{(y)}(t)=t\frac{G(t)-\gamma(y)G(-t)}{1+yt}.
$$
The numerator vanishes at $-1/y$, and the interpolation conditions
hold by evaluation. Put $\alpha_k=G_k/y^k$. Expanding the quotient
and cancelling the pairs with both indices less than $j$ gives
$$
 \frac{\sum_k\alpha_k}{2y^{j-1}}\,[t^j]A^{(y)}
 =\sum_{\substack{r<j\le s\\r+s\ {\rm odd}}}
        (-1)^{j-1+r}\alpha_r\alpha_s .
$$
Each negative summand has $r\le j-2$ and $s\ge j+1$. Match it to
the positive summand $(r+1,s-1)$, which is strictly larger in
magnitude by strict log-concavity of the elementary symmetric
functions of $a_i/y$. The matching is injective and the sum is
nonempty, so every indicated coefficient is positive.
The two endpoint contributions have nonnegative coefficients by
taking $y\downarrow0$ in $A^{(y)}$ and $y\to\infty$ in $yA^{(y)}$.
This proves the claim by linearity.

## The first block in every degree under the forward test

For the actual Eulerian rows with $m\ge2$ and $n\ge3$, the hypotheses
of the forward determinant test also imply
$$
 G_1 M_1-L_1^2>0
$$
in the short certificate. The proof uses two columns of the
recurrence in addition to the interpolation.

Write $A=G_1$, $B=G_2$ with missing coefficients zero,
$\rho=B/A^2$ and $r=n-1$. The pole ratios $q_i$ from (5) are
nonincreasing in $a_i$, so the minimum in the
[finite criterion](negative-euler-pencil.md#a-finite-criterion-for-the-whole-ray)
is $2+q_1$ at the largest squared root. The
[coefficient obstruction](negative-euler-pencil.md#an-obstruction-in-every-degree)
at $\lambda=m+2-m\rho/2$ gives
$$
 q_1<m(1-\rho/2).                                               \tag{6}
$$

We have $\rho<1/10$. For $r\le3$ this is immediate. Otherwise let
$U=[x]P_r(x)$, $V=[x^2]P_r(x)$ in the original rows. Then
$U\ge(3^r-1)/2\ge10r$, $A=U-r$, $B\le V$ and
$V/U^2<2/25$ by the
[outermost root estimates](negative-euler-trajectories.md#coefficient-estimates).

Set $s=a_1/A$. Since $A=\sum_i a_i$ and $B=\sum_{i<j}a_i a_j$,
$$
 s\ge\sum_i a_i^2/A^2=1-2\rho\ge4/5,\qquad
 s(1-s)\le\rho .
$$
Thus $v=(1-s)/s\le25\rho/16$, so $v^2\le\rho/2$. Consequently
$$
 (1-\rho/2)\frac{a_1G(1/a_1)}{2A}
 \le (1-\rho/2)s e^v\le1,
$$
where the last inequality follows from
$(1-\rho/2)s\le(1-v^2)/(1+v)=1-v\le e^{-v}$.

The coefficients of $L-G$ are nonnegative by the preceding argument.
Evaluation at $1/a_1$ and (6) now give
$$
 L_1-G_1\le a_1(L-G)(1/a_1)
      =q_1 a_1G(1/a_1)/2<m A .
$$
Finally $M_1-2L_1+G_1=J(0)=m(1+m)^r>m^2 A$ by the coefficient
of $t$ in the short identity. Thus
$G_1 M_1-L_1^2=A J(0)-(L_1-G_1)^2>0$.

## Why the remaining signs require more information

The forward test does not imply the remaining block inequalities
or even strict Turán positivity for arbitrary triples. Consider
the actual preceding rows at $m=2$, $n=7$ and change only the
two middle coefficients of the successor as follows.
$$
 \begin{aligned}
 G&=1+358t+2072t^2+520t^3,\\
 P&=1+1086t+13728t^2+12680t^3,\\
 H&=1+3272t+u t^2+v t^3+25792t^4.
 \end{aligned}
$$
In each example $[t^3]J=25792$. Direct expansion of (1) gives

| $(u,v)$ | $D_{1,0}$ | $D_{1,1}$ | $D_{2,0}$ |
|---|---:|---:|---:|
| $(68000,159000)$ | 23904640900421632000 | 5297113566617600 | 7894351138465792 |
| $(500000,2300000)$ | 4239951685632000 | 37580677086617600 | 365142667681792 |

In the first example, solving the short identity gives
$M_2-2L_2+G_2=-82766062891536/89823398575<0$, so
$G_2 M_2-L_2^2=G_2(M_2-2L_2+G_2)-(L_2-G_2)^2<0$.
In the second, $P(-5)^2-G(-5)H(-5)=-2325017346610$.
The actual Eulerian row has $(u,v)=(81708,182744)$.

## Finite calculation

For every real $m\ge2$ the signs (2) hold through $n=32$.
In fact the test polynomials have nonnegative coefficients in
$m-2$ with strictly positive constant term. Starting with
$g=z$, $p=z^2-m$ at $n=2$ proves all the stated conclusions
successively, including every minor of the infinite matrix at
each of these degrees. For $m=2,3,4,5$ we also check the signs
directly at integer values through $n=64$. In these ranges with $n\ge3$, (5) and the
[finite criterion](negative-euler-pencil.md#a-finite-criterion-for-the-whole-ray)
also identify the exact largest $\lambda$ for which every
$\mu\ge\lambda-1$ works. It is $H(t_1)/P(t_1)$ at the zero $t_1$
of $G$ closest to zero.

The [integer checker](../scripts/check-negative-euler-differences.cpp)
uses the [gamma recurrence](negative-euler-homotopy.md#exact-calculation)
and fraction-free elimination. The degrees in $m$ of the tested
polynomials are at most $n$ for $[t^d]J$ and $(n-k)n$ for (1),
since each row entry has degree at most $n$. The program takes
one more value than each degree bound at successive integers
starting at two, recovers the falling factorial coefficients by
forward differences, converts to powers of $m-2$ and checks every
sign. From the repository root with GMP and optionally OpenMP run

```sh
c++ -O3 -std=c++17 -fopenmp scripts/check-negative-euler-differences.cpp -lgmpxx -lgmp -o /tmp/check-differences
/tmp/check-differences 32
for m in 2 3 4 5; do OMP_NUM_THREADS=1 /tmp/check-differences 64 "$m"; done
```

## Arbitrarily many columns in large degree

**Theorem.** For $\ell\ge1$ and $n\ge16(\ell+1)^2$, every minor
of $\mathcal D$ in columns $0,\ldots,\ell-1$ is nonnegative
coefficientwise in $m-2$. The same conclusion holds for repeated
triples $G,P,H$.

Put $K=\ell+1$. Shift all selected rows and columns up by one
monomial degree to work with the repeated triples $G,T,tJ$ in
the first $K$ columns. In a block with common shift $b$ write
$u$ for the column index minus $b$. For $u\ge0$ use
$C_u=[x^u]P_{n-1}(x)$ for the original Eulerian row, $h_u=1+mu$.
For any of the three rows, its entry lies coefficientwise between
$1-\tau$ and $1+\tau$ times the corresponding entry of
$$
 C_u,\qquad mu C_u,\qquad m^2u^2 C_u,\qquad
 \tau=1/(2000K^3).                                             \tag{7}
$$
In particular the zeros at $u=0$ in the last two rows are exact.

Here are details. Use the
[column estimates](negative-euler-columns.md#separation-of-the-coefficients)
with $\sigma=200(n+2)e^{-(n-1)/(K-1)}$. Then
$\sigma\le10^{-10}K^{-3}$. Indeed the bound is worst at
$n=16K^2$ and follows there from $(n-1)/(K-1)>16(K+1)$ for
$K\ge2$. For $i=0,1,2$ compare the coefficient of $t^u$ in
$\Gamma_{n-1+i}$ to $h_u^i C_u$. Each step in the original rows
costs a factor between one and $1+\sigma$, and triangular
conversion to gamma coefficients a factor between $1-2\sigma$ and
one. The resulting errors are bounded in both directions by
$4\sigma h_u^i C_u$. In the second difference their sum is
bounded by $4\sigma(1+h_u)^2 C_u$, which is at most
$16\sigma m^2u^2C_u$ for $u\ge1$. The first difference is similar.
This proves (7).

For a block determinant on offsets $u<v<w$ as needed, extract the
$C$ factors and $m^i$ from comparison row $i=0,1,2$ in (7).
Blocks using two rows have remaining determinants $v-u$,
$(v-u)(v+u)$ or $uv(v-u)$. The full triple has determinant
$(v-u)(w-u)(w-v)$. The singletons have factors $1,u,u^2$.
All are positive integers where the diagonal is supported, and
a zero diagonal offset in a block omitting the first row gives a
zero column. Each nonzero block determinant therefore lies between
$49/50$ and $51/50$ times the comparison determinant. Indeed at
most six terms change, each by at most $4\tau K^3$ times the common
factors. No division in the coefficientwise order is needed.

Now apply the [three-row block expansion](negative-euler-bordered.md#a-partial-sign-theorem-for-all-three-rows).
For clarity, the required bound for two blocks at distance $a$ is
that exchanging their columns $c<c'$ with gap $h=c'-c$, keeping
the order inside each block, costs at most $100^{-a}$. The
$C$ factors cost at most $2000^{-ah}$ by (1) there. In the
displayed block factors at most two linear factors can increase
in each block, each by at most $2^h$. For $u$ increasing from a
singleton or the pair $uv(v-u)$, the initial $u$ is positive
because $c$ supports a later block. Thus the bound follows from
$(51/49)^2 16^h 2000^{-ah}\le100^{-a}$. The support condition
is preserved when undoing the exchange, since every row has
minimum supported column equal to its shift or its shift plus one,
in nondecreasing order. The block expansion now proves the claim.
For $G,P,H$ use the same fixed three-by-three matrix as above.

This estimate reaches arbitrarily many columns. Proving the signs
in (2) requires minors that extend much farther, up to column
$n-k-1$.
