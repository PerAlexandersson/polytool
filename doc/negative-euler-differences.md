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
An empty range contributes no rows. Write $B_j=D_{1,j}$ for
$0\le j<r$ by the same rule, allowing each of these shifts in (1).

The number of signs needed depends on the conclusion.

* [Two signs on a parameter interval](#two-signs-on-a-parameter-interval)
  exclude a first collision of the **preceding pair** $g,p$, without
  assuming interlacing in advance.
* Given that pair, $B_0>0$, $B_j\ge0$ for $1\le j<r$ and the leading
  sign $[t^d]J>0$ in odd degree [propagate interlacing](#signs-at-the-previous-two-sets-of-roots)
  to the **successor**. These conditions are linear in $H$.
* The full test below strengthens the conclusion to total
  nonnegativity. Its determinants are Hankel minors of the
  same vector $B$, up to normalization.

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

## Two signs on a parameter interval

For strict interlacing alone it suffices that $B_0>0$ and $B_1\ge0$
in each row $n\ge4$ over $2\le m\le(n+8)/4$.
More generally one may start at any $m_0\ge2$ instead of two. This assertion requires
neither prior interlacing nor a sign on $[t^d]J$. The first two
determinants use $J$ or $tJ$ once and otherwise exactly the same rows.
Their common rows vanish at any common zero $t_0$ of $G,P$.
If $B_0\ne0$, they span the hyperplane of polynomials of degree at
most $n-2$ vanishing at $t_0$. Thus $B_1=t_0 B_0$ since
$(t-t_0)J$ belongs to that hyperplane and moving $tJ$ across the
first two rows costs no sign. This excludes every negative common
zero. A central collision in the monic coordinates forces the even
row to drop gamma degree. Then the last column of $B_0$ vanishes,
as its only possible nonzero entry is $P_r$ for even $n$ or $G_r$
for odd $n$. Thus one can start at $m=(n+8)/4$, where the
[direct induction](negative-euler-homotopy.md#a-direct-induction-for-large-parameters)
applies. The [usual deformation](negative-euler-homotopy.md#an-all-degree-criterion)
now applies starting at large $m$ and using the direct initial
rows through $n=3$.

These two signs hold
[in all sufficiently large degrees](negative-euler-localization.md#the-forward-determinants-in-growing-orders)
for each fixed real $m\ge2$. The starting degree in that proof
is ineffective.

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

### The middle row and an adjacent Bézout matrix

Write $P_r=[t^r]P$ and similarly for $G_r,J_r$ in this section.
Put $\epsilon=n-2r$, $c=0$ for even $n$ and $c=J_r/G_r$ for odd
$n$, so $J^\circ=J-cG$ has degree less than $r$.
Recall that $B_j=D_{1,j}$ for $0\le j<r$.
Write $\mathcal R=H_n(m)$ for the
[adjacent determinant](negative-euler-homotopy.md#the-determinant).
This is (1) with $k=0$, since replacing $P$ by $T=P-G$ preserves
that determinant.

Let $-y_i$ be the roots of $P$, set $b_i=1/y_i$, and let $v_i$ be
twice the [backward residue](negative-euler-backward.md)
$g(\sqrt{b_i})/p'(\sqrt{b_i})$. By interlacing $v_i>0$ and
$$
 \frac{T(t)}{P(t)}=\sum_i\frac{v_i t}{t+y_i},\qquad
 \frac{J^\circ(t)}{P(t)}=\sum_i\frac{v_i f_i}{1+t/y_i},
 \qquad f_i=\frac{J^\circ(-y_i)}{G(-y_i)} .
$$
Indeed expand $zg/p=G/P$ by pairing the residues of $g/p$.
A possible central residue contributes to the constant part of
$G/P$, and $G(0)/P(0)=1$. The second identity follows by residues.

Use the [three-row moments](negative-euler-triples.md#the-theorem)
$\mu_j$ for $J^\circ,P,T$. Then
$$
 \mathcal R=G_r^\epsilon P_r
       \prod_{i<j}(b_i-b_j)^2\prod_i v_i>0,\qquad
 \frac{D_{k,e}}{\mathcal R}
    =\det\left(\frac{\mu_{i+j+e}}{P_r}\right)_{0\le i,j<k}.
$$
For odd $n$ subtract $cG$ from every selected $J$ at its own shift.
Those $G$ rows are present since $e+k-1\le r-k$, including shift
$r-1$ for $B_{r-1}$. The last column now has only the last entry
$G_r$, from shift $r-k$. Expand along it. In both parities replace
the remaining $G$ rows by $P=G+T$ at their matching shifts, then
append $P$ rows at shifts $r-k,\dots,r-1$ and extend to $2r$
columns. This preserves the row order and multiplies the reduced
determinant by $P_r^k$, since the old rows have degree at most
$2r-k-1$. These are exactly the rows in the
[extraction of moment minors](negative-euler-triples.md#extracting-the-moment-minors).
The factor in [formula (5)](negative-euler-triples.md#exact-signs-in-the-eulerian-case)
gains one $v_i$ per evaluation column and the final pivot $P_r$.
This also holds for $k=0$ with an empty moment determinant.
In particular $B_j/\mathcal R=\mu_j/P_r$ and
$$
  \mathcal R^{k-1}D_{k,e}=\det(B_{i+j+e})_{0\le i,j<k}.
$$

Define the Bézout matrix $K$ by its polynomial
$$
 K(t,z)=\frac{G(t)P(z)-P(t)G(z)}{z-t}.
$$
It is invertible since $K(-y_i,z)=G(-y_i)P(z)/(z+y_i)$
isolates the $i$th node upon evaluation at $z=-y_j$.
In ascending coefficient vectors,
$$
 K^{-1}[J^\circ]=(B_j/\mathcal R)_{0\le j<r}.
$$
Indeed it suffices to check this for $J^\circ=K(t,z)$ with
$z>0$, since these polynomials span by invertibility and Vandermonde.
Then $f_i=P(z)/(y_i+z)$, whose moments are
$\mu_j=P(z)z^j/\prod_i(y_i+z)=P_r z^j$ by partial fractions.

## A linear test and the full moment test

Set $Q_i(t)=G(t)/(1+a_i t)$ for each node of (3). For even $n$
this includes $Q_0=G$, of degree $r-1$. Substitution of (3) gives
$$
 K(t,z)=\sum_i w_i Q_i(t)Q_i(z),\qquad
 J(t)=cG(t)+\sum_i w_i q_i Q_i(t),\qquad
 q_i=\sum_{j=0}^{r-1}[t^j]Q_i(t)\frac{B_j}{\mathcal R}.          \tag{4}
$$
At a positive node $q_i=J(-1/a_i)/F(-1/a_i)$ by evaluating $J$
and $F$ at that pole. For even $n$ we also have
$q_0=[t^{r-1}]J/[t^{r-1}]F$ by comparing leading coefficients.

Already $B_0>0$ and $B_j\ge0$ for all other $j$ suffice for
$q_i>0$ and $q_i$ nonincreasing with $a_i$. Indeed each $Q_i$
has nonnegative coefficients and constant term one. For distinct $i,l$ the identity
$$
 Q_i-Q_l=(a_l-a_i)tG/((1+a_i t)(1+a_l t))
$$
gives the comparison. In particular $[t^d]J>0$ follows for even
$n$ by the formula for $q_0$.

Under all the strict determinant signs there is a positive moment
representation $B_j/\mathcal R=\sum_\ell\theta_\ell z_\ell^j$
with $\theta_\ell,z_\ell>0$. To see why endpoints can be avoided,
both Hankel matrices are positive definite when nonempty by
Sylvester's criterion. The vector therefore belongs to the interior
of the [closed moment cone](negative-euler-triples.md#from-moments-to-interpolation).
Subtract a small positive sum on $r$ distinct positive nodes and
represent the remainder by the theorem. Replace any zero or infinite
nodes by nearby positive finite ones, using normalized generators.
The resulting small error can be absorbed in the reserved positive
weights by Vandermonde invertibility.
Consequently
$$
 J^\circ(t)=\sum_\ell\theta_\ell K(t,z_\ell),\qquad
 f_i=\sum_\ell\theta_\ell\frac{P(z_\ell)}{y_i+z_\ell},\qquad
 q_j=\sum_\ell\theta_\ell\frac{G(z_\ell)}{1+a_jz_\ell}.          \tag{5}
$$
Here $i$ indexes poles of $G/P$ and $j$ poles of $P/G$, with
the additional zero node when $n$ is even.

For total nonnegativity take $U=G+uT$ with $u>0$.
For all $u>0$, $U$ has $r$ simple negative zeros, and $T/U$ has
the required expansion with positive weights. Indeed $T/G$ has
positive derivative between poles by (3), and $U=0$ corresponds to
$T/G=-1/u$. This gives one root in each bounded gap and the
rightmost interval, and also in the leftmost interval precisely
when $n$ is even. For $r=1$, $n=2$ this simply solves a linear
equation. The residues of $T/U$ there are negative.
At each root $-y$ of $U$, since
$G(t)U(z)-U(t)G(z)=u(z-t)K(t,z)$, the data for $J^\circ,U,T$ are
$$
 -\frac{J^\circ(-y)}{T(-y)}
    =\sum_\ell\frac{\theta_\ell U(z_\ell)}{y+z_\ell}.
$$
The three-row theorem gives total nonnegativity. Letting $u$ decrease
to zero and adding $cG$ to the first row in each triple gives
$\mathcal D$ for $c\ge0$. The latter operation is left multiplication
by a block diagonal totally nonnegative matrix.

Starting at the second row gives
repeated triples $G,T,tJ$. Within each triple multiply on the
left by the totally nonnegative matrix
$$
 \begin{pmatrix}1&0&0\\1&1&0\\1&2&1\end{pmatrix}.
$$
The resulting triples are $G,P,H$, so Cauchy–Binet proves the first
conclusion.

## Signs at the previous two sets of roots

Assume the linear signs in the introduction. By (4),
$$
 \frac{J(t)}{G(t)}=c+\sum_i\frac{w_i q_i}{1+a_i t}.
$$
Every finite residue is positive and the value at infinity
is positive. The ratio decreases strictly between poles when
$d>0$, so $J$ strictly interlaces $G$.

If $z\ne0$ is a root of $p$, set $Y=z^2$. By (3),
$\sum_i w_i/(Y-a_i)=1$. Choose a positive nonincreasing extension
$q(Y)$ of the values $q_i$. Then
$$
 \frac{J(-1/Y)}{G(-1/Y)}
   =c+Y\sum_i\frac{w_i q_i}{Y-a_i}
   \ \ge\ c+Yq(Y)>0 .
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

These signs also give the [two Wronskian inequalities](negative-euler-forward.md#how-the-two-proofs-meet).
The second is strict if $B_1>0$ for $n\ge4$.

## A coefficient implication for the short certificate

Use the [short polynomial certificate](negative-euler-bracket.md)
and write $G_j,L_j,M_j$ for coefficients in this section. We claim
$L_j>G_j$ for $1\le j\le d$ under the linear signs above, requiring
also $B_1>0$ if $d\ge2$. Indeed $A=L-G$ is uniquely determined
by $A(0)=0$, $\deg A\le d$ and
$$
 \frac{2A(1/a_i)}{G(1/a_i)}=\frac{J(-1/a_i)}{F(-1/a_i)}=q_i
 \qquad(a_i>0).
$$
The certificate identity gives this by evaluation at $-1/a_i$.
Conversely interpolation makes $2L(-t)P(t)-G(-t)H(t)$ divisible by
$G(t)$, giving the unique $M(-t)$ in that identity.

Let $G^{[k]}$ be the truncation of $G$ through degree $k$. Define
$$
 A_k(t)=\frac{(-1)^k}{t^k}\big(
     G(t)G^{[k]}(-t)-G(-t)G^{[k]}(t)\big),\qquad 0\le k<r .
$$
The numerator vanishes through degree $k$. Thus $A_k$ has zero
constant and degree at most $d$. For every $a_i>0$,
$$
 \frac{A_k(1/a_i)}{G(1/a_i)}
 =\sum_{l=0}^k(-a_i)^{k-l}G_l=[t^k]Q_i(t).
$$
Hence $2(L-G)=\sum_k(B_k/\mathcal R)A_k$ by uniqueness.

The coefficient of $t^j$ in $A_k$ vanishes for even $j+k$.
Otherwise it is
$$
 2\sum_{\substack{l\le k<s\\l+s=j+k}}(-1)^{k+l}G_l G_s.
$$
Match each negative term $(l,s)$ to $(l+1,s-1)$.
Indeed $l\le k-1$ and $s\ge k+2$ by parity.
The matched positive term is strictly larger in magnitude by
strict log-concavity of the coefficients of $G$.
This injection proves nonnegativity. For $1\le j\le d$ the sum
is nonempty at $k=0$ for odd $j$, and at $k=1$ for even $j$.
Thus $L_j>G_j$ follows already from the linear test with $B_1>0$
if $d\ge2$.

For $R=M-2L+G$ the same calculation gives
$$
 R=ctG+\sum_{k=0}^{r-1}\frac{B_k}{\mathcal R}
    (-1)^k t^{1-k}\big(F(-t)G^{[k]}(t)-G(t)F^{[k-1]}(-t)\big),
$$
where $F^{[-1]}=0$. Indeed the $k$th column of $K$ evaluated
at $-t$ is
$$
 [z^k]K(-t,z)=(-1)^k t^{-k}
     \big(F(-t)G^{[k]}(-t)-G(-t)F^{[k-1]}(-t)\big)
$$
by expanding $K(-t,z)=(zG(-t)F(z)+tF(-t)G(z))/(z+t)$.
Substitute in $R(t)G(-t)=tG(t)J(-t)-2t(L(t)-G(t))F(-t)$
and cancel.

## The first block in every degree under the forward test

For the actual Eulerian rows with $m\ge2$ and $n\ge3$, the linear
signs above, including $B_1>0$ when $d\ge2$, also imply
$$
 G_1 M_1-L_1^2>0
$$
in the short certificate. The proof uses two columns of the
recurrence in addition to the interpolation.

Write $A=G_1$, $B=G_2$ with missing coefficients zero,
$\rho=B/A^2$ and $r=n-1$. The pole ratios $q_i$ from (4) are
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
directly at integer values through $n=72$. In these ranges with
$n\ge3$, (4) and the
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
for m in 2 3 4 5; do OMP_NUM_THREADS=1 /tmp/check-differences 72 "$m"; done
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
