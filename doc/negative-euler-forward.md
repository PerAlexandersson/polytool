# Interlacing and positivity for forward differences

Write $\Delta\Gamma_n=\Gamma_{n+1}-\Gamma_n$. The first two
differences give an interlacing test for three consecutive rows.
The same recurrence also implies [positivity for differences of every order](#differences-of-every-order).
The latter result needs no root hypothesis.

The [forward determinants](negative-euler-differences.md) control
all minors of an infinite matrix. The [quadratic forms](negative-euler-bracket.md)
and [semidefinite kernel](negative-euler-kernel.md) give Turán
positivity. There is a common, weaker condition for the induction.
It has an exact interpretation as preservation of interlacing.

Use the [negative-lag recurrence](negative-euler-lag.md) and write
$$
 G=\Gamma_{n-1},\quad P=\Gamma_n,\quad H=\Gamma_{n+1},\qquad
 F=(P-G)/t,\qquad J=(H-2P+G)/t.
$$
Assume $n\ge3$ and that $g=z^{n-1}G(-1/z^2)$ and
$p=z^nP(-1/z^2)$ have simple real zeros and strictly interlace.
Put $d=\lfloor(n-1)/2\rfloor$ and assume $[t^d]J>0$.
Here $W(A,B)=A'B-AB'$.

## Two Wronskians

Call a pair $(U,V)$ ordered if both polynomials have positive
constant terms, all zeros are simple and negative, the roots strictly
interlace and the root nearest zero belongs to $V$.
**Theorem.** The following conditions are equivalent.

1. On the real line,
   $$
     W(G,J)>0,\qquad W(J,F)\ge0.                               \tag{1}
   $$
2. The ratio $J/G$ has positive residues at all zeros of $G$
   and is nonnegative at all zeros of $F$.
3. For every $s\ge0$ the pair
   $$
     (G+s tF,\ G+s tF+tJ)
   $$
   is ordered.
4. For every two-by-three matrix of rank two with nonnegative
   entries and minors and positive first column, its product with
   $(G,tF,tJ)^\top$ is an ordered pair.

In particular, for every $s>0$, $b\ge s$ and $c>0$, the transforms
of $G$, $G+s tF$ and $G+b tF+c tJ$ of respective degrees
$n-1,n,n+1$ strictly interlace in adjacent degrees. Taking
$(s,b,c)=(1,2,1)$ propagates strict interlacing to the next row.
Also $H-\lambda P+\mu G=(1-\lambda+\mu)G+(2-\lambda)tF+tJ$
has only real nonpositive roots whenever $\lambda\le2$ and
$\mu\ge\lambda-1$. For the boundary $\mu=\lambda-1$ take a limit.
See the [pencil theorem](negative-euler-pencil.md) for a sharper
bound under additional hypotheses.

### Proof

By the [partial fractions of the preceding pair](negative-euler-differences.md#from-determinants-to-interpolation),
$$
 \frac{F(t)}{G(t)}=c_F+\sum_{i=1}^d\frac{u_i}{1+a_i t},
 \qquad u_i>0,\qquad a_1>\cdots>a_d>0,
$$
where $c_F>0$ for even $n$ and $c_F=0$ for odd $n$.
Thus $F$ has $d$ or $d-1$ simple negative zeros, respectively,
all disjoint from the zeros of $G$. In particular
$F'(\xi)/G(\xi)<0$ at every zero $\xi$ of $F$.

At a zero $\eta$ of $G$ the residue of $J/G$ is
$W(G,J)(\eta)/G'(\eta)^2$. At a zero $\xi$ of $F$ the residue
of $J/F$ is $-W(J,F)(\xi)/F'(\xi)^2$, of sign opposite to
$J(\xi)/G(\xi)$. This proves that 1 implies 2.
Conversely, the polynomial part of $J/G$ is a positive constant
and that of $J/F$ is constant or linear with positive slope.
Differentiating their partial fractions and clearing denominators
proves 1. This also shows that it suffices to check (1) on the
negative half-line.

Under condition 2 the fractions $F/G$ and $J/G$ are both a
nonnegative constant plus terms $u/(1+a t)$ with $u,a>0$.
Consequently
$$
 W(tF,G)>0,\qquad W(tJ,G)>0,\qquad W(tJ,tF)=t^2 W(J,F)\ge0.     \tag{2}
$$
Indeed $(t/(1+a t))'=1/(1+a t)^2$, and at the poles clearing
denominators leaves a strictly positive term. Every combination
$U=A G+B tF+C tJ$ with $A>0$ and $B,C\ge0$ has simple negative
zeros. If $B+C>0$, the ratio $U/G$ increases strictly between
its poles, with one zero in each bounded interval and one between
the last pole and zero. There is also one to the left of the first
pole exactly when the linear coefficient at infinity is positive.
These exhaust the degree. If $B=C=0$ use the roots of $G$.

For the two outputs $U,V$ in 4, expand $W(V,U)$ by the column
pairs. It is the sum of the three expressions (2) multiplied by
the corresponding minors. At least one minor using the first
column is positive since the matrix has rank two and its first
column is positive. Thus $W(V,U)>0$. The ratio $V/U$ has strictly
negative residues at every zero of $U$. Its derivative is positive,
so $\deg V\ge\deg U$ by the leading terms at positive infinity.
Since each degree is $d$ or $d+1$, this proves the required order.

Condition 4 includes 3. Under 3, interlacing with the prescribed
order gives negative residues of the second polynomial divided by
the first, and a polynomial part with nonnegative slope. Thus
$$
 0<W(G+s tF+tJ,G+s tF)=W(tJ,G)+s t^2 W(J,F)
$$
on the real line. Taking $s=0$ and evaluating at each zero $\eta$
of $G$ gives $-\eta W(G,J)(\eta)>0$, which implies $W(G,J)>0$
everywhere by partial fractions. Letting $s$ grow gives
$W(J,F)\ge0$ off zero, hence also at zero by continuity.

For the stated transforms, use 4 with rows $(1,s,0),(1,b,c)$.
Their degrees in $t$ are $\lfloor n/2\rfloor$ and
$\lfloor(n+1)/2\rfloor$. A negative zero $t$ contributes the two
zeros $\pm\sqrt{-1/t}$, with an additional zero at the origin
for odd transform degree. This gives the claimed strict interlacing.
For the preceding pair, $G+s tF$ gives the monic transform
$(1-s)zg+sp$, whose values at the zeros of $g$ are $sp$.
The initial cases are $p_0=1$, $p_1=z$, $p_2=z^2-m$ and
$p_3=z^3-m(m+3)z$. At $n=2$ both $F=m$ and $J=m(m+1)$ are
constant, so no strict Wronskian test is needed.

## Interlacing after taking first differences

For every fixed real $m\ge2$ in all sufficiently large degrees,
and for all real $m\ge2$ through row 101, we have the following
simultaneous conclusions.

* For each $\lambda<1$ the polynomials
  $\Gamma_n-\lambda\Gamma_{n-1}$ have simple negative zeros and
  consecutive rows form ordered pairs, starting with the pair
  indexed by $n=2,3$ in the finite calculation.
* For $\lambda=1$ the same conclusion holds after removing the
  factor $t$, starting with the pair indexed by $n=3,4$.
  In particular the first differences, divided by $t$, strictly
  interlace in consecutive degrees.
* The upper endpoint is sharp. For $\lambda>1$ and even $n$ in
  these ranges the difference has a positive root, since the
  leading coefficient is positive and the constant is negative.

Indeed for $\lambda<1$ use the two rows
$$
 (1-\lambda,1,0),\qquad (1-\lambda,2-\lambda,1)
$$
in condition 4. Their ordered minors are
$(1-\lambda)^2,1-\lambda,1$. For $\lambda=1$ the two polynomials
after division are $F,F+J$. The strict sign
$W(F+J,F)=W(J,F)>0$ gives strict interlacing in the stated order
by the same residue argument. To see the root location directly,
$(F+J)/G$ has positive residues and a positive limit at infinity.
It has exactly $d$ simple negative zeros. The case $n=3$ starts
with constant $F$ and linear $F+J$. For $n=2$ and $\lambda<1$,
subtracting the same multiple of the previous row gives two linear
polynomials with common constant $1-\lambda$ and respective
slopes $m$ and $m(m+3-\lambda)>m$.

Equivalently, on the monic side the sequences
$$
 \frac{p_n(z)-\lambda z p_{n-1}(z)}{1-\lambda}
 \quad(\lambda<1),\qquad
 z p_{n-1}(z)-p_n(z)\quad(\lambda=1)
$$
have simple real roots and strictly interlace between consecutive
indices. The second sequence has degree $n-2$. The sign at
$\lambda=1$ makes its leading coefficient positive.

The eventual assertion uses the
[second difference lemma and quotient bound](negative-euler-bracket.md#interlacing-of-the-second-difference-in-large-degree)
and the implication below. The finite proof is independent of
the asymptotic argument.

## How the two proofs meet

The [quotient bound](negative-euler-bracket.md#the-second-difference-and-a-quotient-bound)
at $\tau=1$ gives $J(\eta)/F(\eta)>0$ at every zero $\eta$ of $G$.
This gives the first sign in 2. At a zero $\xi$ of $F$,
$$
 P(\xi)^2-G(\xi)H(\xi)=-\xi G(\xi)J(\xi).
$$
Hence strict Turán positivity gives the second sign strictly.
The leading sign $[t^d]J>0$ follows from the same quotient lemma.
The [kernel criterion](negative-euler-kernel.md) supplies these
hypotheses as well.

The [linear version of the forward test](negative-euler-differences.md#signs-at-the-previous-two-sets-of-roots)
gives the first sign directly. In its notation, if $\xi=-1/Y$
is a zero of $F$ then $\sum_i w_i/(Y-a_i)=0$. Include the zero
node when $n$ is even. For any nonincreasing extension $q(Y)$
of the pole data,
$$
 \frac{J(\xi)}{G(\xi)}
   =c+Y\sum_i w_i\frac{q_i-q(Y)}{Y-a_i}\ge c .
$$
Here $c>0$ for odd $n$. For even $n\ge4$ equality would
force every $q_i$ equal, so $J$ would be proportional to $F$.
That would make the rows $tJ$ and $T=tF$ proportional in the
determinant $D_{1,1}$. Thus the linear signs give $W(J,F)\ge0$,
strictly if $B_1=D_{1,1}>0$. In particular the full determinant
test and the Turán argument with the quotient bound both give
strict positivity on the real line. For $n=3$ this follows
directly since $F$ is constant and $J$ is linear.

## Two Bézout matrices

The Wronskian inequalities have a matrix formulation that connects
three calculations. The first columns control growing leading
blocks, the highest powers of $m$ supply a starting point for
deformation, and the first gamma columns determine both initial
diagonal entries.

Let $B(A,C)$ be
the $d$-by-$d$ coefficient matrix of
$$
 \frac{A(x)C(y)-A(y)C(x)}{x-y}
$$
in ascending powers of $x$ and $y$. Then (1) is equivalent to
$$
 B(G,J)\succ0,\qquad B(J,F)\succeq0.
$$
In the strict case **all minors of both matrices are positive**.
Thus one may also test strictness using just the leading principal
minors. This uses the same evaluation argument as the
[Bézout test for one row](negative-euler-bezout.md).

Indeed the diagonal evaluation of this polynomial is $W(A,C)$,
giving one implication. Conversely $G$ and $J$ have simple negative
roots under (1), the latter by the strictly decreasing ratio $J/G$
with positive residues and positive limit at infinity. For either
pair $(A,C)=(G,J),(J,F)$ write $A=A(0)\prod_i(1+a_i t)$,
$a_1>\cdots>a_d>0$. The residue of $C/A$ at $-1/a_i$ is
$v_i=W(A,C)(-1/a_i)/A'(-1/a_i)^2\ge0$. Taking partial fractions gives
$$
 B(A,C)=Q\operatorname{diag}(a_i^2 v_i)Q^\top,\qquad
 Q_{ji}=[t^j]\frac{A(t)}{1+a_i t}.
$$

Every minor of $Q$ is positive. For $k$ selected columns, remove
their common factors $A(0)\prod_{i\text{ unselected}}(1+a_i t)$.
The resulting square coefficient matrix in degrees $0,\ldots,k-1$
has determinant $\prod_{i<j\text{ selected}}(a_i-a_j)>0$, by evaluation
at the $k$ poles and the Vandermonde formula. Restoring each factor
amounts to multiplication by a lower bidiagonal matrix with positive
diagonal and subdiagonal. In the Cauchy–Binet expansion for selected
row indices $j_1<\cdots<j_k$ the path of row indices after $h$
factors given by $\min(j_i,i-1+h)$ contributes positively, since
each index stays or increases by one. All other terms are nonnegative.
Cauchy–Binet now proves the assertions about both Bézout matrices.

### Growing principal blocks without a root hypothesis

**Theorem.** For $q\ge1$ and $n\ge64(q+1)^2$ both Bézout matrices
have positive definite leading blocks of order $q$ for every
real $m\ge2$. Every minor of either block using its first $k$ rows
and any $k$ columns has nonnegative coefficients in $m-2$ and
positive constant term. By symmetry this also holds for the first
$k$ columns and arbitrary rows. No interlacing assumption is needed.

The key is a general identity. For $0\le j_1<\cdots<j_k<q$ the
minor of $B(A,C)$ on rows $0,\ldots,k-1$ and these columns
equals the determinant with coefficient rows
$$
 C,A,tC,tA,\ldots,t^{k-1}C,t^{k-1}A
$$
on the columns
$$
 0,1,\ldots,k-1,\ k+j_1,\ldots,k+j_k .
$$
For $k=1$ this gives $C_0 A_{j_1+1}-A_0 C_{j_1+1}$.

Indeed, write $B_i(t)$ for row $i$ of the Bézout matrix as a
polynomial. Expanding in the first variable at zero gives
$$
 t^k B_i(t)=\sum_{l=0}^i t^{k-1-i+l}(C_l A(t)-A_l C(t)).
$$
Group the $C$ rows first and reverse the $A$ rows. The two
permutations together have positive sign. Replace the reversed
$A$ rows by $t^k B_i(t)$ for $0\le i<k$ in increasing order.
The determinant acquires a factor $C_0^k$ by triangularity. The
first $k$ columns now have top block of determinant $C_0^k$ and
zero lower block. Cancelling proves the identity, also when
$C_0=0$ by polynomial continuation.

For $B(G,J)$ the rows in this identity are a subsequence of the
[forward matrix](negative-euler-differences.md). For $B(J,F)$
shift all rows and columns up one degree, giving the rows
$tF,tJ,t^2F,t^2J,\ldots$ in the same matrix. Both choices use
only columns $0,\ldots,2q$. The
[initial column theorem](negative-euler-differences.md#arbitrarily-many-columns-in-large-degree)
applies with $\ell=2q+1$. The sorted diagonal is supported in both
cases, since row $i$ starting at zero has minimum column
$\lfloor i/2\rfloor$ before the common shift and its assigned
column is at least $i$. In the proof of that theorem each sorted
block determinant therefore has positive constant term, and the
block expansion bounds the whole determinant below by a positive
multiple of their product. This proves the coefficient assertion.
Sylvester's criterion gives positive definiteness.

The size $q$ here grows as $\sqrt n$. The full Wronskian test
would follow from positive definiteness through order
$\lfloor(n-1)/2\rfloor$.

### Highest parameter coefficients in every degree

Both Bézout matrices have positive definite highest coefficient
matrices as polynomials in $m$. In fact these coefficient matrices
are strictly totally positive. Their parameter degrees are
$2n-2$ and $2n-1$, respectively, so the two tests have the same
leading signs at every shift $m=c+u$.

Write $E_j=[m^{j-1}]\Gamma_j$ for $j\ge2$.
The [leading coefficient argument](negative-euler-leading.md#first-variation)
gives
$$
 Z=z^2,\qquad t=\frac{Z-1}{4Z},\qquad
 Q_j(z)=2^j z^j E_j(t),\qquad Q_{j+1}=(z^2-1)Q_j'.
$$
In particular $E_j$ has degree $\lfloor j/2\rfloor$ with all its
roots simple and nonpositive. Indeed, $Q_j$ has $\lfloor j/2\rfloor$
positive roots including $1$, and $t$ is strictly increasing on
$z>0$. The root at $t=0$ comes from $z=1$, and $E_j'(0)=1$
by the first gamma column. Thus its leading coefficient is positive.
By bilinearity the desired highest coefficients are
$$
 B(E_{n-1},E_{n+1}/t),\qquad B(E_{n+1}/t,E_n/t).
$$

For the second matrix the roots of $E_{n+1}/t$ correspond to
positive interior zeros $s$ of $Q_{n+1}$. The residues of
$E_n/E_{n+1}=2z Q_n/Q_{n+1}$ are strictly positive there, since
$Q_{n+1}'(s)/Q_n(s)>0$ at the critical points of $Q_n$ and
$dt/dz>0$. For the first matrix the quotient is
$$
 \frac{E_{n+1}}{t E_{n-1}}=\frac{Q_{n+1}/Q_{n-1}}{Z-1}.
$$
Its residue at $t=0$ is one. At the positive interior roots
of $Q_{n-1}$ the numerator has strictly negative residues in $Z$.
Indeed the leading coefficient argument gives nonpositive residues
for $R_j(Z)=Q_{j+2}/Q_j$ and its linear polynomial part has positive
slope. Thus $R_j'(Z)>0$ away from the poles. For $j\ge3$, at any
positive interior root $s$ of $Q_j$ we have
$$
 Q_{j+2}(s)=2s(s^2-1)R_{j-1}'(s^2)Q_{j-1}(s)\ne0
$$
by differentiating $Q_{j+1}=R_{j-1}(z^2)Q_{j-1}$.
There are no such roots for $j=2$. Dividing by $Z-1<0$ gives
strictly positive residues, as required.

The same partial fraction factorization proves the matrix claims.
To allow the zero root, write $A=a\prod_i(t+b_i)$ with
$0\le b_1<\cdots<b_d$ and $a>0$, using columns $A/(t+b_i)$ and
weights equal to the residues. The Vandermonde argument gives
nonnegative minors for these columns. For every size one may choose
a column set containing $b_1$, so all omitted factors have positive
constant term. Every minor on that set of columns is then positive.
This suffices for strict positivity in the Cauchy–Binet expansion.

### Two determinants on a parameter interval

For a fixed $n\ge3$, both matrices are positive definite for
every $m\ge2$ if and only if
$$
 \det B(G,J)\det B(J,F)\ne0\qquad\text{for all }m\ge2 .
$$
Indeed their leading matrices are positive definite by the preceding
argument. As $m$ decreases the first loss of positive definiteness
would require a zero eigenvalue. The identity above expresses
each determinant by $2d$ consecutive rows of its own two-row
coefficient matrix.

In particular, nonvanishing in every degree would suffice to prove
strict interlacing in every degree. Start with $p_2,p_3$ and
induct. There is no separate leading sign to verify for this
criterion. When $n$ is odd, the final diagonal entry of $B(J,F)$
is $[t^d]J\cdot[t^{d-1}]F$ with the second factor positive by
the preceding interlacing pair. When $n$ is even, $F$ has degree
$d$ and positive coefficients. The inequality $W(J,F)>0$ makes
$J/F$ increasing on $[0,\infty)$. Since $J(0)=m(1+m)^{n-1}>0$,
the ratio has a positive limit at infinity. Either way
$[t^d]J>0$, so the Wronskian induction applies.

This is a sufficient criterion for the original problem. The
[adjacent determinant](negative-euler-homotopy.md) instead tests
a collision of just two consecutive rows.

### The first diagonal entry in every degree

There is also a sign in all parameter degrees. In both matrices
the entry at $(0,0)$ has nonnegative coefficients in $m-2$ with
strictly positive constant term.

Use the [first two gamma columns](negative-euler-pencil.md#an-obstruction-in-every-degree).
Set $r=n-1$, $b=1+m$, $c=1+2m$, $A_r=[t]G$, $B_r=[t^2]G$,
$D_r=\Delta B_r$ and $M_r=D_{r+1}-bD_r$. Then
$$
 W(J,F)(0)=(b^r-1)M_r-mD_r .
$$
The series (3) in the column argument give $M_{i+1}\succeq bM_i$
coefficientwise in $m-2$ for $i\ge2$, and each $M_i$ has positive
constant term. Therefore
$mD_r=\sum_{i=2}^{r-1}m b^{r-1-i}M_i\preceq(r-2)M_r$,
which suffices.

For $W(G,J)(0)=mb^r A_r-\Delta^2 B_r$ the same series give
$$
 \sum_{r\ge2}\frac{mb^r A_r-\Delta^2 B_r}{m}z^{r-2}
 =\frac{S(z)}{(1-z)(1-bz)(1-b^2z)(1-cz)},
$$
where
$$
 S(z)=m^3-m+2+b(m^3+m-4)z+b(m^4-m^3+2m+2)z^2
       +\frac{m^3(m-1)b^2 z^3}{1-bz}.
$$
Indeed, the two terms before subtraction on the left give
$b^2 F_1(bz)$ and $(1-z)^2F_2(z)/m$, with the
[column series](negative-euler-gamma.md#a-recurrence-for-each-column)
$F_1,F_2$. All coefficients on the right are nonnegative in $m-2$,
and at $m=2$ every power of $z$ has positive coefficient.

## Exact checks

For every real $m\ge2$ and $3\le n\le100$, both Wronskians are
strictly positive on the whole real line, and $[t^d]J>0$.
In fact each coefficient in $m-2$ is nonnegative as a function
of real $t$, and the constant coefficient is strictly positive.
The [integer checker](../scripts/check-negative-euler-turan.cpp)
uses the same [Bernstein subdivision](negative-euler-turan.md#finite-proof-on-the-parameter-ray)
on the negative axis as for Turán, with degree bound $2d-2$ in $t$
and $2n-1$ in $m$. Equal highest powers in a Wronskian cancel.
On $t\ge0$ the checker verifies the signs coefficientwise.
The negative half-line required 873832 subdivisions.

```sh
c++ -O3 -std=c++17 -fopenmp scripts/check-negative-euler-turan.cpp -lgmpxx -lgmp -o /tmp/check-turan
/tmp/check-turan 101 --wronskians
```

The degree limit in the command refers to the successor.
Thus the induction reaches row 101.

The stronger coefficientwise matrix question is whether every
coefficient in $m-2$ of each Bézout matrix, up to its stated
degree, is positive definite. The checker verifies this for
$3\le n\le50$. It divides the antisymmetric numerator by $x-y$
and tests the leading principal minors by fraction-free elimination.

```sh
/tmp/check-turan 51 --bezout
```

## Differences of every order

Write $s=x+y$, $p=xy$ and $A_n=s^n\Gamma_n(p/s^2)$ for the
[Eulerian rows with negative lag](negative-euler-lag.md).
With $\Delta$ the forward difference in $n$, put
$$
 B_{n,k}=s^{n+k}\Delta^k\Gamma_n(p/s^2)
      =\sum_{j=0}^k\binom kj(-s)^{k-j}A_{n+j}.
$$
In particular $B_{n-1,2}/p$ is the homogeneous lift of the
[second difference](negative-euler-bracket.md#the-second-difference-and-a-quotient-bound).

**Theorem.** For all $n,k\ge0$ the polynomials $B_{n,k}$ have
nonnegative coefficients in $x,y,m-2$. In addition, for
$m_0=3/2+\sqrt2$ every $\Delta^k\Gamma_n(t)$ has nonnegative
coefficients in $t,m-m_0$. For $1\le j\le(n+k)/2$ the coefficient
of $t^j$ is strictly positive at $m=m_0$.

### Ordinary coefficients

Use the [positive pair](negative-euler-turan.md#the-turán-polynomial-as-a-rayleigh-difference)
$V_n=(F_n,R_n)^\top$ on setting all pairs equal, so that $F_n=A_n$.
In this specialization $X=\partial_x$, $Y=\partial_y$. Then
$V_0=(1,0)^\top$ and $V_{n+1}=(sI+D)V_n$ with
$$
 \begin{aligned}
 D_{11}&=p(X+Y),\\
 D_{12}&=p,\\
 D_{21}&=(m-2)(1+xX+yY+pXY)+(2m-2)(xY+yX)\\
       &\quad +(m-1)p(X^2+Y^2),\\
 D_{22}&=(m-2)s+(m-1)p(X+Y).
 \end{aligned}
$$
In particular these entries have nonnegative coefficients in
$x,y,m-2,X,Y$ with all derivatives acting to the right.

For fixed $n$, form
$$
 U(z)=e^{-sz}\sum_{r\ge0} V_{n+r}\frac{z^r}{r!}.
$$
Its first component is $\sum_{k\ge0} B_{n,k}z^k/k!$. Differentiation
in $z$ cancels $sI$ and gives
$$
 U'(z)=D(x,y,X+z,Y+z)U(z).
$$
Indeed $e^{-sz}Xe^{sz}=X+z$ and similarly for $Y$.
Since $U(0)=V_n$ has nonnegative coefficients, induction in $k$
proves the ordinary coefficient assertion.

### Gamma coefficients

It suffices to treat the differences at zero since
$$
 \Delta^k\Gamma_n=\sum_{i=0}^n\binom ni\Delta^{k+i}\Gamma_0.
$$
Write $F_j$ for the column series in the
[gamma positivity proof](negative-euler-gamma.md#a-recurrence-for-each-column).
The binomial transform gives
$$
 R_j(w)=\sum_{k\ge2j}[t^j]\Delta^k\Gamma_0(t)w^{k-2j}
   =\frac{F_j(w/(1+w))}{(1+w)^{2j+1}}.                        \tag{3}
$$
We will prove that each $R_j$ has nonnegative coefficients in
$w,m-m_0$, strictly positive in every power of $w$ at $m=m_0$
when $j\ge1$. The first two columns are $R_0=1$, $R_1=m/(1-mw)$.

Use $q=1+1/\sqrt2$, $\alpha=(1+\sqrt2)/2$, $d_j=2+2\alpha j$,
$W_j=1-(j+1)z/2$ and $H_j,K_j$ as in the
[transfer formulas](negative-euler-gamma.md#two-auxiliary-series).
Write a tilde for substitution $z=w/(1+w)$.
First $F_1=m/((1-z)^2(1-(1+m)z))$, so
$$
 \widetilde H_1=\frac{m}{(1-mw)(1+w)^{\sqrt2}},\qquad
 \widetilde K_1=\frac{m-q+mqw}{(1-mw)(1+w)^{\sqrt2}} .
$$
The logarithm of the reciprocal of the common denominator has
coefficient $(m^r+\sqrt2(-1)^r)/r$ in degree $r\ge1$, positive
coefficientwise in $m-m_0$. This proves both starting signs.

We verify that the transfer preserves these signs for $k\ge2$.
Put $b=(k-1)/2$, $c=(k-2)/2$ and use the notation
$W=W_{k-1}$, $V=W_k$, $C=(1-(1+mk)z)/(VW)$,
$D=V^{d_k}/((1-(1+mk)z)W^{d_{k-1}})$. Then
$$
 \begin{aligned}
 1-\widetilde C&=\frac{(mk-1-b-c)w+(bc+mk)w^2}{(1-bw)(1-cw)},\\
 \widetilde{WD}
   &=\frac{(1-bw)^{d_k}}{(1-mkw)(1-cw)^{d_{k-1}-1}(1+w)^{2\alpha}} .
 \end{aligned}
$$
The first expression has nonnegative coefficients. For the second,
$r[w^r]\log\widetilde{WD}$ equals
$$
 (mk)^r-d_k b^r+(d_{k-1}-1)c^r+2\alpha(-1)^r.
$$
Only the constant coefficient in $m-m_0$ requires a check. Since
$m_0k-d_k b+(d_{k-1}-1)c=2\alpha$, the expression vanishes
at $r=1$. At $r\ge2$ and $k\ge3$ use the tangent to $x^r$ at
$b$ for both $m_0k$ and $c$. The lower bound is
$$
 2\alpha\big(r b^{r-1}+(r-1)b^r+(-1)^r\big)>0
$$
since $b\ge1$. For $k=2$ use $b=1/2$, $c=0$ and $2m_0>5$.
Thus $\widetilde{WD}$ and $\widetilde D=\widetilde{WD}(1+w)/(1-cw)$
have nonnegative coefficients.

Now repeat the proof of the lower bound following (3) of the transfer
formulas, using $1-\widetilde C\ge0$ in place of $1-C\ge0$.
Every derivative $H'(z)$ becomes $(1+w)^2\widetilde H'(w)$,
and likewise for $K$. All coefficients in this lower bound are
therefore nonnegative, giving the induction on $\widetilde H_k$
and $\widetilde K_k$. The term multiplying $\widetilde H_{k-1}$
gives $\widetilde H_k(0)>0$ at $m=m_0$.

For $j\ge3$ recover
$$
 R_j=\frac{(1+w)^{d_j-2j-1}}{(1-(j-1)w/2)^{d_j}}\,\widetilde H_j.
$$
The logarithm of the prefactor has strictly positive coefficients
in every positive degree, since $(j-1)/2\ge1$ and
$0<d_j-2j-1<d_j$. Finally the column recurrence gives
$$
 R_2=\frac{2m}{(1+w)(1-2mw)}
          \left(\frac{m^2+m}{(1-mw)^2}-1\right).
$$
The logarithm of $1/((1+w)(1-2mw))$ has positive coefficients in
every positive degree, coefficientwise in $m-m_0$. The factor in
parentheses has strictly positive coefficients in every degree at
$m=m_0$ and nonnegative coefficients in $m-m_0$. This completes the proof.

In particular, at every $m\ge m_0$ each nonconstant forward
difference with $k\ge1$ has a simple zero at zero and is strictly
positive for $t>0$. These signs do not yet establish interlacing.
