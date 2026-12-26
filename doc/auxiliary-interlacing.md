# Discovering auxiliary interlacing sequences

The Rust route `auxiliary_interlacing` reconstructs a simpler family from
the input and proves an identity for every index. Discovery uses only
the recurrence and seeds. The examples below illustrate each method.

| Input | Recovered family | Conclusion |
| --- | --- | --- |
| A130749 | Motzkin polynomials with the same weights at every height | Simple negative roots and strict interlacing |
| A142706 | Eulerian polynomials whose derivatives are the supplied rows | Simple negative roots and strict interlacing |
| A111595 | Hermite polynomials before squaring | Nonnegative roots, with double roots away from zero |
| A080721, A108558 | [Legendre and even binomial perturbations](perturbed-binomial.md) | Negative roots, with one double root in degree two |
| A208513 | [Chebyshev level sets](rational-interlacing.md) | Simple roots in $(-4,0)$ |
| A210039, A277513 | [Even binomial sections with a term removed](rational-interlacing.md) | Simple negative roots and alternation, allowing degree plateaus |
| A225678, A291977 | [Eulerian gamma polynomials](real-substitutions.md) | Simple real roots |
| A118433 | [Real parts of complex powers](real-substitutions.md) | Simple real roots |
| A046741, A100898, A101350 | [Matching polynomials with two distinguished vertices](matching-system.md) | Simple negative roots. Consecutive rows interlace for the two one-vertex extensions. |
| A119307 | [Gamma expansion using Fibonacci and Pascal rows](gamma-identity.md) | Simple negative roots and strict interlacing |
| A176331 | [Signed binomial sum compared with Legendre polynomials](signed-binomial.md) | Simple negative roots |
| A101919, A101920, A257142 | [Narayana transforms and Schröder paths](schroeder-narayana.md) | Simple negative roots. Strict interlacing for A257142. |
| A104416 | [Diagonals of the Stirling triangle](diagonal-stirling.md) | Nonnegative roots and weak interlacing |
| A110319 | [RNA rows and a common coefficient multiplier](rna.md) | Weak interlacing and simple negative roots away from zero |
| A132014 | [A differential operator on monomials](finite-symbol.md) | Nonnegative roots and weak interlacing |
| A136716 | [Alternating Eulerian steps](parity-euler.md) | Weak interlacing and simple negative roots away from zero |
| A173882, A174148 | [Two weights on binomial cubes](binomial-cube.md) | Negative roots in both cases. Weak interlacing for A173882. |
| A177970 | [Even binomial sections with a geometric sum removed](perturbed-cosine.md) | Simple negative roots and strict interlacing |
| A184366 | [Constant rows with one exceptional zero](finite-symbol.md#constant-rows-with-an-exceptional-zero) | Nonzero constants only after skipping the initial segment through the zero row |
| A187660 | [Alternating combinations of adjacent Chebyshev polynomials](periodic-chebyshev.md) | Simple real roots |
| A319251 | [Differences of Narayana polynomials](narayana-difference.md) | Simple negative roots and strict interlacing |

## Motzkin paths with different weights at height zero

Let $t_0,t_1,c>0$ and $b_0,b_1\ge0$. Give a horizontal step at
height zero weight $T=t_0+t_1 x$ and a horizontal step at positive
height weight $A=T+B$, where $B=b_0+b_1 x$. Give an up step weight
one and a down step weight $C=cx$. Let $P_n(x)$ be the sum of weights
of length-$n$ Motzkin paths returning to height zero and staying
nonnegative.

**Theorem.** Suppose
$$
c\ \ge\ \left(\sqrt{b_0 t_1}-\sqrt{b_1 t_0}\right)^2.
$$
Then $P_n$ has $n$ simple negative zeros, and $P_{n-1}$ strictly
interlaces $P_n$ for every $n\ge1$.

The inequality says exactly that $\Delta(x)=BT-C$ is nonnegative
for $x<0$. Indeed
$$
\Delta(-y)=b_0t_0+(c-b_0t_1-b_1t_0)y+b_1t_1y^2.
$$
Divide by $y$ and take the infimum over $y>0$. This also covers a
vanishing constant or quadratic coefficient. The checker uses only
rational arithmetic. In particular, if $B$ is a nonnegative multiple of
$T$, then every $c>0$ works. No search for the individual zeros of
the path polynomials is needed.

Let $F_n$ denote the same sum with horizontal weight $A$ at all
heights. First-return decomposition gives the ordinary generating
functions
$$
F=1+AzF+Cz^2F^2,\qquad
G=\sum_{n\ge0}P_n z^n=\frac1{1-Tz-Cz^2F}=\frac{F}{1+BzF}.
$$
Consequently
$$
(B-\Delta z)G=B+CzF,\qquad
B P_n-\Delta P_{n-1}=C F_{n-1}\quad(n\ge1). \tag{*}
$$

Both sequences have degree $n$ and positive leading and constant
coefficients. In fact only the path consisting of horizontal steps
contributes to either endpoint coefficient. Put $D_2=A^2-4C$.
The quadratic equation gives $F_0=1$, $F_1=A$ and
$$
(j+3)F_{j+1}=(2j+3)A F_j-jD_2F_{j-1}\quad(j\ge1).
$$
For instance, compare coefficients of the differential equation
$2D S'=D'S$ for $S=1-Az-2Cz^2F$ and $D=S^2=1-2Az+D_2z^2$.
Since $D_2>0$ on $x<0$, the signs of $F_{j+1}$ at the zeros of $F_j$
are opposite those of $F_{j-1}$. These signs, together with the
endpoint signs, give strict interlacing and simple negative zeros
by induction.

First assume $\Delta>0$ on the negative axis. The crucial point
is to compare $P_n$ and $F_n$ at the zeros of $F_{n-1}$.

### A polynomial sign test for the auxiliary sequence

Fix a real number $u$. Let $Y$ be the formal power series with zero
constant term satisfying
$$
Y=z(1+uY-Y^2),\qquad U=\frac{Y}{1+hY}.
$$
Write $f_n=[z^{n+1}]Y$ and $W_n(h)=[z^{n+1}]U$ for $n\ge0$.
In particular $W_n$ is a polynomial in $h$ and $W_n(0)=f_n$.

**Lemma.** Let $n\ge1$, $f_{n-1}=0$ and $f_n\ne0$. Then
$$
\frac{W_n(h)}{f_n}>0\qquad\text{whenever }1+uh-h^2>0.
$$

**Proof.** Put $d=1+uh-h^2$. Multiplying by $1+hY$ and using the
equation for $Y$ gives $hU=dzU+hz-zY$. Thus
$$
hW_n=dW_{n-1}-f_{n-1}. \tag{1}
$$
A second identity, involving only differentiation in $h$ at the
coefficient level, is
$$
(n+2)f_n=
[2+n(1-h^2-uh)] W_n
+n h(u^2+4) W_{n-1}
+h(1+h^2) W_n'. \tag{2}
$$
To verify it, differentiate the equation for $Y$ and substitute
$$
zY_z=\frac{Y(1+uY-Y^2)}{1+Y^2},\qquad
z^2Y_z=\frac{Y^2}{1+Y^2},\qquad
U_z=\frac{Y_z}{(1+hY)^2},\qquad U_h=-U^2
$$
into
$$
(z\partial_z+1)Y
=2U+(1-h^2-uh)(z\partial_z-1)U
+h(u^2+4)z^2U_z+h(1+h^2)U_h.
$$
After multiplication by $(1+Y^2)(1+hY)^2$, both sides are
$(2Y+uY^2)(1+hY)^2$. Taking $[z^{n+1}]$ yields (2).

The set $d>0$ is an interval containing $0$. If $W_n$ vanishes
anywhere in it, (1) gives $W_{n-1}=0$ there. Equation (2) then gives
$$
h\frac{W_n'(h)}{f_n}=\frac{n+2}{1+h^2}>0 .
$$
Choose a zero $h_*$ of smallest absolute value in this interval.
The polynomial $p(r)=W_n(rh_*)/f_n$ satisfies $p(0)=1$,
$p(r)>0$ for $0\le r<1$ and $p(1)=0$, so $p'(1)\le0$.
This contradicts the displayed inequality, for either sign of $h_*$.
This proves the lemma.

### Transferring interlacing

Suppose $F=1+AzF+Cz^2F^2$, $P=F/(1+BzF)$, with coefficients
$F_j=[z^j]F$ and $P_j=[z^j]P$. At a negative root $s$ of
$F_{n-1}$, suppose $C(s)<0$, $F_n(s)\ne0$ and
$\Delta(s)=B(s)(A(s)-B(s))-C(s)>0$.
Set $v=\sqrt{-C(s)}$, $u=A(s)/v$ and $h=B(s)/v$. Substitution gives
$F_j(s)=v^j f_j$ and $P_j(s)=v^j W_j(h)$, while
$1+uh-h^2=\Delta(s)/v^2$. Hence $P_n(s)/F_n(s)>0$.
This is the sign comparison needed to transfer strict interlacing
from $F_{n-1},F_n$ to $F_{n-1},P_n$.

In detail, these signs and the two endpoint signs give a zero of
$P_n$ in every interval of the negative ray cut out by $F_{n-1}$.
This accounts for all $n$ roots with multiplicity one. At any such
root $s$ of $P_n$, equation (*) gives
$$
\frac{P_{n-1}(s)}{P_n'(s)}
=\frac{-C(s)}{\Delta(s)}\frac{F_{n-1}(s)}{P_n'(s)}>0.
$$
Thus the zeros of $P_{n-1}$ strictly interlace those of $P_n$.

**Equality.** Increasing $c$ by any $\epsilon>0$ makes the condition
strict. Taking the coefficientwise limit preserves weak interlacing,
since the degrees and endpoint coefficients stay fixed. Suppose $n\ge2$ and $s$
were a common zero of $P_n,P_{n-1}$. Necessarily $s<0$, and (*) gives
$F_{n-1}(s)=0$. If $\Delta(s)>0$, the sign lemma excludes $P_n(s)=0$.
If $\Delta(s)=0$ then $B(s)\ne0$ and (*) one step earlier gives
$B(s)P_{n-1}(s)=C(s)F_{n-2}(s)\ne0$ by strict interlacing of the
auxiliaries. The case $n=1$ is immediate. Hence there are no common
zeros. Any repeated zero would force a common zero by weak interlacing.
This proves the theorem, including equality.

For example, $T=1+2x$, $B=2+x$, $C=x$ gives
$\Delta=2(1+x)^2$. Here $F_{2j-1}(-1)=P_{2j}(-1)=0$ for $j\ge1$,
while $P_{2j-1}(-1)\ne0$. Requiring strict interlacing with the
auxiliary sequence would lose this example.

### How the checker discovers the parameters

Suppose the first supplied polynomial has index $s$ and degree $m$. Let
$R_{s+i}=\eta P_{m+i}$ for a single unknown nonzero multiplier $\eta$.
The checker tests this ansatz on four consecutive rows, generating
missing rows from the rule. Write $a_i=[x^i]A$ for $i=0,1$.
Consecutive constant and leading coefficient ratios give $t_0,t_1$.
For $u_i=[x]R_{s+i}$, put
$$
d_i=u_{i+2}-2t_0u_{i+1}+t_0^2u_i.
$$
Then $d_i=\eta c a_0^{m+i}$. Indeed,
$$
[x]G=\frac{t_1z}{(1-t_0z)^2}
     +\frac{cz^2}{(1-t_0z)^2(1-a_0 z)}.
$$
Consequently $a_0=d_1/d_0$, $\eta=R_s(0)/t_0^m$ and
$c=d_0/(\eta a_0^m)$. Reversing each row at its own degree
interchanges the two endpoint parameters of $T$ and of $A$,
leaving $c$ unchanged. This follows by swapping the two coefficients
of every horizontal weight and noting that each up-down pair
contributes one power of $x$ and two steps. The same calculation on
the reversed rows gives $a_1$ and checks $c,\eta$ independently.

### Certifying the operator

Recompute all supplied seeds by first-return decomposition.
To certify every subsequent row use the identity
$$
G=\frac{1-(A-2B)z-\sqrt D}{H},\qquad H=2z(B-\Delta z).
$$
The square root has constant term one. Even for $B=0$ the denominator
is a nonzero polynomial. If the first absolute input index is $s$,
replace every term $n^i x^j \partial_x^d R_{n-k}$ of the recurrence
at absolute output $n$ by
$$
x^j(z\partial_z+s-m)^i\left(z^k\partial_x^d G\right).
$$
Here $R_{n-k}$ denotes the row at absolute index $n-k$. In particular
the index operator acts **after** multiplication by $z^k$.
The common row multiplier cancels.

More generally the same checker accepts a proposed
$G=(U+V\sqrt D)/H$ with bivariate polynomial data.
For a rational function it takes $V=0$ and $D=1$.
Separate the rational and square root terms. After $p$ differentiations
a common denominator is $H(HD)^p$. The Rust checker requires the
radical numerator of the residual to vanish identically. Exact
bivariate division must leave a polynomial in $z,x$ of $z$-degree
less than $m+q$, where $q$ is the number of seeds. Therefore every coefficient in
the rule range vanishes. The scalar leading factor of the recurrence
must be nonzero on this entire integer range, which gives uniqueness.

The search requires $m+\max(q,4)\le32$, at most 32 distinct lag and
derivative pairs, lag at most eight,
$x$-degree at most eight on the right, and index degree plus derivative
order at most four. The scalar denominator also has degree at most four.
These are computational limits on matching, independent of the theorem.

For [A130749](binomial-narayana.md) the checker recovers
$T=1+x$, $B=1$ and $c=1$. More generally taking $T=\lambda+x$
for $\lambda>0$ gives the weighted binomial transform there. In this
case $\Delta=\lambda$ and (*) gives
$P_n-\lambda P_{n-1}=xF_{n-1}$.

## Recovering a primitive from a lag derivative

Write the supplied rule as
$$
P_n=L_nP_{n-1}+VP'_{n-1}+U_nP_{n-2}+W_nP'_{n-2},
\qquad V=x(c-kx),\quad c>0,\quad k\ge0.
$$
Here $c,k$ are constant. The checker asks whether $P_n=F_n'$ for
a sequence satisfying
$$
F_n=A_nF_{n-1}+VF'_{n-1},\qquad A_n=a_n+b_nx.
$$
The functions $a_n,b_n$ can be rational in the index. Differentiating
and eliminating $F_{n-2}$ gives the necessary operator identities
$$
\rho_n=\frac{b_n}{b_{n-1}}A_{n-1},\qquad
L_n=A_n+V'+\rho_n,\quad
U_n=b_nV-\rho_n(A_{n-1}+V'),\quad
W_n=-\rho_nV.
$$

These equations give a direct search. Since $[x]\rho_n=b_n$, recover
$b_n=k+[x]L_n/2$, $r_n=\rho_n(0)=-[x]W_n/c$ and
$a_n=L_n(0)-c-r_n$. With $\rho_n=r_n+b_nx$, check all the identities
as polynomial identities after clearing denominators. In particular
$r_nb_{n-1}=b_na_{n-1}$.

Suppose the first two supplied rows are $P_s,P_{s+1}$. Recover
$$
F_s=\frac{P_{s+1}-(A_{s+1}+V')P_s-VP_s'}{b_{s+1}}.
$$
Require $F_s'=P_s$ and $F_s$ of positive degree $d$ with positive
leading coefficient and simple negative roots. Check nonvanishing
of the denominator and the inequalities
$$
a_n>0,\qquad b_n-k(d+n-s-1)>0 \qquad(n\ge s+1).
$$
These include the step used to reconstruct the primitive. They imply
$b_n>0$ throughout. Differentiation therefore produces the two supplied
rows and the entire stored recurrence. Its nonzero denominator gives
uniqueness.

The leading coefficient ratio for $F_n$ is $b_n-k\deg F_{n-1}>0$.
At each zero $r$ of $F_{n-1}$, the sign of $F_n(r)=V(r)F'_{n-1}(r)$
is opposite to that of $F'_{n-1}(r)$. These signs, the positive
constant term and the sign at negative infinity give simple negative
zeros and strict interlacing by induction. Rolle's theorem gives simple
negative zeros of $P_n$. To see strict interlacing, put $g=F_{n-1}$
and $f=F_n$. By interlacing $g/f$ has positive residues and no
polynomial part, so $(g/f)'<0$ off the poles. At a zero $z$ of
$f'$ we have
$$
\frac{g'(z)}{f(z)}=(g/f)'(z)<0,\qquad
\frac{f''(z)}{f(z)}=-\sum_{f(r)=0}\frac1{(z-r)^2}<0.
$$
Thus $P_{n-1}(z)/P_n'(z)>0$ at every zero of $P_n$, as required.

For [A142706](https://oeis.org/A142706), $s=1$, the rule recovers
$V=x(1-x)$, $A_n=1+(n+2)x$ and $F_1=1+11x+11x^2+x^3$. The
leading coefficient ratio is one. In the convention
$E_1=1$, $E_m=(1+(m-1)x)E_{m-1}+x(1-x)E'_{m-1}$,
we obtain $F_n=E_{n+3}$ and $P_n=E'_{n+3}$.

The CLI export includes the two earlier combinatorial rows and reindexes
the operator. In these coordinates the checker recovers $F_1=1+x$ and
$P_n=E'_{n+1}$ from the first two rows, then checks the other two seeds
with the recovered rule.

## Recovering a square

Take nonzero rational $a,\lambda,K$ and $y=x-r$. Consider
$$
P_s=K,\quad P_{s+1}=Kay,\qquad
P_{s+m}=ayP_{s+m-1}-2\lambda yP'_{s+m-1}
+\lambda^2(m-1)^2P_{s+m-2}\quad(m\ge2).
$$
The linear seed determines $a,r$ and the derivative coefficient
determines $\lambda$. The checker compares all three multipliers after
clearing the scalar denominator and tests that the denominator never
vanishes on the rule range. As for primitives, it checks any further
supplied seeds by the same recurrence.

Write $h_0=1$, $h_1=z$, $h_m=zh_{m-1}-(m-1)h_{m-2}$.
The [Hermite square identity](recurrence-proof-candidates.md) gives
$$
P_{s+m}(x)=K\lambda^m h_m(z)^2,\qquad z^2=a(x-r)/\lambda .
$$
Parity makes this a polynomial in $x$. Hermite zeros are simple and
real with opposite pairs. Each pair gives a double root of $P_{s+m}$
on the side of $r$ determined by the sign of $\lambda/a$. Odd $m$
adds a simple root at $r$. The conclusion claims neither simplicity
nor interlacing. For A111595 this gives nonnegative roots. The parent
prover for transforms requiring nonpositive roots therefore cannot
use that particular conclusion.

## Replay

For example, the following commands use the exported rows including any
combinatorial prefix. The same commands work with A142706 and A111595.

```sh
polytool oeis info A130749 --json | jq .recurrence_data > row.json
polytool recurrence prove --json < row.json > proof.json
polytool recurrence prove --verify < proof.json
```

The report contains `certificate.auxiliary_interlacing`. Replay recovers
the auxiliary data again, including the initial integration constant
or the five Motzkin parameters. It recomputes all identities, sign
conditions and seed checks. There is no Lean replay for this route.
