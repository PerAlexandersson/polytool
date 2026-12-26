# A semidefinite test for three consecutive rows

Use the [three-row notation](negative-euler-bracket.md). Thus
$G,P,H$ denote the gamma polynomials of degrees in the sequence
$n-1,n,n+1$, and $g,p,h$ their monic transforms. Set
$$
 d=\lfloor(n-1)/2\rfloor,\qquad
 X=(P-G)/t,\qquad J=(H-2P+G)/t.
$$
All three of $G,X,J$ have degree at most $d$. For a real matrix $B$
of order $d+1$ write $B(t,s)=\sum_{i,j=0}^d B_{ij}t^is^j$.

**Theorem.** Suppose $g,p$ have simple real zeros and strictly
interlace. Suppose there are real symmetric matrices $D\succ0$,
$V\succeq0$ such that
$$
 (t+s)D(t,s)=2ts\big(V(t,s)-X(t)X(s)\big)
      +sG(t)J(s)+tJ(t)G(s).                                   \tag{1}
$$
Then $p^2-gh>0$ on the real axis, and
$h(r)/(r p(r))>2$ at every positive zero $r$ of $g$. In particular
$h$ has simple real zeros strictly interlacing $p$, and all the
[linear combinations](negative-euler-pencil.md#a-finite-criterion-for-the-whole-ray)
$H-\lambda P+\mu G$ with $\lambda\le 2,\mu\ge\lambda-1$ have only real
nonpositive zeros. For $n=2$ this last conclusion follows directly
from $H-\lambda P+\mu G=1-\lambda+\mu+t(J+(2-\lambda)X)$,
using $J=m(1+m)$ and $X=m$.

The test is linear in its two matrices. Below we show that a **single
spectral factor** suffices to decide feasibility, and that exact
certificates can be checked using just integers.

An equivalent form makes the roles of the polynomials more visible.
Expanding $H=G+2tX+tJ$ gives
$$
 P(t)P(s)-\frac{G(t)H(s)+H(t)G(s)}2
     =tsV(t,s)-\frac{t+s}{2}D(t,s).
$$
In particular substitution of $s=\bar t$ proves
$|P(t)|^2>\Re(H(t)\overline{G(t)})$ on the entire open left
half-plane.

## Why the test works

On the diagonal (1) gives
$$
 P(t)^2-G(t)H(t)=t^2 V(t,t)-tD(t,t).                          \tag{2}
$$
Substitution of $t=-1/z^2$ proves strict Turán positivity for $z\ne0$.
At zero multiply (2) by $z^{2n}$ and take the limit. The result is
$D_{dd}>0$ for odd $n$, since then $\deg X<d$ and (1) forces
$V_{dd}=0$. For even $n$ it is $V_{dd}=X_d^2>0$ by (1) and $p(0)\ne0$.

For the other assertion write $a_1,\ldots,a_d$ for the squared
positive roots of $g$ and set $a_0=0$.
The polynomials $F_i(t)=G(t)/(1+a_i t)$ for $0\le i\le d$ form a
basis in degree at most $d$. Indeed evaluation at $t=-1/a_i$ isolates
each index $i>0$, and $F_0=G$. Expand
$$
 X=\sum_i u_i F_i,\qquad D(t,s)=\sum_{i,k} B_{ik} F_i(t)F_k(s),
 \qquad V(t,s)=\sum_{i,k} C_{ik} F_i(t)F_k(s).
$$
Thus $B\succ0$ and $C\succeq0$. By interlacing $u_i>0$ for $i>0$
and $u_0\ge0$. Indeed
$$
 \frac{p(z)}{zg(z)}=1-\sum_{i=0}^d \frac{u_i}{z^2-a_i}
$$
and the residues of $p/g$ are negative.

Setting $s=0$ in (1) gives $D(t,0)=J(t)$, hence
$J=\sum_i q_i F_i$ with $q_i=\sum_k B_{ik}$. Now subtract these
boundary terms in (1) and use $F_i-G=-a_i t F_i$ to get
$$
 C_{ik}=u_i u_k-\tfrac12(a_i+a_k)B_{ik}.                       \tag{3}
$$
Since $C_{ii}\le u_i^2$, positivity gives
$|C_{ik}|\le u_i u_k$. Thus all entries of $B$ are nonnegative,
and its diagonal is positive. Consequently $q_i>0$ for all $i$.
At $r=\sqrt{a_i}>0$ we obtain
$$
 \frac{h(r)}{r p(r)}=2+\frac{J(-1/a_i)}{X(-1/a_i)}
                   =2+\frac{q_i}{u_i}>2.
$$
In particular (3) recasts the test as a matrix inequality with
prescribed row sums and diagonal $A=\operatorname{diag}(a_i)$,
$$
 B\succ0,\qquad B\mathbf1=q,\qquad
 AB+BA\preceq 2uu^\top.                                        \tag{4}
$$
The calculation also shows the converse from (4) to (1).

## A canonical solution

Define the real even polynomial
$$
 N(t)=X(t)X(-t)+\frac{J(t)G(-t)-G(t)J(-t)}{2t}.
$$
Equation (1) forces $V(t,-t)=N(t)$, so $N(ix)\ge0$ for real $x$.
If this fails there is no solution. Otherwise choose a real polynomial
$U$ with
$$
 U(t)U(-t)=N(t),\qquad \deg U\le d,
$$
having no zeros in the open right half-plane. Indeed for nonzero
$N$ take all its roots in the open left half-plane and half the
multiplicity of each root on the imaginary axis. The axis
multiplicities are even by nonnegativity, and conjugation preserves
the chosen multiset. The positive scale is fixed by evaluation at
any point of the imaginary axis where $N$ is positive. If $N=0$
take $U=0$.

Set $V_*(t,s)=U(t)U(s)$ and define $D_*$ by (1). The numerator
vanishes on $s=-t$, so this is a polynomial of degree at most $d$
in each variable.

**Proposition.** Among all symmetric $D,V$ solving (1) with
$V\succeq0$, we have $D_*\succeq D$. In particular the test succeeds
if and only if $N(ix)\ge0$ and $D_*\succ0$.

Write $V(t,s)=\sum_j v_j(t)v_j(s)$ with real polynomials $v_j$.
For $N=0$ all these polynomials vanish and the assertion is immediate.
Otherwise $\sum_j|v_j(ix)|^2=|U(ix)|^2$, so the rational functions
$\phi_j=v_j/U$ have no poles in the closed right half-plane,
including at infinity. At any boundary zero the identity forces
all numerators to vanish to at least the denominator's order.

For positive real $t,s$ the kernel
$$
 \frac{1-\sum_j\phi_j(t)\phi_j(s)}{t+s}
$$
is positive semidefinite. Here is an elementary verification. Give
the strictly proper rational functions without poles in the closed
right half-plane the inner product
$\langle f,g\rangle=\int_{\mathbb R} f(ix)\overline{g(ix)}\,dx/(2\pi)$.
Then $k_s(z)=1/(z+s)$ satisfies $\langle f,k_s\rangle=f(s)$
by closing the contour to the right. The map $(f_j)\mapsto
\sum_j\phi_j f_j$ is contractive by pointwise Cauchy-Schwarz.
Consequently on linear combinations of the $k_s$ the map
$k_s\mapsto(\phi_j(s)k_s)_j$ is contractive, by the reproducing
identity and duality. Expanding the norm inequality gives the
stated kernel.

Multiplying it by $2tU(t)sU(s)$ gives $D_*(t,s)-D(t,s)$ by (1).
Testing this polynomial on $d+1$ distinct positive numbers is a
congruence by an invertible Vandermonde matrix. This proves the
coefficient matrix inequality.

## A coefficient inequality on every vertical line

**Proposition.** Suppose the
[paired root inequalities](negative-euler-all-ranks.md) hold.
For every $v\ge0$ put $t=-v+ix$. Then the polynomial
$$
 |P(t)|^2-\Re\big(H(t)\overline{G(t)}\big)                       \tag{5}
$$
has strictly positive coefficients in $x^2$ from degree zero
through $\lfloor n/2\rfloor$, except that the constant is zero
for $v=0$. In particular the strict inequality on the open left
half-plane holds for every fixed real $m\ge2$ in all sufficiently
large degrees. The [finite root bounds](negative-euler-trajectories.md#finite-checks)
also give the coefficient conclusion through $n=99$ for $m=2,3,4,5$.
At $v=0$ the expression is $x^2 N(ix)$, so the first
part of the spectral test holds as well. This argument leaves the
matrix condition on $D_*$ open.

Write $a_i,b_i,c_i$ for the squared positive roots of $g,p,h$
respectively. For even $n$ append $a_{d+1}=0$. For odd $n$ append
$a_{d+1}=b_{d+1}=0$. The intervals $[a_i,c_i]$ are disjoint.
Put
$$
 W_i=|1+b_i t|^2,\qquad
 U_i=(1-a_i v)(1-c_i v)+a_i c_i x^2,\qquad e_i=c_i-a_i.
$$
Thus $(1+c_i t)(1+a_i\bar t)=U_i+ie_i x$ and
$$
 W_i-U_i=(a_i+c_i-2b_i)v+(b_i^2-a_i c_i)(v^2+x^2).            \tag{6}
$$
This has nonnegative coefficients by the arithmetic and geometric
mean bounds, including for the extra pair in odd degree.

For any subset $S$ write $A_S+iB_S=\prod_{i\in S}(U_i+ie_i x)$.
Then $B_S$ has nonnegative coefficients in $x$. To see this use
$$
 \prod_{i\in S}\frac{1+c_i t}{1+a_i t}
    =1+\sum_{i\in S}\frac{w_i t}{1+a_i t},\qquad w_i>0 .
$$
Indeed at the pole $-1/a_i$ each other factor is positive by
disjointness. A possible linear term for $a_i=0$ has positive
coefficient by taking the limit at infinity. Taking imaginary parts
and clearing the denominators gives
$$
 B_S=x\sum_{i\in S} w_i\prod_{j\in S\setminus\{i\}}
                       \big((1-a_jv)^2+a_j^2x^2\big).
$$

Set $E_S=\prod_{i\in S} W_i-A_S$. For $j\notin S$,
$$
 E_{S\cup\{j\}}=U_j E_S+(W_j-U_j)\prod_{i\in S}W_i+e_j x B_S.  \tag{7}
$$
At most one $U_j$ has nonpositive constant term, since this would
require $v>0$ and $1/v\in[a_j,c_j]$. **Take that factor first**
if it exists. Since $E_\varnothing=0$, (6) and (7) prove
coefficientwise nonnegativity in this order.

For strictness when $v>0$, the first difference (6) is strictly
positive in every degree up to its degree in $x^2$. Every subsequent
$U_j$ has positive constant term, so the degrees already obtained
stay strict. A pair with $b_j>0$ contributes a new positive top
coefficient by the second term of (7). For $v=0$ the same reasoning
starts with the first pair with $b_j>0$ and leaves the constant
zero. This gives the claim, since (5) equals $E_S$ on the full set.

## Exact certificates

The [integer checker](../scripts/check-negative-euler-kernel.py)
succeeds for $m=2,3,4,5$ and $2\le n\le64$.
Starting with $p_0=1$, $p_1=z$, $p_2=z^2-m$, the theorem applies
inductively. The question is whether (4) can be proved in all
degrees.

```sh
python3 scripts/check-negative-euler-kernel.py 64
```

The checker uses dyadic bisections only to propose the off-diagonal
entries of $V$ near those of $V_*$. It fills the diagonal entries
by $V(t,-t)=N(t)$ and obtains $D$ by polynomial division. It checks
(1) coefficient by coefficient after multiplying both sides by a
common positive integer. Positive definiteness is certified by
fraction-free elimination of the leading principal minors. In odd
degree $V$ has a zero last row and column, which are checked separately.
Neither the accuracy of the guessed spectral factor nor any property
of its roots is needed for the resulting proof.
