# Recovering several auxiliary polynomials

The input is one scalar differential recurrence with its seeds. The
checker searches for a column $B_j$ of $m$ auxiliary polynomials,
a matrix $A$ and a column $w$ such that
$$
\begin{aligned}
 p_0&=1,\qquad B_0=\mathbf1,\\
 p_j&=R^0_jp_{j-1}+w^\top(\mathbf1p_{j-1}-B_{j-1}),\\
 B_j&=AB_{j-1}+(\mathbf1-A\mathbf1)p_{j-1},\\
 R^0_j&=1+(d+c(j-1))x+x(s-cx)\partial_x .
\end{aligned}
$$
Here $\mathbf1$ is the column of ones, $d,s>0$ and $c\ge0$. Entries
of $A$ and $w$ can have either sign. Every component takes the value
one at zero. Induction gives $\deg p_j=j$ with leading coefficient
$d^j$, and each component of $B_j$ has degree less than $j$ for $j>0$.

## A sufficient bound including signed weights

Two further bounds treat the auxiliary polynomials together. The
[inner-product theorem](ellipsoidal-residues.md) extends the sharper scalar
signed-residue bound to any number of states; a corollary tests two Hankel
matrices of the recovered rational function directly. The
[Gram matrix theorem](gram-residues.md) uses the positive residues of the
preceding row and includes arbitrary signed sums of delayed differences.
Their exact research checker is
[check-auxiliary-residues.py](../scripts/check-auxiliary-residues.py).
The Rust route implements two of these criteria: the matrix norm bound
below, and the [two-Hankel test](#two-hankel-matrices-of-the-reduced-transfer)
on the recovered rational function. The general inner-product theorem,
its negative-feedback case and the Gram matrix bound are research
criteria with only the Python checker.

Set
$$
 S=s-\sum_{w_i<0}|w_i|,\qquad
 H=\sum_i|w_i|,\qquad M=\max_i\sum_k |A_{ik}|.
$$
**Proposition.** Suppose some $t>0$ satisfies
$$
 S>Ht,\qquad M^2(1+2t+2t^2)\le4t(1+t)(S-Ht).
$$
Then $p_j$ has $j$ simple negative zeros and strictly interlaces $p_{j+1}$.

This extends the [argument for nonnegative weights](signed-residues.md#several-auxiliary-polynomials).
At a zero $-a_i$ of $p_j$, write $r_{\ell i}$ for the residue
of $(B_j)_\ell/p_j$ divided by $a_i$. Each row sums to one.
The induction bound $\sum_i |r_{\ell i}|\le1+2t$ gives
$-t\le r_{\ell i}\le1+t$. It holds initially since $B_1=\mathbf1$.
In the partial fractions of $p_{j+1}/p_j$, the coefficient of
$x/(x+a_i)$ is
$$
 s+ca_i+\sum_\ell w_\ell r_{\ell i}\ \ge\ S-Ht>0.
$$
This gives strict interlacing. Each row of $r$ has squared norm
at most $(1+t)^2+t^2$. The orthogonality identity in the linked
proof bounds the square of the next absolute sum by
$1+M^2(1+2t+2t^2)/(S-Ht)\le(1+2t)^2$, as required.

The checker first requires $S>0$. If $M=0$, a small positive $t$
works. Otherwise the cubic
$$
 C(t)=4t(1+t)(S-Ht)-M^2(1+2t+2t^2)
$$
is negative at zero. Feasibility is equivalent to a positive root
of $C$, since equality forces $S>Ht$. Clearing denominators and
counting positive roots by a signed polynomial remainder sequence
includes repeated roots. For example $S=13/16$, $H=3/16$, $M=1$
give $C(t)=-(1-t)^2(1+3t/4)$. Only $t=1$ works.

## What the lag coefficients determine

Let $\Delta_j=p_j-p_{j-1}$, $E_j=p_j-R^0_jp_{j-1}$ for $j\ge1$.
Subtracting the second update from $\mathbf1p_j$ gives
$$
 \mathbf1p_j-B_j=\mathbf1\Delta_j+A(\mathbf1p_{j-1}-B_{j-1}).
$$
The initial difference is zero. With
$N(z)/D(z)=w^\top(I-zA)^{-1}\mathbf1$ and $D_0=1$, this yields
$$
 D(z)\sum_{j\ge1}E_jz^j
 =z N(z)\sum_{j\ge1}\Delta_jz^j. \tag{1}
$$
The coefficients of $D,N$ are padded to lengths $m+1,m$, respectively.
They may have common factors. Since $D_0=1$, (1) determines every
row from the preceding ones.

For $j\ge m+1$ the coefficient of $p_{j-k}$ in the scalar rule is
the operator
$$
 D_{k-1}R^0_{j-k+1} - D_k +N_{k-1}-N_{k-2},
 \qquad 1\le k\le m+1, \tag{2}
$$
with missing coefficients zero. The first derivative term gives $s,c$.
At every lag the coefficient of $x\partial_x$ gives $sD_{k-1}$.
The constant coefficients in (2) then determine $N$ successively.
The last lag must give $N_m=0$. All polynomial coefficients in the
index and $x$ are compared after clearing the original denominator.
It must be nonzero throughout the supplied rule range. The checker
verifies (1) on every seed, including the early indices where (2)
would omit terms from the initial conditions.

The implementation allows $P_{b+j}=Lr^jp_j$ for nonzero $L,r$.
The first two constant terms and the linear coefficient of the
second row give $L,r,d$. Extra nonzero constant rows may precede
$p_0$. If the supplied rule starts before the first $m+1$ normalized
rows are available, it computes the missing rows exactly and checks
(1) beginning at $j=1$.

## Recovering a matrix and checking it

The checker accepts scalar rules of order $m+1$ for $2\le m\le32$.
The [one-dimensional check](signed-residues.md) has its own sharper bound.
There is no uniqueness claim for $A,w$. A change of coordinates can
improve one of $S,H,M$ while worsening another.

Every candidate undergoes the following test. Starting with
$K_0=\mathbf1$, compute $K_i=AK_{i-1}+D_i\mathbf1$ for $1\le i\le m$.
Require $K_m=0$ and $w^\top K_i=N_i$ for $0\le i<m$.
Equivalently the vector polynomial $K(z)$ satisfies
$$
 (I-zA)K(z)=D(z)\mathbf1,\qquad w^\top K(z)=N(z).
$$
This proves the required identity for the whole series. The search
uses two constructions.

### Blocks of size one and two

Factor $z^mD(1/z)$ over the rationals with a recombination budget of
256. A linear factor gives a scalar block. For a monic quadratic
$(z-a)^2-\delta$, choose a rational $u>0$ just above or equal to
$\sqrt{|\delta|}$ and put $v=(u+\delta/u)/2$. Use
$$
 A_0=aI+\begin{pmatrix}v&u-v\\v-u&-v\end{pmatrix}.
$$
Indeed $(A_0-aI)^2=\delta I$ and the maximum absolute row sum is
$|a|+u$. The construction uses integer square roots and rounds upward
before dividing. For repeated factors, join consecutive blocks by
a superdiagonal block $I/2$, or $I$ for the zero root. Solve the
equations $w^\top K_i=N_i$ if they have full rank.

### Scaled companion matrices

For $\rho\in\{1,-1,1/2,-1/2,2,-2\}$ take $A$ with first row
$(-D_1,-D_2/\rho,\ldots,-D_m/\rho^{m-1})$, subdiagonal $\rho$
and all other entries zero. For this paragraph number the coordinates
from zero. Because $(A-\rho I)\mathbf1=-\rho D(1/\rho)e_0$, the
required weights satisfy
$$
 \rho D(1/\rho)\sum_{i=0}^{m-1} w_i(\rho z)^i
 =\frac{N_0D(z)-(1-\rho z)N(z)}z .
$$
This follows by applying $(I-zA)^{-1}$ and using
$((I-zA)^{-1}e_0)_i=(\rho z)^i/D(z)$.
Skip singular choices of $\rho$. If $D=1$, the checker first tries
$\rho=1$. The auxiliary entries are then simply the earlier rows.
All these searches are sufficient tests. Failure to find a suitable
realization leaves the question open.

### Two Hankel matrices of the reduced transfer

If no tested realization satisfies the bound above, the checker applies
the [positive-feedback Hankel corollary](ellipsoidal-residues.md#two-hankel-matrices-as-a-certificate)
to the same recovered transfer, without searching for a realization.
It keeps the unreduced $N,D$ for the operator identity (2) and the seed
identity (1). A separate copy is reduced over $\mathbb Q[z]$ and
normalized to $D(0)=1$; the canceled factor is invertible as a power
series, so the reduced fraction has the same coefficients. With
$m=\max(1,\deg D,1+\deg N)$ the checker computes the moments
$g_0,\dotsc,g_{2m}$ of $N/D$ exactly and accepts when
$$
 H=(g_{i+j})_{0\le i,j<m}\succ0,\qquad
 2sH-H_2\succeq0,\qquad H_2=(g_{i+j+2})_{0\le i,j<m}.
$$
Both conditions are decided by exact rational inertia (block
$LDL^\top$ with one-by-one and two-by-two pivots). The second
condition includes singular and zero matrices. A zero numerator gives
no certificate. The numerator degree matters even for a polynomial
transfer: $N=1+40z$, $D=1$ needs $m=2$, and its indefinite
$H=\left(\begin{smallmatrix}1&40\\40&0\end{smallmatrix}\right)$
correctly gives no proof, although its row $1+57x+14x^2+x^3$ has
nonreal zeros.

The report has the hypotheses `auxiliary_transfer` (operator identity,
normalization, every supplied row and equality of the original and the
reduced fraction), `hankel_positive_definite` and `hankel_norm_bound`,
with the inertia triples in the order (positive, negative, zero). The
certificate `auxiliary_hankel` stores the prefix, $d,c,s$ and the reduced
$N,D$ in ascending powers of $z$. Replay recomputes the transfer from the
recurrence and every seed, the moments, both matrices and their inertia.
The conclusion is the same as for the matrix bound: simple negative
zeros and strict interlacing of consecutive rows.

For example the rule
$$
\begin{aligned}
 p_j={}&(4+jx)p_{j-1}+x(1-x)p'_{j-1}+3p_{j-2}\\
 &-2\bigl((3+(j-2)x)p_{j-3}+x(1-x)p'_{j-3}\bigr),
\end{aligned}
$$
with seeds $1$, $1+x$, $1+7x+x^2$ has $d=c=s=1$ and the transfer
$(3+4z)/(1-2z^2)$. Its moments are $3,4,6,8,12$, so
$H=\left(\begin{smallmatrix}3&4\\4&6\end{smallmatrix}\right)\succ0$
and $2H-H_2=0$. The certificate is
`{"method":"auxiliary_hankel","prefix":0,"d":"1","c":"1","s":"1","numerator":["3","4"],"denominator":["1","0","-2"]}`.
No realization with initial vector $\mathbf1$ passes the matrix norm
bound for this transfer ([proof](ellipsoidal-residues.md#a-system-beyond-the-previous-matrix-norm-criterion)).

## An example with two hidden polynomials

Take $p_0=B_0=C_0=1$ and
$$
\begin{aligned}
 p_j&=(2+jx)p_{j-1}+x(3-x)p'_{j-1}-2B_{j-1}+C_{j-1},\\
 B_j&=(B_{j-1}+p_{j-1})/2,\qquad
 C_j=(3p_{j-1}-C_{j-1})/2.
\end{aligned}
$$
Pass just the rows $p_j$ to the adaptive finder.

```sh
python3 - <<'PY' > visible.rows
from fractions import Fraction as Q
p = a = b = [1]
for n in range(1, 33):
    print(*p)
    v = p + [0]
    p = [(2 + 3*k)*v[k] + (n-k+1)*v[k-1] - 2*a[k] + b[k]
         for k in range(n)] + [v[n-1]]
    a = [(x+y)*Q(1, 2) for x, y in zip(a, v)] + [0]
    b = [(3*y-x)*Q(1, 2) for x, y in zip(b, v)] + [0]
PY
polytool recurrence find --first-index 0 --json < visible.rows > visible.json
polytool recurrence prove --explain < visible.json
polytool recurrence prove --json < visible.json > proof.json
polytool recurrence prove --verify < proof.json
```

The finder fits nine rows and checks 23 more. It finds the lag-three rule
$$
 p_j=(2+jx)p_{j-1}+x(3-x)p'_{j-1}+\tfrac34 p_{j-2}
 -\tfrac14\big((7+(j-2)x)p_{j-3}+x(3-x)p'_{j-3}\big).
$$
In this example $N=1+3z/2$ and $D=1-z^2/4$. Substitution in (2)
proves that this is exactly the recurrence of the displayed system.
In the opposite direction the proof checker recovers
$A=\operatorname{diag}(1/2,-1/2)$ and $w=(2,-1)^\top$.
It finds $S=2$, $H=3$, $M=1/2$. At $t=1/2$ the difference between
the two sides of the bound is $7/8$. Thus all rows have simple
negative roots and strictly interlace.

The [tests](../tests/integration/auxiliary_system.rs) also include
three distinct delays at the double-root boundary, feedback with an
irreducible cubic, changed seeds, a late singularity, tampering and an
exact realization for which the sufficient bound fails. For the Hankel
test they cover the example above, a redundant state canceled through
the public route, normalization with a constant prefix, a vanishing
left-hand factor, the parameter boundaries and the polynomial transfer
$1+40z$.
