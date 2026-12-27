# Certifying real-rootedness of differential recurrences with delays

The Rust route `residue_cone` proves real-rootedness and, in many
cases, interlacing from a recurrence and its initial rows. The first criterion uses
both ordinary and normalized residues when the degree grows at every
step. The second uses just the normalized residues and allows degree
plateaus. The third handles a single delay with coefficients depending
on the index. The fourth [recovers two coupled recurrences](signed-residues.md)
from a lag-two rule. It bounds the total variation of the signed
residues of a quotient, giving strict interlacing for A157012.
The same method allows [several auxiliary polynomials with signed weights](auxiliary-systems.md).
Two further research results give an
[inner-product bound and a direct Hankel test](ellipsoidal-residues.md),
and a [Gram matrix bound for signed delayed differences](gram-residues.md).
Rust discovery implements the positive-feedback
[two-Hankel test](auxiliary-systems.md#two-hankel-matrices-of-the-reduced-transfer)
as a fallback for recovered auxiliary systems. The general inner-product
theorem and the Gram bound have only a separate exact Python checker.
Two more arguments handle Eulerian rows with a [binomial row](eulerian-residual.md)
or a [geometric sum](eulerian-geometric.md) removed.
Failure leaves real-rootedness open.

## Growing degree

Polytool indexes a recurrence by its **output**. In the notation below,
the absolute output index is `first_index + n + 1`. The implementation
takes a constant nonzero scalar denominator and at least one delay.
On the rule range it allows an affine nondecreasing $b_n$. For each
supplied seed step it recovers $b_n$ from the ratio of leading
coefficients and checks the entire row. The minimum over these ratios
and the first rule value supplies $b$. The other parameters are fixed.

### Statement

Take $b,c>0$, $k,d_j,e_j\ge0$, $\sum d_j\le1$, and $b_n\ge b$. Set $P_0=1$, $p=\min(n,m)$ and
$$
P_{n+1}=\left(1-\sum_{j=1}^p d_j+(b_n+nk)t\right)P_n
+t(c-kt)P_n'+\sum_{j=1}^p(d_j+e_jt)P_{n-j}.
$$
In particular $P_1=1+b_0t$. The truncation and constant term at startup matter. Take $m\ge1$ by padding with zeros.

Put $\eta=k+e_1$. If $\eta=0$, assume $e_j=0$ for all $j$ and omit the terms with denominator $\eta$. Suppose some $\delta>0$ satisfies
$$
4c(c-\sum_jd_j-\delta)\ \ge \sum_{\ell=1}^{m-1}
\left(
\frac{(\sum_{j>\ell}d_j)^2}{\delta^\ell}
+\frac{e_{\ell+1}^2}{\eta b\delta^{\ell-1}}
\right). \tag{1}
$$
Then $P_n$ has $n$ simple negative zeros and strictly interlaces $P_{n+1}$ for every $n$.

### Proof

Every row has constant term one and degree $n$ with positive leading coefficient by cancellation of the degree $n+1$ terms involving $k$. At step $n\ge1$ put $f=P_n$, $F=P_{n+1}$. For each zero $r_i<0$ of $f$ define
$$
u_{ij}=P_{n-j}(r_i)/f'(r_i),\qquad x_{ij}=u_{ij}/(-r_i)
\quad(1\le j\le p).
$$
Write $x_i=x_{i1}$ and $u_i=u_{i1}$. Both are positive by interlacing. Partial fractions at zero give $\sum_i x_{ij}=1$. We maintain
$$
v_i=c-kr_i-\sum_jd_j x_{ij}+\sum_j e_j u_{ij}
\ \ge\ \delta x_i+\eta u_i. \tag{2}
$$
We also maintain two matrix inequalities in positive semidefinite order, indexed by $1\le j,l\le p$,
$$
G_{jl}=\sum_i x_{ij}x_{il}/x_i,\qquad
H_{jl}=\sum_i u_{ij}u_{il}/u_i,
$$

$$
G\preceq B,\quad B_{jl}=\sum_{a=0}^{\min(j,l)-1}\delta^{-a},
\qquad H\preceq b^{-1}\operatorname{diag}(1,\delta^{-1},\ldots,\delta^{1-p}).
\tag{3}
$$
For $n=1$, $x_1=1$, $u_1=1/b_0$, and (1) implies $c-d_1\ge\delta$, proving both bounds.

Partial fractions give
$$
R(t)=F(t)/f(t)=1+b_nt+\sum_i v_i\frac{t}{t-r_i}.
$$
The residues are negative and $R'>0$ away from poles. The behavior at infinity and $R(0)=1$ prove strict interlacing with simple negative zeros. At a new zero $s$ put $z_i=s/(s-r_i)$ and
$$
D=-sR'(s)=1+\sum_i v_i z_i^2.
$$
Primes on residue arrays denote the next row. We have
$$
x'_1=1/D,\quad u'_1=1/R'(s),\quad
x'_{j+1}=x'_1(1-\sum_i x_{ij}z_i),\quad
u'_{j+1}=x'_1(-\sum_i u_{ij}z_i).
$$
The last two equalities follow by evaluating $P_{n-j}/f$ at $s$. Retain only available delays.

To propagate (2), multiply the desired inequality by $D$. The term $k(-s)(D-1)$ is nonnegative. It therefore suffices that
$$
c-\sum_{j=1}^{\min(n+1,m)}d_j-\delta+
\sum_i (cv_i z_i^2+(A_i-C_i)z_i)\ge0,
$$
where $A_i=\sum_{j=1}^{\min(p,m-1)}d_{j+1}x_{ij}$ and $C_i=\sum_{j=1}^{\min(p,m-1)}e_{j+1}u_{ij}$.
Completing squares loses at most
$$
\frac1{4c}\sum_i\frac{(A_i-C_i)^2}{v_i}
\le\frac1{4c}\sum_i\left(\frac{A_i^2}{\delta x_i}+\frac{C_i^2}{\eta u_i}\right).
$$
Apply (3). Expanding $B$ gives exactly the squared tail sums in (1), or smaller truncated sums by nonnegativity. This proves (2) at the next step.

For completeness, two orthogonal matrices prove (3). Their rows are indexed by the zeros $s$ of $F$ and given respectively by
$$
\frac{(1,(\sqrt{v_i}z_i)_i)}{\sqrt D},\qquad
\frac{(\sqrt{b_n},(\sqrt{-r_i v_i}/(s-r_i))_i)}{\sqrt{R'(s)}}.
$$
Their rows have norm one. Orthogonality follows by taking divided differences of $R(t)/t$ and $R(t)$ respectively at distinct zeros. Both matrices are square, so the columns are orthonormal as well.

Applying the first matrix to $(1,(-x_{ij}/\sqrt{v_i})_i)$ gives the column $x'_{j+1}/\sqrt{x'_1}$, with the quotient taken entrywise. The first new column comes from the first unit vector. Consequently $G'$ has first row and column all ones and its remaining block is
$$
\mathbf1\mathbf1^T+\left(\sum_i x_{ij}x_{il}/v_i\right)_{jl}
\preceq \mathbf1\mathbf1^T+G/\delta.
$$
For the second matrix use $(0,(u_{ij}/\sqrt{-r_iv_i})_i)$, since $u'_{j+1}=u'_1\sum_i u_{ij}/(s-r_i)$. The first column comes from the first unit vector divided by $\sqrt{b_n}$. Thus $H'$ has first diagonal entry $1/b_n$, first off-diagonal entries zero, and remaining block
$$
\left(\sum_i u_{ij}u_{il}/(-r_iv_i)\right)_{jl}\preceq H/\delta.
$$
These are precisely the recursions needed for (3), after taking any required principal submatrix. This completes the induction.

### Exact search

Multiply the left side minus the right side of (1) by $\delta^{m-1}$. This polynomial has negative leading coefficient, so feasibility on the positive half-line is equivalent to existence of a positive real root, including roots of even multiplicity. The checker uses the signed polynomial remainder sequence on
the open positive axis. Replay reconstructs the polynomial and its
root count from the original recurrence and seeds.

For example, take $b_n=c=k=1$, $d_2=1/4$, $e_2=1$ and all other delays
zero. The initial rows are $1,1+t,1+4t+t^2$. The polynomial after clearing
denominators is $-64\delta^2+32\delta-1$. There are two positive
roots. With $b_n=c=1$, $d_2=1/2$ and $k=e_1=e_2=d_1=0$ the unscaled
polynomial is $-4(\delta-1/4)^2$. Equality is essential in this case.

## Splitting the inequalities when degrees can stay constant

In the displayed recurrence replace $b_n+nk$ by $L_n$. Suppose
$h_n=L_n-k\deg P_n\ge0$. This includes $h_n=0$. With the other
assumptions on $c,k,d_j,e_j$ as before, put
$D_\ell=\sum_{j>\ell}d_j$ and $E_\ell=\sum_{j>\ell}e_j$.
A second sufficient condition is that some $\delta>0$ satisfies both

$$
4c(c-D_0-\delta)\ge\sum_{\ell=1}^{m-1}D_\ell^2/\delta^\ell,
\qquad
4k(k+E_0)\ge\sum_{\ell=1}^{m-1}E_\ell^2/\delta^\ell. \tag{4}
$$

Every row then has simple negative zeros. Consecutive degrees differ by
zero or one, with the largest zero in the new row whenever it has zeros.
We record weak interlacing since the strict convention in the API
requires an increase of one.

**Proof.** Retain $v_i\ge\delta x_i$ and $G\preceq B$. At $n=0$
these statements are vacuous. Suppose they hold for the current row.
Let $\alpha_j$ be the limit of $P_{n-j}/P_n$ at infinity. This is
nonnegative, and can be nonzero only at equal degrees. Since the rows
have constant term one, we have

$$
P_{n-j}/P_n=1-\sum_i x_{ij}t/(t-r_i),\qquad
R(t)=1+\beta t+\sum_i v_i t/(t-r_i),\qquad
\beta=h_n+\sum_{j=1}^p e_j\alpha_j\ge0 .
$$

When $\beta=0$, $R(-\infty)=1+\sum_i v_i>0$ and there is no
zero to the left of the smallest pole. When there are no poles,
$R=1+\beta t$. Otherwise the same monotonicity argument applies, and
the degree grows exactly when $\beta>0$. The new leading coefficient
is positive in either case.

The first matrix in the proof above still has orthonormal rows. On
a plateau there is one fewer row than columns. Its action on column
vectors is a contraction, so the whole new Gram matrix satisfies

$$
G'\preceq \mathbf1\mathbf1^T+\operatorname{diag}(0,G/\delta),
$$

restricted to the necessary delays. This proves the claimed bound on
$G'$ including the first row and column.

For a new zero $s$, write $\lambda=-s$. Use $u'_j=\lambda x'_j$
and the formula for $x'_j$ above. Truncate the parameters at the
available delays of the new step. With $A_i$ as above and
$C_i^*=\sum_j e_{j+1}x_{ij}$, the required inequality becomes

$$
Dv'-\delta
=cD-D_0-\delta+\sum_i A_i z_i
+\lambda\left(kD+E_0-\sum_i C_i^* z_i\right)\ge0 .
$$

Completing squares separately and using $v_i\ge\delta x_i$ and
$G\preceq B$ proves this by (4). If $k=0$, (4) forces $e_j=0$
for $j>1$, so the second bracket is already nonnegative. Truncating
the delays preserves the first inequality. For the second, each
$E_\ell^2/(k+E_0)$ is nondecreasing when a term is appended beyond
the current last index, since $0\le E_\ell\le E_0$ and both sums
increase by the same amount. New summands are nonnegative. This
completes the induction.

**Exact test.** Clear the negative powers in (4) with
$\delta^{m-1}$, obtaining polynomials $U,V$ for the left sides
minus the right sides. The leading coefficient of $U$ is negative,
and $V(\delta)/\delta^{m-1}$ is nondecreasing on the positive axis.
Thus any feasible parameter can be increased to a positive zero of
$U$ with $V\ge0$. The converse is immediate. The implementation uses
the signs of $V(y^2)$ at all real zeros of $U(y^2)$ after removing
the factor at zero. Each admissible positive parameter occurs twice.
This handles irrational parameters and equality without rounding.

**Degree check.** The checker recovers each seed value $h_n$ from the
linear coefficient and verifies the whole row. On the rule range,
$L_n$ is affine with slope $a$. If $a\ge k$, a nonnegative initial
$h$ stays nonnegative. For $0<a<k$ put $g=k-a$. Require $k/g$ and
the initial $h/g$ to be integers. If the initial $h$ is zero, require
either a preceding rise or all $e_j=0$. A positive $h$ forces a rise
and decreases by $g$. At zero the preceding rise eliminates all
$\alpha_j$ contributions, or the initial check eliminates them
directly. Thus there is a plateau and $h$ increases by $a$. Both
updates preserve nonnegative integer multiples of $g$.

## One delay with coefficients depending on the index

Here $n$ denotes the absolute output index. At $n\ge N$ write

$$
P_n=(a_n+B_n t)P_{n-1}+t(c_n-k_nt)P'_{n-1}
      +(d_n+e_nt)P_{n-2}.
$$

The seeds are positive multiples of $t^s$, except that the older one
may vanish. Put $Q_n=P_n/t^s$ and $A_n=a_n+s c_n$. Require
$A_n,c_n>0$, $d_n,e_n\ge0$, and either $k_n>0$ throughout or
$k_n=0$ identically. Write $p=0$ for an older zero seed and $p=1$
otherwise. The checker verifies the identity and inequality

$$
2B_n=k_n(2s+n-N+p),\qquad c_n>d_n/A_{n-1}\quad(n>N),
$$

with the identity required already at $N$. It uses the integer-range
sign checker, including for nonvanishing of the original denominator.

For $k_n>0$ the input degree of $Q_{n-1}$ is
$\lfloor(n-N+p)/2\rfloor$ by induction. The residual linear
coefficient is $k_n/2$ on rises and zero on plateaus. Every plateau
follows a rise, except possibly the first step where the older row is
zero. Thus the delay cannot contribute to degree growth on a plateau.
When $k_n$ vanishes identically, $B_n=0$ and the lag term alone
decides growth. No degree formula is needed in this case.

To see the induction, write $f=Q_{n-1}$, $g=Q_{n-2}$.
There are no poles in the first step. Later, $g/f$ has positive
residues $u_i$ at the negative zeros $r_i$ of $f$ by interlacing,
with nonnegative limit at infinity. Therefore

$$
\sum_i u_i/(-r_i)\le g(0)/f(0)\le 1/A_{n-1}.
$$

The residue of $Q_n/f$ at $r_i$ is
$r_i(c_n-k_n r_i)+(d_n+e_n r_i)u_i<0$. The value at zero is positive
and the linear coefficient at infinity is nonnegative by the degree
check. The preceding partial fraction argument proves the induction.
Restoring $t^s$ gives weak interlacing and preserves simplicity exactly
when $s\le1$. An initial zero row lies outside the conclusion.

## Short bushes (A108263)

For [A108263](https://oeis.org/A108263), the catalog has $P_1=0$,
$P_2=t$ and
$$
(n+1)P_n=(n-1)(1+t)P_{n-1}+2t(1-t)P'_{n-1}+3(n-1)tP_{n-2}.
$$

The preceding test applies with $s=1$, $N=3$, $p=0$, $A_n=1$,
$c_n=k_n=2/(n+1)$ and $d_n=0$. In particular every $P_n$ for
$n\ge2$ has one simple zero at zero and $\lfloor n/2\rfloor-1$
simple negative zeros.

Here is a separate verification that the recurrence counts the stated
trees. The Rust checker proves the recurrence result and does not
assume this identification. For trees with $n$ edges and $j$ branch
nodes, select the $j$ positive outdegrees among $n+1$ vertices and
write $n$ as a sum of $j$ integers at least two. Exactly one cyclic
shift of the outdegrees minus one has nonnegative proper partial sums
and total $-1$, giving the preorder traversal. Thus for
$1\le j\le\lfloor n/2\rfloor$ the count is

$$
T(n,j)=\frac1{n+1}\binom{n+1}{j}\binom{n-j-1}{j-1}.
$$

At $n\ge3$, divide the three terms of the coefficient recurrence
by $T(n,j)$. Their sum is

$$
\frac{(n-1+2j)(n-2j)(n-j+1)}{n(n-j-1)}
+\frac{j(j-1)}n
+\frac{3j(j-1)(n-j+1)}{n(n-j-1)}=n+1 .
$$

The only possible term above the support is killed by the factor
$n+1-2j$ for odd $n$. The constant term vanishes and the seeds agree.

## Reproduce the growing-degree example

Save this record as `cone.json`. The output index is one more than the
input degree, so the coefficient of $t$ on the current row is the output
index itself.

```json
{
  "schema": "polytool.recurrence.v1",
  "first_index": 0,
  "initial_polynomials": [["1"], ["1","1"], ["1","4","1"]],
  "recurrence": {
    "terms": [
      {"offset":1, "deriv_order":0, "sign":"none", "coeff":{"coeffs":[["3/4"],["0","1"]]}},
      {"offset":1, "deriv_order":1, "sign":"none", "coeff":{"coeffs":[["0","1","-1"]]}},
      {"offset":3, "deriv_order":0, "sign":"none", "coeff":{"coeffs":[["1/4","1"]]}}
    ]
  }
}
```

Run the following commands with the built CLI.

```sh
polytool recurrence prove --json < cone.json > proof.json
polytool recurrence prove --verify < proof.json
```

The `residue_cone` attempt records the coefficients `["-1", "32", "-64"]`
in ascending order and a positive root count of two.
