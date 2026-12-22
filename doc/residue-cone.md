# Certifying real-rootedness of differential recurrences with delays

The Rust route `residue_cone` proves strict interlacing from a recurrence
and its initial rows. It checks the following sufficient condition. Failure
leaves real-rootedness open.

Polytool indexes a recurrence by its **output**. In the notation below,
the absolute output index is `first_index + n + 1`. The implementation
takes a constant nonzero scalar denominator and at least one delay.
On the rule range it allows an affine nondecreasing $b_n$. For each
supplied seed step it recovers $b_n$ from the ratio of leading
coefficients and checks the entire row. The minimum over these ratios
and the first rule value supplies $b$. The other parameters are fixed.

## Statement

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

## Proof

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

## Exact search

Multiply the left side minus the right side of (1) by $\delta^{m-1}$. This polynomial has negative leading coefficient, so feasibility on the positive half-line is equivalent to existence of a positive real root, including roots of even multiplicity. The checker uses the signed polynomial remainder sequence on
the open positive axis. Replay reconstructs the polynomial and its
root count from the original recurrence and seeds.

For example, take $b_n=c=k=1$, $d_2=1/4$, $e_2=1$ and all other delays
zero. The initial rows are $1,1+t,1+4t+t^2$. The polynomial after clearing
denominators is $-64\delta^2+32\delta-1$. There are two positive
roots. With $b_n=c=1$, $d_2=1/2$ and $k=e_1=e_2=d_1=0$ the unscaled
polynomial is $-4(\delta-1/4)^2$. Equality is essential in this case.

The proof requires degree growth by one at every step. The Rust report
does not claim a Lean proof.

## Reproduce the first example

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
