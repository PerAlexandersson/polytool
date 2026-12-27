# Gram bounds for auxiliary recurrences

A positive-semidefinite matrix bound gives an interlacing theorem for
the [auxiliary systems](auxiliary-systems.md), including signed feedback
whose total weight is zero. For finite memory, the matrix condition
becomes one polynomial inequality in one variable. Only states reached
from the prescribed initial column enter the certificate.

## The theorem

Let $A$ be a real square matrix, let $e,w$ be real columns, and put
$h=w^\top e$. Fix $d,s>0$, $c\ge0$, and define
$$
 R^0_j=1+(d+c(j-1))x+x(s-cx)\partial_x.
$$
Start with $P_0=1$, $B_0=e$, and set
$$
 \begin{aligned}
 P_j&=R^0_jP_{j-1}+w^\top(eP_{j-1}-B_{j-1}),\\
 B_j&=AB_{j-1}+(e-Ae)P_{j-1}.
 \end{aligned} \tag{1}
$$
The number $h$ may have either sign or be zero.

**Theorem.** Suppose a symmetric matrix $K\succeq0$ and a number
$\delta>0$ satisfy
$$
 \delta K-AKA^\top\succeq\delta ee^\top, \tag{2}
$$
and
$$
 w^\top AKA^\top w\le4s\delta(s+h-\delta). \tag{3}
$$
Then $P_j$ has $j$ simple negative zeros, and consecutive rows
strictly interlace for every $j\ge0$.

Positive semidefiniteness of $K$ is a separate hypothesis; it does
not follow from (2) alone. Singular $K$ is allowed. Conditions
(2) and (3), together with $K\succeq0$, imply
$$
 K\succeq ee^\top,\qquad s+h\ge\delta>0. \tag{4}
$$
Equality in either certificate inequality is permitted.

## Proof

Equation (1) gives $P_j(0)=1$, $B_j(0)=e$,
$\deg B_j<j$ for $j>0$, and $\deg P_j=j$ with leading
coefficient $d^j$. Suppose $P_j$ has simple negative zeros
$-a_i$ and its predecessor strictly interlaces it. Write
$$
 \frac{P_{j-1}(x)}{P_j(x)}=\sum_i\frac{a_i r_i}{x+a_i},
 \qquad
 \frac{B_j(x)}{P_j(x)}=\sum_i\frac{a_i v_i}{x+a_i}.
$$
Then $r_i>0$, $\sum_i r_i=1$, and $\sum_i v_i=e$.
We induct on the two bounds
$$
 G=\sum_i\frac{v_iv_i^\top}{r_i}\preceq K,\qquad
 H_i=s+ca_i+w^\top v_i\ge\delta r_i. \tag{5}
$$
For the first row, $P_1=1+dx$, $B_1=e$, and the single root
has $a_1=1/d$, $r_1=1$, $v_1=e$. Thus (4) proves (5).

The next quotient is
$$
 F(x)=\frac{P_{j+1}(x)}{P_j(x)}
 =1+dx+\sum_i H_i\frac{x}{x+a_i}. \tag{6}
$$
Since $H_i\ge\delta r_i>0$, the quotient increases strictly
between poles. Its pole limits, its positive value at zero,
and $d>0$ give one simple negative zero in each gap, including
the exterior gaps. These zeros $-b_k$ strictly alternate with
the zeros of $P_j$.

Write
$$
 \frac1{F(x)}=\sum_k\frac{b_k\omega_k}{x+b_k},\qquad
 \omega_k=\frac1{b_kF'(-b_k)}>0,\qquad\sum_k\omega_k=1,
$$
and put $V_i(k)=b_k/(a_i-b_k)$. The
[partial-fraction identities](signed-residues.md#the-next-residues) give
$$
 \sum_k\omega_kV_i(k)=0,\qquad
 \sum_k\omega_kV_i(k)V_l(k)=\frac{\delta_{il}}{H_i}. \tag{7}
$$
The new vector residues of $B_{j+1}/P_{j+1}$ are
$$
 v'_k=\omega_k\left(e+A\sum_i v_iV_i(k)\right).
$$
Consequently (7) gives the exact matrix identity
$$
 \begin{aligned}
 G'&=\sum_k\frac{v'_k(v'_k)^\top}{\omega_k}
   =ee^\top+A\left(\sum_i\frac{v_iv_i^\top}{H_i}\right)A^\top\\
 &\preceq ee^\top+AGA^\top/\delta
 \preceq ee^\top+AKA^\top/\delta\preceq K.
 \end{aligned} \tag{8}
$$
Here the first inequality uses (5), and the last uses (2).

For the second invariant, use
$$
 \frac1{\omega_k}=1+\sum_i H_iV_i(k)^2. \tag{9}
$$
Indeed, evaluating (6) at $-b_k$ gives
$db_k=1-\sum_iH_iV_i(k)$, and differentiation gives
$b_kF'(-b_k)=db_k+\sum_iH_i(V_i(k)^2+V_i(k))$.

Set $H'_k=s+cb_k+w^\top v'_k$. Since $c\ge0$, (9) yields
$$
 \begin{aligned}
 \frac{H'_k-\delta\omega_k}{\omega_k}
 &\ge s+h-\delta+
   \sum_i\left(sH_iV_i(k)^2+(w^\top Av_i)V_i(k)\right)\\
 &\ge s+h-\delta-\frac1{4s}\sum_i\frac{(w^\top Av_i)^2}{H_i}\\
 &\ge s+h-\delta-\frac{w^\top AKA^\top w}{4s\delta}\ge0.
 \end{aligned}
$$
The second line completes squares, the third uses (5), and the
last inequality is (3). Thus $H'_k\ge\delta\omega_k>0$.
Together with (8), this closes the induction.

## A polynomial test for finite memory

Let $a_0,\dotsc,a_{m-1}$ be arbitrary real numbers, with $m\ge1$,
and prescribe $P_i=1$ for every $i\le0$. Consider
$$
 P_j=R^0_jP_{j-1}
 +\sum_{k=0}^{m-1}a_k(P_{j-1-k}-P_{j-2-k})
 \qquad(j\ge1). \tag{10}
$$

**Corollary.** All rows in (10) have simple negative zeros and
consecutive strict interlacing if some $\delta>0$ satisfies
$$
 4s(s+a_0-\delta)
 \ge\sum_{k=1}^{m-1}\frac{a_k^2}{\delta^k}. \tag{11}
$$

Take a state space with basis $e_0,\dotsc,e_{m-1}$, let $e=e_0$,
take the nilpotent shift $Ae_i=e_{i+1}$, $Ae_{m-1}=0$, and put
$w=(a_0,\dotsc,a_{m-1})^\top$. If $C_j=eP_j-B_j$, then
$$
 C_j=e(P_j-P_{j-1})+AC_{j-1},\qquad C_0=0.
$$
Expanding this recurrence identifies (1) with (10). The matrix
$$
 K=\sum_{k=0}^{m-1}\delta^{-k}A^kee^\top(A^\top)^k \tag{12}
$$
is positive semidefinite and satisfies (2) with equality. Moreover,
$$
 \frac{w^\top AKA^\top w}{\delta}
 =\sum_{k=1}^{m-1}\frac{a_k^2}{\delta^k},
$$
so (3) is precisely (11).

This construction works for any matrix and initial column satisfying
$A^me=0$: take $a_k=w^\top A^ke$ and use (12). The full matrix
$A$ need not be nilpotent. Its action outside the subspace generated
by $e,Ae,\dotsc$ does not enter the certificate.

Clearing the positive denominator in (11) gives the polynomial test
$$
 T(\delta)=4s(s+a_0-\delta)\delta^{m-1}
 -\sum_{k=1}^{m-1}a_k^2\delta^{m-1-k}\ge0. \tag{13}
$$
The leading coefficient is $-4s<0$. Thus feasibility is equivalent
to the existence of a positive real zero of $T$: if it is positive
at some positive argument, continuity and its negative limit give a
later zero. Zeros of even multiplicity must be retained. For rational
inputs, an exact signed polynomial remainder sequence decides the test.

For $m=2$, the criterion is equivalent to
$$
 s+a_0>0,\qquad a_1^2\le s(s+a_0)^2. \tag{14}
$$
When $s+a_0>0$, the quadratic (13) attains its maximum at
$\delta=(s+a_0)/2$. When $s+a_0\le0$, (11) is impossible.

## Relation to constant delays

For constant delayed coefficients $d_1,\dotsc,d_m$, set
$$
 a_k=-\sum_{j>k}d_j\quad(0\le k<m).
$$
Telescoping rewrites (10) as
$$
 P_{n+1}=\left(1-\sum_{j=1}^m d_j+(d+cn)x\right)P_n
 +x(s-cx)P'_n+\sum_{j=1}^m d_jP_{n-j}. \tag{15}
$$
Condition (11) becomes
$$
 4s\left(s-\sum_jd_j-\delta\right)
 \ge\sum_{k=1}^{m-1}\frac{(\sum_{j>k}d_j)^2}{\delta^k}.
$$
This matches the constant-delay inequality of the
[earlier residue-cone criterion](residue-cone.md), with all linear
delay terms set to zero. The present proof allows arbitrary signs
for the $d_j$.

The initial rows require a separate check. Equation (15) uses
$P_i=1$ for $i\le0$, while the earlier criterion truncates
unavailable delays. Those conventions can give different initial
rows when $d_j\ne0$ for $j>1$. Agreement of the later recurrences
alone does not identify the two families.

## Equality with a negative lag

Take $d=c=s=1$ and $(a_0,a_1)=(0,1)$. Equation (10) is
$$
 P_j=(1+jx)P_{j-1}+x(1-x)P'_{j-1}+P_{j-2}-P_{j-3},
 \qquad P_i=1\quad(i\le0).
$$
Here
$$
 T(\delta)=4\delta(1-\delta)-1=-(2\delta-1)^2.
$$
The only positive feasible value is $\delta=1/2$, and the theorem
proves strict interlacing in every degree. The first rows are
$$
 1,\qquad 1+x,\qquad 1+4x+x^2,\qquad 1+12x+11x^2+x^3.
$$
In coordinates with $e=\mathbf1$, an exact witness is
$$
 A=\begin{pmatrix}0&1\\0&0\end{pmatrix},\quad
 w=\binom{1}{-1},\quad
 K=\begin{pmatrix}3&1\\1&1\end{pmatrix},\quad\delta=1/2.
$$
Both certificate inequalities are equalities. The individual pole
coefficients remain strictly positive because they are bounded below
by $\delta r_i>0$.

## Exact checks and scope

The [checker](../scripts/check-auxiliary-residues.py) verifies the
matrix witnesses, finite-memory criterion, and worked rows:

    python3 scripts/check-auxiliary-residues.py --rows 12

These are mathematical certificates and a separate exact checker;
the new bounds are not yet integrated into Rust proof discovery.
The [ellipsoidal-residue theorem](ellipsoidal-residues.md) is
complementary: it controls total variation in a suitable inner product
and includes a direct Hankel matrix test. The Gram criterion permits
zero total feedback and focuses on the states reached from the
prescribed initial column.
