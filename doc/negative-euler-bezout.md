# Two determinants for real-rootedness of one row

Write $P_n(x)=(1+x)^n\Gamma_n(x/(1+x)^2)$ for the
[negative-lag recurrence](negative-euler-lag.md).
Put $p_n(z)=z^n\Gamma_n(-1/z^2)$. The
[change of variable](negative-euler-homotopy.md#the-determinant)
identifies the real zeros of $p_n$ with the negative zeros of $P_n$.

Here is a test that can be used one row at a time. It uses two
determinants of order $\lfloor n/2\rfloor$. It requires no assumption
on the zeros of the preceding row. Checking the other determinants
as well gives a test for strict interlacing.

## The matrix

Fix $n\ge4$, put $d=\lfloor n/2\rfloor$, $G=\Gamma_n$, $A=\Gamma_{n-1}$,
$g_j=[t^j]G$, $e=[t^d]A$, and set
$$
 D=2dG-2tG',\qquad b=g_d A-e(nG-2tG').
$$
Both have degree at most $d-1$. In particular $e=0$ if $n$ is even.
With $v(t)=(1,t,\ldots,t^{d-1})^T$, define the symmetric Bézout matrix
$B$ and the vector $X$ by
$$
 v(x)^T B v(y)=\frac{G(x)D(y)-D(x)G(y)}{x-y},\qquad
 X=\operatorname{adj}(B)\,[b].
$$
Brackets denote the column of coefficients in ascending order.
Thus $X_j$ is the determinant obtained by replacing column $j$ of
$B$ by $[b]$, starting at zero. These are polynomials in $m$.

**Theorem.** Fix $m_0\ge2$. Suppose on the entire ray $m\ge m_0$ that
$$
 X_0>0,\qquad X_1\ge0. \tag{1}
$$
Then $P_n$ has $n$ simple negative zeros throughout this ray.
In particular, it suffices to prove coefficientwise nonnegativity in
$m-m_0$ of just these two polynomials and $X_0(m_0)>0$.

**Proof.** For sufficiently large $m$ we have $n$ simple real zeros
of $p_n$ by the [elementary induction](negative-euler-homotopy.md#a-direct-induction-for-large-parameters).
Thus $G$ has degree $d$ and simple negative zeros. As we decrease
$m$, a first failure must be a degree drop or a repeated negative
zero of $G$. Indeed $G(0)=1$, and its coefficients vary continuously.

If $g_d=0$, both $G$ and $D$ have degree at most $d-1$, so the last
column of $B$ vanishes. This forces $X_0=0$ since $d\ge2$.

At a repeated zero $t<0$ we have $G(t)=D(t)=0$, so $Bv(t)=0$.
If the nullity is greater than one the adjugate vanishes. Otherwise
$BX=0$ forces $X=X_0 v(t)$. In particular $X_1=tX_0<0$.
Both possibilities contradict (1). This proves the theorem.

The two signs can also be expressed as
[bordered determinants of shifted coefficient rows](negative-euler-bordered.md),
avoiding the Bézout matrix altogether.
The [localization estimate](negative-euler-localization.md) proves both
signs eventually for each fixed real $m\ge2$.

The [forward determinants](negative-euler-differences.md#two-signs-on-a-parameter-interval)
use the same hyperplane argument to exclude common zeros of two
consecutive rows. The [localization proof](negative-euler-localization.md)
treats the first coordinates of both systems together.

The proof works with **any** polynomial $b$ of degree less than $d$.
The particular choice above has a second use.

## Interlacing and the residues

Assume now at a single parameter that $G$ has degree $d$ and simple
negative zeros $t_i$. Write $Q_i(t)=G(t)/(t-t_i)$. Then
$$
 B=\sum_i(-2t_i)[Q_i][Q_i]^T,\qquad Bv(t_i)=D(t_i)[Q_i].
$$
Indeed, the second equality follows by evaluation, and it verifies the
first on a basis. Consequently $B$ is positive definite.
Put $Z=X/\det B$. At $r_i=\sqrt{-1/t_i}$ we have
$$
 c_i=\frac{p_{n-1}(r_i)}{p_n'(r_i)}
 =\frac{A(t_i)}{D(t_i)}
 =\frac e{g_d}+\frac{[Q_i]^T Z}{g_d}. \tag{2}
$$
For the last equality evaluate $BZ=[b]$ at $t_i$.
The value at $-r_i$ is the same. In odd degree there is one more
root at zero, with residue $e/g_d$.

**Corollary.** If the entries of $X$ are nonnegative and at least one
is positive, then all the nonzero-root residues are strictly positive
provided $e\ge0$. For odd $n$ require also $e>0$. Then $p_{n-1}$
strictly interlaces $p_n$, and the same holds for the original rows.

Indeed all the coefficients of $Q_i$ are positive. The quotient
$p_{n-1}/p_n$ is a sum of simple fractions with positive residues, so
has a zero in every gap. In particular (1) in all rows, with all
other entries nonnegative too, suffices on the full ray. The condition
$e>0$ then follows from the preceding even row. The cases $n\le3$
follow directly from $\Gamma_2=1+mt$, $\Gamma_3=1+m(m+3)t$.

There is more information in (2). The values $c_i$ are nondecreasing
as a function of $r_i^2$, since
$$
 Q_j-Q_i=(t_j-t_i)\frac{G(t)}{(t-t_i)(t-t_j)}.
$$
The inequality is strict if $d\ge2$ and $X_0>0$.
In fact the [backward interpolation condition](negative-euler-backward.md)
is equivalent to $Z$ being the first $d$ moments of a nonzero finite
positive measure with finite support in $(0,\infty)$, assuming
$e>0$ in odd degree. To see it, each atom of mass $w$ at $u$ contributes
$$
 \frac{w Q_i(u)}{g_d}
 =\frac{wG(u)}{u g_d}\frac{r_i^2}{r_i^2+1/u}
$$
to the residue. Conversely every such summand comes from a positive
atom, and the $[Q_i]$ form a basis, making the moment vector unique.

## Exact check on the full parameter ray

The [integer checker](../scripts/check-negative-euler-bezout.py)
verifies that **every** $X_j(2+u)$ has nonnegative coefficients and
positive constant term for $2\le n\le32$. Thus in this range even
the stronger strict interlacing test holds. The sign assertion in
unbounded degree remains a conjecture.

Each gamma coefficient in row $n$ has degree at most $n-1$ in $m$ by
the recurrence. Hence $\deg B_{ij}\le 2(n-1)$ and $\deg b_i\le 2n-3$.
The checker evaluates at $2d(n-1)$ consecutive integers starting at
$m=2$, sufficient for degree at most $2d(n-1)-1$. It uses fraction-free
elimination and converts forward differences to ordinary powers of
$u=m-2$. Run with assertions enabled.

```sh
python3 scripts/check-negative-euler-bezout.py 32
```

## A forward test using two coefficients at the center

Consider instead the residues of the quotient of the **next** row by
the current row. Suppose $p_n$ has simple real zeros. For a zero $r$
put $s=r^2$ and
$$
 w(s)=\frac{-2p_{n+1}(r)}{m(4+s)p_n'(r)}.
$$
This is independent of the choice of sign of $r$.
If all the weights are positive, the residues of $p_{n+1}/p_n$ are
negative. Its polynomial part is $z$, so strict interlacing follows.

Write $h_j=[t^j]\Gamma_{n+1}$. Suppose that, in increasing order of
$s$, all nonpositive weights occur before all positive weights.
In particular it suffices that the weights be nondecreasing.

**Proposition.** Under this sign assumption, strict interlacing follows
from the following inequalities.

* For odd $n$, require $h_{d+1}>0$.
* For even $n$, require
  $h_d>g_d$ and $(h_d+g_d)g_{d-1}>2g_d h_{d-1}$.

**Proof.** In odd degree the first weight is
$w(0)=h_{d+1}/(2m g_d)>0$. In even degree let
$0<s_1<\cdots<s_d$ be the distinct squared zeros and set
$a_i=m(4+s_i)w(s_i)$. Pair opposite roots to obtain
$$
 \frac{p_{n+1}(z)}{z p_n(z)}
 =1-\sum_i\frac{a_i}{z^2-s_i}.
$$
Put $R=h_d/g_d$, $U=g_{d-1}/g_d=\sum_i 1/s_i$ and $V=h_{d-1}/h_d$.
Comparison at zero gives
$$
 M_1=\sum_i a_i/s_i=R-1,\qquad
 M_2=\sum_i a_i/s_i^2=R(U-V).
$$
The two assumptions say exactly $M_1>0$ and $2M_2>U M_1$. Let $j$
be the first index with $a_j>0$, which exists by the first inequality.
If $j\ge2$ then $M_2\le M_1/s_j\le U M_1/2$. Indeed each term in
$M_2-M_1/s_j$ is nonpositive by the sign assumption, and
$U\ge1/s_1+1/s_j$. This contradiction proves the claim.

At the first $\lfloor\sqrt n/8\rfloor$ zeros nearest zero in the
original variable, an [explicit estimate](negative-euler-residues.md)
proves the strict weight ordering for $n\ge256$, $m\ge2$.

The [same checker](../scripts/check-negative-euler-bezout.py) verifies
strict increase of the weights and the indicated coefficient inequalities
for $2\le n\le80$ at $m=2,3$. For $s>0$ it uses
$$
 w(s)=\frac{\Gamma_{n+1}(t)}{m t(1-4t)G'(t)},\qquad t=-1/s.
$$
It isolates all $d$ roots of $G$ by exact endpoint signs and dyadic
bisection. On each interval it bounds the positive and negative parts
of both polynomials in $-t$ separately, then checks that the rational
bounds on consecutive weights are disjoint and correctly ordered.

```sh
python3 scripts/check-negative-euler-bezout.py --weights 80
```
