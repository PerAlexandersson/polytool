# A matrix extension of the signed-residue theorem

The [scalar signed-residue argument](signed-residues.md) extends to a
finite column of auxiliary polynomials with the same quadratic condition.
The additional hypothesis is a positive-definite inner product that
identifies the feedback functional with the initial state. For positive
feedback, a bound on the matrix norm then suffices independently of the
number of states and the total feedback weight.

A useful consequence is an exact test on two Hankel matrices formed
directly from the rational function recovered from a scalar recurrence.
The test needs no search for a suitable realization. Rust proof
discovery implements this test; the other criteria here are research
results with an exact Python checker.

## The theorem

Let $e$ be a nonzero real column, let $A$ be a real square matrix of the
same size, and let $w$ be a real column. Put $h=w^\top e$. Start with
$P_0=1$ and $B_0=e$, and define
$$
\begin{aligned}
P_j&=\bigl(1+h+(d+c(j-1))x\bigr)P_{j-1}
       +x(s-cx)P'_{j-1}-w^\top B_{j-1},\\
B_j&=AB_{j-1}+(e-Ae)P_{j-1}.
\end{aligned} \tag{1}
$$
Here $d,s>0$ and $c\ge0$. The
[previous matrix criterion](auxiliary-systems.md) uses $e=\mathbf1$.
Allowing a general $e$ makes changes of state coordinates explicit.

**Theorem.** Suppose $h\ne0$, and suppose a symmetric positive-definite
matrix $Q$ and a number $L\ge0$ satisfy
$$
 Qe=w/h,\qquad A^\top QA\preceq LQ. \tag{2}
$$
If some $u>0$ satisfies
$$
 \Delta=s(s+h)-h^2u>0, \tag{3}
$$
and
$$
 D(u)=4h^2u^2-\bigl(4s(s+h)-L(2s-h)\bigr)u+Ls\le0, \tag{4}
$$
then $P_j$ has $j$ simple negative zeros, and $P_j$ strictly
interlaces $P_{j+1}$ for every $j\ge0$.

The number $L$ bounds the squared operator norm. Entries of $A$ and
$w$ may have either sign, and the theorem also permits $h<0$.
Condition (3) then forces $s+h>0$. The
[Gram matrix bound](gram-residues.md) also handles examples with $h=0$.

**Corollary.** If $h>0$, conditions (2) and $L\le2s$ suffice.

Indeed, choose the rational witness $u=3s/(4h)$. Then
$$
 \Delta=s(s+h/4)>0,\qquad
 D(u)=-s^2/4-(2s-L)\left(s/4+3s^2/(2h)\right)<0.
$$

The conditions are invariant under an invertible change of state
coordinates. For $B\mapsto TB$, transform
$$
 e\mapsto Te,\quad A\mapsto TAT^{-1},\quad
 w\mapsto T^{-\top}w,\quad Q\mapsto T^{-\top}QT^{-1}.
$$
The scalar polynomials $P_j$ and the scalar conditions do not change.

## The vector inequality

The main point is that the scalar extremal bound remains exact in a
real Hilbert space.

**Lemma.** Let $e$ be a unit vector, and suppose finitely many vectors
$v_i$ satisfy
$$
 \sum_i v_i=e,\qquad \sum_i\|v_i\|\le R=1+2t,
 \qquad t>0.
$$
Put $u=t(1+t)$. If $s>0$ and
$\Delta=s(s+h)-h^2u>0$, then all denominators below are positive and
$$
 \sum_i\frac{\|v_i\|^2}{s+h\langle e,v_i\rangle}
 \le \frac{s+(2s-h)u}{\Delta}
 =\frac{(1+t)^2}{s+h(1+t)}+\frac{t^2}{s-ht}. \tag{5}
$$

To prove the lemma, write $r=\|v_i\|$ and
$\alpha=\langle e,v_i\rangle$. Since
$\|e-v_i\|\le R-r$, squaring gives
$$
 r^2\ge\alpha^2,\qquad 2u-Rr+\alpha\ge0.
$$
These inequalities imply $-t\le\alpha\le1+t$. The two endpoint
denominators have product $\Delta$ and sum $2s+h>0$, so both are
positive. Their sum is positive because $\Delta>0$ implies $h>-s$.

Set
$$
 a=\frac{sR}{2\Delta},\qquad b=\frac{s-2hu}{2\Delta}.
$$
Then
$$
 a+b=\frac{1+t}{s+h(1+t)}>0,
 \qquad a-b=\frac{t}{s-ht}>0,
$$
so $ar+b\alpha\ge0$. The exact identity
$$
\begin{aligned}
 &(s+h\alpha)(ar+b\alpha)-r^2\\
 &\quad=\frac{s}{2u}(2u-Rr+\alpha)(ar+b\alpha)
  +\frac{(s-2hu)^2}{4u\Delta}(r^2-\alpha^2)
\end{aligned} \tag{6}
$$
has nonnegative right side. Divide by the positive denominator and
sum. Since $a>0$, $\sum_i\alpha_i=1$ and $\sum_i r_i\le R$, the
result is at most
$$
 aR+b=\frac{s+(2s-h)u}{\Delta}.
$$
This proves (5). Equality is attained by the two collinear vectors
$(1+t)e$ and $-te$, so the bound is sharp under the stated hypotheses.

## Proof of the theorem

Use the inner product $\langle v,z\rangle_Q=v^\top Qz$. From (2),
$$
 \|e\|_Q=1,\qquad w^\top v=h\langle e,v\rangle_Q.
$$
Induction in (1) gives $P_j(0)=1$, $B_j(0)=e$,
$\deg B_j<j$ for $j>0$, and $\deg P_j=j$ with leading coefficient
$d^j$. The first row is $P_1=1+dx$ and $B_1=e$.

Choose $t>0$ with $u=t(1+t)$ and put $R=1+2t$. Suppose $P_j$ has
simple negative zeros $-a_i$ and write
$$
 \frac{B_j(x)}{P_j(x)}
 =\sum_i\frac{a_i v_i}{x+a_i},\qquad \sum_i v_i=e.
$$
We prove by induction the bound
$$
 \sum_i\|v_i\|_Q\le R. \tag{7}
$$
It holds for the first row, whose only residue vector is $e$.

The recurrence and the logarithmic derivative of $P_j$ give
$$
 F(x)=\frac{P_{j+1}(x)}{P_j(x)}
 =1+dx+\sum_i H_i\frac{x}{x+a_i},
 \qquad H_i=s+ca_i+h\langle e,v_i\rangle_Q>0. \tag{8}
$$
Positivity follows from the lemma and $c\ge0$. Thus $F$ increases
strictly between consecutive poles. At each pole its left and right
limits are $+\infty$ and $-\infty$. Since $d>0$ and $F(0)=1$,
there is also a zero in each exterior gap, with the rightmost zero
strictly below zero. This proves that the new zeros $-b_k$ are simple,
negative, and strictly alternate with the old zeros.

Write
$$
 \frac1{F(x)}=\sum_k\frac{b_k\omega_k}{x+b_k},\qquad
 \omega_k=\frac1{b_kF'(-b_k)}>0,
 \qquad \sum_k\omega_k=1,
$$
and put $V_i(k)=b_k/(a_i-b_k)$. The
[orthogonality identity](signed-residues.md#the-next-residues) is
$$
 \sum_k\omega_kV_i(k)=0,\qquad
 \sum_k\omega_kV_i(k)V_l(k)=\frac{\delta_{il}}{H_i}. \tag{9}
$$
It follows by evaluating $1/F$ and its derivative at its zeros
$-a_i$, and by partial fractions for the products with $i\ne l$.

The new vector residues of $B_{j+1}/P_{j+1}$ are
$$
 z_k=\omega_k\left(e+A\sum_i v_iV_i(k)\right).
$$
Cauchy--Schwarz, (9), (2), and the lemma give
$$
\begin{aligned}
 \left(\sum_k\|z_k\|_Q\right)^2
 &\le\sum_k\omega_k\left\|e+A\sum_i v_iV_i(k)\right\|_Q^2\\
 &=1+\sum_i\frac{\|Av_i\|_Q^2}{H_i}\\
 &\le1+L\frac{s+(2s-h)u}{\Delta}
 \le1+4u=R^2.
\end{aligned}
$$
The last inequality is exactly (4). This proves (7) for the next
row and completes the induction.

## Two Hankel matrices as a certificate

The scalar recurrence determines a rational function
$$
 \frac{N(z)}{D(z)}=w^\top(I-zA)^{-1}e
 =\sum_{k\ge0}g_kz^k;
$$
the [recovery identity](auxiliary-systems.md#what-the-lag-coefficients-determine)
also checks the initial rows. Normalize $D(0)=1$. Choose $m\ge1$
with $\deg N<m$ and $\deg D\le m$, and pad
$D(z)=1+D_1z+\dotsb+D_mz^m$ with zeros when necessary.
Form
$$
 H=(g_{i+j})_{0\le i,j<m},\qquad
 H_2=(g_{i+j+2})_{0\le i,j<m}. \tag{10}
$$

**Corollary.** If
$$
 H\succ0,\qquad 2sH-H_2\succeq0, \tag{11}
$$
the corresponding polynomials have simple negative zeros and
consecutive strict interlacing in every degree, provided the scalar
recurrence and its seeds satisfy the recovery identity.

Here is an explicit realization proving the claim. Index the standard
basis by $0,\dotsc,m-1$, set $e=e_0$, and define the companion matrix
$C$ by
$$
 Ce_i=e_{i+1}\quad(0\le i<m-1),\qquad
 Ce_{m-1}=-\sum_{r=0}^{m-1}D_{m-r}e_r.
$$
Take $w=He_0$. The moments satisfy
$$
 g_{k+m}+D_1g_{k+m-1}+\dotsb+D_mg_k=0\quad(k\ge0).
$$
Consequently $w^\top C^ke_0=g_k$ for every $k\ge0$: the first $m$
values agree, and both sequences satisfy this same recurrence.
Thus the realization has the required rational function. The same
moment recurrence, applied in the last row and column, gives
$$
 C^\top HC=H_2.
$$
Since $h=g_0>0$, setting $Q=H/h$ proves (2) with $A=C$ and
$L=2s$. The preceding corollary applies.

The more general version checks
$$
 h=g_0\ne0,\qquad H/h\succ0,\qquad
 (LH-H_2)/h\succeq0,
$$
together with (3) and (4). It also covers negative $h$.
All these checks use rational arithmetic when $N,D,s,L,u$ are
rational. Only the moments through index $2m$ are required; the
recurrence proves their relevance to every degree.

For diagonal $A$ and positive weights $w_i$, the original coordinates
give a simpler certificate: with $e=\mathbf1$, take
$Q=\operatorname{diag}(w_i/h)$. Then $L=\max_i A_{ii}^2$ works.
In particular, $\max_i A_{ii}^2\le2s$ permits any positive weights,
independently of their number and sum.

The metric theorem also applies when $A$ has nonreal eigenvalues.
For example,
$$
 A=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\quad
 e=\binom{1}{1},\quad w=(h/2)e,\quad Q=I/2
$$
satisfy (2) with $L=1$. Hence every $h>0$ and $s\ge1/2$ give the
conclusion. Here the rational function is $h/(1+z^2)$, whereas the
matrix in (10) is $H=\operatorname{diag}(h,-h)$. This example uses
the metric witness directly.

## A system beyond the previous matrix norm criterion

Take
$$
 A=\begin{pmatrix}0&2\\1&0\end{pmatrix},\qquad
 e=\binom{1}{1},\qquad w=\binom{1}{2},\qquad d=c=s=1.
$$
Then $h=3$, and the rational witness
$$
 Q=\operatorname{diag}(1/3,2/3),\qquad L=2,\qquad u=1/4
$$
satisfies
$$
 Qe=w/h,\quad A^\top QA=2Q,\quad
 \Delta=7/4,\quad D(u)=-1/4.
$$
Thus the system
$$
\begin{aligned}
 P_j&=(4+jx)P_{j-1}+x(1-x)P'_{j-1}-B_{j-1}-2C_{j-1},\\
 B_j&=2C_{j-1}-P_{j-1},\qquad C_j=B_{j-1},
\end{aligned}
$$
with all three initial polynomials equal to one has the conclusion
in every degree. Its first rows are
$$
 1,\qquad 1+x,\qquad 1+7x+x^2,\qquad 1+39x+20x^2+x^3.
$$

Eliminating $B,C$ gives, for $j\ge3$,
$$
\begin{aligned}
 P_j={}&(4+jx)P_{j-1}+x(1-x)P'_{j-1}+3P_{j-2}\\
 &-2\bigl((3+(j-2)x)P_{j-3}+x(1-x)P'_{j-3}\bigr).
\end{aligned}
$$
The associated rational function and Hankel certificate are
$$
 w^\top(I-zA)^{-1}e=\frac{3+4z}{1-2z^2},\qquad
 H=\begin{pmatrix}3&4\\4&6\end{pmatrix}\succ0,
 \qquad H_2=2H.
$$
In particular, (11) includes equality in its semidefinite inequality.

The earlier bound cannot accept any realization of this reduced
rational function with initial vector $e=\mathbf1$, as required by that
criterion. Its poles force eigenvalues $\sqrt2$ and
$-\sqrt2$, so the maximum absolute row sum $M$ satisfies $M^2\ge2$.
Also $H_{\mathrm{old}}=\sum_i|w_i|\ge|h|=3$ and
$S_{\mathrm{old}}=s-\sum_{w_i<0}|w_i|\le1$. For every $t>0$ its
feasibility polynomial therefore satisfies
$$
\begin{aligned}
 &4t(1+t)(S_{\mathrm{old}}-H_{\mathrm{old}}t)
   -M^2(1+2t+2t^2)\\
 &\qquad\le-2-12t^2-12t^3<0.
\end{aligned}
$$
This proves a strict improvement even when the previous criterion is
allowed to change the state coordinates or add redundant states.

## Moments of a positive measure

The proof also applies in a real Hilbert space. Take a unit vector $e$,
a bounded operator $A$, and the feedback functional
$v\mapsto h\langle e,v\rangle$. At each degree the auxiliary polynomial
has finitely many Hilbert-space coefficients, and its partial-fraction
expansion has finitely many residue vectors. The proof uses only their
inner products and the bound $\|Av\|^2\le L\|v\|^2$. Thus the vector
inequality, orthogonality identity, and induction remain valid. In
particular, $h>0$ and $\|A\|^2\le2s$ suffice.

**Corollary.** Let $\nu$ be a probability measure supported on
$[-\sqrt{2s},\sqrt{2s}]$, where $s>0$. Fix $h,d>0$ and $c\ge0$, and put
$$
 \mu_k=h\int \lambda^k\,d\nu(\lambda).
$$
Start with $P_0=1$, and for $j\ge1$ define
$$
 \begin{aligned}
 P_j={}&\bigl(1+(d+c(j-1))x\bigr)P_{j-1}
       +x(s-cx)P'_{j-1}\\
 &+\sum_{k=0}^{j-2}\mu_k(P_{j-1-k}-P_{j-2-k}),
 \end{aligned} \tag{12}
$$
where the sum is empty at $j=1$. Then $P_j$ has $j$ simple negative
zeros, and consecutive rows strictly interlace in every degree.

For the proof use the real Hilbert space $L^2(\nu)$, let
$e(\lambda)=1$, and let $A$ be multiplication by $\lambda$. The
probability normalization gives $\|e\|=1$, and the support gives
$\|A\|^2\le2s$. Put $B_0=e$ and use the auxiliary update
$$
 B_j=AB_{j-1}+(e-Ae)P_{j-1}.
$$
With $C_j=eP_j-B_j$ and $\Delta P_j=P_j-P_{j-1}$, this becomes
$$
 C_j=e\Delta P_j+AC_{j-1},\qquad C_0=0.
$$
Consequently
$$
 h\langle e,C_{j-1}\rangle
 =\sum_{k=0}^{j-2}h\langle e,A^ke\rangle\Delta P_{j-1-k}
 =\sum_{k=0}^{j-2}\mu_k\Delta P_{j-1-k}.
$$
Thus the scalar recurrence is exactly (12). Each displayed sum is
finite, so the Hilbert-space induction proves the strict conclusion
directly.

For a concrete family, take $s=2$, $h=1$, and the probability measure
$$
 d\nu(\lambda)=\frac{\sqrt{4-\lambda^2}}{2\pi}\,d\lambda
 \qquad(-2\le\lambda\le2).
$$
Symmetry gives $\mu_{2k+1}=0$. The substitution $\lambda=2\cos\theta$
evaluates the even moments:
$$
 \mu_{2k}
 =\frac1{2\pi}\int_{-2}^2\lambda^{2k}\sqrt{4-\lambda^2}\,d\lambda
 =\frac1{k+1}\binom{2k}{k}
 =\mathrm{Cat}_k.
$$
The moment generating series is algebraic:
$$
 \sum_{k\ge0}\mu_kz^k
 =\frac{1-\sqrt{1-4z^2}}{2z^2}.
$$
With $d=c=1$, the resulting recurrence is
$$
 \begin{aligned}
 P_j={}&(1+jx)P_{j-1}+x(2-x)P'_{j-1}\\
 &+\sum_{k=0}^{\lfloor(j-2)/2\rfloor}
     \mathrm{Cat}_k(P_{j-1-2k}-P_{j-2-2k}),
 \end{aligned}
$$
again with an empty sum at $j=1$. The corollary proves simple negative
zeros and consecutive strict interlacing in every degree. Its first rows are
$$
 1,\qquad 1+x,\qquad 1+6x+x^2,\qquad
 1+26x+18x^2+x^3.
$$

For this example there is also a finite matrix construction. Let $A$ be
the adjacency matrix of a path with $r$ vertices, and let $e$ be the
coordinate vector at an endpoint. Closed walks give
$e^\top A^{2k}e=\mathrm{Cat}_k$ for $k<r$ and zero for the odd moments.
Moreover $\|A\|\le2$, so $Q=I$ and $L=4=2s$ satisfy the matrix theorem.
For any specified row $P_j$, choose $2r>j-2$. The moments used in its
recurrence agree with the Catalan moments, including all earlier rows.
The finite matrix theorem therefore also proves the stated conclusion.

## Exact checks

The research checker
[check-auxiliary-residues.py](../scripts/check-auxiliary-residues.py)
accepts rational metric and Hankel witnesses. It verifies the displayed
matrix identities, the scalar inequalities, and the vector majorant
identity. Run it from the repository root with Python 3 and SymPy:

```sh
python3 scripts/check-auxiliary-residues.py
python3 scripts/check-auxiliary-residues.py --rows 12
```

The optional second command independently checks negative roots,
simplicity, and strict interlacing through degree 12 for the rational
example, the Catalan example, and the signed-delay example in
[gram-residues.md](gram-residues.md). It also checks the finite path
realization of the Catalan rows.

For a separate rational function, save a JSON object such as

```json
{"kind":"hankel","N":[3,4],"D":[1,0,-2],"d":1,"c":1,"s":1}
```

and pass its path to `--certificate`. This specifies the normalized
auxiliary family in (1). Applying the test to a fitted scalar recurrence
also requires the full operator identity and seed checks in
[auxiliary-systems.md](auxiliary-systems.md#what-the-lag-coefficients-determine).

Rust proof discovery implements the positive-feedback corollary (11)
with $m=\max(1,\deg D,1+\deg N)$ for the reduced transfer: the
`residue_cone` route reports it as the certificate `auxiliary_hankel`
([description](auxiliary-systems.md#two-hankel-matrices-of-the-reduced-transfer)).
The general metric theorem, its negative-feedback version, the Gram
matrix bound and the infinite moment kernels are not part of Rust proof
discovery.
