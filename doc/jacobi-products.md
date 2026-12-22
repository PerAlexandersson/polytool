# Strict interlacing for coefficientwise products of Jacobi polynomials

For $f=\sum_j f_j x^j$ and $g=\sum_j g_j x^j$, put
$f\odot g=\sum_j f_jg_j x^j$. The row ratio in
`hypergeometric_row` can recognize a product of two Jacobi families.
The interlacing argument works for arbitrary pairs of strictly
interlacing sequences with negative zeros.

## A strict form of the Hadamard product argument

**Proposition.** Fix $m\ge 1$. For $i=m-1,m$ let $f_i,g_i$ have
degree $i$, positive leading coefficients and simple negative
zeros. Suppose $f_{m-1}$
strictly interlaces $f_m$ and $g_{m-1}$ strictly interlaces $g_m$.
Then $f_{m-1}\odot g_{m-1}$ strictly interlaces $f_m\odot g_m$,
and both products have simple negative zeros.

**Proof.** We first recall why the coefficient sequence of a polynomial
$u$ of degree $d$ with negative zeros is a multiplier sequence.
If $p$ has only real zeros and $\operatorname{Im} z>0$, then
$$
(u\odot p)(z)=[y^d]\,y^d u(z/y)p(y).
$$
For $d>0$, the polynomial on the right before coefficient extraction has
$d$ zeros strictly below the real axis and all other zeros real.
Differentiating preserves the closed lower half-plane. Its real zeros
can only come from repeated zeros, with multiplicity reduced by one.
Indeed, off the zeros the logarithmic derivative on the real axis has
strictly negative imaginary part. This argument continues at each
differentiation as long as the degree is positive, since the mean of
the zeros is unchanged. The $d$th derivative cannot vanish at zero
unless $x^{d+1}$ divides $p$, in which case $u\odot p=0$. The case
$d=0$ is immediate.

In particular, the coefficientwise product of two degree-$d$
polynomials with simple negative zeros and positive leading
coefficients has simple negative zeros. Real-rootedness follows from the preceding argument and all
coefficients are positive. For simplicity, fix one factor. Its
coefficientwise action is an invertible linear map on polynomials
of degree at most $d$. It maps an open neighborhood of the second
factor into the real-rooted polynomials. A polynomial with a repeated
root has no such neighborhood, since a repeated pair can be perturbed
to a nonreal conjugate pair.

Write $h=f_m\odot g_m$. The case $m=1$ is immediate. For $m\ge 2$,
delete one root from each polynomial, writing
$f_m=(x+a)u$ and $g_m=(x+b)v$, with $a,b>0$. Put $w=u\odot v$.
Then
$$
h=(x+ab)w+a(u\odot xv)+b(xu\odot v).
$$
Every real linear combination of $w$ and $u\odot xv$ is real-rooted,
by applying the multiplier $u$ to $(A+Bx)v$. By the interlacing
criterion for real pencils, the two polynomials weakly interlace.
They both have degree $m-1$, and $u\odot xv$ has its largest root
at zero, to the right of all roots of $w$. Thus, at each root $s$ of
$w$, we have $(u\odot xv)(s)/w'(s)\le 0$. The same holds for
$xu\odot v$. Consequently $h(s)/w'(s)\le 0$, so $w$ weakly
interlaces $h$. For example, this follows by replacing $h$ with
$h-\varepsilon w'$ and taking $\varepsilon\downarrow 0$ after
using the strict alternating signs at the roots of $w$.

The partial fraction expansion of $f_{m-1}/f_m$ has positive
residues. Thus $f_{m-1}$ is a positive linear combination of the
polynomials $u$ obtained by deleting one root. The same holds for
$g_{m-1}$ and $v$. At every root $r$ of $h$ we now obtain
$$
\frac{(f_{m-1}\odot g_{m-1})(r)}{h'(r)}\ge 0,
$$
since this inequality holds for each $w$. Finally, $f_{m-1}$ varies
over an open set while the other three polynomials remain fixed and
the input interlacings stay strict. The displayed linear functional
of $f_{m-1}$ is nonzero, as $g_{m-1}(0)>0$. It must therefore be
strictly positive. This proves the proposition.

Equivalently, writing $q=f_{m-1}\odot g_{m-1}$ and $h=f_m\odot g_m$,
the Wronskian has the following positive decomposition,
$$
h'q-hq'=\sum_{h(r)=0}\frac{q(r)}{h'(r)}
\left(\frac{h(x)}{x-r}\right)^2>0
\qquad(x\in\mathbb R).
$$
This follows by differentiating $q/h$ and clearing the denominator.

## Three choices of Jacobi coordinates

For $a,b>-1$, let $J_m(t)=P_m^{(a,b)}(t)/P_m^{(a,b)}(1)$ in the
usual Jacobi normalization. Its zeros are simple, lie in $(-1,1)$
and strictly interlace those of the next degree by orthogonality
for the positive weight $(1-t)^a(1+t)^b$. Consider the polynomials
$$
H_m^{a,b}(x)=(1-x)^m J_m\left(\frac{1+x}{1-x}\right),\quad
S_m^{a,b}(x)=J_m(1+2x),\quad
R_m^{a,b}(x)=x^m S_m^{a,b}(1/x).
$$
The corresponding zeros lie in $(-\infty,0)$, $(-1,0)$ and
$(-\infty,-1)$, respectively. All three substitutions preserve
strict alternation, including the order reversal for $R$.

The binomial expansion of Jacobi polynomials gives
$$
[x^j]H_m^{a,b}=
\binom{m+a}{m-j}\binom{m+b}{j}\Big/\binom{m+a}{m},
\qquad
[x^j]S_m^{a,b}=\binom mj\frac{(m+1+a+b)_j}{(1+a)_j},
$$
where $(u)_j$ is the rising factorial. Thus the adjacent coefficient
ratio for $1\le j\le m$ is $(m+1-j)/j$ times the following factor.

| Family | Additional factor |
| --- | --- |
| $H_m^{a,b}$ | $(m+1+b-j)/(j+a)$ |
| $S_m^{a,b}$ | $(j+m+a+b)/(j+a)$ |
| $R_m^{a,b}$ | $(m+1+a-j)/(2m+1+a+b-j)$ |

All coefficients are positive. For the last denominator, use
$2m+1+a+b-j\ge m+1+a+b>0$ when $m\ge1$.
By the proposition, any two of these families, with independent
fixed parameters, have a coefficientwise product with simple negative
zeros and strict consecutive interlacing. A fixed positive rescaling
of the argument and nonzero row multipliers preserve these conclusions.

## Fixed multipliers

Another option starts with a single $H_m^{a,b}$. For $u,v>-1$ the
diagonal operator $D_m^{u,v}$ multiplies coefficient $j$ by
$$
\frac{1}{(1+u)_j(1+v)_{m-j}}.
$$
This contributes a factor $(m+1+v-j)/(j+u)$ to the adjacent ratio.
Each application preserves strict interlacing in consecutive degrees.

Indeed, the first factor is independent of $m$ and
$$
\frac1{(1+u)_j}
=\lim_{N\to\infty} N^{-j}
\prod_{i=1}^N\left(1+\frac{j}{u+i}\right).
$$
This follows by cancellation, leaving $(N+1+u)_j/(1+u)_j$ in
the product. The operator $x\partial_x+c$ preserves real-rootedness
for $c>0$ by Rolle's theorem applied to $|x|^c p(x)$ on each
half-line, including zero as an endpoint. A zero of $p$ at the
origin keeps its multiplicity. Thus every finite product above
preserves real-rootedness, as does the limit. Applying the same
operator to both members of an interlacing pair preserves
real-rootedness of the entire pencil, hence weak interlacing.
All diagonal entries are positive, so the operator maps an open
set of strict pairs to an open set. A weakly interlacing pair on
this open set must be strict. Repeated roots are excluded as
before, and a shared simple root would allow one polynomial to
move its root past the other's by a small translation. Reversing
each polynomial at its own degree, applying the multiplier with
parameter $v$ and reversing back proves the assertion for the
second factor as well.

**Corollary.** For every fixed integer $r\ge2$,
$$
B_{m,r}(x)=\sum_{j=0}^m\binom mj^r x^j
$$
has simple negative zeros and strictly interlaces $B_{m+1,r}$.
Indeed $B_{m,2}=H_m^{0,0}$, and
$B_{m,r+1}=m!D_m^{0,0}B_{m,r}$. The proof works for arbitrary
$r$, while the automatic ratio search has a total degree bound of four.

## Examples and recognition

The table gives one factorization for each example, up to a row
multiplier. Write $m$ for the degree and $c$ for the argument scale
in $(F_m\odot G_m)(cx)$.

| Entry | $F_m$ | $G_m$ | $c$ |
| --- | --- | --- | --- |
| A142470 | $H_m^{1,1}$ | $H_m^{2,2}$ | $1$ |
| A155497 | $H_m^{1,1}$ | $H_m^{-1/2,-1/2}$ | $1$ |
| A155516 | $H_m^{-1/2,-1/2}$ | $H_m^{1/2,1/2}$ | $1$ |
| A202750 | $H_m^{0,0}$ | $H_m^{0,0}$ | $1$ |
| A278880 | $S_m^{1/2,-1/2}$ | $R_m^{1/2,-1/2}$ | $1$ |
| A370232 | $S_m^{-1/2,1/2}$ | $S_m^{-1/2,1/2}$ | $1/16$ |

For example, $[x^j]S_m^{-1/2,1/2}=4^j\binom{m+j}{2j}$, which
explains the scale for A370232. Two more examples use the fixed
multipliers, again up to a row multiplier,
$$
\begin{aligned}
\text{A056940}&\quad D_m^{1,1}D_m^{2,2}H_m^{3,3},\\
\text{A140982}&\quad D_m^{1,0}D_m^{2,1}H_m^{2,2}.
\end{aligned}
$$

The checker works with an exact relation between neighboring
coefficients, valid for every index in the certified range.
For an integer affine degree $m=n+r\ge0$, it removes two copies of
$(j-m-1)/j$ and tries both pairings of the remaining monic linear
factors. The slopes determine which line of the table applies.
The intercepts determine $a,b$, which must be greater than $-1$.
Each $S$ or $R$ contributes a minus sign when its ratio is written in
monic factors. After accounting for those signs the remaining scale
must be constant and positive. If there is just one copy of
$(j-m-1)/j$, the three remaining pairs must all have the form in
the $H$ line. One pair gives the Jacobi polynomial, the other two
give the fixed multipliers.

An independent degree bound is essential. For example, in A278880
the $R$ denominator vanishes at $j=2m+1$. The row relation alone
would allow a new coefficient there. The checker verifies the upper
support bound, in these examples by checking the initial degrees and
$e-d\le \ell$ for each term $x^e D^d P_{n-\ell}$ of the rule.
It also requires $e\ge d$ so that the scalar recurrence for the
constant term only uses earlier constants. The certified nonzero
constant term and the ratio on $1\le j\le m$ now determine the
entire polynomial. Any earlier rows and interlacings are checked
separately.

## Verifying the fourth-order relation

Let $p(n,j)c_{n,j}+q(n,j)c_{n,j-1}=0$ be a candidate relation,
where $c_{n,j}=[x^j]P_n$. With $\theta=x\partial_x$ this says that
$H_n=p(n,\theta)+xq(n,\theta+1)$ annihilates $P_n$. The general
search for a system of row identities uses at most three derivatives.
Here we already have a fourth-order candidate. We take $H_n$ itself
as the first generator.

For a lag-one rule $d(n)P_{n+1}=A_n P_n$ the required step is an
operator identity
$$
\nu(n,x) H_{n+1} A_n = B_n H_n
$$
with nonzero $\nu$, tested by right pseudo-division. This proves
induction wherever $\nu(n,x)$ is nonzero as a polynomial in $x$.
The checker verifies the first row and restarts the induction by
checking the next row at each exceptional integer index.

For lag two we work on $(P_n,P_{n+1})$. The checker fits a second
generator involving both rows, with derivative order at most three
and degrees at most four in $n$ and $x$. This gives at most
$2\cdot4\cdot5\cdot5=200$ unknown coefficients. It shifts each
generator, eliminates $P_{n+2}$ by the rule and reduces the resulting
operator by the two generators. Both remainders must vanish.
It verifies the resulting identities by composition and checks the
initial and restart windows exactly. Thus the fit only suggests
generators. Replay repeats the proof of their invariance.

## Recovering higher binomial powers from the operator

The exponent can be read from the recurrence without fitting a
coefficient ratio of the same degree. Suppose the first index is $s$
and the first seed has degree $m_0$. Put $M=m_0+n-s$. Write
$c_{n,k}=[x^k]P_n$. A one-step differential rule with multipliers
of the form $x^j(a_j(n)+x b_j(n))$ on the $j$th derivative gives
$$
d(n)c_{n,k}=U(n,k)c_{n-1,k}+V(n,k)c_{n-1,k-1},
$$
where $U=\sum_j a_j(n)k^{\underline j}$ and
$V=\sum_j b_j(n)(k-1)^{\underline j}$ use falling factorials.

Put $A(n)=U(n,0)$. For an integer $r\ge 2$ and $c>0$ the identity
$$
U(n,k)(M-k)^r+V(n,k)k^r/c=A(n)M^r
$$
proves $P_n(x)=C_n B_{M,r}(cx)$ from matching seeds and
$C_n=A(n)C_{n-1}/d(n)$. Indeed multiply by
$C_{n-1}\binom Mk^r c^k/M^r$ and use the two adjacent binomial
identities. These are valid also at $k=0,M$. No term produces any
higher power. The checker verifies that $A$ and $d$ have no zero at
any integer index in the rule range. Each seed may have its own
nonzero multiplier.

At the first rule index, differentiate the identity in $k$ at zero
and evaluate the original identity at $k=M$ to obtain
$$
r=M\,\partial_k U(n,0)/A(n),\qquad c=V(n,M)/A(n).
$$
The checker verifies the proposed identity in $\mathbb Q[n,k]$.
This direct search covers derivative orders $4\le d_*\le32$,
right-hand coefficient arrays with at most 65 index rows and
$5\le r\le d_*+1$. The upper bound on $r$ follows by reducing
the identity modulo $k^r$. The resulting Taylor polynomial of
$A(n)(1-k/M)^{-r}$ has a nonzero coefficient at $k^{r-1}$.
The general ratio fit handles smaller powers.

Conversely, an operator of order $r-1$ exists for every integer
$r\ge2$. Define
$$
W(t)=\sum_{j=0}^{r-1}\binom{r+j-1}j t^j.
$$
Then $(1-t)^rW(t)+t^rW(1-t)=1$. Subtracting one gives a polynomial
of degree at most $2r-1$ vanishing to order at least $r$ at both
zero and one. Taking $d=A=M^{r-1}$, $U=A W(k/M)$ and
$V=c A W(1-k/M)$ gives the required identity. Expanding in the
two falling factorial bases recovers the differential rule.

## Recovering two polynomial factors

The preceding binomial powers have coefficient ratio
$((M+1-k)/k)^r$ up to a constant. More generally, suppose that
$A(t)=t\,a(t)$ and $B(t)=t\,b(t)$, where $a,b$ have positive
leading coefficients and all their roots are real and strictly less
than one. Assume that at least one of $a,b$ is nonconstant.

**Proposition.** Write $F!_j=\prod_{i=1}^j F(i)$, with $F!_0=1$.
For any nonzero real $C_M$ the polynomials
$$
P_M(x)=C_M\sum_{k=0}^M\frac{x^k}{A!_k B!_{M-k}}
$$
have simple negative roots and strictly interlace in consecutive degrees.

**Proof.** Start with $(1+x)^M$. Up to a row multiplier and a
fixed positive rescaling of $x$, each factor $t+u$ of $a$ contributes
the multiplier $1/(1+u)_k$. Each factor $t+v$ of $b$ contributes
$1/(1+v)_{M-k}$. All parameters exceed $-1$.

For the first factor, reverse the rows if necessary. Put
$L_M=\sum_k\binom Mk x^k/(1+u)_k$. Comparing coefficients gives
$$
(M+1+u)L_{M+1}=(x+2M+1+u)L_M-M L_{M-1}.
$$
Since $L_0=1$ and $L_1=1+x/(1+u)$, the signs at the zeros of $L_M$
alternate and force strict interlacing, including the two exterior
zeros. All coefficients are positive, so all zeros are negative.
Each remaining factor preserves strict interlacing by the
[fixed multiplier argument](#fixed-multipliers). Reversal also
preserves strict alternation on the negative axis. This proves
the proposition, including repeated and irrational roots of $a,b$.

### Recovering the factors

Let $c_{n,k}=[x^k]P_n$ for the supplied recurrence, whose first
index is $s$. Take $M=\deg P_s+n-s$. We seek a relation
$$
A(k)c_{n,k}=B(M+1-k)c_{n,k-1}\qquad (1\le k\le M).
$$
A common positive rescaling permits $B(1)=1$. For every $M>0$,
$$
\frac{c_{n,M-1}}{M c_{n,M}}=a(M),
\qquad
\frac{c_{n,1}}{M c_{n,0}}=\frac{b(M)}{A(1)}.
$$
Thus the two ends of the rows determine two univariate interpolation
problems. The checker uses twelve positive degrees, recovers $A(1)$
and rescales the second polynomial. It tests the remaining rows and
every seed, including all interior coefficients. It checks
real-rootedness of $a,b$ exactly and positivity of every coefficient
of $a(1+t),b(1+t)$. Together these tests give the root and sign
conditions without requiring a factorization over the rationals.

### Verifying the recurrence

Write $f(n)$ for the left-hand factor. For a lag-one rule with
coefficient multipliers $U,V$ as above, put
$\rho(n)=U(n,0)/f(n)$. Substituting the proposed formula reduces to
$$
U(n,k)B(M-k)+V(n,k)A(k)=f(n)\rho(n)B(M).
$$
In fact the proposed row scales satisfy
$C_n/C_{n-1}=\rho(n) B(M)$, where $C_n=c_{n,0} B!_M$.

For lag $L$ up to three, the checker proposes a rational ratio
$\rho(n)=c_{n,0}/c_{n-1,0}$ with numerator and denominator degrees
at most two when $L>1$. It checks the ratios in the last $L$ seeds
and proves that $\rho$ is defined and nonzero from the first required
ratio onward. It also checks $f(n)\ne0$ throughout the rule range.

Put $F_{[j]}(t)=\prod_{i=0}^{j-1}F(t-i)$. A term
$w(n)x^{d+j}\partial_x^d P_{n-h}$ contributes
$$
w(n)(k-j)^{\underline d} A_{[j]}(k) B_{[h-j]}(M-k)
$$
to the polynomial $S_h(n,k)$ obtained by summing these expressions
over lag $h$. Indeed, multiplication by $A!_k B!_{M-k}$ clears the
denominators of the coefficient at $k-j$ in degree $M-h$, leaving
this expression times $C_{n-h}$. We require $0\le j\le h$.
Out-of-range terms vanish because the products then contain $A(0)$
or $B(0)$. No term produces a power above $M$.

Starting with $E_0=f(n)$, compute
$$
E_h=E_{h-1}\rho(n-h+1)B(M-h+1)-S_h(n,k).
$$
The residual of the recurrence after clearing the factorials is
$C_{n-L} E_L$. The checker clears the remaining scalar denominators
and requires the zero polynomial in $\mathbb Q[n,k]$. The formula
now follows by induction from the seeds, with no assumption that
the sampled ratios continue.

This search in `hypergeometric_row` handles $\deg A,\deg B\le12$,
derivative order at most twelve and index degree at most 32. It runs
when the general fit cannot supply a split row relation.
The [CLI example](cli-recurrence.md#recovering-multipliers-from-coefficients)
has $A(t)=t(t^2+3t+1)$ and $B(t)=t$.
