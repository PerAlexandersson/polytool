# Powers of the Narayana and squared Pascal triangles

The Rust route `hypergeometric_row` recognizes the matrix squares
described below, including their reversals. The following argument
works for arbitrary weighted products of the same type.

## A family of triangles

Fix a real $\nu\ge0$. Put $D_0=1$, $D_n=n!\prod_{i=1}^n(i+\nu)$, and
define a lower triangular matrix, with indices starting at zero, by

$$
M_\nu(q)_{n,j}=\frac{D_n}{D_jD_{n-j}}q^{n-j},\qquad q>0.
$$

**Theorem.** For any $m\ge1$ and $q_1,\ldots,q_m>0$, the row
polynomials of $M_\nu(q_1)\cdots M_\nu(q_m)$ have only negative
real zeros. Consecutive rows weakly interlace.

At $q=1$, $M_0(1)_{n,j}=\binom nj^2$ and
$M_1(1)_{n,j}=\binom{n+1}{j}\binom{n+1}{j+1}/(n+1)$.
Thus the theorem covers every positive integer matrix power of both
the entrywise square of Pascal's triangle and the Narayana triangle.

### Proof

Let $F(z)=\sum_{j\ge0}z^j/D_j$. Write $P_n(t)$ for the row
polynomial, in increasing powers of $t$. The factors $D_j$ at
intermediate indices cancel in each matrix product, giving

$$
P_n(t)=D_n[z^n]F(tz)\prod_{i=1}^m F(q_i z). \tag{1}
$$

We first approximate $F$ coefficientwise by polynomials
$F_N(z)=\sum_{j=0}^N\binom Nj j! z^j/(N^j D_j)$ for $N\ge1$.
Leibniz's rule gives

$$
F_N(-Nx)=
\frac{x^{-\nu}e^x}{\prod_{i=1}^N(i+\nu)}
\frac{d^N}{dx^N}\left(e^{-x}x^{N+\nu}\right).
$$

Integration by parts $N$ times shows orthogonality to every polynomial
of degree less than $N$ for the positive weight $x^\nu e^{-x}$ on
$(0,\infty)$. The boundary terms vanish since the derivatives of
orders less than $N$ vanish at both ends. If there were fewer than $N$
sign changes, the product of the linear factors at the sign changes
would contradict this orthogonality. Hence
$F_N(z)=\prod_{i=1}^N(1+a_i z)$ with all $a_i>0$.

Replace $F$ by $F_N$ in (1). Up to $D_n$ the result is the elementary
symmetric polynomial $e_n$ of the $L=(m+1)N$ entries
$w=(a_i t,a_i q_1,\ldots,a_i q_m)_{1\le i\le N}$. Take $N\ge n$.
For $\operatorname{Im}t>0$, the polynomial

$$
e_n(w+y\mathbf1)=\frac1{(L-n)!}
\left(\frac d{dy}\right)^{L-n}\prod_{i=1}^L(y+w_i)
$$

has all its zeros in the closed lower half-plane by Gauss–Lucas.
Any real zero must be strictly negative. Indeed the starting real
zeros are strictly negative and a polynomial with a nonreal zero in
the lower half-plane and none above has a logarithmic derivative with
strictly negative imaginary part at every real nonzero value of the
polynomial. This excludes new real zeros on differentiation. If all
zeros are real, ordinary interlacing suffices.

In particular $e_n(w)$ is nonzero for $\operatorname{Im}t>0$, so as a
real polynomial in $t$ it has only real zeros. Its coefficients and
constant term are positive. Taking the logarithmic derivative in $y$
at zero gives

$$
\operatorname{Im}\frac{(L-n+1)e_{n-1}(w)}{e_n(w)}\le0
\qquad(\operatorname{Im}t>0).
$$

After cancellation, every pole of this real rational function is
simple with positive residue. A higher order pole would give both
signs along rays in the upper half-plane. The numerator degree is one
less than the denominator degree, so the ratio decreases from positive
to negative infinity between successive poles. Restoring common
factors gives weak interlacing. The coefficientwise limit preserves the
degrees and these ordered root inequalities. The limiting constant
terms are positive. This proves the theorem.

## Recognition by coefficient ratios

For $m=2$, $q_1=q_2=1$ and integral $\nu\ge0$, Vandermonde's identity
gives, with $r=M-j$,

$$
C(M,j)=[t^j]P_M=\frac{D_M}{D_j}
\frac{(\nu!)^2(2r+2\nu)!}{r!(r+2\nu)!(r+\nu)!^2}.
$$

Indeed $[z^r]F^2$ is the sum of
$(\nu!)^2\binom{r+\nu}{k}\binom{r+\nu}{r-k}/(r+\nu)!^2$ over $k$.
The ratio $C(M,j)/C(M,j-1)$ and the corresponding ratio after
reversal are respectively

$$
\frac{(j-M-1)(j-M-1-\nu)(j-M-1-2\nu)}
{4j(j+\nu)(j-M-\nu-1/2)},\qquad
\frac{4(j-M-1)(j-M-1-\nu)(j+\nu-1/2)}
{j(j+\nu)(j+2\nu)}.
$$

The Rust route `hypergeometric_row` checks the factor multisets up to a
fixed positive multiplier for a nonnegative integer affine $M=M(n)$.
The constant factor just rescales the variable. The row relation proved
by the annihilator applies at **every** positive integer $j$. Neither
denominator vanishes there, and both numerators first vanish at $M+1$.
Thus a certified nonzero constant term determines the entire row up to
a nonzero scalar, including the vanishing tail. When $M$ has slope one,
the interlacing in the theorem applies. Reversal takes reciprocals of
the negative roots, reversing both ordered lists. This argument uses a
common scaling, orientation and $\nu$ across all rows.

## Identifying the stored recurrences

For $M=n$, the seeds are $P_0=1$, $P_1=2+t$. For $n\ge2$ write

$$
dP_n=(u+vt)P_{n-1}+ct(1-t)P'_{n-1}+bt(t-4)P_{n-2}.
$$

| Catalog entry | $\nu$ | Rule index | $d$ | $u$ | $v$ | $c$ | $b$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| [A318397](https://oeis.org/A318397) | 0 | $n$ | $n^2$ | $4n^2-2n$ | $6n^2-8n+3$ | $8n-6$ | $3(n-1)^2$ |
| [A095801](https://oeis.org/A095801) | 1 | $n+1$ | $(n+2)(n+3)$ | $4n^2+14n+6$ | $6n(n+1)$ | $8n+6$ | $3n(n-1)$ |

These are the specializations at $\nu=0,1$ of

$$
\begin{aligned}
d&=(n+2\nu)(n+3\nu), &u&=2(n+3\nu)(2n+2\nu-1),\\
v&=6n^2+14n\nu-8n+6\nu^2-9\nu+3, &c&=2(4n+6\nu-3),\\
b&=3(n-1)(n+\nu-1).
\end{aligned}
$$

Put $L_i=i(i+\nu)$ and
$R_r=r(r+2\nu)(r+\nu)/(2(2r+2\nu-1))$.
Dividing the coefficient equation by $C(n,j)$ gives the identity

$$
d=(u+cj)\frac{R_r}{L_n}+
(v-c(j-1))\frac{L_j}{L_n}+
b\frac{L_j(L_{j-1}-4R_r)}{L_nL_{n-1}} .
$$

This follows by expansion for every nonnegative integer $\nu$. The factors
$R_0=L_0=0$ handle the endpoints and no term exceeds degree $n$.
Thus verification requires only rational identities and the two
seeds. For [A367177](https://oeis.org/A367177) reverse the first
family, replacing $P_n(t)$ by $t^nP_n(1/t)$. This changes $u+vt$ to
$v-c(n-1)+(u+c(n-1))t$ and $bt(t-4)$ to $b(1-4t)$, keeping the
derivative term. The seeds become $1,1+2t$, as required.
