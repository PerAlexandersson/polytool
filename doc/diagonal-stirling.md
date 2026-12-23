# Diagonals of the Stirling triangle

Let $b>0$. Write $e_k$ for the elementary symmetric polynomial, and set
$$
 a_{m,k}=e_k(b,b+1,\ldots,b+m-k-1),\qquad
 f_m(y)=\sum_{k=0}^{\lfloor m/2\rfloor}a_{m,k}y^k.
$$
The list has length $m-k$, and $e_0=1$ also for the empty list.

**Theorem.** The polynomials $p_n(x)=x^n f_{n+1}(-1/x)$ for $n\ge0$
have only nonnegative roots. The multiplicity at zero is
$\lfloor n/2\rfloor$ and consecutive rows interlace weakly.

For $b=1$ the coefficient of $x^j$ in $p_n$ is the signed Stirling
number of the first kind $s(j+2,2j+2-n)$, taken as zero outside the
usual range. Indeed this coefficient is
$(-1)^{n-j}e_{n-j}(1,\ldots,j+1)$, by the expansion of a falling
factorial. The recurrence for A104416 has the first two rows
$p_2=x^2-3x$, $p_3=x^3-6x^2+2x$ and recurrence index $n-1$.

## An interlacing pair

The elementary symmetric recursion gives
$$
 a_{m,k}=a_{m-1,k}+(b+m-k-1)a_{m-2,k-1}\qquad(m\ge2),
$$
with missing coefficients zero. Put $\theta=y\partial_y$ and
$$
 B_m(y)=\sum_k (b)_{m-k}a_{m,k}y^k,\qquad
 T_m=b+m-1-\theta,\qquad A_m=T_m B_{m-1}.
$$
Here $(b)_j=b(b+1)\cdots(b+j-1)$ and $(b)_0=1$. Then
$B_0=1$, $A_1=B_1=b$ and
$$
 B_m=T_m(B_{m-1}+y A_{m-1})\qquad(m\ge2).
$$
Indeed, the second term contributing to $[y^k]B_m$ has multiplier
$(b+m-k-1)^2$ on $[y^{k-1}]B_{m-2}$, one factor from each operator.

We prove that $B_m(y)+w A_m(y)$ is nonzero whenever $y,w$ have
positive imaginary parts. For $m=1$ this is immediate. Suppose it
holds for $m-1$ and write $B=B_{m-1}, A=A_{m-1}$. Both $A$ and $B$
are real-rooted by specialization at $w=0$ and by taking $w$ to infinity
after division by $w$, using Hurwitz's theorem. Their zeros are negative
by coefficient positivity and the nonzero constant terms. Also
$A/B$ has nonpositive imaginary part in the upper half-plane, since
$-B/A$ cannot be in that half-plane. As $\deg A\le\deg B$,
$$
 \frac{A(y)}{B(y)}=c+\sum_i\frac{d_i}{y+s_i},\qquad
 c,d_i\ge0,\quad s_i>0.
$$
Indeed, after cancellation a pole of order at least two would give
both signs of the imaginary part on a small upper semicircle. The
residues are nonnegative by the same sign condition and $c\ge0$ by
evaluation at positive infinity. Now $yA/B$ has nonnegative imaginary
part there, so $B+y A+w B$ never vanishes for these $y,w$.

The operator $T_m$ preserves this property. In fact, on polynomials
of degree at most $d=\lfloor m/2\rfloor$ its finite multiplier symbol is
$$
 \sum_{k=0}^d\binom dk (b+m-1-k)t^k
 =(1+t)^{d-1}\big(b+m-1+(b+m-1-d)t\big).
$$
It has only negative roots since $m\ge2$ and $b>0$. Apply the
[finite multiplier criterion](rna.md#the-diagonal-operator) after
normalizing the constant term. The degree bound holds since
$\deg B\le d$ and $1+\deg A\le d$. This yields
$B_m+w A_m$ and completes the induction.

## Removing the rising factorials

At fixed $m\ge1$ multiply coefficient $k$ of both polynomials by
$1/(b)_{m-k}$. In degree $d=\lfloor m/2\rfloor$ the symbol is
$$
 \sum_{k=0}^d\binom dk\frac{t^k}{(b)_{m-k}}
 =\frac{d!}{(b)_m}t^d L_d^{(b+m-d-1)}(-1/t).
$$
This follows by the binomial expansion of the generalized Laguerre
polynomial. Its zeros before reversal are positive by orthogonality
with the weight $x^{b+m-d-1}e^{-x}$ on the positive ray, so the symbol
has only negative roots. The finite multiplier criterion again applies.
The resulting polynomials are precisely $f_m$ and $f_{m-1}$, since
$$
 (b+m-1-k)(b)_{m-1-k}=(b)_{m-k}.
$$
Thus $f_m+w f_{m-1}$ is nonzero in the product of upper half-planes.

In particular the $f_m$ have only negative roots. The ratio
$R=f_m/f_{m-1}$ has nonnegative imaginary part in the upper half-plane.
Its degree at infinity is at most one, and $R(0)=1$. By the same
partial fraction argument,
$$
 R(y)=1+c y+\sum_i d_i\frac{y}{y+s_i},\qquad
 c,d_i\ge0,\quad s_i>0.
$$
For $m=n+1$, $n\ge1$, the reversal yields
$$
 \frac{p_n(x)}{p_{n-1}(x)}
 =xR(-1/x)=x-c+\sum_i d_i\frac{x}{1-s_i x}.
$$
This function increases strictly between its poles. All its poles
after cancellation are simple with negative residues. Its linear
part has slope one, hence there is a zero in every gap and one on
each exterior interval, or one zero if there are no poles.
Restoring common factors gives weak interlacing. The degree of
$f_{n+1}$ gives the stated multiplicity at zero.

## Recurrence recognition

In the reversed variable the elementary symmetric recursion gives
$$
 p_0=1,\qquad p_1=x-b,\qquad
 p_n=x p_{n-1}-x(b+1+x\partial_x)p_{n-2}\quad(n\ge2).
$$
For $b=1$ this recovers the A104416 rule.

The checker allows $P_{i+j}(x)=Cr^j p_{d+j}(cx)$ with $C,r\ne0$
and $c>0$. The three multipliers on $xP_{i+j-1}$, $xP_{i+j-2}$ and
$x^2P'_{i+j-2}$ must be $cr$, $-cr^2(b+1)$ and $-cr^2$ respectively.
These determine $b,c,r$. The checker compares the full operators
after clearing the denominator and checks that the original denominator
does not vanish on the recurrence range. The first seed gives $d,C$,
and every seed is checked against the elementary symmetric functions,
up to degree 64 for the last seed.
