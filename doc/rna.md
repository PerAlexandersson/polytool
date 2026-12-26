# RNA rows and a common coefficient multiplier

For $\beta>0$, define
$$
 p_n(x)=\sum_{k=0}^{\lfloor n/2\rfloor}
 \binom{n-k}{k}\binom{n+1-k}{k}
 \frac{k!}{(\beta)_k}x^{n-k},\qquad
 (\beta)_k=\prod_{j=0}^{k-1}(\beta+j).
$$

**Theorem.** For $n\ge0$, the multiplicity at zero of $p_n$ is
$\lceil n/2\rceil$. Its remaining zeros are simple and negative.
Consecutive rows interlace weakly.

The catalog recurrence for A110319 gives $\beta=2$, so the last
factor in the coefficients is $1/(k+1)$. The first rows, starting
at $n=1$, are
$$
 x,\quad x+x^2,\quad 3x^2+x^3,\quad x^2+6x^3+x^4.
$$

## The diagonal operator

Write
$$
 F_m(t)=\sum_k\binom{m-k}{k}t^k.
$$
The recursion $F_m=F_{m-1}+tF_{m-2}$ with $F_0=F_1=1$ gives
$F_m(-s^2)=s^m U_m(1/(2s))$, with $U_m$ the Chebyshev polynomial
of the second kind. The zeros are
$$
 -\frac1{4\cos^2(j\pi/(m+1))},\qquad
 1\le j\le \lfloor m/2\rfloor.
$$
Thus $F_n$ strictly interlaces $F_{n+2}$, since
$j/(n+3)<j/(n+1)<(j+1)/(n+3)$ for $1\le j\le\lfloor n/2\rfloor$.
In particular $F_{n+2}/F_n$ has positive linear coefficient at infinity
and negative residues. Its imaginary part is positive in the upper
half-plane. Equivalently, $F_{n+2}(t)+w F_n(t)$ is nonzero for both
$t,w$ in that half-plane.

Put $d=\lfloor(n+2)/2\rfloor$. The reversed rows
$A(t)=t^np_n(1/t)$ and $B(t)=t^{n+1}p_{n+1}(1/t)$ are obtained
from $F_n$ and $F_{n+2}$ by multiplying the coefficient of $t^k$ by
$$
 M_k=\binom{n+1-k}{k}\frac{k!}{(\beta)_k}.
$$
We will use the same multiplier on both polynomials. For even $n$ we
have $M_d=0$.

Recall the finite multiplier criterion. If
$\sum_{k=0}^d\binom dk m_k t^k=\prod_{i=1}^d (1+a_i t)$ with
$a_i\ge0$, then coefficientwise multiplication by $m_k$ preserves
nonvanishing in the upper half-plane for polynomials of degree at most
$d$, unless the result vanishes identically. The coefficients may depend
on further variables in the upper half-plane. Indeed polarize the
polynomial in $t$, replacing $t^k$ by $e_k(t_1,\ldots,t_d)/\binom dk$,
then substitute $t_i=a_i t$. Zero $a_i$ are allowed by taking a limit
and applying Hurwitz's theorem.

For completeness, polarization preserves nonvanishing by successively
splitting off variables. For $f$ of degree at most $d$ the first step
is $f(t)+(u-t)f'(t)/d$. Fix every other variable in the upper half-plane.
If $\operatorname{Im}t>0$ and $L=f'(t)/f(t)\ne0$, its zeros $r_i$
satisfy $\operatorname{Im}r_i\le0$, and
$$
 -\operatorname{Im}L\ge \operatorname{Im}(t)\sum_i|t-r_i|^{-2}
 \ge \operatorname{Im}(t)|L|^2/d.
$$
A zero of the split expression would give $u=t-d/L$, of imaginary
part at most zero. If $L=0$ the expression is already nonzero.
The degree in $t$ drops to at most $d-1$. Iterating the step gives
the stated polarization, as one sees on each monomial.

The binomial expansion of the Jacobi polynomial gives
$$
 C_d(t)=\sum_{k=0}^d\binom dk^2 \frac{k!}{(\beta)_k}t^k
 =\frac{d!}{(\beta)_d}(1-t)^d
   P_d^{(\beta-1,0)}\left(\frac{1+t}{1-t}\right).
$$
All its zeros are negative by orthogonality on $(-1,1)$ with weight
$(1-x)^{\beta-1}$. Apply the criterion first with symbol
$F_{n+1}$ to $C_d$. The resulting polynomial
$$
 \sum_{k=0}^d\binom dk M_k t^k
$$
has only negative zeros by reality of its coefficients, positivity
of its constant term and nonnegativity of the other coefficients.
Thus $M_k$ satisfies the criterion, with a zero $a_i$ when $n$ is even.

## Returning to the original variable

In particular $A$ has only negative zeros. They are simple because
$F_n$ is an interior point of the real-rooted polynomials of degree
$\lfloor n/2\rfloor$, and every $M_k$ up to that degree is positive.
The diagonal map is invertible on this space and sends a neighborhood
of $F_n$ into the real-rooted polynomials. A repeated zero would
contradict this property, since a repeated linear factor can be
perturbed into a nonreal pair.

The polynomial $B(t)+wA(t)$ is nonzero for $t,w$ in the upper half-plane.
It cannot vanish identically in $t$, since its constant term is $1+w$.
Therefore $B/A$ has nonnegative imaginary part there. Its simple poles
have nonpositive residues, by approaching a pole vertically. Its degree
at infinity is at most one, with nonnegative linear coefficient.
As $A(0)=B(0)=1$, we can write
$$
 \frac{B(t)}{A(t)}=1+b t+\sum_i c_i\frac{t}{t+a_i},
 \qquad b,c_i\ge0,\quad a_i>0.
$$
Here $-a_i$ are the roots of $A$ and we allow $c_i=0$.
Consequently
$$
 \frac{p_{n+1}(x)}{p_n(x)}
 =x\frac{B(1/x)}{A(1/x)}
 =x+b+\sum_i c_i\frac{x}{1+a_i x}.
$$
This ratio increases strictly between its poles, with negative
residues and linear term $x$ at infinity. Its numerator and denominator
after cancellation strictly interlace. Restoring common factors gives
weak interlacing in the asserted direction. The exact multiplicity
at zero follows from the last nonzero coefficient in the defining sum.

## Recognition of the RNA recurrence

For $\beta=2$ let $a_{n,k}=[x^{n-k}]p_n$. For $n\ge2$,
$$
 (n+3)a_{n,k}=(n+3+2k)a_{n-1,k}+(5n+3-8k)a_{n-2,k-1}.
$$
Indeed, dividing the two earlier coefficients by $a_{n,k}$ gives
$$
 \frac{(n-2k)(n-2k+1)}{(n-k)(n-k+1)},\qquad
 \frac{k(k+1)}{(n-k)(n-k+1)}.
$$
These also give the correct zeros at the boundaries, and outside the
support all three coefficients vanish. With $D=\partial_x$ this proves
$$
 (n+3)p_n=\big((3n+1)x-2x^2D\big)p_{n-1}
         +\big((11-3n)x+8x^2D\big)p_{n-2}.
$$
This is the A110319 rule with seeds $p_1=x$, $p_2=x+x^2$.

The checker recognizes $P_{i+j}=Lr^j p_{N+j}(cx)$ with $L,r\ne0$
and $c>0$. The degree of the first seed determines $N$, the ratio
of leading coefficients is $cr$, and the ratio of the derivative
multipliers is $-4r$. The four operator coefficients are compared
exactly after clearing the denominator and shifting the index.
Every seed is checked against the binomial sum, up to order 64 for
the last seed. The original denominator must stay nonzero throughout
the recurrence range. This recognition uses $\beta=2$ only.
