# A fixed differential operator on monomials

Write $U(z)=\sum_{j=0}^d u_j z^j/j!$ with $u_0\ne0$ and let
$$
 p_n(y)=U(\partial_y)y^n=\sum_{j=0}^d u_j\binom nj y^{n-j}.
$$
Terms with $j>n$ are omitted. If $U$ is real-rooted then so is
$p_n$. In fact $U(\partial_y)$ is a product of first-order operators
$1+c\partial_y$ with real $c$, times a nonzero constant. Each preserves
real-rootedness by the sign changes at the old zeros and at infinity,
with a limit for multiple zeros. Moreover $p'_{n+1}=(n+1)p_n$, so
consecutive rows interlace weakly. If the $u_j$ have alternating signs
up to a common factor then the roots are nonnegative. For common signs
they are nonpositive.

For A132014 take $U(z)=(1-z)^2$. The rows start with $1,y-2$ and
$$
 p_n(y)=y^{n-2}\left((y-n)^2-n\right) \qquad(n\ge2).
$$
They equal $(-1)^n n!L_n^{(2-n)}(y)$ by the binomial expansion.
This identifies the multiplicity at zero and the two other roots.

The same proof gives weak interlacing for A235706. Here the recovered
symbol is $U(z)=(1+z)^3$.

## Checking the recurrence

The ordinary generating function is rational in both variables,
$$
 \sum_{n\ge0}p_n(y)z^n=\sum_{j=0}^d \frac{u_j z^j}{(1-yz)^{j+1}}.
$$
For input rows $P_{b+i}(x)=r^i p_{m+i}(x)$, the first degree gives $m$
and consecutive leading coefficients give $r\ne0$. Use a row of degree
at least eight to recover $u_j$ by division by binomial coefficients.
The search takes $2\le d\le8$ and at most 32 initial degrees, checks
every row used for recovery and tests $U$ exactly. Substituting $rz$
for $z$ in the rational series changes the normalization by a common
factor $r^m$. Applying the differential recurrence must leave a
polynomial supported before the first computed degree. The original
denominator is also checked for every computed index.

## Constant rows with an exceptional zero

When all seeds are constants, a characteristic polynomial $(X-r)^d$
gives $P_{b+i}=r^i p_i(1)$ with $p_i(1)$ polynomial in $i$ of degree
less than $d$. Its Newton coefficients $u_j$ are the forward
differences of $r^{-i}P_{b+i}$ at zero. The checker verifies the lag
coefficients and any extra seeds, then uses the same series at $y=1$.
For $2\le d\le8$ and a zero in the seeds it tests the polynomial for
nonvanishing at every integer after the last such zero. Only this tail
is reported. This argument places no root condition on $U$.

For A184366 the catalog groups a scalar sequence into rows with
trailing zeros. At offset $i=0,1,\ldots$ the resulting constant is
$$
 (-1)^i\left(1+i-3\binom i2-2\binom i3\right)
 =(-1)^i(2i+1)\left(1-i(i+1)/6\right).
$$
The row at offset 2 is zero. All later rows are nonzero constants.
The conclusion is specific to this grouping.
