# Alternating combinations of adjacent Chebyshev polynomials

Fix real $u$, $\beta>0$ and let
$$
 U_{-1}=0,\qquad U_0=1,\qquad
 U_n=(x-u)U_{n-1}-\beta U_{n-2}\quad(n\ge1).
$$
These are monic translates and rescalings of the Chebyshev polynomials
of the second kind. For arbitrary real $d_0,d_1$, nonzero $L_0,L_1,r$
and $N\ge0$, consider
$$
 P_{i+j}=L_k r^{\lfloor j/2\rfloor}
           (U_{N+j}+d_k U_{N+j-1}),\qquad k=j\bmod 2.
$$

**Proposition.** Every $P_{i+j}$ has $N+j$ simple real zeros.
If $d_0=d_1$, consecutive rows strictly interlace.

Indeed, for each fixed $d$ the polynomials $V_n=U_n+dU_{n-1}$
satisfy $V_0=1$, $V_1=x-u+d$ and
$$
 V_n=(x-u)V_{n-1}-\beta V_{n-2}\qquad(n\ge2).
$$
Inductively $V_n$ alternates in sign at the zeros of $V_{n-1}$.
Since the polynomials are monic and $\beta>0$, there is also a sign
change between each extreme zero and the corresponding infinity.
This gives $n$ distinct real zeros, strictly interlacing the preceding
ones. Applying this separately to $d_0$ and $d_1$ proves the assertion.

## Recognition from lags two and four

Eliminating $V_{n-1}$ and $V_{n-3}$ gives
$$
 V_n=((x-u)^2-2\beta)V_{n-2}-\beta^2 V_{n-4}\qquad(n\ge4).
$$
Each parity can therefore use its own $d_k$. After restoring the
scales the common recurrence is
$$
 P_{i+j}=r((x-u)^2-2\beta)P_{i+j-2}-r^2\beta^2 P_{i+j-4}\qquad(j\ge4).
$$
The three coefficients of the quadratic determine $r,u,\beta$.
The checker compares both multipliers identically after clearing
denominators and checks nonvanishing throughout the rule range.

The degree of the first row gives $N$. The leading coefficients of the
first two rows give $L_0,L_1$. For a monic $V_n$ of positive degree
the coefficient of $x^{n-1}$ equals $d-nu$, so rows $j=2,1$ determine
$d_0,d_1$ even when $N=0$. The checker compares every seed to the
reconstructed polynomial. The last seed may have degree at most 64.

## Signed binomial rows

For [A187660](https://oeis.org/A187660), take $N=u=0$, $\beta=1$,
$r=-1$ and $(L_0,L_1)=(d_0,d_1)=(1,-1)$. Then
$$
 P_{i+j}=(-1)^{\lceil j/2\rceil}(U_j+(-1)^j U_{j-1})
 =\sum_{k=0}^j(-1)^{\lfloor 3k/2\rfloor}
     \binom{\lfloor (j+k)/2\rfloor}{k} x^k.
$$
Indeed, the recurrence gives
$U_m=\sum_{b=0}^{\lfloor m/2\rfloor}(-1)^b\binom{m-b}{b}x^{m-2b}$.
For $k=j-2b$ use the term of $U_j$, and for $k=j-1-2b$ the term of
$U_{j-1}$. These give the displayed binomial coefficients and signs.

Here the two corrections differ. Consecutive rows need not interlace.
For example, the root of $1-x$ lies to the right of both roots of
$1-x-x^2$.

```sh
polytool oeis info A187660 --json | jq .recurrence_data |
  polytool recurrence prove --explain
```
