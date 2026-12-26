# Consecutive Narayana polynomials

For $j\ge1$ put
$$
 N_j(x)=\sum_{k=0}^{j-1}\frac{1}{j}\binom jk\binom j{k+1}x^k.
$$

**Theorem.** For any fixed real $a>0$, set $p_0=1$ and
$$
 p_n=aN_{n+1}+(1-a)(1+x)N_n\qquad(n\ge1).
$$
Then $p_n$ has $n$ simple negative zeros and strictly interlaces $p_{n+1}$.

For $a=2$ these are the rows of the recurrence for A319251.
The first rows are $1$, $1+x$, $1+4x+x^2$, $1+8x+8x^2+x^3$.
In the gamma expansion, the transformation multiplies the $k$th
coefficient of $N_{n+1}$ by $1+2k(a-1)/n$, since that coefficient is
$\binom n{2k}\binom{2k}k/(k+1)$ by the
[Narayana generating function](schroeder-narayana.md#a-differential-operator).

## An interlacing criterion

Let $E_0=1$, $E_1=t$ and
$$
 E_{n+1}=(1+r_n)t E_n-r_n E_{n-1},\qquad
 0<r_1\le r_2\le\cdots<1.
$$
Define $F_0=1$ and $F_n=a E_n+(1-a)t E_{n-1}$ for $n\ge1$.
We claim that the $F_n$ have simple zeros in $(-1,1)$ and consecutive
polynomials strictly interlace.

First, the $E_n$ have this property. They satisfy
$E_n(\pm1)=(\pm1)^n$ and have positive leading coefficients.
At a zero of $E_n$, the sign of $E_{n+1}$ is opposite to that of
$E_{n-1}$. These signs and the two endpoints give all the zeros by
induction. Likewise, $F_n$ brackets the zeros of $E_{n-1}$, since
$F_n(\pm1)=(\pm1)^n$ and $F_n=aE_n$ at those zeros.

For $-1<t<1$ we have the strict Turán inequality
$$
 \Delta_n=E_n^2-E_{n-1}E_{n+1}>0.
$$
Indeed $\Delta_1=r_1(1-t^2)>0$. For $n\ge2$,
$$
 \Delta_n-r_{n-1}\Delta_{n-1}
 =(r_n-r_{n-1})E_{n-1}(E_{n-1}-tE_n).
$$
If the right side is nonnegative, use induction. Otherwise
$|E_n|>|E_{n-1}|$, so the recurrence gives
$$
 \Delta_n\ge (|E_n|-|E_{n-1}|)(|E_n|-r_n|E_{n-1}|)>0.
$$
At any zero of $F_n$,
$$
 E_{n-1}F_{n+1}=E_n F_n-a\Delta_n=-a\Delta_n<0.
$$
Thus the signs of $F_{n+1}$ alternate at these zeros, starting with
negative sign at the largest one. Together with the endpoint values
this proves the claim.

## Application to Narayana rows

Take $t=(1+x)/(1-x)$ and $E_n(t)=N_{n+1}(x)/(1-x)^n$.
Then $E_n=P_n^{(1,1)}(t)/(n+1)$ by the binomial formula for the
Jacobi polynomial. The Jacobi recurrence gives $r_n=n/(n+3)$.
Equivalently, one can verify directly from the binomial coefficients
that
$$
 (n+3)N_{n+2}=(2n+3)(1+x)N_{n+1}-n(1-x)^2N_n.
$$
We now have $p_n(x)=(1-x)^n F_n(t)$, and the change of variable
takes the negative axis increasingly onto $(-1,1)$. This proves
the theorem for all $a>0$.

## Recognition from a scalar recurrence

Let $S=\sum_{n\ge0}N_{n+1}(x)z^n$. Lagrange inversion gives
$$
 S=1+(1+x)zS+xz^2S^2,\qquad
 P=\sum_{n\ge0}p_n(x)z^n=1-a+\big(a+(1-a)(1+x)z\big)S.
$$
In particular the operator can be checked in a single quadratic
extension using the root $S$ with constant coefficient one.

For $a=2$ and $\theta=z\partial_z$, the identity corresponding to
A319251 is
$$
\begin{aligned}
 &(\theta+2)P
 -z\left(\frac{9+5x}2+\frac{5x-5}2\theta+x(11-x)\partial_x\right)P\\
 &\qquad -z^2\left(-2x+\frac{11-14x-x^2}2\theta+2x(x-3)\partial_x\right)P
 -2z^3(x-1)\theta P
 =2+\frac{x-3}2 z+2z^2 .
\end{aligned}
$$
This follows by implicit differentiation of the quadratic for $S$,
multiplication by $1-(1+x)z-2xz^2S$, and elimination of $S^2$.
Taking the coefficient of $z^n$ for $n\ge3$ gives the catalog rule
at recurrence index $n+1$.

The checker allows $P_{i+j}(x)=Lr^j p_{d+j}(cx)$ with $L,r\ne0$
and $c>0$. Each unscaled row is monic with constant term one, so
the first two rows determine $L,r,c$ and $d$. For $n\ge2$,
$$
 [x]p_n=n+\binom{n-1}{2}+a(n-1),
$$
which determines $a$. The checker generates any additional rows
needed to recover the parameter and verifies every supplied seed
against the binomial sums. The last row used for this step can have
degree at most 31. It applies the supplied operator to $P(rz,cx)$
with the appropriate index shift, verifying that the radical part
vanishes and the polynomial residual is confined to the prescribed
prefix. It also checks the input denominator on the full rule range.
