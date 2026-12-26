# Eulerian polynomials with a geometric sum removed

**Proposition.** Put $S_n(x)=1+x+\cdots+x^n$. For real $m\ge1$ the polynomial
$$
 Y_n(x)=m E_{n+1}(x)-(m-1)S_n(x)
$$
has $n$ simple negative zeros. Here $E_{n+1}$ counts permutations on
$n+1$ letters by descents. The choices $m=2,4$ give A176200 and A176204.

## Reduction to a difference

Write $y=x/(1+x)^2$ and
$$
 E_{n+1}(x)=(1+x)^n G_n(y),\qquad S_n(x)=(1+x)^n T_n(y).
$$
Both gamma polynomials have degree $d=\lfloor n/2\rfloor$. For $G_n$
all zeros are simple and negative, by induction in
$G_{n+1}=(1+2ny)G_n+y(1-4y)G_n'$ from $G_1=1$.
Indeed the leading term of degree $d+1$ cancels when $n$ is even,
and is positive when $n$ is odd. Evaluation at the roots of $G_n$
gives a zero in every gap and one between the largest root and zero,
and a further zero on the left when the degree increases.
For $T_n$ the roots are the distinct positive numbers
$1/(4\cos^2(\pi j/(n+1)))$, $1\le j\le d$, by pairing conjugate
roots of unity in $S_n$.

For $n\ge2$ it suffices to show that $G_n-T_n$ has $d$ simple
nonpositive roots. Indeed the derivative of $G_n/T_n$ has numerator
of degree at most $2d-2$. Rolle's theorem gives $d-1$ distinct negative
zeros between the roots of $G_n$, and, applied to $T_n/G_n$, it gives
$d-1$ distinct positive zeros between the roots of $T_n$. These are
all the zeros of the derivative. Thus on $(-\infty,0]$ there are
$d$ intervals of strict monotonicity. Each contains one root at
level zero. If there are $d$ simple nonpositive roots at level one,
none of them is a critical point, so each interval contains one.
It follows that each level in $[0,1)$ is attained at $d$ distinct
negative points. Apply this to $v=(m-1)/m$.
The two branches of $x\mapsto x/(1+x)^2$ give two simple negative roots
per point, with one additional simple zero at $-1$ for odd $n$.
For $n=0,1$ the result holds directly.

## A recurrence on the interval

Set $z=(1+x)/(1-x)$, so $x=(z-1)/(z+1)$. Put
$$
 W_n(z)=\frac{E_{n+1}(x)}{(1-x)^n},\qquad
 B_n(z)=\frac{S_n(x)}{(1-x)^n}
 =\left(\frac{z+1}2\right)^{n+1}
  -\left(\frac{z-1}2\right)^{n+1},\qquad
 P_n(z)=\frac{W_n(z)-B_n(z)}{z^2-1}.
$$
The numerator vanishes at both endpoints. Each of $W_n,B_n,P_n$
is even for even $n$ and odd for odd $n$. We have $|B_n(z)|\le1$ on $[-1,1]$.
In these coordinates $W_{n+1}=zW_n+(z^2-1)W'_n/2$, by the Eulerian
recurrence. Also $z B_n+(z^2-1)B'_n/2-B_{n+1}=(n+2)(z^2-1)B_{n-1}/4$
by the explicit expression. Hence $P_1=0$ and
$$
 P_{n+1}=2zP_n+\frac{z^2-1}{2}P'_n+\frac{n+2}{4}B_{n-1}
 \quad(n\ge1).
$$
In particular
$$
 A_n=P_n(1)=\frac{2^{n+1}-n-3}{4},\qquad A_{n+1}>2A_n \quad(n\ge2).
$$

We prove that $P_n$ has degree $n-2$ with all its roots simple in
$(-1,1)$ for $n\ge2$. This gives the required statement about $G_n-T_n$
because
$$
 z^n(G_n-T_n)\left(\frac{z^2-1}{4z^2}\right)=(z^2-1)P_n(z).
$$
The positive zeros of $P_n$ give $d-1$ distinct negative points, and
$z=1$ supplies zero. These exhaust the degree bound $d$.

## Finite starting rows

We have $P_2=3/4$, $P_3=5z/2$. For $4\le n\le7$ the following table
gives positive multiples of $P_n$ and sample points at which the signs
alternate, by substitution. Parity supplies the other roots, including
the root at zero for odd $n$.

| $n$ | Positive multiple of $P_n$ | Sample points |
| --- | --- | --- |
| 4 | $115z^2-15$ | $0,1$ |
| 5 | $357z^3-133z$ | $1/4,1$ |
| 6 | $5033z^4-3402z^2+273$ | $0,1/2,1$ |
| 7 | $5039z^5-5048z^3+993z$ | $1/4,3/4,1$ |

Finally
$$
 256P_8=362871 z^6-483933 z^4+161061 z^2-7935.
$$
The table gives signs at the two ends of each interval and a lower
bound for $|P'_8|$ there. Direct rational interval bounds suffice.
In $128P'_8=z(1088613z^4-967866z^2+161061)$ substitute the left
endpoint for positive powers with positive coefficients and the right
endpoint for negative terms to bound the expression in parentheses
from below. Reverse for the upper bound.

| Interval | Signs | Lower bound |
| --- | --- | ---: |
| $(243/1000,244/1000)$ | $-,+$ | 203 |
| $(665/1000,666/1000)$ | $+,-$ | 274 |
| $(911/1000,912/1000)$ | $-,+$ | 753 |

These three positive roots and their negatives account for all six.

## A residue estimate using both endpoints

If the simple roots of $P_n$ are $r_i\in(-1,1)$, define
$$
 p_i=\frac1{(1-r_i^2)P'_n(r_i)},\quad
 M_n=\sum_i|p_i|,\quad
 K_n=\frac1{25}\left(\frac56\right)^{n-8}.
$$
We will maintain $M_n\le K_n$ for $n\ge8$.
The table proves the initial bound since
$$
 M_8 \le 2\left(
 \frac1{203(1-(244/1000)^2)}
 +\frac1{274(1-(666/1000)^2)}
 +\frac1{753(1-(912/1000)^2)}\right)<\frac1{25}.
$$
Partial fractions of $1/P_n$ at both endpoints show that
$\sum_i p_i=(1/P_n(1)-1/P_n(-1))/2$, of absolute value at most
$1/A_n$. Thus $\sum_i p_i^2\le(M_n^2+A_n^{-2})/2$ by separating
positive and negative parts. By parity we also have
$$
 M_n=\sum_i\frac1{(1-r_i)|P'_n(r_i)|},\qquad
 \sum_i(1+r_i)p_i^2=\sum_i p_i^2 .
$$

Write $F=P_{n+1}/P_n$, $R=F(1)=A_{n+1}/A_n>2$. Its partial fractions
take the form
$$
 F(z)=(1+n/2)z-\sum_i\frac{v_i}{z-r_i},\qquad
 v_i=\frac{1-r_i^2}2\left(1-\frac{n+2}2 B_{n-1}(r_i)p_i\right).
$$
Indeed the recurrence gives the coefficients at the poles and at
infinity, and the ratio is odd. Since $(n+2)K_n/2\le1/5$ for $n\ge8$,
we obtain $v_i\ge(2/5)(1-r_i^2)>0$. Thus $F$ increases between
consecutive poles and takes the values $\pm R$ at $\pm1$.
Consequently $P_{n+1}$ has $n-1$ simple roots in $(-1,1)$, one in
each gap and one between each extreme pole and the adjacent endpoint.

At each new root $s$, put
$$
 w_s=\frac{R}{(1-s)F'(s)},\qquad
 \sigma_i=\frac{v_i}{R(1-r_i)},\qquad z_i(s)=\frac{1-s}{s-r_i}.
$$
The vectors $\sqrt{w_s}(1,(\sqrt{\sigma_i}z_i(s))_i)$ form the rows
of an orthogonal matrix. Indeed,
$$
 \frac{F(z)}{R}=1+\frac{1+n/2}{R}(z-1)-\sum_i\sigma_i\frac{1-z}{z-r_i}.
$$
Dividing by $1-z$ and subtracting the equations at distinct zeros gives
$1+\sum_i \sigma_i z_i(s)z_i(t)=0$. Differentiation at $s$ gives
$1+\sum_i\sigma_i z_i(s)^2=1/w_s$. The matrix is square.
In particular $\sum_s w_s=1$. From
$$
 \frac1{P_n(s)}=\frac1{A_n}+\sum_i\frac{z_i(s)}{(1-r_i)P'_n(r_i)}
$$
and orthogonality we obtain
$$
 \sum_s\frac{w_s}{P_n(s)^2}
   =\frac1{A_n^2}+R\sum_i\frac1{v_i(1-r_i) P'_n(r_i)^2}.
$$
Since $P'_{n+1}(s)=F'(s)P_n(s)$, Cauchy–Schwarz and parity now give
$$
\begin{aligned}
 M_{n+1}^2
 &=\frac1{R^2}\left(\sum_s \frac{w_s}{|P_n(s)|}\right)^2\\
 &\le A_{n+1}^{-2}+\frac5{2R}\sum_i(1+r_i)p_i^2\\
 &\le A_{n+1}^{-2}+\frac5{4R}(M_n^2+A_n^{-2}).
\end{aligned}
$$
We have $A_n^{-1}\le K_n/5$ for $n\ge8$ since $A_8=501/4$
and $A_{n+1}>2A_n$. Thus the last bound is at most
$(1/100+(5/8)(1+1/25))K_n^2=(33/50)K_n^2<K_{n+1}^2$.
This completes the proof.

## Scalar operator for recognition

For $R_n=1+nx+x(1-x)\partial_x$, the residual
$U_n=Y_n-R_nY_{n-1}$ equals $(m-1)(n+1)x S_{n-2}$ for $n\ge2$,
and $U_1=0$. Hence
$$
 n(n-1)U_n=(n+1)(n-1)(1+x)U_{n-1}-n(n+1)x U_{n-2}
 \quad(n\ge3).
$$
The normalized linear coefficient of $Y_n$ is
$1+m(2^{n+1}-n-3)$ for $n\ge2$, determining $m$.

The checker allows a positive argument scale, a nonzero geometric
row scale and shifted indices. It compares all six terms of the
operator and checks every seed, up to degree 64 for the last seed.
The resulting proof gives simple negative roots in every degree.
It makes no claim about interlacing.

## Starting with rows

The adaptive fit of A176200 needs enough rows to distinguish the
lag-three rule from candidates that agree only at small indices.
The following command fits 15 rows and verifies the other 17.

```sh
polytool oeis generate A176200 --count 32 --format rows |
  polytool recurrence find --first-index 0 --max-index-degree 3 \
    --max-derivative-order 1 --max-variable-degree 3 --max-recurrence-length 3 \
    --max-denominator-index-degree 2 --max-denominator-variable-degree 0 \
    --fit-extra-rows 4 --json > rule.json
polytool recurrence prove --explain < rule.json
polytool recurrence prove --json < rule.json | polytool recurrence prove --verify
```

The same commands work for A176204. The fit suggests the recurrence.
The identity for $U_n$ above identifies it with the stated family
for all $n$, and the residue estimate proves the root claim.
