# The strip and singularity estimates for real parameters between two and three

Let $2\le m\le3$, $e=1/m$ and $a^2=1-e$. The [characteristic
continuation](negative-euler-contact.md) and [transport of the leading
term](negative-euler-two.md) work throughout this interval, using
$a^2$ in place of $1/2$ inside each square root. Here are the details
of the estimates that depend on the parameter.

## The edge flow contracts

Write $u=A+iB=u(\pi/2+ix)$, $S=\sinh x$, $T=\cosh x$, $Z=B+S$
and $C-iD=\sqrt{1-e-(A+iZ)^2}$. Then $u'=i(T-C+iD)$ in $x$.
By strict comparison on the real segment $A(0)$ increases
with $e$, since both the initial value and right side increase.
Thus $A(0)<0.525$ by the [initial enclosure at two](negative-euler-contact.md#initial-value-at-the-middle-for-m2).
As in the proof at two,
$$
 0<A\le 0.525/T,\qquad C^2\ge S^2+1/2-0.525^2,\qquad
 0\le B\le 0.53x/T.
$$
Indeed $B'\ge-B$ and $B'\le 0.53/T-BS/T$, since, writing
$c=1/2-0.525^2$, the convexity of $z\mapsto\sqrt{z^2+c}$ gives
$C\ge\sqrt{S^2+c}+BS/T$ and
$T-\sqrt{S^2+c}=(1-c)/(T+\sqrt{S^2+c})\le (1-\sqrt c)/T<0.53/T$.
Consequently $|u|<0.7$ and for $x\ge2.9$ the two quantities $k,N_*$
in the [quadratic test](negative-euler-distribution.md#a-quadratic-in-the-eigenvalue)
are at most $3(0.53)^2(1+x^2)/T^2<0.097$, using $|B'|\le0.53x/T$
and $\cosh 2.9>9.1$. The bound decreases there. As in the test at
two, (9) there is positive since
$(1-2q)(1-4q)-4q-6q^2>0$ at $q=0.097$.

For two parameters in the range we have
$$
 |u_1(x)-u_2(x)|\le
 \frac{|A_1(0)-A_2(0)|+1.07 x|e_1-e_2|}{T}.
$$
Indeed, interpolate linearly between $(e_1,u_1)$ and $(e_2,u_2)$
at fixed $x$. Along that segment $Z\ge S$, $0\le D=AZ/C\le A$,
$S/T\le Z/C<1$ by the same algebraic estimates. For the complex
right side $F=i(T-\sqrt{1-e-(u+iS)^2})$ we have
$$
 \Re F_u=-\frac ZC\frac{C^2+A^2}{C^2+D^2}\le-S/T,\qquad
 |F_e|\le 1/(2C)\le1.07/T.
$$
Thus the upper derivative of $T|u_1-u_2|$ is at most $1.07|e_1-e_2|$.

## Checking the remaining interval

The calculation verifies 1,010,309 spectral boxes and 78,419
boxes for the characteristic directions. From the repository root run

```sh
g++ -std=c++17 -O3 -Wall -Wextra -Werror scripts/check-negative-euler-range.cpp -o /tmp/check-range
python3 scripts/check-negative-euler-range.py | /tmp/check-range
```

The [initial values](../scripts/check-negative-euler-range.py) use
the same two polynomial barriers as the proof at two, now with
$a=\sqrt{1-e}$, degree 189 and perturbation $10^{-9}(1+t)^2$.
The [interval checker](../scripts/check-negative-euler-range.cpp)
uses the same outward integer arithmetic as the characteristic rays.
Set $i=48000(1/2-e)$, ranging continuously from 0 to 8000.
The code starts with intervals of width 20 in $i$ and bisects at
grid points as needed. For the left endpoint it integrates the
edge equations by Taylor's theorem through $x=2.9$. For a step
of length $d$ the box for $A,B$ is padded by $d$, checking
$|A'|,|B'|<1$ there. For $S,T$ the linear approximation is padded
by $[0,10d^2]$, since their second derivatives lie between 0 and 20.
The second derivatives of $A,B$ on the box follow from
$$
 C'-iD'=-(A+iZ)(-D+i(2T-C))/(C-iD).
$$
They give Taylor enclosures throughout the step and at the right
endpoint. For $S,T$ the endpoint uses second order Taylor with
the third derivatives on the same box. The contraction bound above
then encloses the *whole* parameter interval, using the initial
values at both ends.

Use the [localization test](negative-euler-contact.md#localization-of-the-exceptional-eigenvalues-for-m2)
with $k=|u|^2/e$ and $J=L^2-(4k/e)(F^2+yG^2)$ in its notation.
Besides the Bernstein test for $f=-J'$, one can check $L(V)>0$
and the first four Bernstein coefficients of $J$ on $[0,V]$,
where $V=v^2$. The fifth is zero. Positivity amounts to
$$
 J(0)>0,\quad 4J(0)>Vf(0),\quad 6f(V)>Vf'(V),\quad f(V)>0.
$$
To avoid cancellation set $Y=Tp-S$ and $R+iH=e/u-Tv-iY$.
Then
$$
 f(V)=\frac{4L(V)|u|^2}{e^2v}(CR-DH).
$$
Indeed $w=2e\lambda$ satisfies
$w^2-2(Th+iY)w+e(1-(p-ih)^2)=0$ for $h=\sqrt y$.
At $h=v$ its principal root is $w=e/u$ and logarithmic derivative
in $h$ is $(C-iD)/(R+iH)$. Differentiate the product formula for
the Schur slack, using $|1-\lambda_1\bar\lambda_2|^2=
4|R+iH|^2/|w|^2$ for the normalized roots at this endpoint.
Here $L(V)>0$ ensures separation.

If neither test succeeds, subdivide $z=h/v$ in $[0,1]$.
The roots are $Th+iY$ plus or minus the square root of
$$
 R^2-H^2-(T^2-e)v^2(1-z^2)+2izRH.
$$
Retain $|wu|\ge e$, with $r=e/(wu)$. The checks give $p^2+v^2<2$
and the following bounds in the remaining boxes. For $i\ge900$
the spectral tests suffice. For the successive ranges with endpoints
$0,100,200,400,600,900$ take $d=0,0.02,0.055,0.13,0.24$ respectively.
Then
$$
 x\le0.12-0.15d,\quad |r|^2\ge0.81+0.36d,\quad
 \Re r\ge0.83+0.4d,\quad -0.55+d\le\Im r\le0.34-d/2-2x.
$$
The [ray argument](negative-euler-contact.md#following-the-characteristics-into-the-known-domain)
now applies on these boxes. The code checks the same two strict
inequalities with the whole interval of $e$ and the corresponding
monotone enclosure of $A(0)$ on each parameter slice.

Finally the [transport argument](negative-euler-two.md) uses only
$A(0)<0.53$, $a^2\ge1/2$ and $c_0<1/3$ in its numerical bounds.
The last follows since $(1-c_0)^2=a(1+c_0)$ and $a$ increases with
$m$. The positivity estimate near zero has lower bound
$m((n-1)/n-n/(4(n-1)))+2/n\ge2-n/(2(n-1))$ for $n\ge3$.
Thus both the strip bound and the two singularities follow.
