# A gamma expansion from Fibonacci and Pascal rows

For a fixed integer $a\ge 0$, put
$$
G_N(y)=\sum_{k\ge0}\binom{N-k}{k}\binom{N+a}{k}y^k,\qquad
P_N(x)=(1+x)^N G_N\left(\frac{x}{(1+x)^2}\right).
$$

**Proposition.** The polynomial $P_N$ has $N$ simple negative zeros
and strictly interlaces $P_{N+1}$.

The case $a=1$ gives [A119307](https://oeis.org/A119307). Indeed, its
row of degree $N$ is
$$
\sum_{j=0}^N[t^N](1+(1+x)t+xt^2)^j.
$$
Choosing $N-k$ nonconstant terms, of which $k$ are quadratic, gives
the gamma coefficient $\binom{N-k}k\sum_{j=0}^N\binom j{N-k}$.
The sum equals $\binom{N+1}k$. The catalog recurrence begins at
index one with $N=2$, so its degree is one more than its index.

## A multiplier argument for two consecutive rows

Write $\odot$ for the coefficientwise product and
$F_N(y)=\sum_k\binom{N-k}k y^k$. From
$F_N=F_{N-1}+yF_{N-2}$ and $F_0=F_1=1$ we get
$$
F_N\left(-\frac1{4\cos^2 t}\right)=
\frac{\sin((N+1)t)}{(2\cos t)^N\sin t}.
$$
Thus the roots are simple and negative, at $t=j\pi/(N+1)$ for
$1\le j\le\lfloor N/2\rfloor$. They alternate strictly with those of
$F_{N+1}$, whose largest root lies farthest to the right.

We have $G_N=F_N\odot(1+y)^{N+a}$. As in the
[Hadamard product argument](jacobi-products.md#a-strict-form-of-the-hadamard-product-argument),
a polynomial with negative zeros acts by its coefficients as a
real-rootedness preserver. Since the multiplier has positive coefficients
through the degree of $F_N$, this diagonal map is invertible there.
The image of a neighborhood of a polynomial with simple negative zeros
is an open set of real-rooted polynomials. Thus $G_N$ also has simple
negative zeros.

To prove strict alternation, set $f=F_{N+1}$, $g=(1+y)^{N+a}$
and $H=f\odot\big((1+y)g\big)=G_{N+1}$. Assume $m=\deg f\ge1$.
For any factorization $f=(y+b)u$ set $w=u\odot g$. Then
$$
H=(y+b)w+b(u\odot yg)+(yu\odot g).
$$
Every real pencil of $w$ with either of the last two products
is real-rooted by applying the fixed multiplier $u$ or $g$.
For $m\ge2$, both products have their largest root at zero, and
their degrees are $m-1$ and $m$ respectively. Hence at every zero $s$
of $w$ both products divided by $w'(s)$ are nonpositive, by weak
interlacing. It follows that $H(s)/w'(s)\le0$, so $w$ weakly
interlaces $H$. Indeed, $H-\varepsilon w'$ has strict sign changes
across the roots of $w$ for $\varepsilon>0$, and we can take the
limit. Consequently $w(r)/H'(r)\ge0$ at every zero $r$ of $H$.
This also holds for $m=1$, when $w$ is a positive constant.

By partial fractions, $F_N$ is a positive combination of the
polynomials $u$ obtained by deleting one root of $f$, plus a positive
multiple of $f$ if the two degrees agree. The additional term is
harmless since
$$
f\odot g=H-\frac{yH'}{N+a+1}.
$$
Thus $G_N(r)/H'(r)\ge0$. This inequality holds for every small
perturbation of $F_N$ of the same degree, since the initial
alternation is strict. The functional is nonzero on the constant
polynomial, so the inequality must be strict. This proves strict
alternation, including the case of equal degrees.

The map $x\mapsto x/(1+x)^2$ is a decreasing bijection from
$(-\infty,-1)$ onto $(-\infty,0)$ and an increasing one from $(-1,0)$
onto the same interval. Each negative zero gives two simple zeros.
For odd $N$ there is also a simple zero at $-1$. The order just proved
for the gamma polynomials gives strict interlacing on the full line.

## Recovering and verifying the identity

The checker allows a positive substitution $x\mapsto cx$, a common
nonzero row multiplier and a shifted starting degree. The first seed
gives the degree and common multiplier. The ratio of consecutive leading
coefficients gives $c$. In any degree $N\ge2$ the unscaled linear
coefficient is $N+(N-1)(N+a)$, which determines $a$. The checker
tries $1\le a\le4$ and uses an initial segment through degree at most
31. It compares all seed coefficients, then certifies the operator
identity for every subsequent degree.

In fact put $t=(1+x)z$, $q=xz^2$ and $D=(1-t)^2-4q$.
Binomial expansion gives
$$
\sum_{N\ge0}P_N(x)z^N
=[v^0]\frac{(1+v)^a}{1-t(1+v)-q(1+v)^2/v}
=\frac1{\sqrt D}\left(\frac{1+t-\sqrt D}{2(t+q)}\right)^a.
$$
To see the last equality, take the residue of
$(1+v)^a/(v-tv(1+v)-q(1+v)^2)$ at the small root $\rho$ of the
denominator. For fixed $x>0$ and sufficiently small positive $z$,
this is the sole pole inside the unit circle. The derivative of the
denominator there is $\sqrt D$ and $1+\rho=(1+t-\sqrt D)/(2(t+q))$.
The resulting coefficient identities are polynomial in $x$.

The [auxiliary sequence checker](auxiliary-interlacing.md) applies
the supplied differential recurrence to this algebraic series after
scaling the argument. It checks that the radical part vanishes and
the rational part is a polynomial in $z$ supported before the first
degree computed by the rule. Nonvanishing of the left-hand factor
then proves equality by induction.
