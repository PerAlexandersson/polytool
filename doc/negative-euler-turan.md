# Turán inequalities on the negative axis

For the [Eulerian recurrence with a negative lag](negative-euler-lag.md)
write
$$
 \mathcal T_n(x)=P_n(x)^2-P_{n-1}(x)P_{n+1}(x),\qquad n\ge1.
$$

**Theorem.** For every real $m\ge2$ the polynomials $P_n$ have
simple negative zeros and consecutive rows strictly interlace
through degree **100**. More precisely, for $1\le n<100$ and
every $x<0$, all coefficients of $\mathcal T_n(x)$ in powers of
$m-2$ are nonnegative, with positive constant term.

The [Wronskian test](negative-euler-forward.md#exact-checks) uses
the same checking method to reach row 101. With the
[quotient bound](negative-euler-bracket.md#the-second-difference-and-a-quotient-bound),
the Turán inequality implies both Wronskian signs. The
[fixed-parameter check](negative-euler-eventual.md#a-finite-check)
covers more degrees for the four catalog examples.
For unbounded degree, the following results concern the sign of
$\mathcal T_n$ itself on the whole negative axis.

* For each fixed real $m\ge2$, the inequality holds in
  [all sufficiently large degrees](negative-euler-turan-eventual.md).
  The proof estimates a second difference in the row number. The
  unknown starting degree leaves a gap after the finite check.
* For $m\ge10^{160}$, an [induction on rational functions](negative-euler-turan-induction.md)
  proves the inequality in **every degree**. The correction to a
  logarithmic derivative has an exact recurrence in which two large
  terms cancel.
* A [criterion using three consecutive squared roots](negative-euler-trajectories.md)
  gives a different way to prove both interlacing and the Turán
  inequality. Each squared root should be convex and log-concave
  in the degree at fixed rank from the outside. These bounds hold
  for the outermost $\lfloor\delta\sqrt{n/\log n}\rfloor$ ranks
  uniformly for some absolute $\delta>0$ and all sufficiently large
  $n$. For each fixed real $m\ge2$ they hold at
  [every rank eventually](negative-euler-all-ranks.md).

## The induction

It would suffice to prove $\mathcal T_n(x)>0$ for every $n\ge1$
and $x<0$. Indeed start with $P_0=1$, $P_1=1+x$. At each zero
$r$ of $P_n$ the inequality says
$$
 P_{n-1}(r)P_{n+1}(r)<0 .
$$
By interlacing, $P_{n-1}$ alternates in sign there and is positive
at the rightmost zero. This puts one zero of $P_{n+1}$ in each
internal gap and one between the rightmost zero and zero since
$P_{n+1}(0)=1$. Monicity supplies the last sign change at the
left. The $n+1$ intervals exhaust the degree.

## Finite proof on the parameter ray

Compute the gamma rows using the
[coefficient recurrence](negative-euler-homotopy.md#exact-calculation).
Put $u=m-2$ and form
$$
 Q_n(s)=\Gamma_n(-s)^2-\Gamma_{n-1}(-s)\Gamma_{n+1}(-s).
$$
For $x<0$, $x\ne-1$, we have
$\mathcal T_n(x)=(1+x)^{2n}Q_n(-x/(1+x)^2)$.
At $x=-1$ we have $\mathcal T_n(-1)=[s^n]Q_n(s)$ by continuity.

For each $0\le j\le\max(n,2n-2)$ the
[integer checker](../scripts/check-negative-euler-turan.cpp) proves
$[u^j]Q_n(s)\ge0$ on $s\ge0$ for $1\le n<100$.
This covers all powers by $\deg_m\Gamma_k\le k-1$ for $k\ge1$.
For $j=0$ it also checks that the coefficient of $s^n$ is positive
and the polynomial is strictly positive on $s>0$.

For a polynomial $\sum_i b_i s^i$ substitute $s=v/(1-v)$ and
multiply by $(1-v)^n$. The Bernstein coefficients on $[0,1]$ are
$b_i/\binom ni$. Clear a positive common denominator. If the
coefficients are nonnegative then the polynomial is nonnegative,
and it is positive in the interior if any coefficient is positive.
Otherwise bisect by de Casteljau's algorithm, requiring a strictly
positive midpoint. Both child lists are multiplied by $2^n$ to
keep all entries integral. Each child then contains a strictly
positive coefficient. In particular the $j=0$ test is strict
throughout the open interval even if no split is needed.

The check used 424099 bisections. Run with C++17 and GMP.
OpenMP is optional.

```sh
c++ -std=c++17 -O3 -fopenmp scripts/check-negative-euler-turan.cpp -lgmpxx -lgmp -o /tmp/check-turan
/tmp/check-turan 100
```

## The Turán polynomial as a Rayleigh difference

There is a multiaffine interpretation of the ordinary Turán test.
Use variable pairs $(x_i,y_i)$, and start with $F_0=1$, $T_0=0$.
With $X=\sum_{i=1}^n\partial_{x_i}$ and
$Y=\sum_{i=1}^n\partial_{y_i}$, introduce a fresh pair $(x,y)$.
The update from $F=F_n,T=T_n$ is
$$
 \begin{aligned}
 F_{n+1}&=(x+y)F+xyT,\\
 T_{n+1}&=m\big[F+x(T+YF)+y(T+XF)+xy((X+Y)T-XYF)\big].
 \end{aligned}
$$
Every variable has degree at most one. On setting all pairs equal,
$F_n$ specializes to the homogeneous Eulerian row $A_n$. Indeed
$$
 T_{n+1}/m=(X+Y+\partial_x+\partial_y)F_{n+1}
               -(1+xX)(1+yY)F_n,
$$
so the two updates recover the recurrence by the chain rule.
The subtraction also disappears at the level of coefficients for
$m\ge2$. Put $R=T-(X+Y)F$. Then
$$
 \begin{aligned}
 R_{n+1}&=(m-2)F+(m-1)(x+y)R\\
   &\quad+x\big((m-2)X+(2m-2)Y\big)F
   +y\big((2m-2)X+(m-2)Y\big)F\\
   &\quad+xy\big((m-1)(X+Y)R+((m-1)(X^2+Y^2)+(m-2)XY)F\big).
 \end{aligned}
$$
All update coefficients in the pair $F,R$ are nonnegative in $m-2$,
since the first rule uses $T=R+(X+Y)F$.

Let $\Delta_{ij}F=(\partial_{x_i}F)(\partial_{x_j}F)
 -F\partial_{x_i}\partial_{x_j}F$.
Differentiating $F_j,T_j$ in $x_1$ deletes the first pair and
returns $F_{j-1},T_{j-1}$ on the remaining pairs, since this holds
for $j=1$ and the updates commute with this derivative. Consequently
$$
 \Delta_{1,n+2} F_{n+2}
  =y_{n+2}^2\big(F_n T_{n+1}-T_n F_{n+1}\big),
$$
where the smaller pair of polynomials omits the first variable pair.
On setting $y_{n+2}=1$ and the first $n+1$ pairs equal to $(x,1)$
this gives
$$
 \Delta_{1,n+2} F_{n+2}
   =\frac{P_n(x)P_{n+2}(x)-P_{n+1}(x)^2}{x}.
$$

Thus nonnegativity of the first-last Rayleigh difference on this
diagonal is the Turán inequality for $x<0$. Requiring nonnegativity
on all real tuples fails even for this same pair of indices. For
$m=2$ take $n=11$, $y_{13}=1$, the first five pairs equal to $(0,0)$,
and pairs six through twelve equal in order to
$$
 (-28,-331),\ (-27,35),\ (-21,22),\ (-16,13),\ (-10,7),\ (-4,4),\ (1,-1).
$$
The values of $F_{11},T_{11}$ omitting the first pair are
$-109811492928693248,4397731990329950208$.
The values of $F_{12},T_{12}$ are
$-63737526561872830464,2553886585817767796736$.
Hence
$$
 \Delta_{1,13} F_{13}=-145539213559279285991592731414102016 .
$$
In particular this lift is not real stable. Indeed, fixing all
remaining variables leaves a bivariate multiaffine polynomial.
Solving for one variable in terms of the other gives a real Möbius
map of determinant $-\Delta_{1,13}>0$. It maps the upper half-plane
into itself. Perturbing the other variables slightly into that
half-plane preserves such a zero by continuity.

The [integer check](../scripts/check-negative-euler-lift.py) needs
only two auxiliary variables. After each insertion,
keep $F,T$ with the common shifts $x_i\mapsto x_i+a$,
$y_i\mapsto y_i+b$ on all pairs inserted so far. The operators
$X,Y$ become $\partial_a,\partial_b$ on those polynomials.

## The leading parameter coefficient

For $n\ge2$, write $E_n=[m^{n-1}]A_n$. Then $E_2=xy$ and
$E_{n+1}=xy(\partial_x+\partial_y)E_n$. Each $E_n$ is a positive
constant times $xy\prod_i(x+\alpha_i y)$ with positive, distinct
$\alpha_i$. Indeed, on the line $x-y=-1$ the differentiation
is ordinary differentiation along the line. The endpoints $x=0$
and $y=0$ are restored by multiplication by $xy$, so Rolle's
theorem proves the claim inductively.

Put $D=\partial_x+\partial_y$. The leading coefficient of the
Turán polynomial is the explicit nonnegative form
$$
 \begin{aligned}
 [m^{2n}]\frac{A_n A_{n+2}-A_{n+1}^2}{xy}
 &=E_n^2 D\left(\frac{E_{n+1}}{E_n}\right)\\
 &=2 E_n^2+\sum_i(1+\alpha_i)(x^2+\alpha_i y^2)
                    \left(\frac{E_n}{x+\alpha_i y}\right)^2.
 \end{aligned}
$$
This follows by differentiating
$x+y+\sum_i(1+\alpha_i)xy/(x+\alpha_i y)$.
The expression is strictly positive whenever $xy\ne0$.
Taking $y=1$ and multiplying by $-x$ proves strict positivity of
the highest coefficient of $\mathcal T_{n+1}(x)$ for $x<0$.
Shifting $m$ by two leaves this coefficient unchanged.

## An exterior interval in every large degree

**Proposition.** Let $n\ge257$, $m\ge2$, $N=n-1$ and
$J=\lfloor\sqrt N/8\rfloor$. Write $a_i=[x^i]P_N$ and $S_i=a_i/a_{i-1}$.
Then $\mathcal T_n(-s)>0$ whenever
$$
 0<s\le1/S_J \quad\text{or}\quad s\ge S_J .
$$
The proof uses only the recurrence and coefficient separation.

By reciprocity the first interval suffices. Put $A=P_N$,
$\theta=x\partial_x$, $H=1+m\theta$. Write
$$
 P_n=HA+D,\qquad P_{n+1}=H P_n+E .
$$
The [column bounds](negative-euler-edge.md#comparing-consecutive-rows)
give $0\le D\le(1+mn)xA$ and $0\le E\le(1+mn)xP_n$
coefficientwise in $x$.

Let $B_i=a_i s^i$ and choose a largest term $B_k=b$ with
$k\le J-1$. This is possible by log-concavity and $s S_J\le1$.
Put $l=B_{k-1}$, $r=B_{k+1}$, with missing terms zero.
By [coefficient separation](negative-euler-residues.md#separating-the-roots)
we have $S_i/S_{i+1}\ge10^8$ for $1\le i\le J$.
Consequently $lr\le10^{-8}b^2$, and the terms beyond $l,r$
decrease outwards by factors at most $\epsilon=10^{-8}$ by
log-concavity. In particular $A(s)\le4b$.

The part of the Turán difference using just $H$ is
$$
 \frac{(HA)^2-AH^2A}{m^2}\bigg|_{x=-s}
 =\sum_{i<j}(-1)^{i+j+1}(j-i)^2 B_iB_j .
$$
The three middle terms contribute $b(l+r)-4lr$, which is at
least $(1-2\sqrt\epsilon)b(l+r)$. The absolute contribution of all
pairs using a tail term is less than $10^{-5}b(l+r)$.
Indeed use $(j-i)^2\le2(i-k)^2+2(j-k)^2$.
The tail has mass at most $2\epsilon(l+r)$ and second moment about
$k$ at most $5\epsilon(l+r)$ by the geometric series. The full
second moment is at most $2(l+r)$.

Finally, at $x=-s$ we have
$$
 |HA|\le8mnb,\quad |D|\le8mnsb,\quad
 |HD|\le16m^2n^2sb,\quad |E|\le32m^2n^2sb .
$$
For the last bound use $P_n(s)\le16mnb$.
Thus $2(HA)D+D^2-A(HD+E)$ has absolute value at most
$512m^2n^2sb^2$. But $r=sS_{k+1}b$ and
$S_{k+1}\ge S_J\ge\exp(8\sqrt N-2)$ by the same separation
estimate. This bounds the error by less than $0.01m^2b(l+r)$,
proving the proposition.
