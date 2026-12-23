# Interlacing in every degree at large parameters

**Theorem.** For every real $m\ge10^{130}$, all the
[negative-lag Eulerian rows](negative-euler-lag.md) have simple negative
zeros and successive rows strictly interlace. In particular
$H_n(m)\ne0$ throughout that ray for every $n$.

The threshold is deliberately large. The point is that it is independent
of the degree. The proof uses a lower bound for the angular density at
height proportional to $1/n$. By (2) this gives a lower bound of order
$mn^2$ for the derivative of the quotient at every new zero, with a
small absolute constant. The main step is to propagate the density
bound. We compare one step of the recurrence to translating the argument
by the reciprocal of a logarithmic derivative, as in (10). We use the
[weights and one-step formula](negative-euler-homotopy.md#a-direct-induction-for-large-parameters)
and keep the stronger lower bound $w_r\ge 1/2$. To control their
evolution we bound the sum of the Poisson kernels of the roots.

## Angular coordinates

Write $r=\cos u_r$, $0<u_r<\pi$, for the roots of $q_n$ and set
$$
 D_n(s)=\frac{d}{ds}\log q_n(\cos s)
       =\sum_r\cot(s-u_r),\qquad
 W_n(s)=\sum_r w_r\cot(s-u_r)+\frac2m\cot s.
$$
Indeed the logarithmic derivative of $\cos s-\cos u$ is
$\tfrac12(\cot((s-u)/2)+\cot((s+u)/2))$. Pair $u$ with
$\pi-u$ and use $w_r=w_{-r}$, which follows from parity.
With $F=q_{n+1}/q_n$ the partial fraction formula gives
$$
 F(\cos s)=\tfrac m2\sin s\, W_n(s),\qquad
 D_{n+1}=D_n+\cot s+W_n'/W_n. \tag{1}
$$
Thus at a zero $z=\cos\theta$ of $q_{n+1}$,
$$
 F'(z)=\tfrac m2\left(\sum_r w_r\csc^2(\theta-u_r)
                    +\tfrac2m\csc^2\theta\right). \tag{2}
$$

## Total variation of the weights

Suppose all weights through row $n$ are at least $1/2$. We use
the exact identity
$$
 \sum_{F(z)=0}\frac{H(z)^2}{F'(z)}
       =\frac2m\sum_r\frac{1-r^2}{w_r},\qquad
 H(z)=\sum_r\frac{1-rz}{z-r}. \tag{3}
$$
In fact, write $A_r=m w_r(1-r^2)/2$, so
$F(t)=L t-\sum_r A_r/(t-r)$, $L=P_{n+1}(1)/(2P_n(1))$.
The columns of the matrix
$$
 \left(\frac{\sqrt{A_r/F'(z)}}{z-r}\right)_{z,r}
$$
are orthonormal. This follows by evaluating the partial fractions
of $1/F$ at $r$ and using $(1/F)'(r)=-1/A_r$ for the diagonal terms,
or by taking the divided difference at two roots $r,r'$ for the
off-diagonal terms. Since $\sum_r r=0$, we have
$H(z)=\sum_r(1-r^2)/(z-r)$, giving (3).

By the weight update
$$
 w_z=1-\frac{(n+2)^2-H(z)^2+S(z)}{8 F'(z)},\qquad
 S(z)=(1-z^2)\sum_r\frac{1-r^2}{(z-r)^2},
$$
we obtain $\sum_z (w_z-1)_+\le n/(2m)$. Applying this to the
preceding row, and using
$\sum_r w_r=(2L-2)/m\ge n-(n+1)/m$ for $n\ge3$ from the
[leading coefficient bound](negative-euler-homotopy.md#a-direct-induction-for-large-parameters),
we get
$$
 \sum_r|w_r-1|\le 2n/m.
$$
For $n\ge3$, $W_n-D_n$ therefore has total variation of the
coefficients of its cotangent terms at most $4n/m$.

We will also need a coarse moment estimate. Write
$M_n=\sum_r(1-r^2)$. Comparing the coefficients of $1/t$ in $F(t)$
at infinity gives
$$
 M_{n+1}=M_n+1-\frac mL\sum_r w_r(1-r^2).
$$
Since $|2L/m-n|\le(2n+2)/m$ this differs from
$(1-2/n)M_n+1$ by at most $20/m$ for $n\ge3$.
Induction from $M_3\in[0,3]$ gives
$$
 |M_n-n/3|\le 3+20n/m. \tag{4}
$$

## The two bounds to propagate

For $s=x+iy$, $y>0$, set $P_j(s)=-\operatorname{Im}D_j(s)$,
$U_j=W_j/D_j$ and
$$
 \kappa=0.6,\quad A=10^{120},\quad y_0=10^{-14},\quad
 B(y)=\frac{A}{y(1+y/y_0)^5}.
$$
In the rest of this proof $P_j(s)$ denotes this angular density. We claim
$$
 P_j(s)\ge\kappa j-B(y)\quad(y>0),\qquad
 |U_j(s)|\ge0.1\quad(B(y)\le\kappa(j+1)). \tag{5}
$$
In proving these bounds through $j=n+1$ we may assume all weights
through row $n$ are at least $1/2$. The first bound at row $n+1$
will then prove the weight condition for subsequent steps. More
precisely, we prove the second bound at row $n$ together with the
first at row $n+1$.

For $y\ge0.7$, both bounds follow term by term from
$-\operatorname{Im}\cot s\ge\tanh y$, $|\cot s|\le\coth y$.
The first bound is automatic when the right side is nonpositive.
We can thus assume $y<0.7$, $B(y)\le\kappa(n+1)$. In particular
$ny\ge10^{49}$, since $yB(y)>10^{50}$. This also settles all small
initial rows for which neither test is needed at such heights.

### An exact formula for the correction

Put $d_j=|D_j(s)|$ and
$Q_j=P_j(s)-\kappa j+B(y/2)$. For $\lfloor n/2\rfloor\le j\le n$,
the first induction hypothesis gives
$$
 P_j(s)\ge P_j(x+8iy)/8\ge (\kappa j-B(y)/8)/8>0.02n,\qquad
 Q_j\ge B(y).
$$
Indeed $-\operatorname{Im}\cot(x+iy)=\sinh y\cosh y/(\sin^2 x+\sinh^2 y)$
gives the comparison at heights $y$ and $8y$ using
$\tanh(8y)\le 8\tanh y$. Also $B(y/2)\ge2B(y)$.

Any positive combination $R$ of real translates of $\cot s$ satisfies
$|R'|\le-\operatorname{Im} R/(\sinh y\cosh y)\le|R|/y$
and $|R''|\le 2\coth(y)|R|/y$. Consequently for
$\lfloor n/2\rfloor\le j<n$, we have $|U_j(s)|\ge0.02$.
Indeed $B(ty)\le B(y)/t$ for $t=(n+1)/(j+1)\le2$, so the second
induction hypothesis applies at $ty$. Integrate
$|(\log U_j)'|\le2/y$ down to height $y$.
Also (1) gives
$$
 |D_j-D_{j-1}|\le3/y,\qquad |D_j'-D_{j-1}'|\le10/y^2
 \quad(\lfloor n/2\rfloor<j\le n).
$$

For the estimates below we use one elementary integral formula.
For any $v>0$, if $P_j(x+iv)\ge p$ for all real $x$, then
$$
 D_j(t+iv)+ip=\int_0^\pi \cot(t-u)\,d\mu(u),\qquad
 d\mu(u)=(P_j(u+iv)-p)\,du/\pi,\qquad \operatorname{Im}t>0. \tag{6}
$$
This follows by integrating the expansion
$\cot t=-i(1+2\sum_{k\ge1}e^{2ikt})$ term by term.
The measure is positive of mass $j-p$.
At $v=y/2$, $p=\kappa j-B(y/2)$ it gives, for $|t-s|\le y/4$,
$$
 |D_j'(t)|\le 10^4 Q_j/y,\qquad |D_j''(t)|\le 10^4 Q_j/y^2. \tag{7}
$$
Indeed the denominators $|\sin(t-iy/2-u)|$ are at least a quarter
of their values at $s$. This follows from
$|\sin(a+ib)|^2=\sin^2 a+\sinh^2 b$ and the real Lipschitz bound
for sine. Use $|\cot(t-iy/2-u)|\le\coth(y/4)$ after differentiating.

The partial fraction expansion of $C_{j-1}q_{j-1}/q_j$ and the
weight definition give the identity
$$
 U_j=1+\frac{2\cot s}{mD_j}+\frac{T_j}{mU_{j-1}},\qquad
 4 T_j=\frac{(j+1)^2-J^2+\sin s\,J'}{D_j D_{j-1}},
 \qquad J=(j-1)\cos s-\sin s\,D_{j-1}.
$$
Indeed $W_j-D_j-(2/m)\cot s$ is
$\sin s\,(C_{j-1}q_{j-1})(\cos s)/(2q_j(\cos s))$.
Now apply (1) at row $j-1$ and the formulas for $H,S$ above,
which at that row become $J,\sin s\,J'$.

For $\lfloor n/2\rfloor<j\le n$ write $d=d_j$, $P=P_j(s)$.
By the difference estimates, $0.99d\le d_{j-1}\le1.01d$,
$P_{j-1}\le2P$, $Q_{j-1}\le2Q_j$. Also $yd\le2n\le100P$.
For $N_j=(j+1)^2-J^2+\sin s\,J'$ we have
$$
 |N_j|\le10^6 d^2,\qquad |\operatorname{Im} N_j|\le10^8 dP.
$$
Indeed $|\cos s|,|\sin s|\le2$ and both imaginary parts have
modulus at most $2y$. Thus $|J|\le110d$,
$|\operatorname{Im}J|\le500P$ and $|J'|\le10^3P/y$.
Since $|U_{j-1}|\ge0.02$, we get $|W_{j-1}|\ge0.01d$.
The identity for $U_j$ now proves $|U_n-1|\le 10^9/m$,
settling the second bound of (5). Moreover with
$V_j=-\operatorname{Im} W_j$, taking imaginary parts in
$W_j=D_j+(2/m)\cot s+N_j/(4mW_{j-1})$ gives
$$
 V_j\le P+\frac{10^{12}}m(P+V_{j-1}).
$$
Starting with $|W_{\lfloor n/2\rfloor}|\le10n/y$ by total variation,
iteration gives $V_j\le2P_j$ for $3n/4\le j\le n$.
Indeed $V_j/P_j$ has initial bound $500/y\le500n$ and the
coefficient multiplying the previous ratio is at most $2\cdot10^{12}/m$.

Define
$$
 E_j=1+\frac{nQ_j/y+P_j/y^2}{d_j^2}.
$$
For $3n/4+1\le j\le n$ we claim
$$
 |T_j|\le10^6,\qquad |T_j'|\le10^{14}E_j. \tag{8}
$$
The second bound uses a cancellation. First, (1) and the bounds
$|W_{j-1}'|\le V_{j-1}/y$,
$|W_{j-1}''|\le 2\coth(y)V_{j-1}/y$ give
$$
 |D_j'-D_{j-1}'|\le |\sin s|^{-2}+10^5 P/(d y^2).
$$
For the first term pair the cotangents at $u$ and $\pi-u$.
The modulus of their sum is
$|\sin(2s)|/|\sin(s-u)\sin(s+u)|$.
Their negative imaginary parts sum to
$\sinh y\cosh y(|\sin(s-u)|^{-2}+|\sin(s+u)|^{-2})$.
Thus $d/P\le2|\sin s|/y$, so
$$
 \frac1{d|\sin s|^2}\le\frac{2P}{d^2 y^2}.
$$
Separate $4T_j$ into
$-\sin^2 s\,D_{j-1}/D_j$ and $V/(D_j D_{j-1})$.
The derivative of the first term is bounded by $10^7 E_j$ by
the difference estimates, using $|D_j'|\le P/y$.
For the second, the remaining numerator is
$$
 V=(j+1)^2-(j-1)^2\cos^2s+
       2(j-1)\sin s\cos s\, D_{j-1}+\sin s\,J'.
$$
Consequently $|V|\le10^6 n d$ and by (7)
$|V'|\le10^9 (n d+nQ_j/y)$, using $ny>1$ and $n\le50d$.
The logarithmic derivative of its denominator has modulus at most
$10^5Q_j/(d y)$ by (7). This proves (8).

Differentiating $U_j$ and using (8) gives
$$
 |U_j'|\le(10^{18}/m)(E_j+|U_{j-1}'|).
$$
Indeed the derivative of $\cot s/D_j$ is bounded by $5 E_j$ by
the paired cotangent estimate. Since $E_{j-1}\le3 E_j$ and
$|U_j'|\le 10^4/y^2$ by the crude estimates on $D_j,W_j$ and
their logarithmic derivatives, iterating gives
$$
 |W_n'/W_n-D_n'/D_n|\le 10^{21} E_n/m. \tag{9}
$$

For the initial term in this iteration use $y^{-1}\le n$ and
$(10^{18}/m)^k\le (10^{18}/m)2^{1-k}$ for $k\ge n/4-1$ steps.

## Propagating the first bound of (5)

Write $D_n(s)=H-iP$, where $H$ now denotes its real part, and put
$$
 d=|D_n(s)|,\quad h=1/D_n(s),\quad b=\operatorname{Im}h=P/d^2,\quad
 p=\kappa n-B(y),\quad K=P-p,\quad T=b B(y)/y .
$$
Here $b\ge\tanh y/n$ by Cauchy–Schwarz and
$|\cot(x+iy)|^2\le-\coth y\operatorname{Im}\cot(x+iy)$.
Also $|h|\le50/n<10^{-46}y$.

The transfer at $s$ is well approximated by a shift to $s+h$.
Indeed $Q_n\le K+64 B(y)$, $P\ge0.02n$, $ny\ge10^{49}$ and
$yB(y)\ge10^{50}$. In particular
$$
 E_n\le 10^5(1+K+T),\qquad
 \frac{Q_n}{d^2y^2}\le10^{-43}(K+T).
$$
By (7), Taylor's formula and (9) give
$$
 \left|\frac{W_n'(s)}{W_n(s)}-D_n(s+h)+D_n(s)\right|
       \le 10^{-35}(1+K+T). \tag{10}
$$

Set $Z=P_n(s+h)-p$. By the first bound of (5) at row $n$ we have
$$
 Z\ge B(y)-B(y+b)\ge B(y) b/(y+b)\ge0.999 T.
$$
In addition $K\le 2Z+10^{12} T$. To see this, the nonnegative
function $P_n(x+iy)-p$ of $x$ has first derivative at $s$
bounded by $10^6\sqrt{K Q_n}/y$. Indeed use Taylor's formula with
(7) a distance $(y/100)\sqrt{K/Q_n}$ in the decreasing direction.
For $K=0$ the derivative is zero. Thus
$$
 |Z-K|\le \frac{10^6\sqrt{K Q_n}}{dy}
      +\frac{10^4 b Q_n}{y}+\frac{10^4 Q_n}{d^2 y^2}
 \le K/2+10^{11}T
$$
by $2uv\le u^2+v^2$ and the estimates above.

Suppose (5) fails at row $n+1$ and $s$.
Since $-\operatorname{Im}\cot s>0$, (1) and (10) imply
$$
 Z\le\kappa+10^{-35}(1+K+T).
$$
Hence $Z\le0.60001$, $T\le0.601$, $K\le10^{12}$.
In particular $p/n\ge0.019$ and $|P/n-p/n|<10^{-30}$.
Using (7) again gives $|D_n(s+h)-D_n(s)|\le10^{-25}d$.

If $p/n\ge0.376$, apply (6) at $v=y$ with this $p$, and
put $M=n-p$, $H_*=\operatorname{Re}D_n(s+h)$. The identity
$$
 -\operatorname{Im}\cot(t-u)=(1+|\cot(t-u)|^2)\tanh(2b)/2,
 \qquad \operatorname{Im}t=b
$$
and Cauchy–Schwarz give
$$
 Z\ge\frac{\tanh(2b)}2\left(M+\frac{H_*^2}{M}\right)
 \ge 0.999 b\left(M+\frac{H^2}{M}\right)
 \ge0.999\min(M/P,P/M)>0.601.
$$
In the second inequality use $d\le|H|+2M$.
This contradicts the upper bound for $Z$.

We may thus assume $B(y)/n>0.224$. If $y\ge y_0$,
$-yB'(y)/B(y)\ge3.5$. Since $b/y<10^{-46}$, we obtain
$$
 Z\ge B(y)-B(y+b)\ge3.49 T\ge 3.49\cdot0.224\tanh(y)/y>0.65.
$$
It remains to consider $y< y_0$.

## Controlling concentration near the real line

We prove $b\ge y/(0.371n)$, contradicting
$T\le0.601$ and $B(y)/n>0.224$.
Since $n+1\ge B(y)/\kappa\ge A/(32\kappa y)$, we have
$Y=1000A/n\le 2\cdot10^{-10}$. By (5) the probability measure
$$
 d\nu(x)=P_n(x+iY)\,dx/(n\pi)
$$
on the circle of length $\pi$ has density at least $0.599/\pi$.
It is the empirical measure of the angles $u_r$ convolved with
$-\operatorname{Im}\cot(x+iY)\,dx/\pi$.
Since this multiplies the $\cos(2x)$ moment by $e^{-2Y}$,
(4) gives $|\int\sin^2 x\,d\nu-1/3|<10^{-4}$.

Put $\rho=0.001$. Every arc of radius $2\rho$ has $\nu$-mass
less than $0.3689$. In fact after subtracting the constant density
$0.599/\pi$ the remaining mass is $0.401$, symmetric under
$x\mapsto -x$, with $\sin^2 x$ moment between $0.0337$ and $0.034$.
If the arc and its reflection are disjoint, the remaining mass
of the arc is at most $0.401/2$. Otherwise the arc is within
$4\rho$ of $0$ or $\pi/2$. Near $0$ the remaining mass there is at most
$(0.401-0.0337)/(1-16\rho^2)$ by the cosine squared moment.
Near $\pi/2$ it is at most $0.034/(1-16\rho^2)$.
Adding back $0.599\cdot4\rho/\pi$ gives the assertion.

The convolution kernel has mass outside radius $\rho$ at most
$4Y\cot(\rho)/\pi$ by integrating $2Y\csc^2 x$.
Thus any arc of radius $\rho$ contains at most $0.369n$ of the
original angles. Apply Cauchy–Schwarz to the summands in $D_n(s)$
within radius $\rho$ of $x$ and bound each other summand by $2/\rho$.
This gives
$$
 d\le\sqrt{0.369n P\coth y}+2n/\rho
    \le\sqrt{0.371n P/y},
$$
using $P\ge0.02n$, $y<10^{-14}$. This proves the claimed bound on
$b$ and finishes the proof of (5).

## Closing the weight induction

The first two rows have weights $1/2$ and $1-2/(m+4)$, respectively.
The density bound in (5) starts at row one by the small-row observation
following (5).
Whenever the weights through row $n$ are at least $1/2$,
we have interlacing through row $n+1$.
To propagate the bound to row $n+1$ it suffices to have
$4F'(z)\ge(n+2)^2+S(z)$ at the zeros of $F$.
The expression for $F'$ by partial fractions gives
$4F'(z)\ge4+mn+mS(z)$, which suffices for $n\le m-4$.

For $n>m-4$ use the already established first bound of (5)
at row $n$ and height $v=10A/n<0.7$.
For $\theta$ as in (2),
$$
 \sum_r \csc^2(\theta-u_r)
 \ge \frac{-\operatorname{Im}D_n(\theta+i v)}{\sinh v\cosh v}
 \ge \frac{0.5 n}{2v}.
$$
Consequently $F'(z)\ge m n^2/(160 A)$ by (2). Since $S\le4F'/m$,
we obtain $4F'-S\ge(n+2)^2$. This completes the proof.
