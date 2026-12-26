# A uniform two-sided estimate on the coefficient lattice

For real $m\ge2$ let $\kappa$ be the exponent of the
[interior asymptotic formula](negative-euler-interior.md) near zero.
For $2\le m\le3$ only the [local estimate](negative-euler-two.md#starting-near-zero)
with the [parameter estimates](negative-euler-range.md) is needed. Use the notation $B,N,V,z,q,I,p,\eta$
and $M_\pm,D_\pm$ of the
[shifted lattice calculation](negative-euler-edge.md#comparing-with-the-positive-recurrence).
Here $B$ denotes the real scalar exponent, and $z=(j-i)/N$ with $j\ge i$.

**Proposition.** Put $\alpha=\kappa-2/m$. Uniformly for $j\ge i\ge0$,
$$
 T(i,j)\asymp e^B (i+\eta)^\alpha.
$$
The constants depend only on $m$. In particular, with $h_i=1+mi$,
$$
 c_i=\lim_{n\to\infty}\frac{T(i,n-i)}{h_i^n}
 \asymp (i+1)^\kappa e^{-2C_m i},\qquad
 \sum_{i\ge0} c_i e^{(2C_m-\delta)i}=O(\delta^{-1-\kappa})
 \quad(\delta\downarrow0).
$$
Indeed, the normalized column is increasing by
[the ratio bound](negative-euler-edge.md#ratios-on-the-coefficient-lattice),
and (8) of the shifted lattice calculation gives the assertion
on taking limits at fixed $i$. The last bound follows by integral
comparison since $-1<\kappa<0$.

## Correcting the trial vector

For $\sigma=\pm1$ set
$$
 g_\sigma=z-\sigma,\quad b_\sigma=(1-I''g_\sigma^2)/2,\quad
 \Lambda_\sigma=e^{\sigma p}/\lambda,\quad
 F_\sigma=\Lambda_\sigma M_\sigma,\quad F=F_++F_-,
 \quad Q=\sum_\sigma g_\sigma F_\sigma.
$$
The matrix $F$ has eigenvalue $1$ with normalized right and left
eigenvectors $V,\ell$, where $V_1=1$ and $\ell V=1$. These vary
smoothly up to $z=1$. Indeed the larger eigenvalue is simple, and
$F$ tends to the matrix with both rows $(0,1)$ since $\Lambda_-$
vanishes to infinite order and $\Lambda_+ q\to 2/m$.
Use the column
$$
 J=\sum_\sigma F_\sigma(g_\sigma V'+b_\sigma V)
   -\frac{2\alpha}q F_- V+\sum_\sigma\Lambda_\sigma D_\sigma V.
$$
All primes here are derivatives with respect to $z$ along $p=p(z)$.
This $J$ is smooth and vanishes to infinite order at $z=1$.
Indeed $b_+$, $V'$ and $D_+V$ vanish to infinite order by
[the expansion (6)](negative-euler-edge.md#the-real-growth-rate),
and $\Lambda_+=O(1/q)$.

The quotient
$$
 \frac{f'}f=-\frac{\ell J}{\ell QV}
$$
defines a smooth positive function $f$ on $[0,1]$ with $f(0)=1$.
To prove this, differentiate the eigenvalue at fixed $z$ in $p$.
Then $\ell QV=z-L_p(z,p)$, strictly negative for $0<z<1$ by
the real growth rate calculation. This denominator is $-q$ up
to a flat error at $z=1$, since $\ell F_-V$ is flat there.
It has a simple zero at zero by
[the local exponent](negative-euler-convergence.md#the-local-exponent).
At zero put $\nu=\psi''(0)$. We have
$$
 V=(1,a)^\top,\quad V'=(0,(1/\nu-1)/(2r))^\top,\quad
 \ell=(1,1/a)/2,\quad \ell F_-V=1/2.
$$
Thus
$$
 \ell J=(1-1/\nu)/(2a)+(1/a-2a)/(2r)-\alpha=0.
$$
The last equality follows by substituting
$a=(1-c_0)^2/(1+c_0)$, $\nu=(1+c_0)/(3-c_0)$ into
$\alpha=\kappa-2/m$, with $c_0=u''(0)$.

Since $\ell(J+(f'/f)QV)=0$, there is a unique smooth vector $W$
with
$$
 (I-F)W=J+(f'/f)QV,\qquad \ell W=0.
$$
The vector $W$ vanishes to infinite order at $z=1$.
Our trial vector for large $N$ is
$$
 Y_{ij}=e^B (i+\eta)^\alpha f(z)\,(V(z)+W(z)/N).
$$
The entries in parentheses are bounded above and away from zero.

## The residual estimate

Under the matrix recurrence for $j>i\ge1$ this trial vector has
relative error $O(1/N^2)$ in each coordinate. Here are details of
the expansion. The two predecessors have
$z_\sigma=z+g_\sigma/(N-1)$. Write $B_\sigma$ for their exponents.
Using the Hessian in the shifted lattice calculation,
$$
 e^{B_\sigma-B}=\frac{\Lambda_\sigma}{N}
 \left(1+\frac{b_\sigma}N+
 \begin{cases}
 O(N^{-2}),&\sigma=+1,\\
 O(N^{-2}q^{-4}),&\sigma=-1.
 \end{cases}\right)
$$
Indeed, the third derivatives along these two unit steps are
$O(1/N^2)$ and $O(1/(N^2 q^3))$, respectively, by differentiating
the Hessian and using $I'''=O(q^{-3})$. Along the minus step the
second order remainder in $B_\sigma-B$ after subtracting the
linear term is bounded above by $O(1/N)$ and in absolute value
by $O(1/(Nq^2))$. Thus the stated error also holds after exponentiation.
The factor $(i+\eta)^\alpha$ is unchanged in the plus step and has
ratio $1-2\alpha/(Nq)+O(1/(N^2q^2))$ in the minus step since
$i\ge1$ and $\eta>0$. Negative powers of $q$ in the minus step
are absorbed by $\Lambda_-$. In the plus step the only possible
loss comes from $\Lambda_+D_+/N$. Here $D_+V$ and $D_+W$ vanish
to infinite order at $z=1$, as do their derivatives, and
$1-z_+$ is comparable to $q$. Thus its first order term suffices
with error $O(N^{-2})$.

After division by $e^B(i+\eta)^\alpha f(z)$, summing both predecessor
contributions gives
$$
 FV+\frac1N\left(FW+J+\frac{f'}f QV\right)+O(N^{-2})
  =V+W/N+O(N^{-2}).
$$
This proves the residual bound.

## Boundary values and comparison

On $i=0$ the two coordinates of the actual vector equal one and
$B=O(1)$ as before. On $i=j$, $n=2i$, the strong interior
asymptotic and Cauchy's estimates give
$$
 P_n(1)\asymp n! r^n n^\kappa,\qquad
 (\log G_n)''(0)=n\nu+O(1).
$$
For the probability distribution with weights $a_{n,k}/P_n(1)$
this gives variance comparable to $n$ since $G_n$ uses $2k-n$.
Its maximum $p_*$ is attained at the center by symmetry and
log-concavity. Chebyshev gives $p_*\gg n^{-1/2}$.
Conversely, at distance $l=\lceil 2/p_*\rceil$ from the center
the probability is at most $p_*/2$ by monotonicity, counting
missing entries as zero. Log-concavity bounds the probabilities
at distance $k$ by $p_*2^{-\lfloor k/l\rfloor}$. This gives
variance $O(1/p_*^2)$ and $p_*\ll n^{-1/2}$.
It follows by Stirling's formula that $T(i,i)\asymp e^B(i+\eta)^\alpha$.
The auxiliary coordinate there is $T(i,i)-(i+1)T(i-1,i)$,
between $(1-(i+1)/h_i)T(i,i)$ and $T(i,i)$ by the column ratio
inequality, so the same comparison holds.

Finally, the predecessor matrices are nonnegative. Starting at a
sufficiently large fixed row, their application increases the upper
comparison constant by at most $1+C/N^2$ per step and decreases the
lower one by at most a factor $1-C/N^2$. Both products stay between
positive constants. The two boundary estimates and induction finish
the proof.
