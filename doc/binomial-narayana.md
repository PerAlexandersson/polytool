# The binomial transform of the Narayana polynomials

The Rust route [auxiliary_interlacing](auxiliary-interlacing.md)
recognizes this family by the more general Motzkin path criterion.
The Taylor remainder argument below gives an independent proof.

For $n\ge1$, let
$$
N_n(t)=\sum_{k=1}^n\frac1n\binom nk\binom n{k-1}t^k,
\qquad N_0(t)=1.
$$
For $\lambda>0$, set
$$
P_n(t;\lambda)=\sum_{j=0}^n\binom nj\lambda^{n-j}N_j(t).
$$

**Theorem.** For every $n\ge1$, the polynomial $P_n(t;\lambda)$ has $n$ simple negative zeros. The zeros of $P_{n-1}$ strictly interlace those of $P_n$. Each zero of $P_n$, in increasing order, is a strictly decreasing function of $\lambda$.

The case $\lambda=1$ gives [A130749](https://oeis.org/A130749). The catalog row at recurrence index $m\ge1$ is $P_{m+1}(t;1)$. The seed rows at indices 1 and 2 are $1+3t+t^2$ and $1+7t+6t^2+t^3$.

## Generating function

Write $P_n=P_n(t;\lambda)$. By Lagrange inversion, $Y=\sum_{n\ge1} N_n(t)z^n$ satisfies $Y=z(1+Y)(t+Y)$. Indeed, $[z^n]Y=[u^{n-1}](1+u)^n(t+u)^n/n$ gives the displayed formula for $N_n$. The binomial transform gives
$$
G(z)=\sum_{n\ge0}P_n z^n
=\frac{1+Y(z/(1-\lambda z))}{1-\lambda z}
=\frac{1-(t+\lambda-1)z-S(z)}{2z(1-\lambda z)},
$$
where
$$
a=t+\lambda+1,\qquad B=(t+\lambda-1)^2+4\lambda,\qquad
D(z)=1-2az+Bz^2,\qquad S(z)=\sqrt{D(z)},\quad S(0)=1.
$$
Here $B=a^2-4t$. For each $t<0$, the quadratic $D(z)=(1-az)^2-4tz^2$ is strictly positive on the real axis. We use its positive square root there.

## An auxiliary interlacing sequence

Let $c_j=[z^j]S(z)$. Comparing coefficients in
$$
D S'=\tfrac12D'S
$$
gives $c_0=1$, $c_1=-a$, $c_2=-2t$ and
$$
(j+1)c_{j+1}=(2j-1)a c_j-(j-2)B c_{j-1}\qquad(j\ge1).
$$
Define $F_j$ by $c_{j+2}=-2t F_j$. Then $F_0=1$, $F_1=a$, and
$$
(j+3)F_{j+1}=(2j+3)a F_j-jB F_{j-1}\qquad(j\ge1).
$$
It follows by induction that $F_j$ is monic of degree $j$ and $F_j(0)=(1+\lambda)^j$.

The $F_j$ have simple negative zeros, with strict interlacing of consecutive terms. Indeed, $F_1$ has root $-1-\lambda$. Assuming the claim up to $j$, the values of $F_{j+1}$ at the zeros of $F_j$ have signs opposite to those of $F_{j-1}$, since $B>0$. These signs alternate, with negative sign at the largest zero and sign $(-1)^j$ at the smallest. The signs at $0$ and at $-\infty$ give the two remaining zeros.

Multiplying $G$ by $1-\lambda z$ yields
$$
P_n-\lambda P_{n-1}=t F_{n-1}\qquad(n\ge1). \tag{1}
$$

## The Taylor remainder

Fix $t<0$ and put $r=1/\lambda$. The identity
$$
D(z)=(1-(t+\lambda-1)z)^2-4z(1-\lambda z)
$$
gives $S(r)=1-(t+\lambda-1)r=(1-t)/\lambda>0$. Put $N=n+1$ and let $S_N(z)=\sum_{j=0}^N c_j z^j$. Comparing coefficients in the formula for $G$ shows that
$$
2P_n=\lambda^{n+1}\bigl(S(r)-S_N(r)\bigr). \tag{2}
$$
This is a finite identity. It makes no assumption about convergence of the Taylor series at $r$.

Truncation of the differential equation for $S$ gives
$$
D S_N'-\tfrac12D'S_N=-(N+1)c_{N+1} z^N+(N-1)B c_N z^{N+1}.
$$
Suppose now that $t$ is a zero of $F_{n-1}$. Then $c_N=0$, and $c_{N+1}=-2tF_n(t)\ne0$ by strict interlacing. Hence
$$
\left(\frac{S_N}{S}\right)'(z)
=-\frac{(N+1)c_{N+1}z^N}{D(z)^{3/2}}.
$$
Since $S_N(0)/S(0)=1$, monotonicity on $[0,r]$ and (2) give
$$
\operatorname{sgn} P_n(t)=\operatorname{sgn} c_{N+1}
=\operatorname{sgn} F_n(t)
\quad\text{at each zero of }F_{n-1}. \tag{3}
$$

The polynomial $P_n$ is monic of degree $n$ with $P_n(0)=\lambda^n>0$. For $n\ge2$, (3) and the interlacing of $F_{n-1}$ and $F_n$ give one zero of $P_n$ in each of the $n$ intervals cut out by $F_{n-1}$ on the negative axis. The case $n=1$ follows from $P_1=t+\lambda$.

At any zero $s$ of $P_n$, (1) gives $P_{n-1}(s)=-sF_{n-1}(s)/\lambda$. Since $F_{n-1}$ strictly interlaces $P_n$ and both are monic, $P_{n-1}(s)/P_n'(s)>0$, where the prime now denotes the derivative in $t$. This proves strict interlacing of the $P_n$. Finally $\partial_\lambda P_n=nP_{n-1}$ gives
$$
\frac{ds}{d\lambda}=-n\frac{P_{n-1}(s)}{P_n'(s)}<0.
$$

## Checking the stored recurrence for A130749

At $\lambda=1$, define
$$
L=(1-z)(1-(2+3t)z)z\partial_z-2t(1-t)z\partial_t,
\quad J=1-2(1+t)z+(2+3t)z^2,
$$
$$
E=z((2+3t)z-(2+t)),\quad H=2z(1-z),\quad A=1-tz.
$$
Direct expansion yields $LD=2ED$, $LH=(J+E)H$ and $LA=EA+H$. Thus $LS=ES$, and $G=(A-S)/H$ satisfies $(L+J)G=1$. The coefficient of $z^n$ for $n\ge2$ gives
$$
(n+1)P_n=(3n-1)(1+t)P_{n-1}
+2t(1-t)\partial_tP_{n-1}
-(n-1)(2+3t)P_{n-2}.
$$
Replacing $n$ by $m+1$ and dividing both sides by two recovers the stored operator at output index $m$. The two displayed seed rows agree, and the denominator is nonzero throughout the rule range. Hence the recurrence and the transform define the same rows for all indices.
