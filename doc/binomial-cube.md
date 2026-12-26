# Two weights on binomial cubes

Let
$$
 B_{n,k}=\frac{n+1}{(k+1)(n-k+1)}\binom nk^3,\qquad
 R_{n,k}=\frac{2k(n-k)}n B_{n,k}\qquad (n\ge1).
$$
Write $B_n,R_n$ for the polynomials with these coefficients.

**Theorem.** Each of the following polynomials has only negative roots.
$$
 \begin{aligned}
 B_n(x)+\beta R_n(x)&\qquad (\beta\ge0),\\
 1+x^n+\beta R_n(x)&\qquad (\beta\ge2/3).
 \end{aligned}
$$
In the second family consecutive rows interlace weakly. Take row zero
to be one in both families.

At $\beta=1$ the first family gives A174148. Indeed, divide its defining
binomial expression by $B_{n,k}$ to obtain
$[k(n-k+1)+(k+1)(n-k)]/n$. The second family at $\beta=1$ gives A173882.
Writing $C_0=1$, $C_j=(j-1)!j!(j+1)!/2$ for $j\ge1$, its coefficients
are $C_n/(C_k C_{n-k})$. The two endpoints account for the difference
between this expression and $R_{n,k}$.

## Diagonal factors

To obtain $B_n$ from $(1+x)^n$ multiply coefficient $k$ by
$$
 \frac{n!(n+1)!}{k!(k+1)!(n-k)!(n-k+1)!}.
$$
The diagonal factors $1/k!$ and $1/(k+1)!$ preserve real-rootedness
of polynomials with positive coefficients. One elementary proof uses
the operators $\theta+a$, where $\theta=x\partial_x$ and $a>0$.
They preserve negative roots by the signs at consecutive zeros and
at zero, with a limit for multiple zeros. For $b=0,1$ use
$$
 \frac1{(k+b)!}
 =\lim_{M\to\infty}M^{-k}\prod_{i=1}^{M}\frac{k+b+i}{b+i}.
$$
Reversal gives the factors in $n-k$. Lastly, when $\beta>0$,
$1+2\beta k(n-k)/n$ is a positive multiple of
$(k+a)(n-k+a)$, where $a(a+n)=n/(2\beta)$ and $a>0$.
This proves the first assertion.

## A constant perturbation of a hypergeometric series

For $N\ge3$ define
$$
 H_N(x)=x\sum_{j=0}^{N-1}\binom{N-1}{j}
        \frac{(-x/(N-1))^j}{(2)_j(3)_j},
$$
where $(b)_j$ is a rising factorial. The same diagonal argument,
also valid for $1/(k+2)!$ by dividing the product limit by $2!$,
shows that all roots are real and nonnegative. The zero at zero is
simple. Comparing consecutive coefficients gives
$$
 (\theta^3-\theta)H_N=-\frac{x}{N-1}(N-\theta)H_N .
$$

**Lemma.** For $0<\alpha\le3/2$, the polynomial $\alpha-H_N(x)$ has
$N$ distinct positive roots.

Put $h(t)=H_N(e^t)$ and $a=(N-1)/N$. Then
$$
 h'''-h'=-e^th/a+e^th'/(N-1).
$$
The useful quantity is
$$
 E(t)=h(t)^2+2a e^{-t}h'(t)h''(t).
$$
It tends to zero as $t\to-\infty$, and
$$
 E'(t)=2a e^{-t}\left((h'')^2-h'h''+(h')^2\right)
             +\frac2N(h')^2.
$$
This is positive except at isolated points. In particular a positive
multiple zero of $H_N$ would give $E=0$, which is impossible. At a
critical point $E=h^2$. The absolute heights of all successive
extrema therefore increase strictly.

The first two terms of $H_N$ are $x-x^2/6$. On $0<x\le3$ the
subsequent terms alternate with decreasing magnitudes, and the same
holds for the derivative. In fact for the terms in degrees $k,k+1$
the absolute derivative ratio is
$x(N-k)/((N-1)k^2(k+2))$. Thus $H_N'(x)>0$ on this interval and
$H_N(3)>3-9/6=3/2$. Its first local maximum exceeds $3/2$.
The signs at zero, at the successive extrema and at infinity prove
the lemma.

## From the series to consecutive rows

For $\beta\ge2/3$ take $\alpha=1/\beta$ and
$F_N(z)=\alpha-H_N(-z)$. The lemma gives
$F_N(z)=\alpha\prod_{i=1}^N(1+a_i z)$ with $a_i>0$.
Define
$$
 D_{N,n}(x)=[z^n]F_N(z)F_N(xz).
$$
These polynomials have only negative roots and adjacent ones
interlace for $0\le n<N$. Here is a direct proof. The polynomial
$$
 W(x,y)=\alpha^2\prod_{i=1}^N(y+a_i)(y+a_i x)
       =\sum_j D_{N,j}(x)y^{2N-j}
$$
is nonzero when both variables have positive imaginary part. So are
its successive $y$-derivatives by the univariate Gauss–Lucas theorem.
Setting $y=0$ by a limit shows that each coefficient is real-rooted,
and the coefficients are positive. Take $V=\partial_y^{2N-n-1}W$.
For $\operatorname{Im}x>0$, the logarithmic derivative
$$
 \frac{V_y(x,0)}{V(x,0)}
 =(2N-n)\frac{D_{N,n}(x)}{D_{N,n+1}(x)}
$$
has nonpositive imaginary part, by summing the reciprocals of the
negatives of the roots in $y$. After cancellation, the ratio has only
simple poles with positive residues. A higher order pole or a negative
residue would give positive imaginary part near that pole. Thus the
zeros alternate, with common factors allowed before cancellation.

As $N\to\infty$ the series $F_N$ converges coefficientwise to
$\alpha+\sum_{j\ge1} z^j/C_j$. For $n\ge1$ it follows that
$$
 \lim_{N\to\infty}\frac{C_n}{\alpha}D_{N,n}(x)
 = 1+x^n+\beta R_n(x).
$$
The degrees and positive endpoint coefficients persist, so weak
interlacing and negativity pass to the limit.

## Exact recognition

The input rows may be $Lr^j p_{m+j}(cx)$, for $L,r\ne0$ and $c>0$.
The degree and the two ends of the first two rows determine $m,L,r,c$.
For either candidate, the linear coefficient in any degree $n\ge2$
then determines $\beta$. All supplied rows are checked.

For the operator identity put $p(t)=t^2(t+1)$ and write
$p_{[b]}(t)=\prod_{i=0}^{b-1}p(t-i)$. For $0\le j\le h$ we have
$$
 \frac{B_{n-h,k-j}}{B_{n,k}}
 =\frac{p_{[j]}(k)p_{[h-j]}(n-k)}{p_{[h]}(n)} .
$$
This includes zero coefficients outside the smaller row.
A term $x^{d+j}\partial_x^d$ at lag $h$ contributes the falling
factorial of $k-j$ of length $d$ and the scale $r^{-h}c^{-j}$.
With maximum lag $l$, clearing $p_{[l+1]}(n)$ also clears the
denominator $n-h$ in the quadratic weight. The checker requires
a zero polynomial in the index and $k$. For the second family it
separately compares the contributions from each end, as polynomials
in the index at fixed distance from that end. This remains sufficient
where the two ends overlap. The identity applies for $n>l$.
If necessary the checker also generates and compares the step at $n=l$.
The input denominator must be nonzero at every computed index.

The search allows lag at most eight, derivative order at most six,
index degrees up to eight, at most 32 lag and derivative pairs, and
degree at most 47 among the rows used to identify the parameters.
It only tries terms with $0\le j\le h$.
