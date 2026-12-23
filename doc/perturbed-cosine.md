# Even binomial sections with a geometric sum removed

Set
$$
 E_n(x)=\sum_{k=0}^n\binom{2n}{2k}x^k,\qquad
 S_n(x)=\sum_{k=0}^n x^k.
$$

**Theorem.** For any $w_n\ge0$, the polynomial
$$
 p_n(x)=(1+w_n)E_n(x)-w_n S_n(x)
$$
has $n$ simple negative zeros. The weights may be chosen
independently in each row. For affine weights $w_n=a+bn$ with $a,b\ge0$,
consecutive rows strictly interlace.

**Proof.** There is nothing to show for $n=0$. For $n\ge1$ put
$x=-\tan^2\theta$ with $0\le\theta<\pi/2$. The binomial theorem gives
$$
 \cos^{2n}\theta\,E_n(x)
 =\operatorname{Re}(\cos\theta+i\sin\theta)^{2n}
 =\cos(2n\theta).
$$
The other summand satisfies
$$
 \left|\cos^{2n}\theta\, S_n(x)\right|
 \le\sum_{k=0}^n\cos^{2(n-k)}\theta\,\sin^{2k}\theta
 \le(\cos^2\theta+\sin^2\theta)^n=1.
$$
Both expressions extend continuously to $\pi/2$. At
$\theta=j\pi/(2n)$ for $0\le j\le n$, the sign of
$\cos^{2n}\theta\,p_n(-\tan^2\theta)$ is therefore $(-1)^j$.
The $n$ intervening open intervals give distinct negative roots,
exhausting the degree.

## Strict interlacing

Write $h_n=w_n/(1+w_n)$. We claim that $p_n$ strictly interlaces
$p_{n+1}$ whenever
$$
 0\le h_{n+1}-h_n\le\frac{1-h_n}{n}\qquad(n\ge1).
$$
This includes all $w_n=a+bn$ with $a,b\ge0$, since then
$h_{n+1}-h_n=(1-h_n)b/(1+a+b(n+1))$.

Put $r=\cos^2\theta$, $t=2r-1=\cos(2\theta)$ and
$\sigma=r(1-r)$. After normalization, the two expressions above give
$$
 G_n=\cos^{2n}\theta\,S_n(-\tan^2\theta)
     =r^{n+1}+(-1)^n(1-r)^{n+1},\qquad
 F_n=\frac{\cos^{2n}\theta}{1+w_n}\,p_n(-\tan^2\theta)
     =\cos(2n\theta)-h_nG_n.
$$
Since $G_{n+1}=tG_n+\sigma G_{n-1}$, at a zero of $F_n$,
$$
 F_{n+1}=-\sin(2n\theta)\sin(2\theta)
   -(h_{n+1}-h_n)tG_n-h_{n+1}\sigma G_{n-1}. \tag{1}
$$
Number the zeros in increasing order of $\theta$, starting at one.
The first term in (1) has sign $(-1)^k$ at zero $k$, since
$(k-1)\pi/(2n)<\theta<k\pi/(2n)$.

At the first zero $\theta\le\pi/4$. For $n=1$ the zero is exactly
$\pi/4$, since $F_1=(1-h_1)\cos(2\theta)$, and for $n\ge2$ the
inequality is strict. Here $t,G_n,G_{n-1}\ge0$, so $F_{n+1}<0$.
Reflection $\theta\mapsto\pi/2-\theta$ multiplies $F_j$ by $(-1)^j$.
Thus the last zero has the required sign $(-1)^n$. These cases
account for all zeros when $n=1,2$.

At any interior zero, $n\ge3$ and
$\sigma=\sin^2(2\theta)/4\ge\sin^2(\pi/n)/4\ge1/n^2$.
The magnitude of the first term in (1) is
$$
 B=2\sqrt{\sigma(1-h_n^2 G_n^2)}.
$$
We have $B\ge 2\sqrt{\sigma(1-h_n)}$, so the second term has
magnitude at most $(1-h_n)/n\le B/2$. Also
$|G_n|\le r^2+(1-r)^2=1-2\sigma$ yields
$B\ge 4\sigma\sqrt{1-\sigma}\ge2\sqrt3\,\sigma$.
The last term has magnitude at most $\sigma\le B/(2\sqrt3)$.
Since $1/2+1/(2\sqrt3)<1$, the sign is $(-1)^k$.

Finally $F_{n+1}(0)=1-h_{n+1}>0$ and
$F_{n+1}(\pi/2)=(-1)^{n+1}(1-h_{n+1})$. We obtain one zero in
every gap including both end gaps. The decreasing substitution
$x=-\tan^2\theta$ preserves strict interlacing. The initial pair is
$p_0=1$, $p_1=1+x$.

## The order-eight recurrence

For A177970, set $w_n=2n$. At recurrence index $m\ge1$ the row is
$p_{m+1}$. In particular the first two rows are
$1+26x+x^2$ and $1+99x+99x^2+x^3$.

The proof checker allows $w_n=a+bn$ with $a,b\ge0$.
Both components have elementary exponential representations,
$$
 E_n=\tfrac12\left((1+\sqrt x)^{2n}+(1-\sqrt x)^{2n}\right),
 \qquad S_n=\frac{1-x^{n+1}}{1-x}.
$$
For each base $v$, the sequence $(a+bn)v^n$ is annihilated
by $(1-vL)^2$, where $L$ shifts the index back by one.
Pairing the two conjugate bases gives the polynomial identity
$$
 (1-L)^2(1-xL)^2
 \left(1-2(1+x)L+(1-x)^2L^2\right)^2 p_n=0
 \qquad(n\ge8).
$$
The identity over rational functions in $x$ also holds at $x=1$
after clearing denominators. Expansion gives the eight lag terms
of the catalog rule.

For inputs $P_{i+j}=Cr^j p_{d+j}(cx)$ with $C,r\ne0$, $c>0$,
the constant and leading coefficients of the first two rows determine
$C,r,c$ and the first degree $d$. For $n\ge2$,
$$
 [x]p_n=\binom{2n}2+\left(\binom{2n}2-1\right)w_n.
$$
Thus the linear coefficients in two consecutive normalized rows
determine $a,b$. The checker compares all eight lag multipliers
after the substitutions $x\mapsto cx$, $L\mapsto rL$, verifies
nonvanishing of the supplied denominator throughout the recurrence
range and checks every seed against the binomial formula. The last
seed can have degree at most 64.
