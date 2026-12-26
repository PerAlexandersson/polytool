# A Turán inequality in every degree at large parameters

**Theorem.** For every real $m\ge10^{160}$, every $n\ge1$ and every
$x<0$, the [Eulerian rows with negative lag](negative-euler-lag.md)
satisfy
$$
 \mathcal T_n(x)=P_n(x)^2-P_{n-1}(x)P_{n+1}(x)>0 .
$$
The large constant comes in part from the
[angular density bound](negative-euler-density.md), which also
gives strict interlacing. Here we prove the inequality between
successive zeros as well. The estimate for the induction uses a
cancellation of two terms, each of which can be much larger than
the positive term.

At $m=2$, the bound $w_i\ge1/2$ used below already fails in
row 15. A [rigidity theorem for the weights](negative-euler-weight-bounds.md)
shows that substituting lower bounds for the individual weights
in the update can work indefinitely only if all those bounds are
eventually exact.

## The quotient and the correction

Put $x=-e^{-2t}$, $z=\tanh t$, $b=1-z^2$ and
$q_k(z)=P_k(x)/(1-x)^k$. Primes in this note denote derivatives
in **$t$**. On row $k$ write the zeros of $q_k$ as $\tanh t_i$.
Away from those points put
$$
 \begin{aligned}
 h_i&=\coth(t-t_i),& H&=\sum_i h_i,& S&=\sum_i(h_i^2-1),\\
 X&=H-kz,& Y&=X-2z/m,& L&=kb+S,\qquad M=\sqrt{1+L}.
 \end{aligned}
$$
In particular $X=(\log |q_k(z)|)'$, $H'=-S$, $X'=-L$.
Use a subscript $+$ for the quantities at row $k+1$. Define
$$
 W=-\frac{2q_{k+1}(z)}{m q_k(z)},\qquad V=W-Y,\qquad K=-W'.
$$
The [partial fractions and weight formula](negative-euler-homotopy.md#a-direct-induction-for-large-parameters)
give
$$
 W=\sum_i w_i(h_i-z)-2z/m,\qquad
 K=\sum_i w_i(h_i^2-1+b)+2b/m.                                \tag{1}
$$
Use also
$$
 N=(k+2)^2-H^2+S,\qquad B=\frac b{4m}N,\qquad R=WV-B .
$$
The following are meromorphic identities.
$$
 Y_+=Y-K/W,\qquad V_+=B/W,\qquad
 W(W-W_+)=K+R.                                                  \tag{2}
$$
Indeed, the first identity comes from logarithmic differentiation
of the quotient. For the second, the
[lag operator](negative-euler-lag.md#what-one-interlacing-step-requires)
satisfies $4 C_k q_k/q_k=N$, since $L_k q_k/q_k=-H$ and $H'=-S$.
The recurrence therefore gives $V_+=bN/(4mW)$. The last identity
follows by subtraction. In particular
$$
 \mathcal T_{k+1}(x)=(1-x)^{2k+2}\frac{m^2}4 q_k(z)^2(K+R).
                                                                    \tag{3}
$$
When $W$ is large, the useful formula is
$$
 R_+=B-B_+ -(K+R) B/W^2.                                        \tag{4}
$$
This is (2) applied to $R_+=W_+V_+-B_+$.
The difference $B-B_+$ is essential here.

## A bound for the density

In the rest of the proof put $D=10^{62}$ and $\epsilon=D^2/m\le10^{-36}$.
We use just
$$
 kb\le D\sqrt L.                                                  \tag{5}
$$
For $k\le10^{124}$ this is immediate. Otherwise write
$z=\cos\theta$, $\tanh t_i=\cos\theta_i$. The
[Poisson estimate](negative-euler-density.md#closing-the-weight-induction)
at height $10^{121}/k$ gives
$\sum_i\csc^2(\theta-\theta_i)\ge k^2/(4\cdot10^{121})$.
Indeed the estimate there uses the lower bound for the density,
which holds at every angle. Differentiating
$\sum_i\cot(\theta-\theta_i)=-X/\sin\theta$ in $\theta$ gives
$$
 b\sum_i\csc^2(\theta-\theta_i)=L-zX .
$$
By $|X|\le2k+\sqrt{k S}$ we have $L-zX\le 2S+4k$.
Multiply by $b$ once more to obtain (5).

## Bounds that hold across the poles

For each $k\ge2$ we prove simultaneously
$$
 |V|\le10^{14}\epsilon(M+|Y|),\qquad
 |R|\le10^{20}\epsilon M^2,\qquad
 1/2\le w_i\le3/2.                                              \tag{6}
$$
The first bound implies the third by multiplying by $|t-t_i|$
and passing to the limit at a pole, where $M$ and $|Y|$ both
have leading coefficient one. In particular $L/2\le K\le2L$.
At row two both weights are $1-2/(m+4)$, so $V=-2X/(m+4)$.
The bounds follow from $|X|\le4+\sqrt{2S}$ and the definitions.

Here are two estimates used below. Since $|H-kz|\le |Y|+1$ and
$kb\le D\sqrt L$, expansion about $kz$ gives
$$
 |B|\le10\epsilon (M+|Y|)^2,\qquad
 |Y|\le 10M\ \Longrightarrow\ |B|\le10^3\epsilon L.               \tag{7}
$$
For the latter use
$4m|B|\le (kb)^2+(4k+4)b+2kb|X|+bX^2+bS$.
When $L<1$ one has $kb\le L$ and $|X|\le16$.
When $L\ge1$ use $M\le\sqrt{2L}$ and (5).

For the step from $k$ to $k+1$ take $t$ away from both sets of
zeros. Delete the nearest old point $t_p$, and put $h=h_p$.
Then
$$
 \sum_{i\ne p}(h_i^2-1)\le3M_+^2,\qquad
 |H-h-H_+|\le4M_+,\qquad
 |K-w_p h^2|\le10M_+^2 .                                       \tag{8}
$$
In fact every remaining old point has a new point between it and
$t_p$ and therefore at least as close to $t$ as itself. Consequently
$|h_i|\le M_+$ for $i\ne p$, and also at all new points with their
own $\coth$ terms. On either side of $t$, the number of remaining
old points within any distance exceeds the new count by at most
one, and is smaller by at most two, by interlacing. Integrate the
counts of terms above each level, using $h_i^2-1$ and $|h_i|$
respectively. This proves the first two inequalities and (1) gives
the last. In particular
$$
 |K/W-h|\le5M_+,\qquad M^2\le4M_+^2+h^2 ,                         \tag{9}
$$
by $K/W=Y-Y_+=H-H_++z$.

### A single large pole

First suppose $|h|>100M_+$. By (8) and (9),
$$
 |W|\ge |h|/3,\qquad |W-w_p h|\le 10 M_+ .
$$
We claim that $|Y_+|\le 10^4 M_+$. For this it is useful to use
(6) at a nearby point, since $Y$ itself contains the large pole.

Move a distance $1/(10M_+)$ in $t$ away from $t_p$, to a point $v$.
All the other old points are initially at distance at least $1/M_+$
by the bound on each $|h_i|$ in the proof of (8).
During the move each $h_i^2-1$ for $i\ne p$ increases by a factor
at most four. Indeed for $d\ge1/M_+$ and $0\le e\le1/(10M_+)$
we have
$\sinh(d-e)/\sinh d=\cosh e-\coth d\,\sinh e\ge1/2$
using $\coth d\le1+1/d$. Also $b$ changes by a factor at most two.
Thus the derivatives of $W-w_p h$ and $Y-h$ are bounded by
$40 M_+^2$ throughout by (1) and (8).
At $v$ we have $|h(v)|\le 11M_+$, $M(v)\le 20M_+$ and
$|W(v)|\le 40M_+$. By (6), $|Y(v)|\le 50M_+$.
Moving back for $Y-h$ gives $|Y-h|\le 70M_+$, proving the claim by (9).

In $N$ the square $h^2$ cancels exactly. More explicitly, writing
$H_0=H-h$,
$$
 N=(k+2)^2-H_0^2-2hH_0-1+\sum_{i\ne p}(h_i^2-1).
$$
Use $|H_0-kz|\le 71M_+$, $kb\le D M_+$ by (5) at the next row,
and $|h|>100M_+$. Expansion about $kz$ now gives
$|B|\le10^5\epsilon |h|M_+$. Thus $|V_+|\le 3\cdot10^5\epsilon M_+$
and $|W_+|\le 2\cdot10^4 M_+$.
With (7) at the next row, $|R_+|\le10^{11}\epsilon M_+^2$.
This proves (6) in this case.

### No large pole

We now have $|h|\le100M_+$, so $M\le 101M_+$ and
$|K/W|\le105M_+$.
If $|Y|\le10M$, (7) and $K\ge L/2$ give
$$
 |V_+|\le 2000\epsilon |K/W|\le 3\cdot10^5\epsilon M_+ .
$$
Also $|Y_+|\le1200M_+$ by (2). Estimating $R_+=W_+V_+-B_+$
as above proves (6).

Finally suppose $|Y|>10M$. Then $|W|\ge |Y|/2$ by (6) and
$|K/W|\le4L/|Y|$. Thus $|Y_+|\ge0.9|Y|$.
By (7), $|V_+|\le30\epsilon |Y|$ and $|B/W^2|\le60\epsilon$.
For (4) use
$$
 4m |B-B_+|
 \le b\big(2k+5+S+S_+ + (2|H|+|H_+-H|)|H_+-H|\big).
$$
Here $|H_+-H|\le1+4L/|Y|$. The part multiplying one uses
$b|H|\le b(k+\sqrt{kS})\le2L$. For the part multiplying
$4L/|Y|$ use $b|H|\le kb+b(|Y|+1)\le (D+2)|Y|$ by (5).
It follows that $|B-B_+|\le10^7\epsilon M_+^2$.
Equation (4), $K\le2L$ and the inductive bound on $R$ prove (6).
This completes the induction.

## When the positive term is small

By (3) and (6), $K+R\ge L/4$ whenever $L\ge10^{-8}$.
Multiplying by $q_k^2$ and taking limits includes all poles,
since a simple zero of $q_k$ cancels the simple pole of $h_i$.
The [finite proof](negative-euler-turan.md) handles $n<100$.
We finish by considering row $k=n-1\ge99$ with $L<10^{-8}$.
Take $t\ge0$ by reciprocity and let $j$ be the number of row $k$
points $t_i>t$. In particular $z>0.99$.

### At least two points to the right

Use a minus subscript for row $k-1$. Suppose $j\ge2$.
All row $k$ points have distance greater than $8$ from $t$
since $\operatorname{csch}^2(8)>10^{-8}$.
By interlacing there are at least $j-1$ old points to the right
of $t+8$. Delete the nearest old point. Each remaining old point
is at distance greater than $8$, and the sum of its
$\operatorname{csch}^2$ terms over the remaining set is at most
$3S$ by the counting argument of (8), using $S$ as the upper
limit on the levels.

The nearest old point cannot have distance at most one.
Otherwise $W_-$ is positive just to its right, yet negative at
$t+3$, forcing a new zero in the gap. To see the negative sign,
each point to the right contributes at most $-0.99$ in (1).
The deleted point contributes at most
$1.5(\coth 2-0.99)<0.08$. For all the other points on the left,
use $\coth d-1\le\operatorname{csch}^2 d$ for $d>0$, together
with $1-\tanh(t+3)\le b$. Their contribution is at most
$1.5(3S+kb)$.

It follows that $S_-\le\operatorname{csch}^2(1)+3S<1$.
At $t$ itself the nearest old point, if on the left, contributes
at most $1.5(\coth 1-0.99)<0.49$. Thus
$W_-\le-0.99(j-1)+0.50\le-j/5$.
Also $|H_--H|\le 10$ by (8), and $|H-k|\le2j+S$.
Consequently
$$
 |B_-|\le100 kb j/m,\qquad |B_--B|\le100 kb/m,\qquad
 |V|=|B_-/W_-|\le 500 kb/m .
$$
The second bound uses $|H|,|H_-|\le k+1$.
Finally $|V_-|\le (|R_-|+|B_-|)/|W_-|\le1$ by (6).
Thus $|W-W_-|\le 14$ by subtracting the formulas $W=Y+V$.
The identity $R=B_--B+(W-W_-)V$ gives
$|R|\le 10^4 kb/m<L/4$, as required.

### At most one point to the right

Put $s=e^{-2t}$ and $A=P_k$. The root moduli of $A$ are
$\xi_i=e^{-2t_i}$. Give index $\ell$ probability
$p_\ell=[x^\ell]A(x)\cdot s^\ell/A(s)$. By factorization this
is the law of a sum of independent Bernoulli variables with
probabilities $s/(s+\xi_i)$. Thus its variance is
$$
 \sigma^2=\sum_i\frac{s\xi_i}{(s+\xi_i)^2}\le S/4,\qquad
 S=4\sum_i\frac{s\xi_i}{(s-\xi_i)^2}.
$$
The most likely individual outcomes sum to $j$. A union bound
gives $p_j\ge1-2\sigma^2>0.99$ since $\min(p,1-p)\le2p(1-p)$.
Write $s_i=([x^i]A)/([x^{i-1}]A)$ for the coefficient ratios.
When $j\le1$, log-concavity and the
[lattice inequalities](negative-euler-edge.md#ratios-on-the-coefficient-lattice)
give
$$
 \sigma^2\ge p_j p_{j+1}=p_j^2 s\,s_{j+1}
 \ge0.98s\,s_2,\qquad s_2\ge\exp((k-3)/2).
$$
The first bound follows by taking half the mean squared difference
of two independent copies.

With $\theta=x\partial_x$ we therefore have
$$
 \frac{((\theta A)^2-A\theta^2 A)(-s)}{A(s)^2}
 =\frac S4\prod_i h_i^{-2}
 \ge \tfrac14 S e^{-S} >9(k+1)^2s .
$$
Here $k\ge99$. The [column error estimate](negative-euler-turan-eventual.md#applying-the-lemma)
bounds the difference between $\mathcal T_{k+1}(-s)$ and
$m^2((\theta A)^2-A\theta^2 A)(-s)$ by
$9m^2(k+1)^2s A(s)^2$. This proves positivity in the last case
and completes the proof.
