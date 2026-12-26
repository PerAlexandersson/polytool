# Two substitutions for differential recurrences

In both cases the input has a scalar leading factor. The checker
compares polynomial identities after clearing it and verifies that
it is nonzero throughout the rule range. Write $P_m$ for the row
at absolute index $s+m$, where $s$ is the first supplied index.
The conclusion is that every row has only simple real zeros.
Neither case requires the zeros to have one sign.

## Eulerian gamma polynomials

Let $L=a+bx$, $b\ne0$, $y=L(1-L)$ and $r\ne0$. Given a nonzero
constant $P_0$, suppose
$$
P_{m+1}=r\left((L+2my)P_m+\frac{y(1-2L)}{b}P_m'\right).
$$
For $m\ge1$ we have
$$
P_m=P_0 r^m L\,\Gamma_m(y),\qquad
\Gamma_1=1,\qquad
\Gamma_{m+1}=(1+2(m-1)y)\Gamma_m+y(1-4y)\Gamma_m'.
$$
Indeed, the product rule gives this recurrence since
$L+(1-L)(1-2L)=1-2y$ and $(1-2L)^2=1-4y$.
These are the gamma polynomials of the Eulerian polynomials.
Substitution of $E_m(t)=(1+t)^{m-1}\Gamma_m(t/(1+t)^2)$ gives
$E_1=1$ and $E_{m+1}=(1+mt)E_m+t(1-t)E_m'$.

Here is a direct proof of the root claim. Inductively $\Gamma_m$
has degree $d=\lfloor (m-1)/2\rfloor$, constant term one and
positive coefficients up to degree $d$. In fact, if $c_j$ are the old
coefficients, the new ones are
$$
(j+1)c_j+2(m+1-2j)c_{j-1}.
$$
The coefficient at $d+1$ is positive for even $m$ and zero otherwise.
At each negative root of $\Gamma_m$ the sign of the next row is
opposite to the derivative. Starting from the constant rows, these
signs give a root between successive roots and between the rightmost
root and zero. When the degree increases the sign at minus infinity
gives the remaining root, with $\Gamma_3=1+2y$ the first such case.
Thus all roots are simple and negative. Each has two distinct real
preimages under $L(1-L)$, one on each side of $[0,1]$ in the $L$
coordinate. The factor $L$ supplies one more simple root.

For A225678 take $L=x$ and for A291977 take $L=1-x$. Both have
$r=1$. The checker recovers $rL=P_1/P_0$ and uses the cubic coefficient
$2rb^2$ of the derivative multiplier to recover $r$ and then $L$.
It checks both multipliers and all prescribed steps.

## Real parts of powers

Let $t=x-h$, $b>0$ and $r\ne0$. Suppose $P_0$ is a nonzero constant,
$P_1$ has degree one, $P_2$ has degree two and
$P_2(h)=-b[x^2]P_2$. For $m\ge1$ put
$$
P_{m+2}=r\left((3t^2-b)P_m-\frac{2t(t^2+b)}{m}P_m'\right).
$$
For $z=t+i\sqrt b$ the operator in parentheses takes $z^m$ to
$z^{m+2}$ since
$$
3t^2-b-2t(t^2+b)/z=z^2.
$$
Write $P_j=\operatorname{Re}(C_j z^j)$ for $j=1,2$.
This is possible since the two seed spaces are spanned respectively
by $t,1$ and $t^2-b,t$. The real part of each $C_j$ is nonzero
by the degree assumption. Thus
$P_{j+2k}=r^k\operatorname{Re}(C_j z^{j+2k})$.
As $x$ runs over the real line the argument of $z$ runs strictly
from $\pi$ to $0$. The cosine of $(j+2k)\arg z+\arg C_j$ vanishes
exactly $j+2k$ times, always simply.

The quadratic multiplier determines $r$ by its leading coefficient,
$h$ by its vertex and $b$ by its value there. The second multiplier
is checked after multiplication by $m$. Every extra seed is checked
by the displayed recurrence. A118433 has $h=0$ and $r=b=1$.
