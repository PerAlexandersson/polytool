# A backward interlacing test at the squared zeros

Use the [monic polynomials](negative-euler-homotopy.md#the-determinant)
$G_n(x)=x^n\Gamma_n(-1/x^2)$, and fix $n\ge2$.
Suppose $G_n$ has $n$ simple real zeros. For a squared zero $t_i=r_i^2$ put
$$
 c_i=\frac{G_{n-1}(r_i)}{G_n'(r_i)}.
$$
This is independent of the choice of sign of $r_i$.

Consider the following interpolation condition. There are finitely many
$a_j,s_j>0$, with at least one summand, for which
$$
 c_i=c(t_i),\qquad
 c(t)=c_*+\sum_j a_j\frac{t}{t+s_j},                       \tag{1}
$$
where $c_*=0$ for even $n$ and $c_*>0$ for odd $n$.
In particular $c$ is increasing and all its positive-order divided
differences alternate in sign, starting with positive first differences.

**Proposition.** Condition (1) implies that $G_{n-1}$ has simple real
zeros strictly interlacing those of $G_n$. Moreover at every nonzero
critical point $x$ of $G_n$ the quantity
$$
 -\frac{G_{n-1}(x)}{xG_n(x)}
$$
is positive and decreases strictly with $x^2$.

Indeed all residues $c_i$ are positive, which proves strict interlacing
by partial fractions. With $r$ ranging over all signed zeros, subtract
$c(x^2) G_n'/G_n$ from that partial fraction expansion. Pairing opposite
zeros gives the exact identity
$$
 \frac{G_{n-1}(x)}{G_n(x)}
   =c(x^2)\frac{G_n'(x)}{G_n(x)}-x B(x^2),\qquad
 B(t)=\sum_j\frac{a_j s_j}{t+s_j}\sum_r\frac1{r^2+s_j}.
$$
This proves the assertion at the critical points.

For $m=2$ or real $m\ge3$ a proof of (1) for every row having simple
real zeros would give strict interlacing in every degree. Start above
any prescribed degree by [eventual real-rootedness](negative-euler-eventual.md)
and work **backwards**. No explicit starting degree is needed.
The open question is how to prove (1) in general.
The [three-row theorem](negative-euler-triples.md)
identifies a version of (1) allowing endpoint masses with total
nonnegativity of a repeating coefficient matrix. For the exterior
nodes, [explicit interpolation](negative-euler-residues.md) works
without assumptions on the other roots. There is an equivalent [moment problem for a Bézout matrix](negative-euler-bezout.md#interlacing-and-the-residues).

## Testing without isolating the zeros

Put $d=\lfloor n/2\rfloor$ and $\epsilon=n-2d$. Write
$$
 G_n(x)=x^\epsilon U(x^2),\qquad G_{n-1}(x)=x^{1-\epsilon}V(x^2).
$$
Here $U$ is monic of degree $d$ and has distinct positive zeros
$t_1,\ldots,t_d$. For odd $n$ put $c_*=V(0)/U(0)$ and check $c_*>0$.
Define $f$ of degree less than $d$ by polynomial arithmetic modulo $U$,
$$
 f\equiv \frac{1}{2tU'}
 \begin{cases}
 V,&n\text{ even},\\[2pt]
 \big(V-c_*(U+2tU')\big)/t,&n\text{ odd}.
 \end{cases}                                                \tag{2}
$$
The odd numerator is divisible by $t$ before taking residues.
Indeed $f(t_i)=(c_i-c_*)/t_i$ at each positive squared zero.

**Sufficient test.** Form $R_0=(-1)^{d-1}f/U$. For $k=0,\ldots,d-1$
take $b_k(t)=t$ for even $k$ and $b_k(t)=1$ for odd $k$, and set
$$
 \alpha_k=\lim_{t\to\infty} b_k(t)R_k(t),\qquad
 R_{k+1}=\frac{\alpha_k}{R_k}-b_k.
$$
If the first $d$ numbers $\alpha_k$ exist and are strictly positive,
then (1) holds.

To prove this, truncate the continued fraction
$R_k=\alpha_k/(b_k+R_{k+1})$ after $d$ terms.
If $d$ is odd append one extra term with any positive coefficient,
so that the last denominator is $1$. Denote the resulting rational
function by $\widehat R$. Then
$$
 R_0(t)-\widehat R(t)=O(t^{-d-1}).
$$
Indeed the error at level $d-1$ is $O(t^{-1})$ for even $d$ and
$O(t^{-2})$ for odd $d$. Going out one level multiplies the error
by $O(t^{-2})$ for a denominator starting with $t$ and by $O(1)$
for one starting with $1$.

The truncated fraction has the form
$\widehat R=\sum_j \lambda_j/(t+s_j)$ with $\lambda_j,s_j>0$.
Starting from zero, each pair of steps sends $H$ to
$$
 \frac{a}{t+b/(1+H)},\qquad a,b>0.
$$
If $H$ is a sum of the stated form, the denominator maps the upper
half-plane into itself, is positive on the nonnegative axis and
has derivative at least $1$ on the real axis wherever regular.
The derivative assertion follows from $H'\le0$, with removable
points handled by continuity. Hence all poles of the new fraction
are negative and simple with positive residues. It vanishes at
infinity.

Finally $f$ is the polynomial part at infinity of
$(-1)^{d-1}U\widehat R$ by the error estimate. Taking the polynomial
part of each $U(t)/(t+s_j)$ and evaluating at a zero of $U$ gives
$$
 f(t_i)=\sum_j \frac{\lambda_j\prod_{\ell=1}^d(t_\ell+s_j)}{t_i+s_j}.
$$
This gives (1) with $a_j=\lambda_j\prod_\ell(t_\ell+s_j)$.

## Exact calculation

For $m=2,3$ the [integer checker](../scripts/check-negative-euler-backward.py)
verifies (1) for every $2\le n\le80$ using the test above.
The hypothesis on the zeros in these degrees follows from the
[separate finite check](negative-euler-eventual.md#a-finite-check).
Run with Python 3.9 or later.

```sh
python3 scripts/check-negative-euler-backward.py 80 2 3
```

The checker computes a positive multiple of (2) by the extended
Euclidean algorithm and verifies the modular inverse by multiplication.
It tracks each numerator and denominator up to positive scaling,
since multiplying $R_k$ by a positive constant changes $\alpha_k$
by the same factor and leaves $R_{k+1}$ unchanged.
