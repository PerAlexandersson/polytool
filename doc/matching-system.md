# Recovering a matching recurrence

The matching enumerator of a graph $G$ with positive edge weights is
$$
M_G(x)=\sum_{F\text{ matching in }G} x^{|F|}\prod_{e\in F}w_e.
$$
The empty matching contributes one. The checker searches for a graph
construction whose matching enumerators, up to a common nonzero factor,
satisfy the supplied recurrence and agree with every seed.

## Four states

Only two vertices of the current graph may acquire new edges. Call them
terminals 0 and 1. Initially either terminal may be absent, and the
initial graph has no edges. The four auxiliary polynomials count matchings
according to the subset of terminals that are present and unmatched.
Their sum is the target polynomial.

A step adds one or two new vertices. Each new edge has at least one new
endpoint. Choose a matching of the new edges that avoids unavailable
terminals and multiply the corresponding state by $(wx)^j$ for $j$
chosen edges, all of weight $w>0$. Record which of the next two terminals
are still available. Forgetting a terminal only removes its eligibility
for future edges. Every matching decomposes uniquely into an old
matching and a choice at this step. Thus one fixed four-by-four matrix
$T(x)$ updates all four polynomials.

The certificate uses the following conventions.

- `initial_mask` records the initially present terminals in bits 0 and 1.
- `new_vertices` is one or two. New vertices have labels 2 and, if needed, 3.
- `edge_mask` has bits numbered from zero in the order
  $(0,2),(1,2),(0,3),(1,3),(2,3)$. Omit edges to absent terminals.
- `terminals` gives the slots retained as terminals 0 and 1. With one new
  vertex the choices are $(0,2)$ and $(1,2)$. With two they are $(2,3)$.
- `scale` is the first row, a nonzero constant. The first graph with
  edges determines `weight` from its linear coefficient divided by the
  scale and the number of edges. The search examines the first three steps.

There are at most $4(2\cdot3+31)=148$ choices before fitting the weight.
Some give the same sequence. Examples with unit weight and scale are

| Record | Initial mask | New vertices | Edge mask | Terminals | Graph after $n$ steps |
| --- | ---: | ---: | ---: | --- | --- |
| A100898 | 1 | 1 | 3 | $(0,2)$ | Path on $n$ vertices with a common hub |
| A101350 | 0 | 1 | 3 | $(1,2)$ | Path on $n$ vertices with edges also between vertices two steps apart |
| A046741 | 0 | 2 | 22 | $(2,3)$ | Ladder with $n$ rungs, after exchanging the two vertices on alternate rungs |

## Why four residuals suffice

Let $s$ be the first index and $S$ the number of seeds. The checker
requires a stationary rule
$$
P_{s+n}=\sum_{h=1}^L a_h(x)P_{s+n-h},\qquad n\ge S\ge L.
$$
It checks that the original multipliers equal $f(s+n)a_h(x)$ identically,
where the left-hand factor $f$ is nonzero throughout the rule range.
It checks each seed and the next four rows against the transfer.
Indeed, writing $v$ for the scaled initial state, the residual at $n$ is
$$
\mathbf{1}^{\mathsf T} T^{n-L}
\left(T^L-\sum_{h=1}^L a_h T^{L-h}\right)v .
$$
By Cayley–Hamilton these residuals satisfy a monic order-four recurrence
over $\mathbb Q[x]$. Four consecutive zero residuals starting at $S$
prove the identity at every later index. The starting vector can be
essential even when the polynomial in parentheses is nonzero.

The search accepts at most 32 seeds, lag at most eight, no derivatives
and degrees at most eight in the index and in $x$.

## Negative roots and interlacing

Here is the vertex-deletion proof of the matching theorem. Put
$\mu_G(z)=z^{|V(G)|} M_G(-1/z^2)$. For $\operatorname{Im} z>0$
induct on the vertex count to show that $\mu_G(z)\ne0$ and each ratio
$R(G,v)=\mu_G(z)/\mu_{G-v}(z)$ has positive imaginary part. The empty
graph has $\mu=1$. Sorting matchings by the edge at $v$, if any, gives
$$
R(G,v)=z-\sum_{u\sim v}\frac{w_{uv}}{R(G-v,u)}.
$$
Every summand with its minus sign has positive imaginary part, proving
the induction. Conjugation gives real-rootedness of $\mu_G$, and
$M_G(0)=1$ now implies that every root of $M_G$ is negative.

Suppose $G$ has a spanning path ending at $v$. Then $\mu_G$ has simple
roots and $\mu_{G-v}$ strictly interlaces it. To see this, induct along
the path, starting with one vertex. Write $H=G-v$ and let $u$ be the
predecessor of $v$ on the path. By induction the roots of $\mu_H$ are
simple and $\mu_{H-u}$ vanishes at none of them. At each such root,
every ratio $\mu_{H-a}/\mu_H$ has nonnegative residue since it has
negative imaginary part in the upper half-plane. The residue for $a=u$
is strictly positive. Consequently $R(G,v)$ has a pole with strictly
negative residue at each root of $\mu_H$. Since $R(G,v)\sim z$ at
infinity, it has a zero in every intervening interval and in both
exterior intervals. These account for all $|V(G)|$ roots.

For one new vertex the checker tests whether the path extends at each
step from the newest vertex. The initial graph is empty or consists of
one vertex, which in the latter case is joined to the first new vertex.
Subsequent vertices connect to the preceding new vertex. For two new
vertices it starts with the empty graph and requires a rung and two
disjoint edges linking each pair of successive rungs. The spanning path
then extends by crossing to a new vertex and traversing its rung.

Positive roots of $\mu_G$ map in increasing order to roots of $M_G$ by
$z\mapsto -1/z^2$. Simplicity follows in both constructions. With one
new vertex, deletion recovers the preceding graph. If the new graph has
even order, the preceding polynomial has one fewer positive root and
its positive roots lie in the gaps. If the new graph has odd order, its
zero at the origin puts the first positive root of the preceding
polynomial to the left of the first new positive root. Thus the
alternation has the required direction in both cases. The report uses
weak interlacing because degrees can coincide.
