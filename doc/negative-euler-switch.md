# A coefficientwise inequality on the Eulerian triangle

Write $f\preceq g$ if $g-f$ has nonnegative coefficients in $m-1$.
For the [Eulerian recurrence with a negative lag](negative-euler-lag.md)
put $T(i,j)=[x^i y^j]A_{i+j}(x,y)$ and $h_b=1+mb$.

**Theorem.** For integers $i,j,r,s\ge0$ and $d\ge1$ put
$$
 E=T(i,j+s+d)T(i+r+d,j),\qquad
 F=T(i+d,j+s)T(i+r,j+d).
$$
Then
$$
 F\succeq
 \left(\frac{i+1+r}{i+1}\frac{j+1+s}{j+1}\right)^d E,
 \qquad
 (h_i h_j)^d F \succeq (h_{i+r} h_{j+s})^d E. \tag{1}
$$

For $d=1$, the choices $(r,s)=(1,1),(1,0),(0,1)$ give strict
ultra-log-concavity along rows and binomially normalized comparisons
between adjacent rows. In particular every order-two minor of the
infinite matrix with coefficient rows
$P_{n-1},P_n,xP_{n-1},xP_n,\ldots$ is nonnegative coefficientwise
in $m-1$. Indeed, let two rows have degrees before shifting $n_A,n_B$
and monomial shifts $k_A,k_B$, in that order. For columns $u<v$ take
$$
 r=k_B-k_A,\quad s=n_B-n_A+r,\quad d=v-u,\quad
 i=u-k_B,\quad j=n_A-v+k_A.
$$
Here $r,s\ge0$. If the negative product is nonzero then $i,j\ge0$
and that product is $E$, while the positive product is $F$.

## Two choices of orientation

Use the [word interpretation](negative-euler-lag.md#a-word-interpretation).
The ordinary weight of each step is $h_b$, where $b$ counts the
earlier copies of the opposite letter. Replace the product of ordinary
weights on each consecutive $yx$ by its joint weight
$$
 K(U,V)=h_U h_V-m(U+1)V=1+mU(1+(m-1)V),
$$
where $U,V$ are the respective earlier opposite counts. Distinct $yx$
pairs are disjoint. The sum of the resulting products over words with $i$
letters $x$ and $j$ letters $y$ equals $T(i,j)$, first for integer $m$ and hence
polynomially. All factors are nonnegative in $m-1$.

We may instead use $xy$ pairs, with $U,V$ the earlier opposite counts
in that order. Indeed exchanging the letters gives $T(j,i)=T(i,j)$.
This applies to a whole prefix of any length as well.

## The cut

Take words $A,B$ counted by $E$, in the indicated order.
Use $yx$ pairs on $A$ and $xy$ pairs on $B$.
Align their right ends. At any common time, including the start of
the shorter word, write the prefix counts as $(p,P)$ for $A$ and
$(q,Q)$ for $B$, listing the $x$ count first. We have
$$
 (q-p)-r=(P-Q)-s.
$$
The common difference starts nonpositive since the length of $B$
minus that of $A$ is $r-s$. It ends at $d$. Cut at the last time
when it is zero. The first steps after the cut are necessarily $y,x$,
and at every later time $q-p\ge r+1$, $P-Q\ge s+1$.

Group inputs by the cut, the prefix counts there and the two
suffixes after it. Any two prefixes with those counts are allowed.
There can be no pair crossing either cut, by the chosen orientations
and the first letters of the suffixes. The sum over prefixes contributes
exactly $T(p,P)T(q,Q)$ with counts at the cut.

Exchange the suffixes, retaining the orientation of each **suffix**.
The two outputs, with letter counts $(i+d,j+s),(i+r,j+d)$, use
$xy,yx$ pairs respectively. Again no pair crosses either cut, so
the sum over prefixes contributes the same product. The output groups
are disjoint. Indeed after the cut the common difference above
changes sign. Thus its last zero recovers the cut, and the counts
there and the output suffixes determine the group.

## The suffix weights

The prefix counts after the exchange on the suffix from $A$ are
$(p+r,P-s)$, and on that from $B$ they are $(q-r,Q+s)$.
Thus the earlier opposite count gains $r$ at each $y$ step from $A$
and $s$ at each $x$ step from $B$. Each gain is at either an ordinary
step or the **first** step of a pair. The other steps have corresponding
losses, allowing zero changes when $r$ or $s$ vanishes.

Match each loss of an argument from $D$ to $D-t$ with a gain
from $b$ to $b+t$ in the other word for the same type of letter,
with $D-b\ge t+1$. Here $t=r$ for $y$ and $t=s$ for $x$.

* Equal letters at the same time match directly since the difference
  before them is at least one.
* Among mixed steps match each $x,y$ with an earlier unused $y,x$.
  This is possible since the common difference never becomes negative.
  At the earlier step the arguments gaining are $p,Q$. At the later
  step the arguments losing are the later $q,P$ respectively, with
  the required gaps by monotonicity of both prefix counts and the
  strict inequalities before that step.

Update the arguments one match at a time. The two steps affect different
factors since they are in different words. Holding any other argument
at its current value, write the affected factors as $1+\alpha b$ and
$\gamma D+\delta$. We have $\alpha\succeq m$ by the formula for $K$
in its first argument, and $\gamma,\delta\succeq0$. The change
in their product is
$$
 t\big(\gamma(\alpha(D-b-t)-1)+\alpha\delta\big)\succeq0.
$$
This argument allows the two arguments of a pair to be updated at
different times, since every intermediate argument is nonnegative.

There remain $d$ unmatched $y,x$ steps.
For a $y$ argument we have $b\le i$ and
$$
\begin{aligned}
 (i+1)(1+\alpha(b+r))-(i+1+r)(1+\alpha b)
   &=r(\alpha(i+1-b)-1)\succeq0,\\
 h_i(1+\alpha(b+r))-h_{i+r}(1+\alpha b)
   &=r(\alpha-m+m\alpha(i-b))\succeq0 .
\end{aligned}
$$
For an $x$ argument use $b\le j$ and replace $i,r$ by $j,s$.
Multiply the respective bounds for the unmatched steps, include the
matched steps and sum over the disjoint output groups. This proves (1).

For the strictness in the three cases stated above, some outputs
have no zero of the common difference. For $(r,s)=(1,1)$ take two
identical words. For $(1,0)$ prepend a $y$ to the first output to
obtain the second. For $(0,1)$ prepend an $x$ to the second output
to obtain the first. In each case the common difference is constantly
$-1$ and the omitted product is positive for every real $m\ge1$.
