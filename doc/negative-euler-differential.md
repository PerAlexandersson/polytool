# A differential test for the combined derivative terms

Use the notation of the [reciprocal derivative argument](negative-euler-polar.md#a-different-pair-for-the-induction).
In particular $G_n=\Gamma_n$ denotes the gamma polynomial here and
$C_n=nG_n-2tG_n'$, $K_n=(G_{n+1}-G_n-tG_n')/t$.

## A sufficient differential inequality

For $m=2$, write
$$
 p=z^nG_n(-1/z^2),\quad
 h=z^{n+1}G_{n+1}(-1/z^2),\quad
 k=z^{n-1}K_n(-1/z^2).
$$
Then $p'=z^{n-1}C_n(-1/z^2)$. Put
$$
 \begin{aligned}
 Lp&=(n+2)^2p-zp'-(z^2+4)p'',\\
 D&=\tfrac n2 z(p')^2+\tfrac{n+2}2 p(p'-zp''),\\
 B_n&=(n+1)z(h'p'-hp'')-(Lp)p''.
 \end{aligned}
$$

**Proposition.** Suppose $G_n$ has full degree and simple negative
zeros. Assume $K_n/C_n$ has nonnegative residues and a positive
finite limit at infinity, as in the
[proposition on the pair](negative-euler-polar.md#a-different-pair-for-the-induction). If $B_n(z)>0$ on $z>0$ then
$K_{n+1}/C_{n+1}$ has strictly positive residues.
The leading coefficient still requires a separate check.

**Proof.** From the definition of $K_n$ and the gamma recurrence,
$$
 k=\tfrac{n+2}{2}zp-\tfrac{z^2}2p'-h,\qquad
 z^{n+2}G_{n+2}(-1/z^2)
  =(n+2)zh-(z^2+4)h'+\tfrac12 Lp.
$$
For the second identity, on a term $z^j$ of $p$ the lag contributes
$((n+2)^2-j^2)z^j/2-2j(j-1)z^{j-2}$. These are the two
lag terms of the gamma recurrence.

For $z>0$ we have $D>0$. Indeed, off the zeros of $p$, set
$w_i=z^2/(z^2-a_i^2)$ for its real roots $a_1,\ldots,a_n$.
By symmetry $zp'/p=\sum_iw_i$ and differentiation gives
$$
 \frac{zD}{p^2}=(n+2)\sum_iw_i^2-\left(\sum_i w_i\right)^2>0.
$$
At a positive zero of $p$ the first term of $D$ is strictly positive.

The ratio $k/p'$ equals $K_n/C_n$ evaluated at $-1/z^2$,
so is nonincreasing between its poles. Consequently
$p''k-p'k'=h'p'-hp''-D\ge0$ throughout the positive axis by continuity.
At every positive zero of $h'$ we obtain
$$
 h p''\le -D<0,\qquad
 ((n+1)zh+Lp)p''=-B_n<0 .
$$
Thus $(n+1)zh+Lp$ has the sign of $h$ there. Since $h$ has simple
real zeros, $h''$ has the opposite sign. Now at these critical points
$$
 z^n K_{n+1}(-1/z^2)=-\tfrac12((n+1)zh+Lp).
$$
This has the sign of $h''$, proving the strict residue signs by the
increasing substitution $t=-1/z^2$.

For a convenient sufficient leading coefficient test, put
$$
 r=\lim_{z\to0} k(z)/p'(z)>0.
$$
For even $n$ put $s=-p''(0)/p(0)>0$. The exact leading coefficient
test is
$$
 4[t^{n/2}]G_{n+1}>
 \tfrac{(n+2)^2}{2}[t^{n/2}]G_n+4[t^{n/2-1}]G_n,
 \qquad\text{equivalently}\qquad
 r>\tfrac12+\frac{n^2-4}{8s}.
$$
Indeed $h'(0)/p(0)=(n+2)/2+rs$, and the next polynomial has
constant term $-4h'(0)+(Lp)(0)/2$.

For odd $n$ put $s=-p'''(0)/p'(0)\ge0$. It suffices that
$$
 r>\frac{(n+1)(n-5)+4s}{n+1+8s}.
$$
Indeed $h(0)/p'(0)=-r$, and dividing
$h'p'-hp''\ge D$ by $z$ and taking the limit from the right
gives $h''(0)/p'(0)\ge n+1+rs>0$.
Writing $k_+=z^nK_{n+1}(-1/z^2)$, one has
$$
 2k_+'(0)/p'(0)=(n+1)r+8h''(0)/p'(0)-(n+1)(n+3)-4s .
$$
The displayed bound on $r$ makes this positive, as needed for
$k_+'(0)/h''(0)>0$.

The [checker](../scripts/check-negative-euler-polar.py) verifies the
differential inequality and both leading tests in rows $2$ through
$120$. It expands $2B_n$ in $y=z^2$, substitutes $y=u/(1-u)$ and
multiplies by $(1-u)^n$. On an interval of $0\le u\le1$, nonnegative
Bernstein coefficients with at least one positive coefficient certify
strict positivity in the interior. Otherwise the checker tests the
midpoint and bisects by the de Casteljau algorithm, using exact integers.
This takes 11929 bisections in total. Starting at $G_2=1+2t$, $K_2=6$
and $C_2=2$, these tests alone suffice to propagate the residue and
leading signs through $n=121$.

One might try to replace $h'p'-hp''$ by its lower bound $D$ in $B_n$
to obtain an inequality in just one row. This fails on the actual rows.
The resulting polynomial at $n=62$ is strictly negative when
$z^2=185/65351$.

```sh
python3 scripts/check-negative-euler-polar.py --differential 120
```

## Why the hypotheses do not propagate by themselves

These are obstructions to an induction on arbitrary input pairs.
The modified row is not a counterexample to the original conjecture.

Keep the genuine $G_4=1+36t+20t^2$, but take $G_5=1+116t+64t^2$.
Then $C_4=4+72t$ and $K_4=44+4t$, so the strict residue and
leading signs at $n=4$ hold. Nonetheless applying the actual lag
recurrence once gives $G_6=1+358t+1112t^2-248t^3$.
Thus one cannot omit the new leading coefficient test.

A second example preserves the leading signs while losing a residue.
Keep the same $G_4$, replace the last coefficient of $G_5$ by $144$,
and use the actual lag recurrence at every subsequent step. This gives
$$
 \begin{aligned}
 G_6&=1+358t+1512t^2+72t^3,\\
 G_7&=1+1086t+10928t^2+7752t^3,\\
 G_8&=1+3272t+67708t^2+131448t^3+22656t^4.
 \end{aligned}
$$
At $n=4$, $C_4=4+72t$ and $K_4=44+84t$ have the required signs.
For $n=4,5,6$ the ratios $r$ in the leading coefficient tests are
$7/6,1/2,311/126$, respectively, strictly above the bounds
$11/12,29/67,25/42$. With $y=z^2$ we have
$$
 \begin{aligned}
 2B_4&=y^2(80y^2-3360y+36000)
             +(151200y^2-196992y+145152),\\
 2B_5/y&=y^2(120y^2-17664y+720000)
             +(2321152y^2-9415296y+18120960).
 \end{aligned}
$$
All four quadratics have positive leading coefficients and negative
discriminants. This proves strict positivity of the residues and leading ratio through
$n=6$. But $2B_6(1/2)=-73563667/512$, and
$$
 W(C_7,K_7)(-4)=-9944236.
$$
Since $G_7$ has simple negative zeros by the earlier steps, the last
identity forces a negative residue of $K_7/C_7$.
This also rules out direct propagation of the stronger differential
inequality on the same unrestricted inputs.

The obstruction persists for [arbitrarily large starting degrees](negative-euler-seeds.md)
even with a growing number of initial coefficients fixed.
