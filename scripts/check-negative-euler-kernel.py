"""Verify bivariate kernels by integer arithmetic."""

import argparse
from math import isqrt
from pathlib import Path
from runpy import run_path

rows = run_path(str(Path(__file__).with_name("check-negative-euler-backward.py")))["rows"]
BITS = 208
UNIT = 1 << BITS
W = 1 << (3*BITS)
LOSS = 1 << 76


def roots(f, a, step):
    """Propose dyadic roots of the reversed alternating polynomial."""
    out = []
    left = 0
    bounds = list(a)
    if ((step == 1 and len(bounds) == len(f)-1 and bounds)
            or (step == 2 and len(bounds) == len(f))):
        left = bounds.pop(0)
    if len(bounds) < len(f)-1:
        bounds.append((1+(f[1]//f[0]))*UNIT)
    elif len(bounds) >= len(f):
        raise ArithmeticError("degree mismatch")
    for j, right in enumerate(bounds):
        if left >= right:
            raise ArithmeticError("unordered brackets")
        lo, hi = left, right
        while hi-lo > 1:
            x = (lo+hi)//2
            y = x**step
            value = 0
            for c in f:
                value = (c << BITS)-((value*y) >> (step*BITS))
            if (-1)**j*value > 0:
                lo = x
            else:
                hi = x
        out.append(lo)
        left = right
    return out


def definite(a):
    # Fraction-free elimination certifies positive leading minors.
    prev = 1
    for i, row in enumerate(a):
        if row[i] <= 0:
            raise ArithmeticError(f"nonpositive pivot at {i}")
        for j in range(i+1, len(a)):
            for k in range(j, len(a)):
                a[j][k], rem = divmod(a[j][k]*row[i]-row[j]*row[k], prev)
                if rem:
                    raise ArithmeticError("division failed")
        prev = row[i]


def check(g, p, h, a):
    d = len(g)-1
    p = p+[0]*(d+2-len(p))
    g = g+[0]
    x = [v-w for v,w in zip(p[1:],g[1:])]
    j = [u-2*v+w for u,v,w in zip(h[1:],p[1:],g[1:])]
    t = [((-1)**k*j[2*k+1] if 2*k+1<=d else 0)+sum((-1)**(l+k)*(x[l]*x[2*k-l]-g[l+1]*j[2*k-l])
             for l in range(max(0,2*k-d), min(2*k,d)+1)) for k in range(d+1)]
    e = d if x[d] else d-1
    if e < 0 or min(t[:e+1]) <= 0:
        raise ArithmeticError("spectral coefficients inconclusive")

    # Approximate a rank-one solution. Only its off-diagonal entries are used.
    b = roots(t[:e+1], a, 2)
    u = [isqrt(t[0]*UNIT**2)]
    for z in b:
        u.append(0)
        for k in range(len(u)-1,0,-1):
            u[k] += (z*u[k-1]) >> BITS
    if e < d:
        u.append(0)
    v = [[s*r*(UNIT-LOSS) for s in u] for r in u]
    # Enforce the antidiagonal sums exactly and verify positivity.
    for k in range(d+1):
        v[k][k] = W*t[k]-2*sum((-1)**(l+k)*v[l][2*k-l] for l in range(k+1,min(d,2*k)+1))
    if e < d and any(v[d]):
        raise ArithmeticError("unexpected last row")
    definite([line[:e+1] for line in v[:e+1]])

    # Solve (t+s)D=2ts(V-WXX')+W(sGJ'+tJG') and check all coefficients.
    D = [[0]*(d+2) for _ in range(d+2)]
    for r in range(d+1):
        for k in range(r, d+1):
            z = W*g[r]*j[k]
            if r:
                z += 2*(v[r-1][k]-W*x[r-1]*x[k])+W*j[r-1]*g[k+1]-D[r-1][k+1]
            D[r][k] = D[k][r] = z
    for r in range(d+2):
        for k in range(d+2):
            z = W*((g[r]*j[k-1] if k else 0)+(g[k]*j[r-1] if r else 0))
            if r and k:
                z += 2*(v[r-1][k-1]-W*x[r-1]*x[k-1])
            if z != (D[r][k-1] if k else 0)+(D[r-1][k] if r else 0):
                raise ArithmeticError(f"identity failed at {r},{k}")
    definite([line[:-1] for line in D[:-1]])


def run(n, m):
    data = list(rows(n+1,m))
    a = []
    for k in range(2,n+1):
        g, p, h = data[k-1:k+2]
        a = roots(g, a, 1)
        try:
            check(g, p, h, a)
        except ArithmeticError as exc:
            raise ArithmeticError(f"m={m} n={k}") from exc
    print(f"m={m}: kernels verified for 2 <= n <= {n}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", nargs="?", type=int, default=30)
    parser.add_argument("m", nargs="*", type=int, default=[2,3,4,5])
    args = parser.parse_args()
    if args.n < 2 or min(args.m) < 2:
        parser.error("require n,m >= 2")
    for value in args.m:
        run(args.n, value)
