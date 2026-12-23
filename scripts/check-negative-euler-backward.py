"""Exact continued-fraction test for the backward interpolation condition.

Run with Python 3.9 or later. The input rows must independently be known
to have simple negative zeros. All polynomial lists are in ascending order.
"""
import argparse
from math import gcd


def rows(limit, m):
    """Yield the gamma coefficients."""
    p, q = [1], [0]
    yield p

    def get(f, j):
        return f[j] if 0 <= j < len(f) else 0

    for n in range(1, limit + 1):
        a = []
        for j in range(n // 2 + 1):
            t = n + 1 - 2 * j
            a.append((1 + m*j)*get(p, j) + 2*m*t*get(p, j-1)
                     - m*j*(n-j)*get(q, j-1) - m*t*(t+1)*get(q, j-2))
        p, q = a, p
        yield p


def mul_mod(a, b, u):
    """Return a*b modulo the monic polynomial u."""
    d = len(u) - 1
    f = [0] * max(d, len(a) + len(b) - 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            f[i+j] += v*w
    for i in range(len(f)-1, d-1, -1):
        for j in range(d):
            f[i-d+j] -= f[i]*u[j]
    return f[:d]


def inverse(u):
    """Return a positive integer multiple of (2t U')^-1 modulo U."""
    d = len(u) - 1
    p, q = u, [(2*i - 2*d)*v for i, v in enumerate(u[:-1])]
    original = q
    w, z = [0], [1]
    # Modulo u we have p = w*original and q = z*original.
    while len(q) > 1:
        if not q[-1]:
            raise ArithmeticError("unexpected degree drop in extended Euclidean algorithm")
        a, b = p[-1], q[-1]
        l, r = b*b, b*p[-2] - a*q[-2]
        # Eliminate the top two coefficients using l*p - (r + a*b*t)*q.
        rem = [l*x - r*y - a*b*h for x,y,h in zip(p[:-2], q, [0]+q)]
        aux = [l*x - r*y - a*b*h for x,y,h in zip(w+[0]*3, z+[0], [0]+z)]
        g = gcd(*rem, *aux) or 1
        p, q = q, [v//g for v in rem]
        w, z = z, [v//g for v in aux]
    if not q[0] or mul_mod(z, original, u) != q + [0]*(d-1):
        raise ArithmeticError("modular inverse check failed")
    return z if q[0] > 0 else [-v for v in z]


def check(n, p, q):
    """Check c_* and the first floor(n/2) continued-fraction signs."""
    u, v = [list(reversed([a*(-1)**k for k,a in enumerate(l)])) for l in (p,q)]
    d = len(u)-1
    if n % 2:
        if u[0]*v[0] <= 0:
            raise ArithmeticError(f"nonpositive c_* in row {n}")
        # Positive multiple of (V-c_*(U+2t U'))/t.
        v = [(x*u[0] - v[0]*(1+2*j)*y)*(-1)**d
             for j,(y,x) in enumerate(zip(u,v))][1:]
    f = mul_mod(v, inverse(u), u)
    p, q = u, [(-1)**(d-1)*v for v in f]
    for k in range(d):
        # q/p is a positive multiple of R_k. The denominator is positive
        # at infinity by induction. Multiplying R_k by a positive constant
        # changes alpha_k by that constant and leaves R_{k+1} unchanged.
        if q[-1] <= 0:
            raise ArithmeticError(f"nonpositive pivot at n={n}, k={k}")
        if k+1 == d:
            break
        bq = [0]+q if k % 2 == 0 else q
        r = [x*q[-1] - y*p[-1] for x,y in zip(p[:-1], bq)]
        g = gcd(*r) or 1
        p, q = q, [x//g for x in r]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("limit", nargs="?", type=int, default=30)
    parser.add_argument("parameters", nargs="*", type=int, default=[2, 3])
    args = parser.parse_args()
    if args.limit < 2:
        parser.error("limit must be at least 2")
    for m in args.parameters:
        previous = [1]
        for n, row in enumerate(rows(args.limit, m)):
            if n >= 2:
                check(n, row, previous)
            previous = row
        print(f"m={m} passed rows 2 through {args.limit}", flush=True)
