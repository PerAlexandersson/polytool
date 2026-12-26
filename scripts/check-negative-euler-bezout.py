"""Exact signs for the backward Bezout test. Run with Python 3.9 or later."""
import sys
from fractions import Fraction
from math import factorial


def rows(m, n):
    """Return Gamma_(n-1), Gamma_n with ascending coefficients."""
    a, b = [1], [1]
    for k in range(1, n):
        c = [0] * ((k + 1) // 2 + 1)
        for j, x in enumerate(b):
            c[j] += (1 + m*j)*x
            if 2*j < k:
                c[j+1] += 2*m*(k - 2*j)*x
        for j, x in enumerate(a):
            c[j+1] -= m*(j+1)*(k-j)*x
            if 2*j < k-2:
                c[j+2] -= m*(k-1-2*j)*(k-2-2*j)*x
        a, b = b, c
    return a, b


def bezout(n, a, g):
    """B with right hand side b in the last column."""
    d = n // 2
    e = a[-1] if n % 2 else 0
    h = [2*(d-j)*g[j] for j in range(d+1)]
    b = [[0]*(d+1) for _ in range(d)]
    for i in reversed(range(d)):
        for j in range(d):
            b[i][j] = g[i+1]*h[j] - h[i+1]*g[j]
            if i+1 < d and j:
                b[i][j] += b[i+1][j-1]
        b[i][d] = g[d]*a[i] - e*(n-2*i)*g[i]
    return b


def quotient(a, b):
    q, r = divmod(a, b)
    assert r == 0
    return q


def cramers(b):
    """Symmetric Bareiss elimination, followed by scaled back substitution."""
    d = len(b)
    prev = 1
    for k in range(d):
        pivot = b[k][k]
        assert pivot > 0
        for i in range(k+1, d):
            for j in range(i, d+1):
                b[i][j] = quotient(pivot*b[i][j] - b[k][i]*b[k][j], prev)
        prev = pivot
    x = [0]*d
    for i in reversed(range(d)):
        x[i] = quotient(prev*b[i][-1] - sum(b[i][j]*x[j] for j in range(i+1, d)), b[i][i])
    return x


def coefficients(values):
    """Convert integer samples at 0,1,... to ascending power coefficients."""
    a = []
    for k in range(len(values)):
        a.append(quotient(values[0], factorial(k)))
        values = [y-x for x, y in zip(values, values[1:])]
    for k in reversed(range(len(a)-1)):
        for j in range(k, len(a)-1):
            a[j] -= k*a[j+1]
    return a


def verify(n):
    d = n // 2
    samples = [cramers(bezout(n, *rows(m, n))) for m in range(2, 2+2*d*(n-1))]
    for j, values in enumerate(zip(*samples)):
        c = coefficients(values)
        assert c[0] > 0 and min(c) >= 0, (n, j, [i for i,x in enumerate(c) if x < 0][:6])
    print(f"n={n} passed ({d} polynomials)", flush=True)


def scaled(f, x, den):
    """Return den**deg(f) * f(x/den), including padding zeros."""
    assert den > 0 and not den & (den-1)
    shift = den.bit_length() - 1
    a = 0
    for i, b in enumerate(reversed(f)):
        a = a*x + (b << (i*shift))
    return a


def box(f, left, right, den):
    # Positive and negative parts separately monotone on the interval.
    plus = [max(0, x) for x in f]
    minus = [min(0, x) for x in f]
    return (scaled(plus, left, den) + scaled(minus, right, den),
            scaled(plus, right, den) + scaled(minus, left, den))


def isolate(f, u, v, left, right, den):
    """Enclose u/v at a root of f by dyadic bisection."""
    y = scaled(f, left, den)
    if scaled(f, right, den) == 0:
        left = right
    else:
        assert y*scaled(f, right, den) < 0
    for it in range(450):
        if it % 8 == 0:
            num = box(u, left, right, den)
            div = box(v, left, right, den)
            if div[0]*div[1] > 0:
                ratios = [Fraction(a, b) for a in num for b in div]
                if (max(ratios)-min(ratios)) * 10**32 < 1:
                    return min(ratios), max(ratios)
        mid = left + right
        den *= 2
        z = scaled(f, mid, den)
        left, right = 2*left, 2*right
        if z == 0:
            left = right = mid
        elif (z > 0) == (y > 0):
            left = mid
        else:
            right = mid
    raise ArithmeticError("interval too wide")


def order(n, m):
    g, h = rows(m, n+1)
    if n % 2:
        assert h[-1] > 0
    else:
        a, b = g[-2:]
        c, d = h[-2:]
        assert d > b and (d+b)*a > 2*b*c
    # Evaluate at t=-x. Pad numerator and denominator to the same degree.
    f = [(-1)**j*a for j, a in enumerate(g)]
    u = [(-1)**j*a for j, a in enumerate(h)] + [0]*(len(g)+1-len(h))
    v = [0]*(len(g)+1)
    for j, a in enumerate(f):
        v[j] += m*j*a
        v[j+1] += 4*m*j*a
    # Count distinct roots using disjoint half-open intervals.
    bounds = []
    for k in range(-g[1].bit_length()-1, g[-2].bit_length()+2):
        left, den = 16 << max(k, 0), 16 << max(-k, 0)
        a = scaled(f, left, den)
        for i in range(1, 17):
            right = (16+i) << max(k, 0)
            b = scaled(f, right, den)
            if b == 0 or a*b < 0:
                bounds.append(isolate(f, u, v, left, right, den))
            left, a = right, b
        if len(bounds) == n//2:
            break
    assert len(bounds) == n//2, (m, n, len(bounds))
    if n % 2:
        w0 = Fraction(h[-1], 2*m*g[-1])
        bounds.append((w0, w0))
    assert all(a > d for (a, _), (_, d) in zip(bounds, bounds[1:])), (n, m)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if sys.argv[1] == "--weights":
        limit = int(sys.argv[2])
        for m in (2, 3):
            for n in range(2, limit+1):
                order(n, m)
            print(f"m={m} passed the weight test through row {limit}", flush=True)
    else:
        for n in range(2, int(sys.argv[1]) + 1):
            verify(n)
