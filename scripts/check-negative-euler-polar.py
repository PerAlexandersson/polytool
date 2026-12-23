"""Exact tests of the reciprocal derivative argument at m = 2."""

from fractions import Fraction
from math import comb


def row_pair(n):
    """Return P_{n-1}, P_n in ascending powers from the original recurrence."""
    a, b = [1], [1, 1]
    for j in range(2, n + 1):
        a, b = b, [1] + [
            (1 + 2 * k) * b[k]
            + (1 + 2 * (j - k)) * b[k - 1]
            - 2 * k * (j - k) * a[k - 1]
            for k in range(1, j)
        ] + [1]
    return a, b


def derivative(f):
    return [i * f[i] for i in range(1, len(f))]


def value(f, x):
    result = 0
    for a in reversed(f):
        result = result * x + a
    return result


def wronskian(f, g, x):
    return value(derivative(f), x) * value(g, x) - value(f, x) * value(derivative(g), x)


def gamma(f):
    """Expand a reciprocal polynomial in x^i (1+x)^(d-2i)."""
    d = len(f) - 1
    remainder = f.copy()
    result = []
    for i in range(d // 2 + 1):
        a = remainder[i]
        result.append(a)
        for k in range(d - 2 * i + 1):
            remainder[i + k] -= a * comb(d - 2 * i, k)
    assert not any(remainder)
    return result


def states(n):
    a, b = row_pair(n)
    # X_n = P_n - x(n-theta) P_{n-1}.
    f = [b[0]] + [b[i + 1] - (n - i) * v for i, v in enumerate(a)]
    assert f.pop() == 0
    h = derivative(f)
    k = h[::-1]
    # B = (k-h)/(1-x), A = h-xB.
    coeffs = []
    total = 0
    for i in range(len(h) - 1):
        total += k[i] - h[i]
        coeffs.append(total)
    assert total == h[-1] - k[-1]
    first = gamma([a - b for a, b in zip(h, [0] + coeffs)])
    assert first == derivative(gamma(b))
    return f, h, k, first, gamma(coeffs)


def reflected_grid(left, center):
    left = list(map(Fraction, left))
    return left + center + [1 / x for x in reversed(left)]


def verify():
    f, h, k, _, delta = states(15)
    grid = reflected_grid(
        [-20000000, -2000, -1200, -100, -70, -30, -15, -9, -5, -4,
         Fraction(-5, 2), -2, Fraction(-3, 2), Fraction(-6, 5)], [-1]
    )
    # Each interval contains one root, alternating Y, X from the left.
    for i, (a, b) in enumerate(zip(grid, grid[1:])):
        poly = f if i % 2 else f[::-1]
        assert value(poly, a) * value(poly, b) < 0

    # Every nonzero nonnegative combination of h and k has 13 negative zeros.
    grid = reflected_grid([-3000, -200, -30, -9, -4, -2, Fraction(-5, 4)], [])
    for i, x in enumerate(grid):
        assert all((-1) ** (13 - i) * value(p, x) > 0 for p in (h, k))
    assert k[0] > h[0] > 0 and sum(k) == sum(h)
    assert wronskian(h, k, 0) > 0
    assert wronskian(h, k, -1) == -875818574414997536636928
    assert delta[-1] == -14566086144
    print("n=15: Y precedes X, h and k are compatible, W(h,k)(-1) =", wronskian(h, k, -1))
    print("n=15: leading coefficient of Delta_16 =", delta[-1])

    _, _, _, first, delta = states(22)
    signs = [value(p, -45) > 0 for p in (first, derivative(first), delta, derivative(delta))]
    assert signs == [True, False, True, True] and value(derivative(first), -45) < 0
    print("n=22: W(G'_22,Delta_23)(-45) =", wronskian(first, delta, -45))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify()
