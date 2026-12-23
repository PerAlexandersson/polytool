"""Enclose u(pi/2) for m=2 between rational differential barriers."""

from itertools import accumulate
from math import isqrt

SCALE = 10**36
A = isqrt(SCALE**2 // 2)


def trial():
    """Rounded Taylor coefficients, used only to propose the two barriers."""
    v = [(4 * SCALE + A - isqrt(A * (8 * SCALE + A))) // 2]
    d = [2 * SCALE - v[0]]
    for n in range(1, 270):
        value = 2 * sum(d[i] * d[n - i] for i in range(1, n))
        value += sum(v[i] * v[n - 1 - i] - d[i] * d[n - 1 - i] for i in range(n))
        v.append(value // (4 * d[0] * (n + 1) + 2 * A))
        d.append(-(n + 1) * v[-1])
    return v


def square(p):
    # One trailing zero makes p[-1] convenient for multiplication by t.
    result = [0] * (2 * len(p))
    for i, a in enumerate(p):
        for j, b in enumerate(p):
            result[i + j] += a * b
    return result


def certify(proposal, sign):
    v = proposal[:]
    for i, value in enumerate([1, 2, 1]):
        v[i] += sign * value * 10**23
    d = [-(i + 1) * a for i, a in enumerate(v)]
    d[0] += 2 * SCALE
    if not (min(v) > 0 and sum(v) < 2 * A and sum(d) > 0):
        raise ValueError("barrier or square root out of range")
    vv, dd = square(v), square(d)
    v.extend([0] * len(v))
    a = A if sign > 0 else A + 1
    # Lower bound for -sign times [(2-t)d^2 - v(2a-tv)].
    coefficients = [
        -sign * (2 * dd[i] - dd[i - 1] - 2 * a * v[i] + vv[i - 1])
        for i in range(len(dd))
    ]
    if min(accumulate(coefficients)) <= 0:
        raise ValueError("differential comparison failed")
    return sum(v) - a


if __name__ == "__main__":
    proposal = trial()
    lo = certify(proposal, -1)
    hi = certify(proposal, 1)
    if not 52422897820 * 10**25 < lo < hi < 52422897835 * 10**25:
        raise ValueError("endpoint outside claimed interval")
    print("0.52422897820 < u(pi/2) < 0.52422897835")
