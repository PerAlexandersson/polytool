"""Enclose u(pi/2) for 2 <= m <= 3 between rational differential barriers."""

from itertools import accumulate
from math import isqrt

SCALE = 10**36
A = None


def trial():
    """Rounded Taylor coefficients, used only to propose the two barriers."""
    v = [(4 * SCALE + A - isqrt(A * (8 * SCALE + A))) // 2]
    d = [2 * SCALE - v[0]]
    for n in range(1, 190):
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
        v[i] += sign * value * 10**27
    d = [-(i + 1) * a for i, a in enumerate(v)]
    d[0] += 2 * SCALE
    if not (min(v) >= 0 and sum(v) < 2 * A and sum(d) > 0):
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


def bounds(i):
    global A
    A = isqrt((24000 + i)*SCALE**2//48000)
    p = trial()
    lo = certify(p, -1)
    hi = certify(p, 1)
    return lo//(SCALE//10**11), -(-hi//(SCALE//10**11))


if __name__ == "__main__":
    for i in list(range(0, 1200, 2)) + list(range(1200, 8001, 10)):
        print(i, *bounds(i))
