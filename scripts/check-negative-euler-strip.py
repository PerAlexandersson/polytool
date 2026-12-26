#!/usr/bin/env python3
"""Check the real inequalities on the boundary of the negative Eulerian strip."""

from fractions import Fraction as Q
from math import isqrt


def root(x, upper=False):
    """Outward rounding in units of 10^(-10)."""
    base = 10**10
    return Q(isqrt(int(base**2 * x)) + int(upper), base)


def certify(l, r):
    # l <= X <= r, t <= 1-X^2 <= T
    t, T = 1 - r*r, 1 - l*l
    g = Q(153, 200)
    f = 1 + g * root(T, True) / 3
    e = Q(2, 3) - T*T/9
    # V bounds U/(CX), monotone increasing in f
    v = f / root(e*t + f*f*l*l)
    b = (1 + T*T/3) / (1 + root(1 - T/3 - T**3/9)) - l*l/(2*(1+l))
    mu = (T + g*g*r*r)/3
    nu = (T*v*v*r*r + max(root(T, True)*b, g*r - root(t)/2)**2)/3
    if mu >= 1 or mu + 3*nu >= 1:
        return False
    base = (1-mu-nu)*(1-mu-3*nu)
    coef = 1 + 2*v*(1-mu-2*nu) - v*v*(2*mu+nu) + mu
    if base + 2*mu*r*r*min(0, coef) <= 0:
        return False
    if r <= Q(4, 5):
        a = (3*t/4)**2
        d = max(0, g*root(T, True)*b - a)
        return base > (2*r*r*d*d/a*(2*mu+nu) + 4*r*r*d)/3
    return base > (2*T*b*b*(2*mu+nu) + 4*g*r*r*root(T, True)*b)/3


if __name__ == '__main__':
    count = 500
    for j in range(count):
        if not certify(Q(j, count), Q(j+1, count)):
            raise ValueError(f'failed on interval {j}')
    print(f'Verified all {count} subintervals.')
