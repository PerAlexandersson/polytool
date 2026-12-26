"""Verify the boundary spectral estimate or isolate exceptional reciprocal eigenvalues.

All bounds use integer arithmetic. The only floating-point conversions are
in diagnostic output. The initial interval is certified separately.
"""

from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O so that verification remains enabled.")

P = 1 << 84


class I:
    """Integer endpoints in units of 2**-84."""

    __slots__ = ("hi", "lo")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        if isinstance(b, int):
            return I(self.lo + b * P, self.hi + b * P)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if isinstance(b, int):
            return I(self.lo * b, self.hi * b) if b >= 0 else (-self) * (-b)
        a, c, d, e = self.lo, self.hi, b.lo, b.hi
        values = (a * d, a * e, c * d, c * e)
        return I(min(values) // P, -(-max(values) // P))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int):
            assert b > 0
            return I(self.lo // b, -(-self.hi // b))
        assert b.lo > 0
        return I(
            self.lo * P // (b.hi if self.lo > 0 else b.lo),
            -(-self.hi * P // (b.lo if self.hi > 0 else b.hi)),
        )

    def sq(self):
        a, b = self.lo, self.hi
        return I(
            0 if a <= 0 <= b else min(a * a, b * b) // P, -(-max(a * a, b * b) // P)
        )

    def sqrt(self, clip=False):
        assert self.hi >= 0 and (clip or self.lo >= 0)
        return I(isqrt(max(0, self.lo) * P), isqrt(self.hi * P) + 1)

    def __repr__(self):
        return f"[{self.lo / P:.10g},{self.hi / P:.10g}]"


ZERO, ONE, HALF = I(0), I(P), I(P // 2)
A0 = I(52422897820 * P, 52422897835 * P) / 10**11


def sqrt_parts(a, z):
    # C-iD = sqrt(1/2 - (A+iZ)^2), C > 0
    e, f = HALF - a.sq() + z.sq(), a * z
    c = ((e + (e.sq() + 4 * f.sq()).sqrt()) / 2).sqrt()
    return c, f / c


def series(state, degree):
    # Coefficients of A,B,S,T about any point with the indicated state.
    a, b, s, t = state
    c, d = sqrt_parts(a, b + s)
    den = c.sq() + d.sq()
    aa, bb, ss, tt, zz, cc, dd = [a], [b], [s], [t], [b + s], [c], [d]
    for j in range(1, degree + 1):
        aa.append(-dd[-1] / j)
        bb.append((tt[-1] - cc[-1]) / j)
        ss.append(tt[-1] / j)
        tt.append(ss[-2] / j)
        if j == degree:
            break
        zz.append(bb[-1] + ss[-1])
        u = zz[0] * zz[j] - aa[0] * aa[j]
        v = aa[0] * zz[j] + aa[j] * zz[0]
        for k in range(1, j):
            l = j - k
            u += (zz[k] * zz[l] - aa[k] * aa[l] - cc[k] * cc[l] + dd[k] * dd[l]) / 2
            v += aa[k] * zz[l] - cc[k] * dd[l]
        cc.append((c * u + d * v) / den)
        dd.append((c * v - d * u) / den)
    return list(zip(aa, bb, ss, tt))


def step(state, h):
    # Enclose the trajectory by strict inclusion up to the first exit.
    pad = 2 * h.hi
    tube = tuple(I(v.lo - pad, v.hi + pad) for v in state[:2]) + tuple(
        I(v.lo - 40 * pad, v.hi + 40 * pad) for v in state[2:]
    )
    rhs = series(tube, 1)[1]
    span = I(0, h.hi)
    for v, f, bounds in zip(state, rhs, tube):
        y = v + f * span
        assert bounds.lo < y.lo and y.hi < bounds.hi, (y, bounds)
    a = series(state, 5)
    rem = series(tube, 6)[-1]

    def value(r):
        z = rem
        for row in reversed(a):
            z = tuple(v + r * w for v, w in zip(row, z))
        return z

    return value(h), value(span)


def schur(p, v, k, t, s):
    # c=k(1-(p+iq)^2), b=4|u|(s-t*(p+iq)), y=q^2.
    # Check |c|<1 and negative derivative of the Schur slack on [0,v^2].
    p2, k2, V = p.sq(), k.sq(), v.sq()
    a = t * p
    b = (s - a) * (1 + k * (1 - p2))
    c = k * (s + a)
    d = t * (1 - k * (1 + p2)) + 2 * k * s * p
    e = t * k

    def pair(y):
        r = 1 - k2 * ((1 - p2).sq() + 2 * (1 + p2) * y + y.sq())
        l = 2 * k2 * (1 + p2 + y)
        u = d - e * y
        f = 2 * l * r + 8 * k * (2 * (b + c * y) * c + u.sq() - 2 * e * y * u)
        g = 4 * k2 * r - 2 * l.sq() + 8 * k * (2 * c.sq() - 4 * e * u + 2 * e.sq() * y)
        return r, f, g

    r1, f1, g1 = pair(V)
    _, f0, g0 = pair(ZERO)
    return min(r1.lo, f0.lo, (3 * f0 + V * g0).lo, (3 * f1 - V * g1).lo, f1.lo) > 0


def locate(x, state, near_center):
    a, b, s, t = state
    c, d = sqrt_parts(a, b + s)
    u2 = a.sq() + b.sq()
    assert 100 * u2.hi < 49 * P
    p, v = (d * a - (t - c) * b) / u2, ((t - c) * a + d * b) / u2
    if v.lo <= 0:
        return -1
    if schur(p, v, 2 * u2, t, s):
        return 0
    if not near_center:
        return -1
    assert (p.sq() + v.sq()).hi < 2 * P
    y = t * p - s

    def verify(h):
        # z = p-ih. The two eigenvalues equal t*h+i*y plus or minus
        # the square root of the following discriminant.
        f = (t.sq() - HALF) * h.sq() - y.sq() - (1 - p.sq()) / 2
        g = h * (2 * t * y - p)
        size = (f.sq() + g.sq()).sqrt()
        if f.hi < 0:
            N = ((size - f) / 2).sqrt()
            M = g / (2 * N)
        elif f.lo > 0:
            M = ((size + f) / 2).sqrt()
            N = g / (2 * M)
        else:
            M = ((size + f) / 2).sqrt(clip=True)
            N = ((size - f) / 2).sqrt(clip=True)
            if g.hi <= 0:
                N = -N
            elif g.lo < 0:
                N = I(-N.hi, N.hi)
        for sign in (-1, 1):
            l, j = t * h + sign * M, y + sign * N
            den = (l.sq() + j.sq()) * u2
            if 4 * den.hi < P:
                continue
            # r = 1/(2 lambda u)
            den = I(max(P // 4, den.lo), den.hi)
            if 324 * den.hi > 100 * P:
                return False
            re = (l * a - j * b) / (2 * den)
            im = -(l * b + j * a) / (2 * den)
            if (
                100 * re.lo < 83 * P
                or 100 * im.lo < -55 * P
                or 100 * (im + 2 * x).hi > 34 * P
            ):
                return False
        return True

    todo = [I(0, v.hi)]
    n = 0
    while todo:
        h = todo.pop()
        if verify(h):
            n += 1
            continue
        if h.hi - h.lo <= P // (1 << 18):
            return -1
        mid = (h.lo + h.hi) // 2
        todo.extend([I(h.lo, mid), I(mid, h.hi)])
    return n


def advance(left, state, scale):
    end, box = step(state, ONE / scale)
    count = locate(
        I(left * P, (left + 1) * P) / scale, box, 100 * (left + 1) <= 12 * scale
    )
    if count >= 0:
        return end, count
    assert scale < 250000, (left, scale, state)
    mid, first = advance(2 * left, state, scale * 2)
    end, second = advance(2 * left + 1, mid, scale * 2)
    return end, first + second


if __name__ == "__main__":
    state = A0, ZERO, ZERO, ONE
    total = 0
    for start, stop, scale in [(0, 320, 2000), (80, 2000, 500)]:
        for i in range(start, stop):
            state, count = advance(i, state, scale)
            total += count
    print(f"Verified the strip edge on [0,4], including {total} subintervals for q.")
