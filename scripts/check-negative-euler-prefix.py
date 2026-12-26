"""Check the first twenty squared roots in every degree at m = 2,3,4,5.

Use the previously verified interlacing through degree 1000 and the
explicit exterior interlacing theorem above that. See negative-euler-prefix.md.
Only integer arithmetic is needed.
"""
import argparse
from fractions import Fraction


BITS = 90
UNIT = 1 << BITS
PREC = 200
KEEP = 90


def threshold(j):
    return 20*(j+1)**2


def check_start(p, n, j, m):
    """The propagation test for rank j, performed only when n = threshold(j)."""
    def d(k):
        return Fraction(p[k-1]*p[k+1], p[k]**2)

    h = 1+m*j
    if not (256*(j+1)**5*(d(j)+Fraction((n+1)*p[j], p[j+1])) <= 1
            and (j+1)*d(j-1)*h**4 <= j*d(j)*(h-m)**4):
        raise ArithmeticError(f"propagation test failed at {m=}, {n=}, {j=}")


def bracket(p, n, j, older):
    """Enclose xi in (l, h) / 2**e using signed tests inside its gap."""
    a, b = p[j-1], p[j]
    scale = max(0, b.bit_length()-a.bit_length()-3)
    e = scale+BITS

    # Truncate the polynomial for x = -w / 2**scale, 0 <= w <= 1.
    # One unit per coefficient plus one unit per Horner step bounds
    # the error. The omitted coefficients cost at most n more units.
    shift = b.bit_length()-scale*j-PREC
    terms = []
    for k, v in enumerate(p):
        r = shift+scale*k
        c = v >> r if r >= 0 else v << -r
        if not c and k > j:
            # At rank j the coefficient was large. Log-concavity
            # bounds each remaining scaled coefficient by one unit.
            break
        terms.append(c)
    else:
        if n >= len(p):
            raise ArithmeticError(f"increase KEEP at {n=}, {j=}")
    error = 3*(n+1)

    def evaluate(x):
        v = 0
        for c in reversed(terms):
            v = c-((v*x) >> BITS)
        return v if j % 2 else -v

    def rescale(x, old_e):
        return x << (e-old_e) if e >= old_e else x >> (old_e-e)

    l, h = 0, UNIT
    if j > 1:
        _, hi, old_e = older[j-2]
        l = rescale(hi, old_e)+1
    if j <= len(older):
        lo, _, old_e = older[j-1]
        h = min(h, rescale(lo, old_e))

    # Integer Newton steps merely propose a short interval. Accept it
    # only if both endpoints are strictly inside the gap and the signs
    # are certified. Bisection handles poor initial guesses.
    x = (a << e)//b
    for _ in range(7):
        if not l < x < h:
            break
        v = dv = 0
        for c in reversed(terms):
            dv = -v-((dv*x) >> BITS)
            v = c-((v*x) >> BITS)
        if not dv:
            break
        step = (v << BITS)//dv
        x -= step
        if abs(step) <= 1:
            if l <= x-2 and x+2 <= h and evaluate(x-2) > error and evaluate(x+2) < -error:
                return x-2, x+2, e
            break

    if not (0 <= l < h <= UNIT and evaluate(l) > error and evaluate(h) < -error):
        raise ArithmeticError(f"gap failed at {n=}, {j=}")
    while h-l > 1:
        mid = (l+h)//2
        v = evaluate(mid)
        if v > error:
            l = mid
        elif v < -error:
            h = mid
        else:
            raise ArithmeticError(f"sign inconclusive at {n=}, {j=}")
    return l, h, e


def squared(interval):
    """Return rigorous lower and upper bounds after scaling by UNIT."""
    l, h, e = interval
    def down(x):
        return (UNIT << e)//x - 2*UNIT + ((x*UNIT) >> e)
    return down(h), down(l)+2


def check(m, count):
    p, q = [1], []
    previous, older, gaps = [], [], []
    for n in range(1, threshold(count)+2):
        r = [1]
        for j in range(1, min(n, KEEP)+1):
            v = (1+m*(n-j))*p[j-1]
            if j < n:
                v += (1+m*j)*p[j]-m*j*(n-j)*q[j-1]
            r.append(v)
        q, p = p, r
        for j in range(2, count+1):
            if n == threshold(j):
                check_start(p, n, j, m)
        gaps = [bracket(p, n, j, gaps) for j in range(1, min(n//2, count+1)+1)]
        current = [squared(pair) for pair in gaps]
        for j in range(2, min((n-1)//2, count)+1):
            if n-1 > threshold(j):
                continue
            al, ah = older[j-1] if j <= len(older) else (0, 0)
            bl, bh = previous[j-1]
            cl, ch = current[j-1]
            if not (ah < bl and bh < cl and al+cl > 2*bh and bl*bl > ah*ch
                    and (j == len(current) or current[j][1] < al)):
                raise ArithmeticError(f"comparison failed at {m=}, row {n-1}, {j=}")
        older, previous = previous, current
    print(f"m={m}, ranks 2 through {count} verified", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("parameters", nargs="*", type=int, default=[2, 3, 4, 5])
    parser.add_argument("--count", type=int, choices=range(2, 21), default=20)
    args = parser.parse_args()
    for parameter in args.parameters:
        if parameter not in (2, 3, 4, 5):
            parser.error("parameters must belong to {2,3,4,5}")
        check(parameter, args.count)
