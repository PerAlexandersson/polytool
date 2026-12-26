"""Certify arithmetic and geometric mean bounds for squared Eulerian roots.

Run with Python 3.9 or later. No floating point arithmetic is used.
"""
import argparse
from pathlib import Path
from runpy import run_path


rows = run_path(str(Path(__file__).with_name("check-negative-euler-backward.py")))["rows"]


def isolate(g, previous, unit, m, n):
    """Return lower endpoints for the squared roots scaled by unit, width one."""
    coefficients = [(-unit)**j * v for j, v in enumerate(g)]

    def sign(x):
        value = 1
        for c in coefficients[1:]:
            value = value*x + c
        return (value > 0) - (value < 0)

    result = []
    bounds = [(g[1]+1)*unit] + previous + [0]
    for j in range(len(g)-1):
        lo, hi = bounds[j+1], bounds[j]
        expected = (-1)**j
        if not (0 <= lo < hi and sign(hi) == expected and sign(lo) == -expected):
            raise ArithmeticError(f"bracket failed at m={m}, row {n}, rank {j+1}")
        while hi-lo > 1:
            mid = (lo+hi)//2
            if sign(mid)*expected < 0:
                lo = mid
            else:
                hi = mid
        result.append(lo)
    return result


def verify(m, limit, bits):
    older, previous = [], []
    count = 0
    for n, g in enumerate(rows(limit, m)):
        if n < 2:
            continue
        current = isolate(g, previous, 1 << bits, m, n)
        for j, b in enumerate(previous):
            a = older[j] if j < len(older) else 0
            c = current[j]
            where = f"m={m}, row {n-1}, rank {j+1}"
            if not (a+1 < b and b+1 < c):
                raise ArithmeticError(f"order failed at {where}")
            if a+c <= 2*(b+1):
                raise ArithmeticError(f"convexity failed at {where}")
            if j < len(older) and b*b <= (a+1)*(c+1):
                raise ArithmeticError(f"log-concavity failed at {where}")
            if j+1 < len(current) and current[j+1]+1 >= a:
                raise ArithmeticError(f"two-row comparison failed at {where}")
            count += 1
        older, previous = previous, current
    print(f"m={m}, 2 <= n < {limit}, verified {count} triples", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("limit", nargs="?", type=int, default=30)
    parser.add_argument("parameters", nargs="*", type=int, default=[2, 3, 4, 5])
    parser.add_argument("--bits", type=int, default=100)
    args = parser.parse_args()
    if args.limit < 3 or args.bits < 1 or min(args.parameters) < 2:
        parser.error("require limit >= 3, bits >= 1 and m >= 2")
    for parameter in args.parameters:
        verify(parameter, args.limit, args.bits)
