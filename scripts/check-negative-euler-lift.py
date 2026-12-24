"""Verify the obstruction to multiaffine stability in negative-euler-turan.md.

Only the coefficients of common shifts a,b are needed. All operations
use Python integers. The state dictionaries map exponents to coefficients.
"""


def add(*terms):
    out = {}
    for term in terms:
        for index, value in term.items():
            out[index] = out.get(index, 0) + value
    return {i: x for i, x in out.items() if x}


def scale(f, c):
    return {i: c*x for i, x in f.items()}


def times(f, position, constant):
    """Multiply by constant + a or constant + b."""
    shifted = {(i + (position == 0), j + (position == 1)): x
               for (i, j), x in f.items()}
    return add(scale(f, constant), shifted)


def diff(f, position):
    return {(i - (position == 0), j - (position == 1)): x * (i, j)[position]
            for (i, j), x in f.items() if (i, j)[position]}


def evaluate(pairs):
    f, t = {(0, 0): 1}, {}
    for x, y in pairs:
        mixed = add(diff(t, 0), diff(t, 1), scale(diff(diff(f, 0), 1), -1))
        g = add(times(f, 0, x), times(f, 1, y), times(times(t, 0, x), 1, y))
        target = add(f, times(add(t, diff(f, 1)), 0, x),
                     times(add(t, diff(f, 0)), 1, y), times(times(mixed, 0, x), 1, y))
        f, t = g, scale(target, 2)
    return f.get((0, 0), 0), t.get((0, 0), 0)


if __name__ == "__main__":
    pairs = [(0, 0)]*5 + [(-28, -331), (-27, 35), (-21, 22), (-16, 13),
                         (-10, 7), (-4, 4), (1, -1)]
    f, t = evaluate(pairs[1:])
    g, w = evaluate(pairs)
    delta = f*w - g*t
    if delta != -145539213559279285991592731414102016:
        raise ArithmeticError("unexpected Rayleigh difference")
    print("First-last Rayleigh difference at n=13:", delta)
