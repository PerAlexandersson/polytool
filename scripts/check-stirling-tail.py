"""Prove a nonreal pair for every n >= 718, using integers only.

Run with Python 3. See doc/restricted-stirling.md for the degree bound
that makes the forward-difference check valid for every subsequent row.
"""

from math import comb

START = 718
DEGREE = 30


def power_sums():
    """Interpolate the power sums exactly from rows 0 through 61.

    The proved bound deg(s_k(n)) <= k+1 makes these low-index values
    determine the entire polynomial. See the binomial-type proposition
    in doc/restricted-stirling.md.
    """
    kmax = 2 * DEGREE
    rows = [[1] + [0] * kmax]
    samples = [[0] * (kmax + 1)]
    for n in range(1, kmax + 2):
        weights = [comb(n - 1, j) for j in range(min(n, 5))]
        a = [sum(w * rows[-j-1][i-j] for j, w in enumerate(weights) if j <= i)
             for i in range(kmax + 1)]
        rows.append(a)
        s = [n]
        for k in range(1, kmax + 1):
            # Newton's identities for a[i] = e_i(lambda).
            s.append((-1)**(k-1) * k * a[k]
                     - sum((-1)**j * a[j] * s[k-j] for j in range(1, k)))
        samples.append(s)

    # Newton interpolation: s_k(n) = sum_j Delta^j s_k(0) binom(n,j).
    coefficients = []
    for k in range(kmax + 1):
        values = [sample[k] for sample in samples[:k+2]]
        differences = []
        while values:
            differences.append(values[0])
            values = [y - x for x, y in zip(values, values[1:])]
        coefficients.append(differences)

    for n in range(START, START + kmax + 3):
        binomials = [comb(n, j) for j in range(kmax + 2)]
        yield [sum(a * b for a, b in zip(row, binomials))
               for row in coefficients]


def exact(a, b):
    q, r = divmod(a, b)
    if r:
        raise ArithmeticError("nonintegral quotient")
    return q


def witness(s):
    """Solve the first d Hankel equations by fraction-free elimination."""
    d = DEGREE
    matrix = [s[i:i+d+1] for i in range(d)]
    prev = 1
    for i, row in enumerate(matrix):
        pivot = row[i]
        for target in matrix[i+1:]:
            for j in range(i+1, d+1):
                target[j] = exact(pivot * target[j] - target[i] * row[j], prev)
        prev = pivot
    u = [0] * d + [prev]
    for i in reversed(range(d)):
        row = matrix[i]
        u[i] = exact(-sum(row[j] * u[j] for j in range(i+1, d+1)), row[i])
    return [v * START**j for j, v in enumerate(u)]


def main():
    sums = list(power_sums())
    q = witness(sums[0])
    # The sign check only needs an integer polynomial q. Its derivation
    # by elimination is independent of the verification below.
    kmax = 2 * DEGREE
    b = [0] * (kmax + 1)
    for i, x in enumerate(q):
        for j, y in enumerate(q):
            b[i+j] += x * y
    values = [sum(b[k] * s[k] * n**(kmax-k) for k in range(kmax + 1))
              for n, s in enumerate(sums, START)]
    for j in range(kmax + 2):
        if values[0] >= 0:
            raise ArithmeticError(f"nonnegative difference of order {j}")
        values = [y - x for x, y in zip(values, values[1:])]
    if values != [0]:
        raise ArithmeticError("unexpected difference beyond the degree bound")
    print(f"All differences of orders 0 through {kmax+1} are negative at {START}.")


if __name__ == "__main__":
    main()
