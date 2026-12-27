#!/usr/bin/env python3
"""Check exact auxiliary-residue certificates and the worked examples.

Requires SymPy. All scalar inputs must be integers or rational numbers;
JSON fractions use strings such as "1/2". Floats are rejected, not rounded.

The certificate checks prove hypotheses of the all-degree theorems in
doc/ellipsoidal-residues.md and doc/gram-residues.md. Optional finite root
checks are independent verification of examples, not all-degree proofs.

Usage:
    python3 scripts/check-auxiliary-residues.py
    python3 scripts/check-auxiliary-residues.py --rows 12
    python3 scripts/check-auxiliary-residues.py --certificate witness.json

A witness is an object with kind "aligned_metric", "gram", "hankel", or
"finite_transfer" and the corresponding check function's named arguments.
Matrix witnesses use A, w, e, d, c, s and either Q, L, u or K, delta.
Hankel witnesses use ascending coefficient lists N, D and d, c, s, with
optional L, u and m. Finite-transfer witnesses use mu and d, c, s.
Transfer witnesses specify the normalized auxiliary family in the notes.
Applying them to a fitted scalar rule also requires the full operator
identity and seed checks described in doc/auxiliary-systems.md.
The check functions return evidence on success and raise ValueError on
invalid input or a failed certificate. No discovery claim follows from
failure of a sufficient criterion.
"""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import re
import sys

import sympy as sp


X, Z, DELTA = sp.symbols("x z delta")


def rational(value):
    """Accept only exact rational inputs, including integer/fraction strings."""
    if isinstance(value, bool):
        raise ValueError("Boolean values are not rational certificate inputs")
    if isinstance(value, (int, sp.Rational)):
        return sp.Rational(value)
    if isinstance(value, Fraction):
        return sp.Rational(value.numerator, value.denominator)
    if isinstance(value, str) and re.fullmatch(r"[+-]?\d+(?:/[+-]?\d+)?", value.strip()):
        pieces = value.strip().split("/")
        denominator = int(pieces[1]) if len(pieces) == 2 else 1
        if denominator == 0:
            raise ValueError("A rational denominator must be nonzero")
        return sp.Rational(int(pieces[0]), denominator)
    raise ValueError(f"Expected an exact integer or fraction, received {value!r}")


def rational_matrix(value):
    """Copy a matrix, checking each entry before arithmetic is performed."""
    if isinstance(value, sp.MatrixBase):
        return sp.Matrix(value.rows, value.cols, [rational(entry) for entry in value])
    require(isinstance(value, (list, tuple)), "A matrix must be a list of rows or a column list")
    if not value:
        return sp.zeros(0)
    if all(isinstance(row, (list, tuple)) for row in value):
        columns = len(value[0])
        require(all(len(row) == columns for row in value), "Matrix rows must have the same length")
        return sp.Matrix(len(value), columns, [rational(entry) for row in value for entry in row])
    # Validate raw strings before constructing a SymPy matrix: matrix creation
    # otherwise sympifies strings, while this input format permits fractions only.
    return sp.Matrix([rational(entry) for entry in value])


def require(condition, message):
    if not condition:
        raise ValueError(message)


def is_positive_semidefinite(value, *, strict=False):
    """Exact Schur-complement test, including zero pivots of singular PSDs."""
    matrix = rational_matrix(value)
    if matrix.rows != matrix.cols or matrix != matrix.T:
        return False
    while matrix.rows:
        pivot = matrix[0, 0]
        if pivot < 0 or (strict and pivot == 0):
            return False
        if pivot == 0:
            # A zero diagonal of a PSD matrix forces its entire row to zero.
            if any(matrix[0, j] != 0 for j in range(1, matrix.cols)):
                return False
            matrix = matrix[1:, 1:]
        else:
            column = matrix[1:, 0]
            matrix = matrix[1:, 1:] - column * column.T / pivot
    return True


def system_data(A, w, e, d, c, s):
    """Validate the common recurrence data and return exact copies."""
    A, w, e = map(rational_matrix, (A, w, e))
    d, c, s = map(rational, (d, c, s))
    require(A.rows > 0 and A.rows == A.cols, "A must be a nonempty square matrix")
    require(w.shape == e.shape == (A.rows, 1), "w and e must be matching columns")
    require(d > 0 and s > 0 and c >= 0, "Require d > 0, s > 0 and c >= 0")
    return A, w, e, d, c, s


def check_aligned_metric(A, w, e, d, c, s, Q, L, u):
    """Verify the aligned positive-definite metric and scalar inequalities."""
    A, w, e, d, c, s = system_data(A, w, e, d, c, s)
    Q = rational_matrix(Q)
    L, u = map(rational, (L, u))
    h = (w.T * e)[0]
    require(h != 0, "The aligned-metric criterion requires h != 0")
    require(Q.shape == A.shape, "Q must have the same shape as A")
    require(is_positive_semidefinite(Q, strict=True), "Q must be symmetric positive definite")
    require(Q * e == w / h, "The metric alignment Q e = w/h fails")
    require(L >= 0 and u > 0, "Require L >= 0 and u > 0")
    require(is_positive_semidefinite(L * Q - A.T * Q * A), "The squared norm bound fails")
    delta = s * (s + h) - h * h * u
    quadratic = 4 * h * h * u * u - (4 * s * (s + h) - L * (2 * s - h)) * u + L * s
    require(delta > 0, "The scalar Delta must be strictly positive")
    require(quadratic <= 0, "The scalar quadratic must be nonpositive")
    return {"kind": "aligned_metric", "h": h, "Delta": delta, "quadratic": quadratic}


def check_gram(A, w, e, d, c, s, K, delta):
    """Verify the Gram invariant, without requiring metric alignment."""
    A, w, e, d, c, s = system_data(A, w, e, d, c, s)
    K, delta = rational_matrix(K), rational(delta)
    require(K.shape == A.shape, "K must have the same shape as A")
    require(delta > 0, "delta must be strictly positive")
    require(is_positive_semidefinite(K), "K must be symmetric positive semidefinite")
    propagated = A * K * A.T
    require(
        is_positive_semidefinite(delta * K - propagated - delta * e * e.T),
        "The Gram matrix inequality fails",
    )
    h = (w.T * e)[0]
    margin = 4 * s * delta * (s + h - delta) - (w.T * propagated * w)[0]
    require(margin >= 0, "The Gram scalar margin must be nonnegative")
    return {"kind": "gram", "h": h, "delta": delta, "scalar_margin": margin}


def coefficient_polynomial(coefficients, variable=Z):
    require(isinstance(coefficients, (list, tuple)), "Coefficients must be a list")
    values = [rational(value) for value in coefficients]
    require(bool(values), "A coefficient list must be nonempty")
    return sp.Poly(sum(value * variable**i for i, value in enumerate(values)), variable, domain=sp.QQ)


def rational_transfer(A, w, e):
    """The exact rational function w^T (I-zA)^(-1) e."""
    return sp.cancel((w.T * (sp.eye(A.rows) - Z * A).inv() * e)[0])


def hankel_realization(N, D, m=None):
    """Build the moment companion realization after exact cancellation."""
    numerator = coefficient_polynomial(N)
    denominator = coefficient_polynomial(D)
    require(not denominator.is_zero and denominator.eval(0) != 0, "D(0) must be nonzero")
    fraction = sp.cancel(numerator.as_expr() / denominator.as_expr())
    n_expr, d_expr = fraction.as_numer_denom()
    numerator, denominator = sp.Poly(n_expr, Z, domain=sp.QQ), sp.Poly(d_expr, Z, domain=sp.QQ)
    scale = denominator.eval(0)
    numerator, denominator = numerator.mul_ground(1 / scale), denominator.mul_ground(1 / scale)
    require(not numerator.is_zero, "The Hankel criterion requires a nonzero transfer")
    minimum_size = max(int(numerator.degree()) + 1, int(denominator.degree()), 1)
    if m is None:
        m = minimum_size
    require(isinstance(m, int) and not isinstance(m, bool) and m >= minimum_size,
            "m must be an integer with deg N < m and deg D <= m")
    moments = []
    for k in range(2 * m + 1):
        moments.append(numerator.nth(k) - sum(denominator.nth(j) * moments[k - j]
                                             for j in range(1, min(k, m) + 1)))
    H = sp.Matrix(m, m, lambda i, j: moments[i + j])
    H2 = sp.Matrix(m, m, lambda i, j: moments[i + j + 2])
    A = sp.zeros(m)
    for i in range(m - 1):
        A[i + 1, i] = 1
    for i in range(m):
        A[i, m - 1] = -denominator.nth(m - i)
    e = sp.eye(m)[:, 0]
    w = H * e
    require(A.T * H * A == H2, "The companion/Hankel identity fails")
    require(sp.cancel(rational_transfer(A, w, e) - fraction) == 0,
            "The companion realization has the wrong transfer")
    return A, w, e, H, H2, moments


def check_hankel(N, D, d, c, s, L=None, u=None, m=None):
    """Verify the rational two-Hankel criterion, optionally with general L,u."""
    A, w, e, H, H2, moments = hankel_realization(N, D, m)
    d, c, s = map(rational, (d, c, s))
    h = moments[0]
    require(h != 0, "The Hankel criterion requires g_0 != 0")
    require((L is None) == (u is None), "Supply both L and u, or neither")
    if L is None:
        require(h > 0, "The default two-Hankel corollary requires g_0 > 0")
        L, u = 2 * s, 3 * s / (4 * h)
    evidence = check_aligned_metric(A, w, e, d, c, s, H / h, L, u)
    return {**evidence, "kind": "hankel", "H": H, "H2": H2, "moments": moments}


def finite_realization(mu):
    """A nilpotent realization of sum mu_k z^k, including zero trailing terms."""
    require(isinstance(mu, (list, tuple)), "mu must be a coefficient list")
    moments = [rational(value) for value in mu]
    require(bool(moments), "mu must contain at least its constant coefficient")
    size = len(moments)
    A = sp.zeros(size)
    for i in range(size - 1):
        A[i + 1, i] = 1
    return A, sp.Matrix(moments), sp.eye(size)[:, 0]


def check_finite_transfer(mu, d, c, s):
    """Decide the finite-transfer inequality exactly, including tangency.

    Multiplication by delta^r gives a polynomial with negative leading
    coefficient. A positive root is therefore equivalent to a nonnegative
    value somewhere on delta > 0. Remove zero roots before counting;
    repeated positive roots are valid equality certificates.
    """
    A, w, e = finite_realization(mu)
    A, w, e, d, c, s = system_data(A, w, e, d, c, s)
    moments = list(w)
    r = len(moments) - 1
    expression = 4 * s * (s + moments[0] - DELTA) * DELTA**r
    expression -= sum(moments[k]**2 * DELTA**(r - k) for k in range(1, r + 1))
    polynomial = sp.Poly(expression, DELTA, domain=sp.QQ)
    zero_multiplicity = 0
    while polynomial.eval(0) == 0:
        polynomial = polynomial.exquo(sp.Poly(DELTA, DELTA, domain=sp.QQ))
        zero_multiplicity += 1
    positive_roots = int(polynomial.count_roots(0, sp.oo))
    require(positive_roots > 0, "No positive delta satisfies the finite-transfer inequality")
    return {
        "kind": "finite_transfer", "h": moments[0],
        "polynomial_after_removing_zero_roots": list(reversed(polynomial.all_coeffs())),
        "removed_zero_multiplicity": zero_multiplicity,
        "distinct_positive_roots": positive_roots,
    }


def generate_rows(A, w, e, d, c, s, count):
    """Generate P_0 through P_count directly from the coupled recurrence."""
    A, w, e, d, c, s = system_data(A, w, e, d, c, s)
    require(isinstance(count, int) and count >= 0, "The row limit must be nonnegative")
    h, polynomial, states = (w.T * e)[0], sp.Integer(1), e
    rows = [sp.Poly(polynomial, X, domain=sp.QQ)]
    for j in range(1, count + 1):
        successor = ((1 + h + (d + c * (j - 1)) * X) * polynomial
                     + X * (s - c * X) * sp.diff(polynomial, X) - (w.T * states)[0])
        states = (A * states + (e - A * e) * polynomial).applyfunc(sp.expand)
        polynomial = sp.expand(successor)
        rows.append(sp.Poly(polynomial, X, domain=sp.QQ))
    return rows


def bezout_matrix(polynomial, previous):
    """Coefficient matrix of (P(x)Q(y)-P(y)Q(x))/(x-y), in ascending order."""
    n = polynomial.degree()
    matrix = sp.zeros(n)
    for i in range(1, n + 1):
        for j in range(i):
            coefficient = polynomial.nth(i) * previous.nth(j) - polynomial.nth(j) * previous.nth(i)
            for k in range(i - j):
                matrix[i - 1 - k, j + k] += coefficient
    return matrix


def check_rows(rows):
    """Independent exact negative-root count, simplicity and interlacing checks."""
    for j, polynomial in enumerate(rows):
        require(polynomial.degree() == j and polynomial.LC() > 0 and polynomial.eval(0) == 1,
                f"Row {j} has incorrect degree, leading sign or constant coefficient")
        if j:
            require(sp.gcd(polynomial, polynomial.diff()).degree() == 0, f"Row {j} has a multiple root")
            require(polynomial.count_roots(-sp.oo, 0) == j, f"Row {j} lacks j negative roots")
            require(is_positive_semidefinite(bezout_matrix(polynomial, rows[j - 1]), strict=True),
                    f"Rows {j - 1},{j} fail strict interlacing")


def check_majorant_identity():
    """Verify the symbolic identity behind the Hilbert-space majorant."""
    t, s, h, r, alpha = sp.symbols("t s h r alpha")
    u, R = t * (1 + t), 1 + 2 * t
    delta = s * (s + h) - h * h * u
    a, b = s * R / (2 * delta), (s - 2 * h * u) / (2 * delta)
    left = (s + h * alpha) * (a * r + b * alpha) - r * r
    right = (s * (2 * u - R * r + alpha) * (a * r + b * alpha) / (2 * u)
             + (s - 2 * h * u)**2 * (r * r - alpha * alpha) / (4 * u * delta))
    require(sp.factor(left - right) == 0, "The vector majorant identity fails")


def generate_catalan_rows(count):
    """The positive-moment example, computed directly from Catalan delays."""
    rows = [sp.Poly(1, X, domain=sp.QQ)]
    for j in range(1, count + 1):
        previous = rows[-1].as_expr()
        feedback = sum(
            sp.binomial(2 * k, k) / (k + 1)
            * (rows[j - 1 - 2 * k].as_expr() - rows[j - 2 - 2 * k].as_expr())
            for k in range(j // 2)
        )
        successor = ((1 + j * X) * previous
                     + X * (2 - X) * sp.diff(previous, X) + feedback)
        rows.append(sp.Poly(successor, X, domain=sp.QQ))
    return rows


def expect_rejection(label, callback):
    try:
        callback()
    except ValueError:
        return
    raise ValueError(f"Invalid certificate was accepted: {label}")


def builtin_checks(row_limit):
    """Check examples, exact identities, boundary cases and rejected witnesses."""
    A, w, e = sp.Matrix([[0, 2], [1, 0]]), sp.Matrix([1, 2]), sp.Matrix([1, 1])
    Q = sp.diag(sp.Rational(1, 3), sp.Rational(2, 3))
    metric = dict(A=A, w=w, e=e, d=1, c=1, s=1, Q=Q, L=2, u="1/4")
    evidence = [check_aligned_metric(**metric), check_hankel([3, 4], [1, 0, -2], 1, 1, 1)]
    C, wc, ec, _, _, _ = hankel_realization([3, 4], [1, 0, -2])
    require(sp.cancel(rational_transfer(A, w, e) - (3 + 4 * Z) / (1 - 2 * Z**2)) == 0,
            "The metric example has the wrong transfer")

    A2, w2, e2 = sp.Matrix([[0, 1], [0, 0]]), sp.Matrix([1, -1]), sp.Matrix([1, 1])
    gram = dict(A=A2, w=w2, e=e2, d=1, c=1, s=1, K=[[3, 1], [1, 1]], delta="1/2")
    evidence.extend([check_gram(**gram), check_finite_transfer([0, 1], 1, 1, 1)])
    C2, wc2, ec2 = finite_realization([0, 1])
    require(sp.cancel(rational_transfer(A2, w2, e2) - Z) == 0, "The Gram example has the wrong transfer")
    require(sp.cancel(rational_transfer(C2, wc2, ec2) - Z) == 0, "The finite realization has the wrong transfer")
    check_gram(C2, wc2, ec2, 1, 1, 1, sp.diag(1, 2), "1/2")
    check_gram([[0, 0], [0, 0]], [1, 0], [1, 0], 1, 1, 1, [[1, 0], [0, 0]], 1)
    check_aligned_metric([[0]], ["-1/2"], [1], 1, 1, 1, [[1]], 0, 1)
    require(check_finite_transfer([0, 1, 0], 1, 1, 1)["removed_zero_multiplicity"] == 1,
            "The finite test must remove a zero root before counting")

    count = max(6, row_limit)
    first = generate_rows(A, w, e, 1, 1, 1, count)
    second = generate_rows(A2, w2, e2, 1, 1, 1, count)
    require(first == generate_rows(C, wc, ec, 1, 1, 1, count), "Metric and Hankel realizations disagree")
    require(second == generate_rows(C2, wc2, ec2, 1, 1, 1, count), "Gram and finite realizations disagree")
    # Closed walks from an endpoint of a path have Catalan moments until
    # they can reach the far boundary and return. The finite matrix theorem
    # proves each chosen prefix using its own exact metric certificate.
    size = max(1, (count + 1) // 2)
    path = sp.zeros(size)
    for i in range(size - 1):
        path[i, i + 1] = path[i + 1, i] = 1
    endpoint = sp.eye(size)[:, 0]
    check_aligned_metric(path, endpoint, endpoint, 1, 1, 2, sp.eye(size), 4, "3/2")
    catalan = generate_catalan_rows(count)
    require(catalan == generate_rows(path, endpoint, endpoint, 1, 1, 2, count),
            "Catalan delays and the certified path realization disagree")
    require([p.as_expr() for p in first[:4]] == [1, 1 + X, 1 + 7 * X + X**2,
                                                1 + 39 * X + 20 * X**2 + X**3],
            "The displayed example rows disagree")
    check_majorant_identity()
    require(is_positive_semidefinite([[1, 1], [1, 1]]), "Singular PSD matrix rejected")
    require(not is_positive_semidefinite([[0, 1], [1, 0]]), "A zero pivot with a nonzero row was accepted")
    require(not is_positive_semidefinite([[1, 1], [1, 1]], strict=True), "Singular matrix accepted as PD")
    expect_rejection("negative metric", lambda: check_aligned_metric(**{**metric, "Q": -Q}))
    expect_rejection("wrong norm bound", lambda: check_aligned_metric(**{**metric, "L": 1}))
    expect_rejection("indefinite K", lambda: check_gram(**{**gram, "K": [[1, 2], [2, 1]]}))
    expect_rejection("finite transfer above tangency", lambda: check_finite_transfer([0, "1001/1000"], 1, 1, 1))
    expect_rejection("zero delta only", lambda: check_finite_transfer([-1, 0], 1, 1, 1))
    expect_rejection("floating scalar", lambda: check_aligned_metric(**{**metric, "s": 1.0}))
    expect_rejection("floating matrix", lambda: check_gram(**{**gram, "K": [[3.0, 1], [1, 1]]}))
    expect_rejection("matrix expression string", lambda: rational_matrix([["sqrt(4)"]]))
    if row_limit:
        check_rows(first[:row_limit + 1])
        check_rows(second[:row_limit + 1])
        check_rows(catalan[:row_limit + 1])
    return {"accepted": True, "certificates": evidence,
            "identical_rows_checked_through": count, "finite_root_checks_through": row_limit,
            "catalan_path_realization_checked_through": count,
            "majorant_identity": "exact", "invalid_witnesses": "rejected"}


def check_json_certificate(document, row_limit):
    require(isinstance(document, dict), "A certificate must be a JSON object")
    parameters = dict(document)
    kind = parameters.pop("kind", None)
    checks = {"aligned_metric": check_aligned_metric, "gram": check_gram,
              "hankel": check_hankel, "finite_transfer": check_finite_transfer}
    require(kind in checks, "Unknown certificate kind")
    evidence = checks[kind](**parameters)
    if row_limit:
        d, c, s = (parameters[name] for name in ("d", "c", "s"))
        if kind == "hankel":
            A, w, e, _, _, _ = hankel_realization(parameters["N"], parameters["D"], parameters.get("m"))
        elif kind == "finite_transfer":
            A, w, e = finite_realization(parameters["mu"])
        else:
            A, w, e = (parameters[name] for name in ("A", "w", "e"))
        check_rows(generate_rows(A, w, e, d, c, s, row_limit))
    return {"accepted": True, "certificate": evidence, "finite_root_checks_through": row_limit}


def json_exact(value):
    if isinstance(value, sp.MatrixBase):
        return [[str(entry) for entry in row] for row in value.tolist()]
    if isinstance(value, sp.Rational):
        return str(value)
    raise TypeError(f"Unexpected output type: {type(value).__name__}")


def reject_json_float(value):
    raise ValueError(f"Floating-point JSON values are forbidden: {value}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--rows", type=int, default=0, metavar="N",
                        help="independently check roots and interlacing through row N (default: none)")
    parser.add_argument("--certificate", type=Path, help="check one JSON witness instead of the built-in checks")
    arguments = parser.parse_args()
    try:
        require(arguments.rows >= 0, "--rows must be nonnegative")
        if arguments.certificate:
            with arguments.certificate.open(encoding="utf-8") as source:
                document = json.load(source, parse_float=reject_json_float, parse_constant=reject_json_float)
            result = check_json_certificate(document, arguments.rows)
        else:
            result = builtin_checks(arguments.rows)
        print(json.dumps(result, indent=2, default=json_exact))
        return 0
    except (ValueError, TypeError, OSError) as error:
        print(json.dumps({"accepted": False, "reason": str(error)}))
        return 1


if __name__ == "__main__":
    sys.exit(main())
