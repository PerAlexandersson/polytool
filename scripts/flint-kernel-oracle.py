#!/usr/bin/env python3
"""Independent oracle for `polytool bench kernels` cases, computed with python-flint.

Usage (python-flint in a virtual environment outside the synced tree):

    polytool bench kernels [--quick] [--only K] --emit-cases DIR
    VENV/bin/python scripts/flint-kernel-oracle.py DIR [--timing]
    polytool bench kernels [--quick] [--only K] --check-results DIR

The script reads every `<id>.json` case listed in `DIR/manifest.json`,
computes the result with FLINT (via python-flint) and overwrites
`<id>.result.json` in the documented neutral format, so that
`--check-results` compares polytool against FLINT.  With `--timing` it also
prints a tab-separated table `id, kernel, flint_seconds` (median of 3 runs).
The case format is documented in polytool's `doc/cli.md` (`bench kernels`).

python-flint is used only as a development oracle; it is not a dependency of
any crate.
"""

import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import flint

# Decimal conversion of large Python ints is capped by default (Python 3.11+).
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def integers(values):
    return [int(v) for v in values]


def rational(text):
    return Fraction(text)


def rational_text(value):
    value = Fraction(value)
    return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"


def poly_text(p):
    """An fmpz_poly / fmpq_poly as ascending decimal strings, no trailing zeros."""
    coefficients = [Fraction(int(c.p), int(c.q)) if hasattr(c, "q") else Fraction(int(c)) for c in p.coeffs()]
    while coefficients and coefficients[-1] == 0:
        coefficients.pop()
    return [rational_text(c) for c in coefficients]


def fmpq_poly_of(coefficients):
    return flint.fmpq_poly([flint.fmpq(int(Fraction(c).numerator), int(Fraction(c).denominator)) for c in coefficients])


def leading_minors_poly(matrix):
    """Fraction-free Bareiss over Z[t] with exact division (no pivoting)."""
    n = len(matrix)
    a = [[flint.fmpz_poly(integers(entry)) for entry in row] for row in matrix]
    denominator = flint.fmpz_poly([1])
    minors = []
    for k in range(n):
        pivot = a[k][k]
        if pivot.is_zero():
            if k == n - 1:
                minors.append(pivot)
                break
            return None
        minors.append(pivot)
        if k == n - 1:
            break
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                quotient, remainder = divmod(numerator, denominator)
                assert remainder.is_zero(), "inexact Bareiss division"
                a[i][j] = quotient
        denominator = pivot
    return [poly_text(m) for m in minors]


def rational_kernel(columns, rows):
    if not rows:
        basis = []
        for j in range(columns):
            v = ["0"] * columns
            v[j] = "1"
            basis.append(v)
        return {"rank": 0, "free_columns": list(range(columns)), "basis": basis}
    m = flint.fmpq_mat(len(rows), columns, [flint.fmpq(int(rational(x).numerator), int(rational(x).denominator)) for row in rows for x in row])
    reduced, rank = m.rref()
    pivots = []
    for i in range(rank):
        for j in range(columns):
            if reduced[i, j] != 0:
                pivots.append(j)
                break
    free = [j for j in range(columns) if j not in pivots]
    basis = []
    for f in free:
        v = [Fraction(0)] * columns
        v[f] = Fraction(1)
        for i, p in enumerate(pivots):
            entry = reduced[i, f]
            v[p] = -Fraction(int(entry.p), int(entry.q))
        basis.append([rational_text(x) for x in v])
    return {"rank": int(rank), "free_columns": free, "basis": basis}


def codec_encode(value, codec):
    """polytool's canonical encodings (`exact_encoding`); bytes as lowercase hex."""
    if codec == "decimal":
        return str(flint.fmpz(value))
    if codec == "hex":
        return hex(int(value))
    value = int(value)
    magnitude = abs(value)
    order = "little" if codec == "bytes_le" else "big"
    body = magnitude.to_bytes((magnitude.bit_length() + 7) // 8, order)
    return (bytes([1 if value < 0 else 0]) + body).hex()


def codec_decode(text, codec):
    if codec == "decimal":
        return flint.fmpz(text)
    if codec == "hex":
        return int(text, 16)
    raw = bytes.fromhex(text)
    magnitude = int.from_bytes(raw[1:], "little" if codec == "bytes_le" else "big")
    return -magnitude if raw[0] == 1 else magnitude


def compute(case):
    kernel = case["kernel"]
    inputs = case["inputs"]
    if kernel in ("poly_mul", "poly_square"):
        a = flint.fmpz_poly(integers(inputs["a"]))
        b = a if kernel == "poly_square" else flint.fmpz_poly(integers(inputs["b"]))
        return poly_text(a * b)
    if kernel == "poly_divrem_q":
        a = fmpq_poly_of(inputs["a"])
        b = fmpq_poly_of(inputs["b"])
        quotient, remainder = divmod(a, b)
        return {"quotient": poly_text(quotient), "remainder": poly_text(remainder)}
    if kernel == "poly_gcd_q":
        g = fmpq_poly_of(inputs["a"]).gcd(fmpq_poly_of(inputs["b"]))
        return poly_text(g)
    if kernel == "resultant":
        return str(int(flint.fmpz_poly(integers(inputs["a"])).resultant(flint.fmpz_poly(integers(inputs["b"])))))
    if kernel == "discriminant":
        f = flint.fmpz_poly(integers(inputs["f"]))
        return str(int(f.discriminant()))
    if kernel == "real_root_count":
        f = flint.fmpz_poly(integers(inputs["f"]))
        if f.degree() <= 0:
            return 0
        # arb_fmpz_poly_complex_roots isolates every root of a squarefree
        # integer polynomial with certified enclosures and reports the real
        # roots with an exactly zero imaginary part.
        count = 0
        for factor, _ in f.factor_squarefree()[1]:
            for root, _ in factor.complex_roots():
                if root.imag.is_exact() and root.imag == 0:
                    count += 1
        return count
    if kernel in ("determinant", "bareiss_determinant"):
        rows = [integers(row) for row in inputs["matrix"]]
        n = len(rows)
        if n == 0:
            return "1"
        return str(int(flint.fmpz_mat(n, n, [x for row in rows for x in row]).det()))
    if kernel == "leading_minors_poly":
        return leading_minors_poly(inputs["matrix"])
    if kernel == "rational_kernel":
        return rational_kernel(inputs["columns"], inputs["matrix"])
    if kernel == "integer_format":
        return codec_encode(flint.fmpz(inputs["x"]), case["parameters"]["codec"])
    if kernel == "integer_parse":
        return str(flint.fmpz(codec_decode(inputs["encoded"], case["parameters"]["codec"])))
    raise ValueError(f"unknown kernel {kernel}")


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    directory = Path(sys.argv[1])
    timing = "--timing" in sys.argv[2:]
    manifest = json.loads((directory / "manifest.json").read_text())
    ids = [entry["id"] if isinstance(entry, dict) else entry for entry in manifest.get("cases", manifest)]
    if timing:
        print("id\tkernel\tflint_seconds")
    for case_id in ids:
        case = json.loads((directory / f"{case_id}.json").read_text())
        times = []
        result = None
        for _ in range(3 if timing else 1):
            start = time.perf_counter()
            result = compute(case)
            times.append(time.perf_counter() - start)
        record = {
            "schema": "polytool.bench.kernels.result.v1",
            "id": case_id,
            "kernel": case["kernel"],
            "result": result,
        }
        (directory / f"{case_id}.result.json").write_text(json.dumps(record) + "\n")
        if timing:
            print(f"{case_id}\t{case['kernel']}\t{sorted(times)[len(times) // 2]:.6f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
