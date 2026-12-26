#!/usr/bin/env python3
"""Verify the finite coefficient comparisons in negative-euler-effective-edge.md."""


def check(m):
    # T(n-k,k) depends only on the two preceding rows up to index k.
    # Keep zero entries beyond each row's degree.
    older = [0] * 129
    last = [1] + [0] * 128
    checked = 0
    for n in range(1, 2049):
        row = [1] + [0] * 128
        for k in range(1, min(n, 128) + 1):
            i = n - k
            row[k] = ((1 + m*k) * last[k] + (1 + m*i) * last[k-1]
                      - m*i*k * older[k-1])
        older, last = last, row

        if n < 32 or n % 16:
            continue
        j = n // 16 - 1
        h = 1 + m*j
        left = row[j]**2 * (h*h - m*m)**(n-1)
        right = row[j-1] * row[j+1] * h**(2*n-2)
        if left < right:
            raise ArithmeticError(f"failed at m={m}, n={n}, j={j}")
        checked += 1
    if checked != 127:
        raise ArithmeticError(f"checked {checked} columns for m={m}")
    print(f"m={m} passed all {checked} integer comparisons")


if __name__ == "__main__":
    for parameter in (2, 3, 4, 5):
        check(parameter)
