# SPDX-License-Identifier: Apache-2.0
"""Small dense linear algebra that runs unchanged on floats and Fractions.

Synthetic research prototype, not operational software.
"""
from __future__ import annotations

from operator import mul


def transpose(a):
    return [list(c) for c in zip(*a)]


def matmul(a, b):
    cols = list(zip(*b))
    return [[sum(map(mul, row, col)) for col in cols] for row in a]


def matvec(a, v):
    return [sum(map(mul, row, v)) for row in a]


def add(a, b, sign=1):
    if sign == 1:
        return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]
    return [[x - y for x, y in zip(r, s)] for r, s in zip(a, b)]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def ldl(a):
    """Factor symmetric positive definite a = L D L^T. Rejects anything else."""
    n = len(a)
    if any(len(row) != n for row in a):
        raise ValueError("matrix must be square")
    low, d = [[0] * n for _ in range(n)], [0] * n
    for j in range(n):
        lj = low[j]
        t = [lj[k] * d[k] for k in range(j)]
        pivot = a[j][j] - sum(map(mul, lj, t))
        if not pivot > 0:
            raise ValueError("matrix is not positive definite")
        d[j] = pivot
        lj[j] = 1
        for i in range(j + 1, n):
            low[i][j] = (a[i][j] - sum(map(mul, low[i], t))) / pivot
    return low, d


def solve_ldl(factor, b):
    """Solve a X = b for a matrix right-hand side given ldl(a)."""
    low, d = factor
    n = len(d)
    out = []
    for col in zip(*b):
        y = list(col)
        for i in range(n):
            y[i] = y[i] - sum(x * z for x, z in zip(low[i][:i], y))
        y = [v / p for v, p in zip(y, d)]
        for i in range(n - 1, -1, -1):
            y[i] = y[i] - sum(low[k][i] * y[k] for k in range(i + 1, n))
        out.append(y)
    return transpose(out)


def inverse_spd(a):
    """Inverse and determinant of a symmetric positive definite matrix."""
    n = len(a)
    if n == 1:
        if not a[0][0] > 0:
            raise ValueError("matrix is not positive definite")
        return [[1 / a[0][0]]], a[0][0]
    if n == 2:
        (p, q), (r, s) = a
        det = p * s - q * r
        if not (p > 0 and det > 0):
            raise ValueError("matrix is not positive definite")
        return [[s / det, -q / det], [-r / det, p / det]], det
    f = ldl(a)
    det = 1
    for p in f[1]:
        det = det * p
    inv = solve_ldl(f, identity(n))
    return [[(inv[i][j] + inv[j][i]) / 2 for j in range(n)] for i in range(n)], det


def cholesky(a):
    """Lower Cholesky factor in floating point."""
    low, d = ldl(a)
    return [[low[i][j] * d[j] ** 0.5 for j in range(len(d))] for i in range(len(d))]
