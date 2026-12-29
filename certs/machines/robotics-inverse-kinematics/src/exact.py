"""Small dense matrices over Q. Vectors are tuples and matrices are tuples of rows."""

from fractions import Fraction as Q
from math import isqrt


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


class IrrationalRoot(ValueError):
    """A real square root exists but does not belong to Q."""


def root(value):
    """The nonnegative rational square root, if it exists."""
    check(value >= 0, "negative radicand")
    out = Q(isqrt(value.numerator), isqrt(value.denominator))
    if out * out != value:
        raise IrrationalRoot("irrational square root")
    return out


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def cross(a, b):
    x, y, z = a
    u, v, w = b
    return y*w - z*v, z*u - x*w, x*v - y*u


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def scale(k, v):
    return tuple(k * x for x in v)


def eye(n):
    return tuple(tuple(int(i == j) for i in range(n)) for j in range(n))


def transpose(a):
    return tuple(zip(*a, strict=True))


def mv(a, x):
    return tuple(dot(row, x) for row in a)


def mm(a, b):
    cols = transpose(b)
    return tuple(mv(cols, row) for row in a)


def subtract(a, b):
    return tuple(add(x, scale(-1, y)) for x, y in zip(a, b, strict=True))


def reduce_rows(a, width):
    """Gauss-Jordan elimination on the first width columns, tracking signed pivots."""
    rows = [tuple(row) for row in a]
    rank, volume = 0, Q(1)
    for j in range(width):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        if pivot != rank:
            rows[pivot], rows[rank] = rows[rank], rows[pivot]
            volume = -volume
        divisor = rows[rank][j]
        volume *= divisor
        rows[rank] = scale(Q(1) / divisor, rows[rank])
        for i, row in enumerate(rows):
            if i != rank and row[j]:
                rows[i] = add(row, scale(-row[j], rows[rank]))
        rank += 1
    return rank, volume, tuple(rows)


def rank(a):
    return reduce_rows(a, len(a[0]))[0]


def det(a):
    check(all(len(row) == len(a) for row in a), "determinant needs square matrix")
    pivots, volume, _ = reduce_rows(a, len(a))
    return volume if pivots == len(a) else Q(0)


def inverse(a):
    n = len(a)
    check(all(len(row) == n for row in a), "inverse needs square matrix")
    block = tuple(x + y for x, y in zip(a, eye(n), strict=True))
    pivots, _, out = reduce_rows(block, n)
    check(pivots == n, "singular matrix")
    return tuple(row[n:] for row in out)
