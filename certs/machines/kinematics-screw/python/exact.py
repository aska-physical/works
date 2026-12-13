"""Small rational vector and matrix operations. Matrices are tuples of rows."""
from fractions import Fraction as Q


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def dot(u, v):
    return sum((a * b for a, b in zip(u, v, strict=True)), Q(0))


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return (b*z - c*y, c*x - a*z, a*y - b*x)


def add(u, v):
    return tuple(a + b for a, b in zip(u, v, strict=True))


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v, strict=True))


def scale(s, v):
    return tuple(s * a for a in v)


def cs(t):
    t = Q(t)
    return ((1 - t*t) / (1 + t*t), 2*t / (1 + t*t))


def transpose(a):
    return tuple(zip(*a, strict=True))


def columns(cols):
    return transpose(tuple(cols))


def flat(a):
    return tuple(x for row in a for x in row)


def mv(a, v):
    return tuple(dot(row, v) for row in a)


def mm(a, b):
    bt = transpose(b)
    return tuple(mv(bt, row) for row in a)


def eye(n):
    return tuple(tuple(Q(int(i == j)) for j in range(n)) for i in range(n))


def det(a):
    """Bareiss elimination with row pivoting over Q."""
    n = len(a)
    check(n > 0 and all(len(row) == n for row in a), "determinant shape")
    a = [list(map(Q, row)) for row in a]
    sign, last = 1, Q(1)
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if a[i][k]), None)
        if pivot is None:
            return Q(0)
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[k][k]*a[i][j] - a[i][k]*a[k][j]) / last
        last = a[k][k]
    return sign * a[-1][-1]


def _rref(a, width):
    rows = [tuple(map(Q, row)) for row in a]
    pivots = []
    for j in range(width):
        k = len(pivots)
        pivot = next((i for i in range(k, len(rows)) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[k], rows[pivot] = rows[pivot], rows[k]
        rows[k] = scale(1 / rows[k][j], rows[k])
        for i, row in enumerate(rows):
            if i != k and row[j]:
                rows[i] = sub(row, scale(row[j], rows[k]))
        pivots.append(j)
    return rows, pivots


def rank(a):
    return len(_rref(a, len(a[0]))[1]) if a else 0


def inv(a):
    n = len(a)
    check(n > 0 and all(len(row) == n for row in a), "inverse shape")
    aug = tuple(tuple(row) + unit for row, unit in zip(a, eye(n), strict=True))
    rows, pivots = _rref(aug, n)
    check(len(pivots) == n, "singular inverse")
    return tuple(row[n:] for row in rows)


def nullspace(a):
    n = len(a[0])
    rows, pivots = _rref(a, n)
    basis = []
    for j in range(n):
        if j not in pivots:
            col = list(eye(n)[j])
            for i, p in enumerate(pivots):
                col[p] = -rows[i][j]
            basis.append(tuple(col))
    return tuple(basis)
