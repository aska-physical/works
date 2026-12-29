"""Exact planar four-bars and the alternating-twist Bennett family."""

from exact import Q, check, columns, cross, cs, det, dot, eye, mm, mv, rank


def _planar(x):
    check(len(x) == 14, "planar fields")
    kind, claimed_rank, *rest = x
    lengths = rest[:4]
    p = tuple(zip(rest[4::2], rest[5::2]))
    check(p[0] == (0, 0) and p[3] == (lengths[3], 0), "fixed bar")
    edges = tuple((u - x0, v - y0) for (x0, y0), (u, v) in zip(p, p[1:] + p[:1]))
    for length, edge in zip(lengths, edges):
        check(length > 0 and dot(edge, edge) == length * length, "planar length")
    s, m, n, longest = sorted(lengths)
    check(longest < s + m + n, "nondegenerate four-bar")
    margin = m + n - s - longest
    if margin > 0:
        expected = (1, 3, 1, 2)[lengths.index(s)]
    else:
        expected = 4 if margin == 0 else 5
    check(kind == expected, "Grashof class")
    # Differentiate the planar loop vector with respect to the three free angles.
    jacobian = columns((-dy, dx) for dx, dy in edges[:3])
    actual_rank = rank(jacobian)
    collinear = all(y == 0 for _, y in p)
    check(claimed_rank == actual_rank == (1 if collinear else 2), "planar rank")


def _dh(t, length, skew):
    c, s = cs(t)
    C, S = skew
    return ((c, -s * C, s * S, length * c),
            (s, c * C, -c * S, length * s),
            (0, S, C, 0),
            (0, 0, 0, 1))


def _loop(u, v, t1, t2, a, b):
    # Reverse one axis orientation to express acute line skews in directed DH.
    first = _dh(u, a, tuple(-k for k in cs(t1)))
    second = _dh(v, b, cs(t2))
    pose = eye(4)
    screws = []
    for transform in (first, second, first, second):
        omega = tuple(row[2] for row in pose[:3])
        origin = tuple(row[3] for row in pose[:3])
        screws.append(omega + cross(origin, omega))
        pose = mm(pose, transform)
    return pose, columns(screws)


def _bennett(x, broken):
    check(len(x) == 14, "Bennett fields")
    u, v, t1, t2, a, b, nominal, claimed_rank, minor, du, dv, *offset = x
    check((t1, t2, a) == (Q(1, 3), Q(1, 2), 3), "Bennett geometry")
    check(b == (Q(4001, 1000) if broken else 4), "Bennett opposite links")
    check(nominal == 6 * (4 - 1) - 5 * 4 == -2, "Gruebler count")
    k = (t1 + t2) / (t1 - t2)
    check(u * v == k, "Bennett half-angle relation")
    balanced = b * cs(t1)[1] == a * cs(t2)[1]
    check(balanced == (not broken), "Bennett skew ratio")
    pose, jacobian = _loop(u, v, t1, t2, a, b)
    check(tuple(row[3] for row in pose[:3]) == tuple(offset), "Bennett residual")
    check(tuple(row[:3] for row in pose[:3]) == eye(3), "Bennett rotation")
    check((pose == eye(4)) == (not broken), "Bennett closure")
    angular = tuple(row[:3] for row in jacobian[:3])
    check(minor == det(angular) == -cs(t1)[1] * cs(t2)[1] * cs(v)[1] != 0,
          "Bennett angular minor")
    check(claimed_rank == rank(jacobian) == (4 if broken else 3), "Bennett rank")
    check(du == Q(2) / (1 + u * u) and dv == -2 * k / (u * u + k * k), "Bennett rates")
    velocity = mv(jacobian, (du, dv, du, dv))
    check(any(velocity) == broken, "Bennett tangent")


def verify(tag, x):
    if tag == "planar":
        _planar(x)
    else:
        check(tag in ("bennett", "broken"), "linkage tag")
        _bennett(x, tag == "broken")


def records():
    # Classes, ranks, lengths a..d and the two moving pin positions.
    for kind, r, a, b, c, d, x1, y1, x2, y2 in (
        (1, 2, 5, 17, 13, 23, 3, 4, 18, 12),
        (1, 2, 13, 17, 5, 23, 5, 12, 20, 4),
        (2, 2, 17, 13, 23, 5, Q(-77, 5), Q(36, 5), Q(-44, 5), Q(92, 5)),
        (3, 2, 15, 5, 17, 21, 9, 12, 13, 15),
        (4, 2, 5, 17, 15, 27, 3, 4, 18, 12),
        (4, 1, 5, 17, 15, 27, -5, 0, 12, 0),
        (5, 2, 5, 13, 10, 22, 4, 3, 16, 8),
    ):
        yield "planar", (kind, r, a, b, c, d, 0, 0, x1, y1, x2, y2, d, 0)

    samples = (Q(1, 3), Q(1, 2), 1, Q(3, 2), 2, 3, 4, 5)
    for u in samples:
        for sign in (1, -1):
            yield "bennett", _witness(Q(sign * u), False)
    yield "broken", _witness(Q(1), True)


def _witness(u, broken):
    v = Q(-5) / u
    params = (u, v, Q(1, 3), Q(1, 2), 3, Q(4001, 1000) if broken else 4)
    pose, jacobian = _loop(*params)
    minor = det(tuple(row[:3] for row in jacobian[:3]))
    return (*params, -2, rank(jacobian), minor, Q(2) / (1 + u * u),
            Q(10) / (u * u + 25), *(row[3] for row in pose[:3]))
