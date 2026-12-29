"""Exact 6R space Jacobians and 6-6 leg wrenches in power-pairing order."""

from exact import (Q, add, check, columns, cross, cs, det, dot, eye, flat,
                   inv, mm, mv, nullspace, rank, scale, sub, transpose)

X, Y, Z = eye(3)
ZERO = (Q(0),) * 3
TARGET = (1, 2, -1, -2, 3, 4)


def _rotation(axis, t):
    c, s = cs(t)
    if axis == Z:
        return ((c, -s, 0), (s, c, 0), (0, 0, 1))
    return ((c, 0, s), (0, 1, 0), (-s, 0, c))


def arm(t):
    """Accumulate the frames, translating after joints 1, 2 and 3."""
    frame, p, screws = eye(3), ZERO, []
    for axis, offset, angle in zip((Z, Y, Y, Z, Y, Z),
                                   (scale(2, Z), scale(3, X), scale(4, X),
                                    ZERO, ZERO, ZERO), t, strict=True):
        omega = mv(frame, axis)
        screws.append(omega + cross(p, omega))
        frame = mm(frame, _rotation(axis, angle))
        p = add(p, mv(frame, offset))
    pose = tuple(row + (coord,) for row, coord in zip(frame, p, strict=True))
    return pose, columns(screws)


def _arm_type(t):
    c2, s2 = cs(t[1])
    c3, s3 = cs(t[2])
    _, s5 = cs(t[4])
    radius = 3*c2 + 4*(c2*c3 - s2*s3)
    factors = (s5, s3, radius)
    check(factors.count(0) <= 1, "combined arm singularity")
    return (factors.index(0) + 1 if 0 in factors else 0), 12*radius*s3*s5


def platform(t):
    """Map leg multipliers to the covector (moment, force) at the origin."""
    yaw = _rotation(Z, t)
    legs, top = [], set()
    for i, (x, y) in enumerate(((5, 0), (3, 4), (-3, 4), (-5, 0),
                               (-3, -4), (3, -4))):
        base = x, y, 0
        local = mv(_rotation(Z, Q((-1)**i, 5)), base)
        tip = add(scale(Q(13, 5), mv(yaw, local)), scale(6, Z))
        top.add(tip)
        f = sub(tip, base)
        legs.append(cross(base, f) + f)
    check(len(top) == 6, "coincident platform attachments")
    return columns(legs)


def _witnesses(matrix, kind, free=None):
    if not kind:
        return mv(inv(matrix), TARGET) + TARGET
    right, = nullspace(matrix)
    if free is None:
        free, = nullspace(transpose(matrix))
    return right + free


def records():
    a, b = Q(1, 2), Q(1, 3)
    poses = (
        (0, (0, 0, 1, 0, 1, 0)),
        (0, (a, -b, a, b, -a, 1)),
        (0, (-b, 1, -a, 1, -b, -a)),
        (1, (a, 0, -b, 1, 0, a)),
        (1, (-1, -b, 1, a, 0, -b)),
        (2, (-a, -b, 0, a, -1, 1)),
        (2, (b, a, 0, -b, a, -1)),
        (3, (a, -b, -1, a, -b, 1)),
        (3, (-b, -3, 1, -b, a, 0)),
    )
    for kind, t in poses:
        pose, jac = arm(t)
        yield "arm", ((kind,) + t + flat(pose) + flat(jac) + (det(jac),)
                      + _witnesses(jac, kind))
    for t in (0, a, 1, -1):
        kind = int(abs(t) == 1)
        g = platform(t)
        free = (0, 0, 1, 0, 0, -10*t)
        yield "platform", ((kind, t) + flat(g) + (det(g),)
                           + _witnesses(g, kind, free))


def verify(tag, x):
    if tag == "arm":
        check(len(x) == 68, "arm arity")
        t = x[1:7]
        pose, matrix = arm(t)
        check(flat(pose) == x[7:19], "tool pose")
        kind, expected = _arm_type(t)
    else:
        check(tag == "platform" and len(x) == 51, "platform arity")
        matrix = platform(x[1])
        c, s = cs(x[1])
        kind, expected = int(c == 0), -176947200*c
        if kind:
            check(x[-6:] == (0, 0, 1, 0, 0, -10*s), "platform free twist")
    check(kind == x[0], "singularity classification")
    check(flat(matrix) == x[-49:-13], "geometric Jacobian")
    for line in transpose(matrix):
        check(dot(line[:3], line[3:]) == 0, "line moment")
    determinant = det(matrix)
    check(determinant == x[-13] == expected, "determinant witness")
    check((determinant == 0) == bool(kind), "singular determinant")
    check(rank(matrix) == (5 if kind else 6), "Jacobian rank")
    right, left = x[-12:-6], x[-6:]
    if kind:
        check(any(right) and not any(mv(matrix, right)), "right null vector")
        check(any(left) and not any(mv(transpose(matrix), left)), "left null vector")
    else:
        inverse = inv(matrix)
        check(mm(inverse, matrix) == mm(matrix, inverse) == eye(6), "Jacobian inverse")
        check(left == TARGET and mv(matrix, right) == left and mv(inverse, left) == right,
              "regular solve")
