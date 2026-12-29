"""Exact serial arms. Each joint is a (cosine, sine) pair, modulo a full turn."""

from fractions import Fraction as Q

if __package__ in (None, ""):
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.exact import (
    IrrationalRoot, add, check, cross, det, dot, eye, inverse, mm, mv, root, scale,
    subtract, transpose,
)

ZERO = (1, 0)
RIGHT = (0, 1)
L1, L2, TOOL = 3, 2, Q(1, 2)
X, Y, Z = eye(3)
ORIGIN = (0, 0, 0)
IDENTITY = eye(3), ORIGIN


def cayley(t):
    check(type(t) in (int, Q), "rational parameter required")
    t = Q(t)
    return (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)


def turn(a, b):
    c, s = a
    u, v = b
    return c*u - s*v, s*u + c*v


def neg(a):
    return a[0], -a[1]


def rz(a):
    c, s = a
    return ((c, -s, 0), (s, c, 0), Z)


def ry(a):
    c, s = a
    return ((c, 0, s), Y, (-s, 0, c))


def rotation(r):
    check(len(r) == 3 and all(len(row) == 3 for row in r), "rotation dimensions")
    check(mm(transpose(r), r) == eye(3) and det(r) == 1, "improper rotation")
    return r


def compose(left, right):
    r, p = left
    s, t = right
    return mm(r, s), add(p, mv(r, t))


def valid(q):
    check(len(q) in (2, 3, 6, 7), "unsupported chain")
    for pair in q:
        check(len(pair) == 2 and all(type(x) in (int, Q) for x in pair)
              and dot(pair, pair) == 1, "invalid joint")


def dh_table(n):
    """Standard DH rows (a, d, alpha) with no angle offsets."""
    check(n in (2, 3, 6, 7), "unsupported chain")
    if n == 2:
        return ((L1, 0, ZERO), (L2, 0, ZERO))
    arm = ((0, 1, RIGHT), (L1, 0, ZERO), (L2, 0, neg(RIGHT)))
    if n == 3:
        return arm
    wrist = ((0, 0, neg(RIGHT)), (0, 0, RIGHT),
             (0, TOOL, RIGHT if n == 7 else ZERO))
    return arm + wrist + (((1, 0, neg(RIGHT)),) if n == 7 else ())


def dh_link(pair, a, d, alpha):
    c, s = pair
    u, v = alpha
    return ((c, -s*u, s*v), (s, c*u, -c*v), (0, v, u)), (a*c, a*s, d)


def forward(q):
    """Return the DH pose and the base-frame geometric Jacobian at the tool."""
    valid(q)
    pose, axes = IDENTITY, []
    for pair, row in zip(q, dh_table(len(q)), strict=True):
        r, p = pose
        axes.append((mv(r, Z), p))
        pose = compose(pose, dh_link(pair, *row))
        rotation(pose[0])
    tip = pose[1]
    columns = [cross(axis, add(tip, scale(-1, p))) + axis for axis, p in axes]
    return pose, transpose(columns)


def poe(q):
    """Space screws at home, independently specified without any DH frames."""
    valid(q)
    if len(q) == 2:
        axes = ((Z, ORIGIN), (Z, (3, 0, 0)))
        home = (5, 0, 0)
    else:
        center = (5, 0, 1)
        axes = ((Z, ORIGIN), (scale(-1, Y), Z), (scale(-1, Y), (3, 0, 1)),
                (Z, center), (Y, center), (Z, center),
                (scale(-1, Y), (5, 0, Q(3, 2))))
        home = {3: center, 6: (5, 0, Q(3, 2)), 7: (6, 0, Q(3, 2))}[len(q)]
    pose = IDENTITY
    for (axis, point), (c, s) in zip(axes[:len(q)], q, strict=True):
        # Rodrigues applied to the coordinate basis. Translation is (I-R)point.
        columns = [add(add(scale(c, e), scale(s, cross(axis, e))),
                       scale((1-c)*dot(axis, e), axis)) for e in eye(3)]
        r = transpose(columns)
        pose = compose(pose, (r, add(point, scale(-1, mv(r, point)))))
    return compose(pose, (eye(3), home))


def derivatives(q):
    """Differentiate the DH product, replacing one homogeneous factor at a time."""
    valid(q)
    links = [dh_link(pair, *row) for pair, row in zip(q, dh_table(len(q)), strict=True)]
    prefix = IDENTITY
    for i, (r, p) in enumerate(links):
        suffix = IDENTITY
        for link in links[i+1:]:
            suffix = compose(suffix, link)
        dr = (scale(-1, r[1]), r[0], ORIGIN)
        dp = (-p[1], p[0], 0)
        # The derivative's homogeneous bottom row is zero, so omit prefix translation.
        yield compose((prefix[0], ORIGIN), compose((dr, dp), suffix))
        prefix = compose(prefix, (r, p))


def euler_map(a, b):
    """ZYZ coordinate rates to spatial angular velocity."""
    c, s = a
    u, v = b
    return ((0, -s, c*v), (0, c, s*v), (1, 0, u))


def analytical(q, r, jacobian):
    """Check every Cartesian derivative. Return task coordinate derivatives."""
    cols = []
    geometric = transpose(jacobian)
    check(len(geometric) == len(q), "Jacobian dimensions")
    if len(q) == 6:
        a, b, _ = zyz(r, 1)
    for i, (dr, dp) in enumerate(derivatives(q)):
        w = mm(dr, transpose(r))
        x, y, z = w[2][1], w[0][2], w[1][0]
        check(w == ((0, -z, y), (z, 0, -x), (-y, x, 0)), "non-skew velocity")
        check(dp + (x, y, z) == geometric[i], "DH differential mismatch")
        if len(q) == 6:
            # Differentiate atan2(R12,R02), acos(R22), atan2(R21,-R20).
            da = (r[0][2]*dr[1][2] - r[1][2]*dr[0][2]) / (b[1]**2)
            db = -dr[2][2] / b[1]
            dc = (r[2][1]*dr[2][0] - r[2][0]*dr[2][1]) / (b[1]**2)
            check(mv(euler_map(a, b), (da, db, dc)) == (x, y, z), "Euler differential")
            cols.append(dp + (da, db, dc))
        elif len(q) == 7:
            cols.append(dp + sum(dr, ()))
        else:
            cols.append(dp[:len(q)])
    return transpose(cols)


def zyz(r, sign):
    """Recover either regular ZYZ branch. At a pole no isolated pair exists."""
    check(type(sign) is int and sign in (1, -1), "wrist sign")
    s = sign * root(1 - r[2][2]**2)
    check(s != 0, "Euler pole")
    return ((r[0][2] / s, r[1][2] / s), (r[2][2], s),
            (-r[2][0] / s, r[2][1] / s))


def planar(x, y):
    """Law of cosines, followed by complex division for the first joint."""
    norm = x*x + y*y
    if not (L1 - L2)**2 <= norm <= (L1 + L2)**2:
        return
    c = Q(norm - L1*L1 - L2*L2, 2*L1*L2)
    h = root(1 - c*c)
    for s in (h, -h) if h else (h,):
        u, v = L1 + L2*c, L2*s
        yield ((x*u + y*v) / norm, (y*u - x*v) / norm), (c, s)


def solve(n, p, r=None, *, rational_wrists_only=False):
    """Enumerate regular rational solutions. Supplying r always enforces full pose.

    For 2R and 3R omit r to solve position only. A nonsquare or a coordinate
    singularity raises ValueError. With rational_wrists_only, omit nonsquare
    wrist branches after solving the arm. An empty subset then says nothing
    about reachability over the reals.
    """
    check(type(n) is int and n in (2, 3, 6) and len(p) == 3, "inverse problem dimensions")
    check(all(type(x) in (int, Q) for x in p), "rational position required")
    if r is not None:
        r = tuple(tuple(row) for row in r)
        check(all(type(x) in (int, Q) for row in r for x in row), "rational rotation required")
        rotation(r)
    if n == 2:
        candidates = planar(*p[:2]) if p[2] == 0 else ()
        return tuple(q for q in candidates if r is None or rz(turn(*q)) == r)
    if n == 6:
        check(r is not None, "wrist orientation required")
        p = add(p, scale(-TOOL, mv(r, Z)))
    x, y, z = p
    height = z - 1
    distance2 = x*x + y*y + height*height
    if not (L1-L2)**2 <= distance2 <= (L1+L2)**2:
        return ()
    radius = root(x*x + y*y)
    check(radius != 0, "shoulder axis")
    solutions = []
    for length in (radius, -radius):
        yaw = (x / length, y / length)
        for pitch, elbow in planar(length, height):
            arm = yaw, pitch, elbow
            base = mm(rz(yaw), ry(neg(turn(pitch, elbow))))
            if n == 3:
                if r is None or base == r:
                    solutions.append(arm)
            else:
                wrist = mm(transpose(base), r)
                try:
                    pair = [arm + zyz(wrist, flip) for flip in (1, -1)]
                except IrrationalRoot:
                    if not rational_wrists_only:
                        raise
                    continue
                solutions.extend(pair)
    return tuple(solutions)


def projector(j):
    jt = transpose(j)
    return subtract(eye(len(jt)), mm(mm(jt, inverse(mm(j, jt))), j))
