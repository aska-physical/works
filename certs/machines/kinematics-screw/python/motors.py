"""Hamilton products, screw extraction, and infinitesimal reciprocity."""
from exact import (Q, add, check, cross, cs, det, dot, eye, flat, inv, mm,
                   mv, nullspace, rank, scale, sub, transpose)

X, Y, Z = eye(3)
O = (Q(0),) * 3
ONE = (Q(1),) + (Q(0),) * 7
POINT = (1, -2, 3)


def ham(a, b):
    s, u, t, v = a[0], a[1:], b[0], b[1:]
    return (s*t - dot(u, v),) + add(add(scale(s, v), scale(t, u)), cross(u, v))


def compose(a, b):
    return (ham(a[:4], b[:4])
            + add(ham(a[:4], b[4:]), ham(a[4:], b[:4])))


def conj(a):
    return (a[0],) + scale(-1, a[1:4]) + (a[4],) + scale(-1, a[5:])


def unit(a):
    check(dot(a[:4], a[:4]) == 1, "unit norm")
    check(dot(a[:4], a[4:]) == 0, "Study orthogonality")


def skew(u):
    x, y, z = u
    return ((0, -z, y), (z, 0, -x), (-y, x, 0))


def combine(a, b, op):
    return tuple(op(u, v) for u, v in zip(a, b, strict=True))


def rotation(r):
    # Euler–Rodrigues as I + 2(s K + K^2), K = [imag(r)]_x.
    s, k = r[0], skew(r[1:])
    return tuple(add(e, scale(2, add(scale(s, v), w)))
                 for e, v, w in zip(eye(3), k, mm(k, k), strict=True))


def phi(a):
    unit(a)
    rot = rotation(a[:4])
    t = scale(2, ham(a[4:], conj(a)[:4]))
    check(t[0] == 0 and det(rot) == 1 and mm(transpose(rot), rot) == eye(3),
          "proper displacement")
    return tuple(row + (d,) for row, d in zip(rot, t[1:], strict=True)) + ((0, 0, 0, 1),)


def cayley(a):
    rot = rotation(a[:4])
    if not a[0]:
        check(det(combine(eye(3), rot, add)) == 0, "half turn")
        return
    k = skew(scale(Q(1)/a[0], a[1:4]))
    check(rot == mm(combine(eye(3), k, add), inv(combine(eye(3), k, sub))), "Cayley map")


def _group(x):
    check(len(x) == 48, "group fields")
    a, b, c, ab = (x[i:i+8] for i in range(0, 32, 8))
    for m in (a, b, c):
        unit(m)
    abc = compose(ab, c)
    check(compose(a, b) == ab, "dual product")
    check(compose(a, compose(b, c)) == abc, "associativity")
    for m in (a, b, c, ab, abc):
        image = phi(m)
        cayley(m)
        check(compose(m, conj(m)) == compose(conj(m), m) == ONE, "inverse")
        check(phi(scale(-1, m)) == image, "double cover")
    check(phi(ab) == mm(phi(a), phi(b)) and phi(abc) == mm(phi(ab), phi(c)),
          "SE(3) homomorphism")
    check(flat(phi(abc)) == x[32:], "homogeneous witness")


def _extract(a, u, foot, slide):
    pose = phi(a)
    r = tuple(row[:3] for row in pose[:3])
    t = tuple(row[3] for row in pose[:3])
    check(mv(r, u) == u and dot(t, u) == slide, "screw advance")
    d = combine(eye(3), r, sub)
    check(rank(d) == 2, "unique axis direction")
    # The extra projector fixes the otherwise free axial coordinate.
    normal = combine(d, tuple(scale(v, u) for v in u), add)
    check(mv(inv(normal), sub(t, scale(slide, u))) == foot, "Chasles foot")
    check(add(mv(r, foot), t) == add(foot, scale(slide, u)), "axis image")


def _screw(x):
    check(len(x) == 33, "screw fields")
    u, foot, s, slide, k = x[:3], x[3:6], *x[6:9]
    base, sample, end = x[9:17], x[17:25], x[25:]
    check(dot(u, u) == 1 and dot(u, foot) == 0, "screw frame")
    check(0 < s <= Q(1, 5) and k in (-2, -1, 0, 1, 2, 3, 4), "screw parameter")
    c, sn = cs(s)
    check(base[:4] == (c,) + scale(sn, u), "screw rotor")
    _extract(base, u, foot, slide)
    result = ONE
    for _ in range(abs(int(k))):
        result = compose(result, base if k > 0 else conj(base))
    check(sample == result, "screw power")
    check(end == compose(base, compose(base, base)) and end[0] > 0, "ScLERP endpoint")
    _extract(end, u, foot, 3*slide)
    if k:
        _extract(sample, u, foot, k*slide)
    else:
        check(sample == ONE, "zero power")


def power(twist, wrench):
    return dot(twist[:3], wrench[3:]) + dot(twist[3:], wrench[:3])


def _line(x):
    check(len(x) == 15, "line fields")
    t, w, h, line, work = x[:6], x[6:12], *x[12:]
    a = dot(t[:3], t[:3])
    b = dot(t[:3], t[3:])
    check(a and b / a == h, "screw pitch")
    check(line == int(b == 0), "Klein quadric")
    check(power(t, w) == work, "virtual power")


def joint_spaces():
    rotations = tuple(e + cross(POINT, e) for e in (X, Y, Z))
    translations = tuple(O + e for e in (X, Y, Z))
    rz = rotations[2]
    return ((rz,), (translations[2],), (add(rz, scale(Q(2, 3), translations[2])),),
            (rz, translations[2]), rotations,
            rotations + translations[:1], rotations + translations[:2])


def _ball(x):
    check(len(x) == 38, "Ball fields")
    label, dim = x[:2]
    check(label in range(1, 8) and dim in range(1, 6), "joint type")
    rows = tuple(x[i:i+6] for i in range(2, 38, 6))
    twists, forces = rows[:int(dim)], rows[int(dim):]
    check(twists == joint_spaces()[int(label)-1], "joint basis")
    check(rank(twists) == dim and rank(forces) == 6-dim, "reciprocal dimension")
    covectors = tuple(t[3:] + t[:3] for t in twists)
    check(nullspace(covectors) == forces, "reciprocal RREF")
    check(all(power(t, f) == 0 for t in twists for f in forces), "constraint work")


def bracket(a, b):
    return cross(a[:3], b[:3]) + add(cross(a[:3], b[3:]), cross(a[3:], b[:3]))


def jacobi(a, b, c):
    ab = bracket(a, b)
    check(ab == scale(-1, bracket(b, a)), "antisymmetry")
    total = add(add(bracket(a, bracket(b, c)), bracket(b, bracket(c, a))), bracket(c, ab))
    check(not any(total), "Jacobi")
    return ab


def _lie(x):
    check(len(x) == 30, "Lie fields")
    check(jacobi(x[:6], x[6:12], x[12:18]) == x[18:24], "motor bracket")
    check(bracket(x[12:18], x[18:24]) == x[24:], "nested bracket")


def identities():
    # Trilinearity extends both basis checks to arbitrary rational inputs.
    for basis in (eye(6), eye(8)):
        for a in basis:
            for b in basis:
                for c in basis:
                    if len(a) == 6:
                        jacobi(a, b, c)
                    else:
                        check(compose(compose(a, b), c) == compose(a, compose(b, c)),
                              "algebra associativity")


def verify(tag, x):
    handlers = {"group": _group, "screw": _screw, "line": _line, "ball": _ball, "lie": _lie}
    check(tag in handlers, "motor tag")
    handlers[tag](x)


def motor(r, t):
    return r + scale(Q(1, 2), ham((0,) + t, r))


def records():
    transforms = (motor((Q(3, 5),) + scale(Q(4, 5), X), POINT),
                  motor((Q(4, 5),) + scale(Q(3, 5), Y), (0, 1, -3)),
                  motor((Q(1, 2),)*4, (Q(1, 3), 2, -1)),
                  motor((0,) + Z, (2, 4, 6)),
                  motor((1,) + O, (-5, 0, 3)),
                  motor((Q(12, 13),) + scale(Q(-5, 13), Z), (1, 2, -2)))
    loop = transforms * 2
    for i in range(len(transforms)):
        a, b, c = loop[i:i+3]
        ab = compose(a, b)
        yield "group", a + b + c + ab + flat(phi(compose(ab, c)))
    for u, p, s, slide in ((Z, POINT, Q(1, 5), Q(2, 3)),
                           ((Q(1, 3), Q(2, 3), Q(-2, 3)), (2, 1, -3), Q(1, 6), -2),
                           ((Q(3, 5), 0, Q(4, 5)), (3, 2, 1), Q(1, 7), 0)):
        foot = sub(p, scale(dot(p, u), u))
        c, sn = cs(s)
        r = (c,) + scale(sn, u)
        t = sub(add(foot, scale(slide, u)), mv(rotation(r), foot))
        base = motor(r, t)
        end = compose(compose(base, base), base)
        powers = (conj(compose(base, base)), conj(base), ONE, base, compose(base, base),
                  end, compose(end, base))
        for k, sample in enumerate(powers, -2):
            yield "screw", u + foot + (s, slide, k) + base + sample + end
    for axis, h in (((1, 3, 2), 0), ((2, -1, 5), 0),
                    ((1, 2, 3), Q(-3, 7)), ((4, -3, 2), Q(1, 5))):
        t = axis + add(cross(POINT, axis), scale(h, axis))
        f = (2, -1, 4, 3, 0, -2)
        yield "line", t + f + (h, int(h == 0), power(t, f))
    for label, twists in enumerate(joint_spaces(), 1):
        forces = nullspace(tuple(t[3:] + t[:3] for t in twists))
        yield "ball", (label, len(twists)) + flat(twists + forces)
    for i in range(1, 5):
        a, b, c = (1, 0, i, -2, 3, 4), (i, 3, 1, 0, -1, i), (0, i, 4, 1, Q(1, i), -3)
        ab = bracket(a, b)
        yield "lie", a + b + c + ab + bracket(c, ab)
