"""Ray transfer and unfolded resonator witnesses in the (height, slope) basis."""
from math import gcd

from core import Q, check

IDENTITY = (Q(1), Q(0), Q(0), Q(1))
MINUS_I = tuple(-x for x in IDENTITY)


def _compose(m, n):
    a, b, c, d = m
    e, f, g, h = n
    return (a*e + b*g, a*f + b*h, c*e + d*g, c*f + d*h)


def _sl(m):
    a, b, c, d = m
    check(a*d - b*c == 1, "ray determinant")
    return m


def _element(kind, u, co, si):
    check(co*co + si*si == 1, "GRIN phase")
    if kind == 3:
        check(u > 0, "GRIN scale")
        return _sl((co, si/u, -u*si, co))
    check((co, si) == (1, 0), "unused phase")
    if kind == 0:
        check(u >= 0, "propagation length")
        return (Q(1), u, Q(0), Q(1))
    if kind == 1:
        check(u != 0, "lens focal length")
        return (Q(1), Q(0), -Q(1)/u, Q(1))
    check(kind == 2, "unknown ray element")
    return (Q(1), Q(0), -2*u, Q(1))


def _leg(length, curvature):
    check(length > 0, "mirror separation")
    return _sl(_compose(_element(2, curvature, 1, 0),
                        _element(0, length, 1, 0)))


def _round(tag, fields):
    if tag == "BOW":
        m = IDENTITY
        for length, curvature in zip(fields[::2], fields[1::2]):
            m = _compose(_leg(length, curvature), m)
        return _sl(m)

    length, k1, k2, g1, g2 = fields
    check((g1, g2) == (1-length*k1, 1-length*k2), "mirror g factors")
    leg1 = _leg(length, k1)
    m = _sl(_compose(leg1, _leg(length, k2)))
    tr = m[0] + m[3]
    check(tr == 4*g1*g2 - 2, "round-trip trace")
    check((0 < g1*g2 < 1) == (abs(tr) < 2), "Kogelnik-Li interval")
    if g1 == g2 == 0:
        check(_compose(leg1, leg1) == m == MINUS_I, "confocal half trip")
        check(_compose(m, m) == IDENTITY, "confocal period")
    if g1 == g2 == -1:
        check(tr == 2 and m[1] == -2*length, "concentric shear")
    if g1 == g2 == 1:
        check(m == _element(0, 2*length, 1, 0), "planar propagation")
    return m


def _aperiodic(m, invariant):
    # A common denominator per step keeps large coordinates integral.
    # The quadratic form has a fixed denominator that cancels on both sides.
    def clear(entries):
        scale = 1
        for value in entries:
            d = value.denominator
            scale = scale // gcd(scale, d) * d
        return (scale, *(x.numerator*(scale//x.denominator) for x in entries))

    k, a, b, c, d = clear(m)
    _, u, v, r = clear(invariant)
    h, t = 2, -1
    energy = 4*u - 4*v + r
    for _ in range(1000):
        h, t = a*h + b*t, c*h + d*t
        energy *= k*k
        check(u*h*h + 2*v*h*t + r*t*t == energy, "aperiodic invariant drift")


def _stable(m, w):
    a, b, c, d = m
    u, v, r, x, z2, inv_r, period, final_x, final_y = w
    check(u == abs(c) and u > 0 and u*r > v*v, "invariant normalization and positivity")
    form = (u, v, v, r)
    check(_compose((a, c, b, d), _compose(form, m)) == form, "quadratic invariant")

    # Equate real and imaginary parts of C q^2 + (D-A) q - B.
    check(z2 > 0 and 4*c*c*z2 == 4-(a+d)**2, "Rayleigh range")
    check(2*c*x == a-d and c*(x*x-z2) + (d-a)*x == b, "Gaussian fixed point")
    check(inv_r*(x*x+z2) == x, "wavefront curvature")

    expected = {-1: 3, 0: 4, 1: 6}.get(a+d, 0)
    check(period == expected, "ray period")
    if not period:
        check(final_x == final_y == 0, "unused orbit fields")
        _aperiodic(m, (u, v, r))
        return
    power = IDENTITY
    for step in range(1, expected + 1):
        power = _compose(m, power)
        check((power == IDENTITY) == (step == expected), "minimal period")
    h, t = Q(2), Q(-1)
    initial = 4*u - 4*v + r
    for _ in range(1000):
        h, t = a*h + b*t, c*h + d*t
        check(u*h*h + 2*v*h*t + r*t*t == initial, "ray invariant drift")
    check((h, t) == (final_x, final_y), "orbit endpoint")


def _marginal(m, period):
    a, b, c, d = m
    sign = (a+d)/2
    nil = (a-sign, b, c, d-sign)
    check(_compose(nil, nil) == (0, 0, 0, 0), "boundary nilpotent")
    check(period == (1 if m == IDENTITY else 2 if m == MINUS_I else 0),
          "boundary scalar or shear")


def _unstable(m, disc, root, coeff):
    # lambda_g = root + coeff*sqrt(disc), with the larger modulus.
    tr = m[0] + m[3]
    check(2*root == tr and root*coeff > 0 and 4*coeff**2 == 1, "expanding root")
    check(abs(root) > 1 and root*root - coeff*coeff*disc == 1,
          "reciprocal multipliers")
    check(_compose(m, m) == tuple(tr*t-e for t, e in zip(m, IDENTITY)),
          "eigenspace polynomial")


def verify(tag, v):
    if tag == "RAY":
        check(len(v) == 8, "ray width")
        check(_element(*v[:4]) == _sl(tuple(v[4:])), "ray transfer")
        return
    check(tag in ("CAVITY", "BOW"), "unknown resonator")
    size = 5 if tag == "CAVITY" else 8
    check(len(v) >= size + 6, "short resonator")
    m = _round(tag, v[:size])
    check(m == tuple(v[size:size+4]), "round-trip matrix")
    band, disc, *w = v[size+4:]
    check(disc == (m[0]+m[3])**2 - 4, "resonator discriminant")
    check(band == (disc > 0) - (disc < 0), "stability class")
    check(len(w) == {-1: 9, 0: 1, 1: 2}[band], "resonator witness width")
    if band < 0:
        _stable(m, w)
    elif band == 0:
        _marginal(m, w[0])
    else:
        _unstable(m, disc, *w)


def _certificate(tag, fields):
    fields = tuple(map(Q, fields))
    m = _round(tag, fields)
    a, b, c, d = m
    tr = a+d
    disc = tr*tr - 4
    prefix = (tag, *fields, *m, (disc > 0)-(disc < 0), disc)
    if disc > 0:
        return (*prefix, tr/2, Q(1 if tr > 0 else -1, 2))
    if disc == 0:
        return (*prefix, 0 if a != d or b or c else (1 if a == 1 else 2))
    s = 1 if c > 0 else -1
    x, z2 = (a-d)/(2*c), -disc/(4*c*c)
    period = {-1: 3, 0: 4, 1: 6}.get(tr, 0)
    h, t = (Q(2), Q(-1)) if period else (0, 0)
    if period:
        for _ in range(1000 % period):
            h, t = a*h + b*t, c*h + d*t
    return (*prefix, s*c, s*(d-a)/2, -s*b, x, z2, x/(x*x+z2), period, h, t)


def records():
    for args in ((0, 3, 1, 0), (1, 4, 1, 0), (1, -2, 1, 0), (2, Q(1, 3), 1, 0),
                 (2, 0, 1, 0), (3, 2, Q(3, 5), Q(4, 5)), (3, Q(2, 3), 0, 1)):
        args = tuple(map(Q, args))
        yield ("RAY", *args, *_element(*args))
    eps = Q(1, 10**7)
    for length, k1, k2 in (
        (1, 1, 1), (1, 2, 2), (3, 0, 0), (3, Q(1, 3), 0),
        (1, Q(1, 2), Q(1, 2)), (1, 0, Q(1, 2)), (1, 0, Q(1, 4)),
        (2, Q(3, 4), 1), (1, Q(1, 4), Q(1, 4)),
        (1, 0, -Q(1, 8)), (1, 0, Q(9, 8)),
        (1, 0, eps), (1, 0, 0), (1, 0, -eps),
    ):
        yield _certificate("CAVITY", (length, k1, k2, 1-length*k1, 1-length*k2))
    for fields in (
        (Q(1, 2), 0, Q(3, 2), Q(1, 4), Q(3, 4), 0, Q(5, 4), Q(1, 4)),
        (1, Q(1, 5), 2, Q(1, 3), 1, Q(-1, 4), 2, Q(1, 6)),
        (1, 1, 1, 1, 1, 1, 1, 1),
        (1, -1, 2, 0, 1, -1, 2, 0),
    ):
        yield _certificate("BOW", fields)


def point(i):
    """Plane/curved cavity of unit length, varying signed curvature."""
    delta = Q(i-5000, 10**7)
    return (1+delta, 2+4*delta, (delta > 0)-(delta < 0))


def verify_point(i, v):
    check(0 <= i < 10000 and len(v) == 3, "cavity sweep domain")
    k = Q(5000-i, 10**7)
    product, tr, kind = v
    m = _round("CAVITY", (Q(1), Q(0), k, Q(1), product))
    check(tr == m[0]+m[3], "sweep trace")
    check(kind == (abs(tr) > 2) - (abs(tr) < 2), "sweep class")
