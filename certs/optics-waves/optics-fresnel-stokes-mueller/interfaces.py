"""Generate plane-interface certificates and floating-point counterexamples."""

import math
import struct
from fractions import Fraction as Q


def _power(z):
    return z[0] ** 2 + z[1] ** 2


def _pair(z):
    return [str(x) for x in z]


def _interface(kind, n1, n2, si, ci, st, ct):
    # ct is a pair with nonnegative imaginary part for a decaying wave.
    out = dict(kind=kind, n1=str(n1), n2=str(n2), si=str(si), ci=str(ci),
               st=str(st), ct=_pair(ct))
    incident = n1 * ci
    flux_ratio = n2 * ct[0] / incident
    for pol, a, index in (("s", incident, n2), ("p", n2 * ci, n1)):
        # Multiply (a - b)/(a + b) by the conjugate of the denominator.
        x, y = index * ct[0], index * ct[1]
        denominator = (a + x) ** 2 + y ** 2
        r = ((a * a - x * x - y * y) / denominator, -2 * a * y / denominator)
        t = (2 * incident * (a + x) / denominator, -2 * incident * y / denominator)
        out["r" + pol] = _pair(r)
        out["t" + pol] = _pair(t)
        out["R" + pol] = str(_power(r))
        out["T" + pol] = str(flux_ratio * _power(t))
    return out


def fresnel():
    """Choose two points on the unit circle, then solve Snell's law for n1/n2."""
    for n1, n2 in ((Q(1), Q(3, 2)), (Q(3, 2), Q(1))):
        yield _interface("normal", n1, n2, Q(0), Q(1), Q(0), (Q(1), Q(0)))

    angles = []
    for x, y, z in ((3, 4, 5), (5, 12, 13), (8, 15, 17)):
        angles.extend(((Q(x, z), Q(y, z)), (Q(y, z), Q(x, z))))
    for si, ci in angles:
        for st, ct in angles:
            if si == st:
                continue
            kind = "brewster" if st == ci else "oblique"
            n1, n2 = max(Q(1), st / si), max(Q(1), si / st)
            yield _interface(kind, n1, n2, si, ci, st, (ct, Q(0)))
        yield _interface("critical", 1 / si, Q(1), si, ci, Q(1), (Q(0), Q(0)))
        # sec^2 - tan^2 = 1 gives a rational imaginary cosine above threshold.
        for u, v in angles:
            yield _interface("tir", 1 / (si * v), Q(1), si, ci, 1 / v, (Q(0), u / v))


def _binary32(x):
    return struct.unpack(">f", struct.pack(">f", x))[0]


def _cascade(bits, initial_q, triples):
    # A rotator through theta turns the linear Stokes components by 2 theta.
    rnd = _binary32 if bits == 32 else float
    q, u = initial_q, Q(0)
    x, y = rnd(q), rnd(u)
    rounded = []
    axes = []
    for a, b, d in triples:
        c, s = Q(a, d), Q(b, d)
        axes.append(_pair((c, s)))
        C, D = c * c - s * s, 2 * c * s
        q, u = C * q - D * u, D * q + C * u

        # Round the matrix once and each elementary operation separately.
        f, g = rnd(C), rnd(D)
        x, y = rnd(rnd(f * x) - rnd(g * y)), rnd(rnd(g * x) + rnd(f * y))
        rounded.append(["1", str(Q(x)), str(Q(y)), "0"])

    dop2 = rnd(rnd(x * x) + rnd(y * y))
    radicand = rnd(1 - dop2)
    if not (dop2 > 1 and Q(x) ** 2 + Q(y) ** 2 > 1):
        raise ArithmeticError("floating-point witness failed")
    try:
        root = math.sqrt(radicand)
    except ValueError:
        # Python signals the IEEE invalid operation as a domain error.
        pass
    else:
        if not math.isnan(root):
            raise ArithmeticError("expected invalid square root")
    return dict(kind="drift", bits=bits, input=["1", str(initial_q), "0", "0"],
                axes=axes, exact=["1", str(q), str(u), "0"], rounded=rounded,
                margin=str(1 - q * q - u * u), rounded_margin=str(Q(radicand)),
                dop2=str(Q(dop2)), sqrt="NaN")


def drift():
    """Use a pure state and its nearest less polarized neighbor at each precision."""
    yield _cascade(32, Q(1), [(3, 4, 5), (12, 35, 37)])
    yield _cascade(32, 1 - Q(1, 2**24), [(20, 21, 29), (7, 24, 25), (5, 12, 13)])
    yield _cascade(64, Q(1), [(3, 4, 5), (3, 4, 5), (5, 12, 13)])
    yield _cascade(64, 1 - Q(1, 2**53), [(12, 35, 37)] * 5)
