"""Lossless dielectric interfaces in the incidence plane."""

from core import Q, check


STEP = Q(1, 10_000_000)


def _amplitudes(a, b, ci, ct):
    """The two cosines may share any positive scale factor."""
    ds = a * ci + b * ct
    dp = b * ci + a * ct
    rs = (a * ci - b * ct) / ds
    rp = (b * ci - a * ct) / dp
    ts = 2 * a * ci / ds
    tp = 2 * a * ci / dp
    flux = b * ct / (a * ci)
    return rs, ts, rp, tp, rs**2, flux * ts**2, rp**2, flux * tp**2


def _verify_optics(a, b, ci, ct, v):
    rs, ts, rp, tp, Rs, Ts, Rp, Tp = v
    # Discard the common scale of the cosines and use their ratio.
    ratio = ct / ci
    check(rs == (a - b * ratio) / (a + b * ratio), "s reflection")
    check(rp == (b - a * ratio) / (b + a * ratio), "p reflection")
    check(ts == 1 + rs and tp == a * (1 + rp) / b, "field transmission")
    for r, t, R, T in ((rs, ts, Rs, Ts), (rp, tp, Rp, Tp)):
        check(R == r**2 and T == b * ratio * t**2 / a, "normal flux")
        check(R + T == 1, "Fresnel conservation")


def _kappa2(a, b, sine):
    return (a * sine)**2 - b**2


def _phase(a, b, sine, k):
    c2 = 1 - sine**2
    d = c2 * k

    def pair(u, w):
        scale = u**2 * c2 + w**2 * k
        return (u**2 * c2 - w**2 * k) / scale, -2 * u * w / scale

    return d, *pair(a, 1), *pair(b**2, a)


def _verify_phase(a, b, sine, k, phase):
    check(a > b and b / a < sine < 1, "TIR domain")
    check(k == _kappa2(a, b, sine) and k > 0, "evanescent wavevector")
    d, xs, ys, xp, yp = phase
    c2 = 1 - sine**2
    check(d == c2 * k, "phase radicand")
    for x, y, scale in ((xs, ys, 1 / a), (xp, yp, a / b**2)):
        # r = (1 - i h)/(1 + i h) with h = scale * sqrt(k/c2).
        h2 = scale**2 * k / c2
        check(x == (1 - h2) / (1 + h2), "phase real part")
        check(y * c2 * (1 + h2) == -2 * scale, "phase orientation")
        check(x**2 + d * y**2 == 1, "unit reflection")


def verify(tag, v):
    lengths = {"FRESNEL": 14, "BREWSTER": 16, "TIR": 9, "CRITICAL": 21}
    check(len(v) == lengths.get(tag), "interface record shape")
    a, b = v[:2]
    check(a > 0 and b > 0, "positive indices")

    if tag == "FRESNEL":
        ci, si, ct, st = v[2:6]
        check(min(ci, si, ct, st) > 0, "first quadrant")
        check(ci**2 + si**2 == 1 and ct**2 + st**2 == 1, "unit directions")
        check(a * si == b * st, "Snell law")
        _verify_optics(a, b, ci, ct, v[6:])
    elif tag == "BREWSTER":
        tangent, norm2, ci2, si2, ct2, st2 = v[2:8]
        check(tangent == b / a, "Brewster tangent")
        check(norm2 == a**2 + b**2, "direction scale")
        check(ci2 == st2 == a**2 / norm2, "Brewster incidence")
        check(ct2 == si2 == b**2 / norm2, "complementary refraction")
        check(a**2 * si2 == b**2 * st2, "Snell at Brewster incidence")
        _verify_optics(a, b, a, b, v[8:])
        check(v[10] == v[14] == 0 and v[15] == 1, "Brewster p zero")
        check(v[12] == ((b**2 - a**2) / norm2)**2 > 0, "Brewster s contrast")
    elif tag == "TIR":
        _verify_phase(a, b, v[2], v[3], v[4:])
    else:
        eta, lo, hi, kl, k0, kh = v[2:8]
        check(eta == b / a and 0 < lo < eta < hi < 1, "critical direction")
        check(eta - lo == hi - eta == STEP, "critical spacing")
        check(kl == _kappa2(a, b, lo) < 0, "below critical")
        check(k0 == _kappa2(a, b, eta) == 0, "grazing transmission")
        check(kh > 0, "above critical")
        # ct vanishes. The positive incident cosine cancels.
        _verify_optics(a, b, Q(1), Q(0), v[8:16])
        check(tuple(v[12:16]) == (1, 0, 1, 0), "zero transmitted normal flux")
        _verify_phase(a, b, hi, kh, v[16:])


def records():
    """Rational direction pairs, complementary angles and critical crossings."""
    directions = [(Q(x, z), Q(y, z)) for x, y, z in (
        (3, 4, 5), (4, 3, 5), (5, 12, 13), (12, 5, 13), (15, 8, 17)
    )]
    for ci, si in directions:
        for ct, st in directions:
            if ci == ct and ci != Q(3, 5):
                continue
            a, b = Q(1), si / st
            yield ("FRESNEL", a, b, ci, si, ct, st, *_amplitudes(a, b, ci, ct))
    a, b, ci, si, ct, st = map(Q, (3, 4, "3/5", "4/5", "4/5", "3/5"))
    yield ("FRESNEL", a, b, ci, si, ct, st, *_amplitudes(a, b, ci, ct))

    for x, y in ((1, Q(4, 3)), (1, Q(3, 2)), (3, 4), (5, 12), (4, 3), (2, 1)):
        a, b = Q(x), Q(y)
        norm2 = a**2 + b**2
        i, t = a**2 / norm2, b**2 / norm2
        yield ("BREWSTER", a, b, b / a, norm2, i, t, t, i, *_amplitudes(a, b, a, b))

    for x, y, sine in ((3, 2, Q(4, 5)), (5, 3, Q(12, 13)), (25, 12, Q(4, 5))):
        a, b = Q(x), Q(y)
        k = _kappa2(a, b, sine)
        yield ("TIR", a, b, sine, k, *_phase(a, b, sine, k))

    for x, y in ((2, 1), (Q(3, 2), 1), (5, 3)):
        a, b = Q(x), Q(y)
        eta = b / a
        lo, hi = eta - STEP, eta + STEP
        kl, k0, kh = (_kappa2(a, b, s) for s in (lo, eta, hi))
        yield ("CRITICAL", a, b, eta, lo, hi, kl, k0, kh,
               *_amplitudes(a, b, Q(1), Q(0)), *_phase(a, b, hi, kh))
