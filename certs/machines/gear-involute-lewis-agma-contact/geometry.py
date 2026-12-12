"""External involute spur gears. All angles below are acute."""

from fractions import Fraction as F
from math import isqrt


def _require(test, message):
    if not test:
        raise ValueError(message)


def _strings(*values):
    return [str(v) for v in values]


def _atan(x):
    # Ten terms end in a negative term. The next partial sum is an upper bound.
    _require(0 < x < 1, "arctangent domain")
    lower = sum((-1)**i * x**(2*i + 1) / (2*i + 1) for i in range(10))
    return lower, lower + x**21 / 21


def _pi():
    # Two tangent doublings then a subtraction prove Machin's identity.
    # Both doubled arguments stay below pi/2 since each input tangent is < 1.
    a, b = F(1, 5), F(1, 239)
    t = a
    for _ in range(2):
        _require(0 < t < 1, "tangent branch")
        t = 2*t / (1 - t*t)
    _require(t > b and t - b == 1 + t*b, "angle difference is pi/4")
    al, ah = _atan(a)
    bl, bh = _atan(b)
    low, high = F(3141592653589, 10**12), F(3141592653590, 10**12)
    _require(low < 16*al - 4*bh < 16*ah - 4*bl < high, "pi enclosure")
    return low, high


def _sine_squared(degrees, pi):
    # Sine increases on this interval. Bound the two ends by consecutive
    # alternating partial sums before squaring.
    a, b = (degrees * p / 180 for p in pi)
    _require(0 < a < b < 1, "sine domain")

    def lower(x):
        return x - x**3 / 6 + x**5 / 120 - x**7 / 5040

    lo, hi = lower(a), lower(b) + b**9 / 362880
    _require(0 < lo < hi < 1, "sine enclosure")
    return lo**2, hi**2


def _root(q):
    scale = 10**8
    k = isqrt(q.numerator * scale**2 // q.denominator)
    return F(k, scale), F(k+1, scale)


def _rack(degrees, addendum, shift, pi):
    a, b = _sine_squared(degrees, pi)
    scale = 10**8
    lo, hi = F(a*scale // 1, scale), F(b*scale // 1 + 1, scale)
    threshold = 2*addendum / hi, 2*addendum / lo
    previous = threshold[0] // 1
    return {
        "degrees": str(degrees),
        "addendum": str(addendum),
        "sin_squared": _strings(lo, hi),
        "tooth_threshold": _strings(*threshold),
        "first_clear": previous + 1,
        "shift_threshold_at_previous": _strings(addendum - previous*hi/2,
                                                addendum - previous*lo/2),
        "shift_at_previous": str(shift),
    }


def _check_rack(row, degrees, addendum, pi):
    _require(F(row["degrees"]) == degrees and F(row["addendum"]) == addendum,
             "rack parameters")
    lo, hi = map(F, row["sin_squared"])
    a, b = _sine_squared(degrees, pi)
    _require(0 < lo <= a < b <= hi < 1 and a-lo < F(1, 10**8)
             and hi-b <= F(1, 10**8), "sin squared enclosure")
    zl, zh = map(F, row["tooth_threshold"])
    _require(zl*hi == zh*lo == 2*addendum, "tooth threshold")
    z = row["first_clear"]
    _require((z-1)*hi < 2*addendum < z*lo, "strict integer threshold")
    xl, xh = map(F, row["shift_threshold_at_previous"])
    x = F(row["shift_at_previous"])
    _require(2*xl + (z-1)*hi == 2*xh + (z-1)*lo == 2*addendum,
             "profile shift threshold")
    _require(0 < xl < xh <= x < addendum and (z-1)*lo >= 2*(addendum-x),
             "insufficient profile shift")


def _mesh(centre, working, pitch, sine, cosine, lengths, base_pitch):
    span = working * sine
    path = [a + b - span for a, b in zip(*lengths)]
    return {
        "delta": str(working - centre),
        "centre": str(working),
        "sine": str(sine),
        "cosine": str(cosine),
        "pitch": _strings(*(r*working/centre for r in pitch)),
        "span": str(span),
        "path": _strings(*path),
        "contact_ratio": _strings(path[0]/base_pitch[1], path[1]/base_pitch[0]),
        "continuous": path[0] > base_pitch[1],
    }


def build():
    pi = _pi()
    module = 2
    teeth = [24, 48]
    sine, cosine = F(5, 13), F(12, 13)
    pitch = [F(module*z, 2) for z in teeth]
    centre = sum(pitch)
    base = [r*cosine for r in pitch]
    tips = [r + module for r in pitch]
    lengths = [_root(t*t - b*b) for t, b in zip(tips, base)]
    base_pitch = [p*module*cosine for p in pi]
    angles = [(sine, cosine), (F(152, 377), F(345, 377)), (F(36, 85), F(77, 85))]
    return {
        "pi": _strings(*pi),
        "racks": [_rack(F(20), F(1), F(1, 100), pi),
                  _rack(F(29, 2), F(1), F(1, 20), pi),
                  _rack(F(20), F(4, 5), F(1, 20), pi)],
        "boundary": {"teeth": 12, "shift": str(1 - 12*sine**2/2)},
        "module": module,
        "teeth": teeth,
        "sine": str(sine),
        "cosine": str(cosine),
        "centre": str(centre),
        "pitch": _strings(*pitch),
        "base": _strings(*base),
        "tips": _strings(*tips),
        "tip_tangents": [_strings(*pair) for pair in lengths],
        "base_pitch": _strings(*base_pitch),
        "pitch_per_unit_delta": _strings(*(b/sum(base) for b in base)),
        "signed_speeds": [-2, 1],
        "meshes": [_mesh(centre, sum(base)/c, pitch, s, c, lengths, base_pitch)
                   for s, c in angles],
    }


def _check_law(data, pitch, base, centre):
    # The common normal touches both base circles. Its velocity on each
    # flank is the signed angular speed times the corresponding lever arm.
    z1, z2 = data["teeth"]
    w1, w2 = data["signed_speeds"]
    b1, b2 = base
    _require(w1 < 0 < w2 and w1*b1 + w2*b2 == 0, "normal velocity")
    _require(-F(w1, w2) == F(z2, z1) == b2/b1, "external gear ratio")

    # R_i(delta) = pitch_i + slope_i * delta. Check both coefficients
    # of each identity, so no particular value of delta enters the proof.
    slopes = tuple(map(F, data["pitch_per_unit_delta"]))
    for (r1, r2), total in ((pitch, centre), (slopes, 1)):
        _require(r1 + r2 == total, "pitch tangency")
        _require(r1*sum(base) == total*b1 and r2*sum(base) == total*b2,
                 "operating projection onto the base circles")
        _require(r1*z2 == r2*z1 and w1*r1 + w2*r2 == 0, "rolling ratio")
    return slopes


def _check_mesh(row, delta, pitch, slopes, base, lengths, base_pitch, start):
    centre = F(row["centre"])
    s, c = F(row["sine"]), F(row["cosine"])
    _require(F(row["delta"]) == delta and centre == sum(pitch) + delta,
             "centre perturbation")
    _require(0 < s < 1 and 0 < c < 1 and s*s + c*c == 1, "operating angle")
    _require(centre*c == sum(base), "working cosine")
    radii = list(map(F, row["pitch"]))
    _require(len(radii) == 2 and sum(radii) == centre, "operating tangency")
    span = F(row["span"])
    _require(span > 0 and span**2 + sum(base)**2 == centre**2, "tangent span")
    for i, r in enumerate(radii):
        _require(r == pitch[i] + slopes[i]*delta and r*c == base[i],
                 "working radius")
        # Bound both ends of contact by the usable, rack-generated flank.
        _require(0 < start[i] < span - lengths[1-i][1] < r*s < lengths[i][0],
                 "flank interference or absent pitch point")
    low, high = map(F, row["path"])
    _require(0 < low < high and low + span == lengths[0][0] + lengths[1][0]
             and high + span == lengths[0][1] + lengths[1][1], "contact path")
    el, eh = map(F, row["contact_ratio"])
    _require(el*base_pitch[1] == low and eh*base_pitch[0] == high,
             "contact ratio bounds")
    _require((row["continuous"] is True and 1 < el < eh)
             or (row["continuous"] is False and 0 < el < eh < 1),
             "contact regime")


def verify(data):
    pi = tuple(map(F, data["pi"]))
    _require(pi == _pi(), "pi endpoints")
    cases = [(F(20), F(1)), (F(29, 2), F(1)), (F(20), F(4, 5))]
    _require(len(data["racks"]) == len(cases), "rack count")
    for row, (angle, ka) in zip(data["racks"], cases):
        _check_rack(row, angle, ka, pi)
    m, teeth = data["module"], data["teeth"]
    _require(m == 2 and teeth == [24, 48], "reference pair")
    s, c = F(data["sine"]), F(data["cosine"])
    _require(s == F(5, 13) and c > 0 and s*s + c*c == 1, "reference angle")
    boundary = data["boundary"]
    _require(boundary["teeth"] == 12 and 2*(1 - F(boundary["shift"])) == 12*s*s,
             "equality at the undercut boundary")
    centre = F(data["centre"])
    pitch, base, tips = (tuple(map(F, data[k])) for k in ("pitch", "base", "tips"))
    lengths = [tuple(map(F, pair)) for pair in data["tip_tangents"]]
    _require(all(len(v) == 2 for v in (pitch, base, tips, lengths)), "pair size")
    for z, r, b, t, (lo, hi) in zip(teeth, pitch, base, tips, lengths):
        _require(z*s*s > 2 and 2*r == m*z and r*c == b and t-r == m,
                 "reference flank")
        _require(0 < lo < hi and hi - lo == F(1, 10**8)
                 and lo**2 + b**2 <= t**2 < hi**2 + b**2, "tip tangent bounds")
    pl, ph = map(F, data["base_pitch"])
    _require(pl == pi[0]*2*base[0]/teeth[0] and ph == pi[1]*2*base[1]/teeth[1],
             "base pitch bounds")
    slopes = _check_law(data, pitch, base, centre)
    # The unit-addendum rack reaches m/s from the reference pitch point,
    # measured along the common normal towards the base tangent point.
    start = [r*s - m/s for r in pitch]
    deltas = [F(0), F(72, 115), F(1368, 1001)]
    _require(len(data["meshes"]) == len(deltas), "mesh count")
    for row, delta in zip(data["meshes"], deltas):
        _check_mesh(row, delta, pitch, slopes, base, lengths, (pl, ph), start)
    _require([r["continuous"] for r in data["meshes"]] == [True, True, False],
             "missing transition")


def invalid_tests():
    cases = [
        (("module",), 0),
        (("teeth", 0), -24),
        (("pitch_per_unit_delta", 1), "1/3"),
        (("signed_speeds", 0), 2),
        (("racks", 0, "first_clear"), 17),
        (("racks", 1, "shift_at_previous"), "0"),
        (("boundary", "shift"), "18/169"),
        (("tip_tangents", 0, 0), "-1"),
        (("meshes", 1, "centre"), "72"),
        (("meshes", 1, "cosine"), "12/13"),
        (("meshes", 2, "span"), "0"),
        (("meshes", 2, "continuous"), True),
    ]
    for path, value in cases:
        bad = build()
        target = bad
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = value
        try:
            verify(bad)
        except ValueError:
            continue
        raise RuntimeError(f"accepted invalid geometry at {path}")
    return len(cases)
