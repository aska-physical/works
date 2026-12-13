"""Principal shear on the axis of a frictionless circular Hertz contact."""

from fractions import Fraction as Q

MAXIMUM = "The centreline shear has a unique strict subsurface maximum"
PEAK = "A rational enclosure of the peak at Poisson ratio 3/10"
YIELD = "The elastic trial stress crosses the Tresca limit below the surface"
TENSION = "Radial stress need not remain compressive along the axis"


def _angle(t):
    # tan(2 atan(1/2)) = 4/3. Small arguments keep the series short.
    parts = [1 / t] if t >= 2 else [Q(1, 2), Q(1, 2), (3 - 4*t) / (4 + 3*t)]
    total = Q(0)
    for x in parts:
        s = Q(0)
        for k in reversed(range(20)):
            s = Q(1, 2*k + 1) - x*x*s
        total += x*s
    scale = 10**9
    n = total * scale // 1
    return Q(n, scale), Q(n + 1, scale)


def _station(t, u):
    d = 1 + t*t
    angles = _angle(t)
    radial = [1 / (2*d) - u * (1 - t*x) for x in angles]
    return {
        "z/a": str(t),
        "angle": list(map(str, angles)),
        "axial": str(-1 / d),
        "radial": list(map(str, radial)),
        "shear": [str((r + 1/d) / 2) for r in radial],
        "gap slope": [str(u * (x - t/d) - 3*t/d**2) for x in angles],
    }


def generate():
    u = Q(13, 10)
    return {
        "theorems": {
            MAXIMUM: [
                {
                    "u": str(v),
                    "surface gap": str(Q(3, 2) - v),
                    "surface slope divided by (pi/2)": str(v),
                    "curvature numerator": [str(-3 - 2*v), str(9 - 2*v), "0"],
                }
                for v in (Q(0), Q(3, 2))
            ],
            PEAK: {
                "nu": str(u - 1),
                "left": _station(Q(48086, 100000), u),
                "right": _station(Q(48087, 100000), u),
                "peak shear": [str(Q(n, 10**8)) for n in (31002050, 31002051)],
            },
            YIELD: {
                "surface axial": "-1",
                "surface radial": str(Q(1, 2) - u),
                "surface shear": str((Q(3, 2) - u) / 2),
                "uniaxial yield stress": "3/5",
                "shear limit": "3/10",
            },
        },
        "counterexamples": {TENSION: _station(Q(2), u)},
    }


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _series(x):
    """Enclose atan(x) between adjacent alternating sums."""
    _require(0 < x <= Q(1, 2), "argument outside series range")
    lower = sum((-1)**k * x**(2*k + 1) / (2*k + 1) for k in range(24))
    return lower, lower + x**49 / 49


def _check_station(row, u):
    t = Q(row["z/a"])
    d = 1 + t*t
    # Independent reduction via atan(1) = atan(1/2) + atan(1/3).
    parts = [1/t] if t >= 2 else [Q(1, 2), Q(1, 3), (1 - t)/(1 + t)]
    lo, hi = map(sum, zip(*map(_series, parts)))
    a, b = map(Q, row["angle"])
    _require(a < lo < hi < b and b - a == Q(1, 10**9), "invalid angle bounds")
    z = Q(row["axial"])
    _require(z*d == -1, "axial equilibrium")
    fields = ("radial", "shear", "gap slope")
    _require(all(len(row[key]) == 2 for key in fields), "interval length")
    for i, angle in enumerate((a, b)):
        r, shear, slope = (Q(row[key][i]) for key in fields)
        _require(r + z/2 + u == u*t*angle, "radial stress")
        _require(2*shear == r - z > 0, "principal shear")
        _require((u*angle - slope)*d*d == t*(u*d + 3), "stress gradient")
    return t


def verify(section):
    proofs = section["theorems"]
    ends = proofs[MAXIMUM]
    _require([Q(row["u"]) for row in ends] == [0, Q(3, 2)], "elastic range")
    for row in ends:
        u = Q(row["u"])
        gap = Q(row["surface gap"])
        slope = Q(row["surface slope divided by (pi/2)"])
        _require(gap == Q(3, 2) - u >= 0 and slope == u >= 0, "surface data")
        # G' = u A + (h1 t + h3 t^3)/D². Differentiate after clearing D³.
        h1, h3 = -u - 3, -u
        c0, c2, c4 = map(Q, row["curvature numerator"])
        _require(c0 == h1 - u < 0 and c2 == 3*(h3 - h1) - 2*u > 0
                 and c4 == -h3 - u == 0, "curvature sign change")

    peak = proofs[PEAK]
    u = 1 + Q(peak["nu"])
    _require(u == Q(13, 10), "Poisson ratio")
    left, right = peak["left"], peak["right"]
    low_t, high_t = (_check_station(row, u) for row in (left, right))
    _require(high_t - low_t == Q(1, 10**5) and low_t > 0, "depth bracket")
    _require((9 - 2*u)*high_t**2 < 3 + 2*u, "concavity interval")
    _require(Q(left["gap slope"][0]) > 0 > Q(right["gap slope"][1]), "peak location")
    # The left tangent bounds the entire peak interval from above.
    lower, upper = map(Q, peak["peak shear"])
    low, high = map(Q, left["shear"])
    tangent = high + (high_t - low_t) * Q(left["gap slope"][1]) / 2
    _require(lower < low < tangent < upper and upper - lower == Q(1, 10**8),
             "peak magnitude")

    trial = proofs[YIELD]
    axial, radial = Q(trial["surface axial"]), Q(trial["surface radial"])
    surface, limit = Q(trial["surface shear"]), Q(trial["shear limit"])
    _require(axial == -1 and radial + u == Q(1, 2), "surface stresses")
    _require(2*surface == radial - axial and 2*limit == Q(trial["uniaxial yield stress"])
             and surface < limit == Q(3, 10) < lower, "Tresca crossing")

    tail = section["counterexamples"][TENSION]
    _require(_check_station(tail, u) == 2 and Q(tail["radial"][0]) > 0, "tensile example")
