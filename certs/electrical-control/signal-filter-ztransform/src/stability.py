"""Exact real Schur recursion, Routh arrays and the bilinear change of variable."""

from fractions import Fraction as Q
from math import comb
from re import fullmatch


def vector(values):
    return [str(x) for x in values]


def step_up(k):
    """Monic denominator from real reflection coefficients k_1 through k_n."""
    a = [Q(1)]
    for value in map(Q, k):
        padded = a + [Q(0)]
        a = [p + value * q for p, q in zip(padded, reversed(padded))]
    return a


def jury(a):
    """Normalized paired rows. Stop at the first nonpositive pivot."""
    a = list(map(Q, a))
    if not a or not a[0]:
        raise ValueError("zero leading coefficient")
    row = [v / a[0] for v in a]
    rows, k = [], []
    status = "stable"
    while len(row) > 1:
        r = row[-1]
        pivot = 1 - r * r
        k.append(str(r))
        rows.append({"forward": vector(row), "reverse": vector(reversed(row)),
                     "pivot": str(pivot)})
        if pivot <= 0:
            # Equality alone cannot distinguish a unit root from reciprocal roots.
            status = "singular" if pivot == 0 else "unstable"
            break
        reduced = [(p - r * q) / pivot for p, q in zip(row, reversed(row))]
        if reduced.pop() or reduced[0] != 1:
            raise ValueError("invalid reduction")
        row = reduced
    if status == "stable" and step_up(reversed(k)) != [v / a[0] for v in a]:
        raise ValueError("reflection reconstruction failed")
    return {"rows": rows, "k": k, "status": status}


def routh(a):
    """Descending powers of s, positive leading convention, regular arrays only."""
    a = list(map(Q, a))
    if len(a) < 2 or a[0] <= 0:
        raise ValueError("expected positive leading term and degree at least one")
    width = (len(a) + 1) // 2
    rows = [a[::2], a[1::2] + [Q(0)] * (len(a) % 2)]
    while len(rows) < len(a):
        u, v = rows[-2:]
        if v[0] <= 0:
            raise ValueError("nonpositive Routh pivot")
        rows.append([u[i] - u[0] * v[i] / v[0] for i in range(1, width)] + [Q(0)])
    if rows[-1][0] <= 0:
        raise ValueError("nonpositive terminal Routh pivot")
    return {"rows": [vector(row) for row in rows], "pivots": vector(row[0] for row in rows)}


def multiply(a, b):
    out = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def _power(a, b, n):
    return [comb(n, i) * a ** (n - i) * b ** i for i in range(n + 1)]


def _scale(period):
    period = Q(period)
    if period <= 0:
        raise ValueError("sample period must be positive")
    return 2 / period


def tustin(a, period):
    """H(s) descending -> F(x) ascending, x = z^-1. Keep the full scale."""
    c = _scale(period)
    n = len(a) - 1
    if n < 1 or not Q(a[0]):
        raise ValueError("invalid analog polynomial")
    out = [Q(0)] * (n + 1)
    for i, v in enumerate(map(Q, a)):
        term = multiply(_power(c, -c, n - i), _power(1, 1, i))
        out = [p + v * q for p, q in zip(out, term)]
    return out


def inverse_tustin(d, period):
    """(c+s)^n F((c-s)/(c+s)) / (2c)^n, using Horner's rule."""
    c = _scale(period)
    n = len(d) - 1
    if n < 1 or not Q(d[0]):
        raise ValueError("invalid digital denominator")
    out = [Q(d[-1])]
    for i in range(1, n + 1):
        term = _power(c, 1, i)
        out = [p + Q(d[n - i]) * q for p, q in zip(multiply(out, [c, -1]), term)]
    return [v / (2 * c) ** n for v in reversed(out)]


def warp(period, tangent):
    """Rational point on the unit circle and its exact imaginary-axis image."""
    c, t = _scale(period), Q(tangent)
    x, y = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
    # s = c (z-1)/(z+1), evaluated using the conjugate of z+1.
    norm = (x+1)**2 + y*y
    re, im = c * (x*x + y*y - 1) / norm, 2*c*y / norm
    if re or im != c*t:
        raise ValueError("frequency residual")
    return {"tan_half": str(t), "z": vector([x, y]), "omega_analog": str(im)}


def allpass(a):
    """Compare all Laurent coefficients after clearing a common delay."""
    a = list(map(Q, a))
    if jury(a)["status"] != "stable":
        raise ValueError("unstable all-pass denominator")
    b = a[::-1]
    # Autocorrelate B directly and A via polynomial multiplication.
    n = len(a) - 1
    lags = [sum(b[j] * b[j+i] for j in range(n+1-i)) for i in range(n+1)]
    residual = [x - y for x, y in zip(lags[:0:-1] + lags, multiply(a, b))]
    if any(residual):
        raise ValueError("nonzero Laurent residual")
    return {"numerator": vector(b), "residual": vector(residual)}


def _pole_residual(a, re, im):
    u = v = Q(0)
    for value in a:
        u, v = u * re - v * im + value, u * im + v * re
    return [u, v]


def _schur_record(name, a, pole=None):
    a = list(map(Q, a))
    table = jury(a)
    result = {"id": name, "kind": "schur", "a": vector(a), "jury": table}
    if pole is None:
        result["allpass"] = allpass(a)
    else:
        x, y = map(Q, pole)
        norm = x*x + y*y
        residual = _pole_residual(a, x, y)
        expected = "singular" if norm == 1 else "unstable"
        if norm < 1 or any(residual) or table["status"] != expected:
            raise ValueError("invalid obstructing pole")
        result["pole"] = vector([x, y])
        result["norm_squared"] = str(norm)
        result["residual"] = vector(residual)
    return result


def noncausal(pole):
    """The region of convergence matters even for a reciprocal numerator."""
    r = Q(pole)
    if r <= 1:
        raise ValueError("need a real outside pole")
    a, b = [Q(1), -r], [-r, Q(1)]
    table = jury(a)
    # Inside |z| < r the impulse is left-sided. For j >= 1,
    # h[-j] = (r - 1/r) r^(-j). The two junction equations fix h[0].
    h0, tail = -1/r, r - 1/r
    energy = h0*h0 + tail*tail / (r*r - 1)
    if energy != 1 or [h0 - tail, -r*h0] != b or table["status"] != "unstable":
        raise ValueError("invalid noncausal obstruction")
    # Outside |z| > r the causal impulse has a growing geometric tail.
    causal = [b[0], b[1] + r*b[0]]
    for _ in range(6):
        causal.append(r * causal[-1])
    if not causal[1] or any(_pole_residual(a, r, Q(0))):
        raise ValueError("missing causal pole")
    return {"kind": "noncausal", "id": "forged-allpass", "pole": str(r),
            "a": vector(a), "b": vector(b), "jury": table, "causal": vector(causal),
            "left_energy": str(energy), "h0": str(h0), "tail_factor": str(tail)}


def _mapped_pole(a, d, period, pole):
    u, v = map(Q, pole)
    c = _scale(period)
    if u >= 0 or any(_pole_residual(a, u, v)):
        raise ValueError("expected a left half-plane pole")
    den = (c-u)**2 + v*v
    x, y = (c*c-u*u-v*v) / den, 2*c*v / den
    margin = 1 - x*x - y*y
    residual = _pole_residual(d, x, y)
    if any(residual) or margin <= 0 or margin != -4*c*u / den:
        raise ValueError("pole map residual")
    return {"s": vector([u, v]), "z": vector([x, y]),
            "margin": str(margin), "residual": vector(residual)}


def _map_record(name, a, period, poles=()):
    a, period = list(map(Q, a)), Q(period)
    analog = routh(a)
    d = tustin(a, period)
    inverse = inverse_tustin(d, period)
    residual = [p - q for p, q in zip(inverse, a)]
    if any(residual):
        raise ValueError("nonzero bilinear residual")
    return {"kind": "tustin", "id": name, "analog": vector(a), "period": str(period),
            "routh": analog, "digital": vector(d), "jury": jury(d),
            "inverse": vector(inverse), "residual": vector(residual), "allpass": allpass(d),
            "poles": [_mapped_pole(a, d, period, pole) for pole in poles],
            "warp": [warp(period, t) for t in ("-3", "-1/2", "0", "1/3", "1", "5/2")]}


def _cases():
    yield "first-order", [2, -1], None
    yield "conjugate", [8, -4, 5], None
    yield "delay-zero", [1, "-1/2", 0], None
    yield "six-stage", step_up(["2/3", "-1/3", "3/5", "1/7", "-2/5", "1/8"]), None
    yield "close-inside", [1000000, -999999], None
    yield "unit-positive", [2, -3, 1], (1, 0)
    yield "unit-negative", [1, 1], (-1, 0)
    yield "unit-pair", [5, -6, 5], ("3/5", "4/5")
    yield "outside-real", [4, -5], ("5/4", 0)
    yield "outside-late", [8, -14, 3], ("3/2", 0)
    yield "outside-pair", [4, -8, 5], (1, "1/2")


def _maps():
    yield "low-pass", [1, 3], "1/4", [(-3, 0)]
    yield "damped", [1, 2, 5], "1/12", [(-1, 2), (-1, -2)]
    yield "cubic", [1, 2, 2, 1], "3/5", [(-1, 0)]
    yield "quartic", [1, 10, 35, 50, 24], "2/3", [(-k, 0) for k in range(1, 5)]
    # Start in the other direction, including a rational fifth-order example.
    d = step_up(["1/4", "-3/4", "2/7", "1/9", "-5/8"])
    yield "inverse-design", inverse_tustin(d, "1/2"), "1/2"
    yield "sextic", [1, 6, 15, 20, 15, 6, 1], "1/8", [(-1, 0)]


def records():
    return ([_schur_record(*case) for case in _cases()] +
            [_map_record(*case) for case in _maps()] + [noncausal(2)])


def _read(values, lower=2, upper=9):
    if type(values) is not list or not lower <= len(values) <= upper:
        raise ValueError("invalid rational vector")
    for v in values:
        if (type(v) is not str or len(v) > 72 or
                not fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", v) or str(Q(v)) != v):
            raise ValueError("invalid rational")
    return values


def verify(record):
    """Recompute the full certificate from its declared polynomial."""
    if type(record) is not dict or type(record.get("id")) is not str:
        raise ValueError("missing id")
    try:
        name = record["id"]
        if record["kind"] == "schur":
            pole = _read(record["pole"], 2, 2) if "pole" in record else None
            expected = _schur_record(name, _read(record["a"]), pole)
        elif record["kind"] == "noncausal":
            _read([record["pole"]], 1, 1)
            expected = noncausal(record["pole"])
        elif record["kind"] == "tustin":
            _read([record["period"]], 1, 1)
            if type(record["poles"]) is not list or len(record["poles"]) > 8:
                raise ValueError("invalid pole list")
            poles = [_read(point["s"], 2, 2) for point in record["poles"]]
            expected = _map_record(name, _read(record["analog"]), record["period"], poles)
        else:
            raise ValueError("unknown kind")
    except (KeyError, TypeError, ArithmeticError) as exc:
        raise ValueError("invalid input") from exc
    if record != expected:
        raise ValueError("incorrect stability certificate")
