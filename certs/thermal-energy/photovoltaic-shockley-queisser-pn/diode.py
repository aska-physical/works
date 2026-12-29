"""Illuminated junction certificates, in V, A/cm², W/cm² and Ω cm²."""

from copy import deepcopy
from fractions import Fraction as F
from re import fullmatch


THEOREMS = (
    "Illuminated junction balance, terminal power and circuit limits",
    "Strict fill-factor bound and loss with increasing series resistance",
    "Tenfold series resistance halves the peak power of the interpolated curve",
    "A tenfold resistance change can halve the smooth Shockley peak",
    "Shunt leakage bounds the voltage and collapses the available power",
    "Zero series resistance precludes crossing the cell's own shunt threshold",
)
COUNTEREXAMPLES = (
    "A cell below its measured characteristic resistance can still supply power",
)

STEP = F(18, 1000)
DARK = F(1, 10**12)
LIGHT = DARK * (2**35 - 1) + 35 * STEP / 1000
SHUNT = F(1000)
LOG_BOUNDS = (F(69, 100), F(7, 10))
SHORT_INDICES = (0, 1, 2, 4, 7, 11, 14, 19, 20)
# Pairs of open- and short-circuit indices, with and without series loss.
SHUNT_TESTS = ((35, 0), (34, 0), (32, 0), (18, 0), (9, 0), (5, 0), (2, 0), (18, 9))


def _current(k, shunt):
    return LIGHT - DARK * (2**k - 1) - STEP * k / shunt


def _point(k, series, shunt):
    current = _current(k, shunt)
    voltage = k * STEP - current * series
    return dict(k=k, voltage=voltage, current=current, power=current * voltage)


def _peak(series):
    peak = max((_point(k, series, SHUNT) for k in range(36)), key=lambda p: p["power"])
    # A tangent to the inverse junction curve gives a quadratic power bound.
    slopes = [STEP / (DARK * 2**peak["k"] * log + STEP / SHUNT) for log in LOG_BOUNDS]
    peak["ceiling"] = peak["power"] + max(
        (peak["voltage"] - (series + s) * peak["current"])**2 / (4 * (series + s))
        for s in slopes
    )
    return peak


def generate():
    nodes = [dict(exponential=2**k, junction=k * STEP, current=_current(k, SHUNT))
             for k in range(36)]
    series = []
    for h in SHORT_INDICES:
        jsc = _current(h, SHUNT)
        r = STEP * h / jsc
        peak = _peak(r)
        box = STEP * 35 * jsc
        ff = peak["power"] / box
        loss = series[0]["ff"] - ff if series else F(0)
        series.append(dict(rs=r, jsc=jsc, peak=peak, ff=ff, ff_loss=loss,
                           ff_ceiling=peak["ceiling"] / box))

    # Solve 2 P_33(10 r) = P_31(r) for r before checking maximality.
    a, b = _current(31, SHUNT), _current(33, SHUNT)
    half = STEP * (66 * b - 31 * a) / (20 * b**2 - a**2)
    defects = []
    for r in (F(1), half, F(21, 20)):
        nominal, damaged = _peak(r), _peak(10 * r)
        defects.append(dict(rs=r, nominal=nominal, damaged=damaged,
                            ratio_lower=damaged["power"] / nominal["ceiling"],
                            ratio_upper=damaged["ceiling"] / nominal["power"]))

    shunts = []
    for n, h in SHUNT_TESTS:
        voc = STEP * n
        shunt = voc / (LIGHT - DARK * (2**n - 1))
        jsc = _current(h, shunt)
        r = STEP * h / jsc
        point = _point((h + n) // 2, r, shunt)
        bound = (LIGHT * shunt)**2 / (4 * (r + shunt))
        shunts.append(dict(rs=r, rsh=shunt, voc=voc, jsc=jsc, point=point,
                           power_ceiling=bound))
    return dict(step=STEP, j0=DARK, jph=LIGHT, rsh=SHUNT, voc=STEP * 35,
                log_lower=LOG_BOUNDS[0], log_upper=LOG_BOUNDS[1],
                nodes=nodes, series=series, defects=defects, shunts=shunts)


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _read(row, names, other=""):
    _require(type(row) is dict and row.keys() == set(names.split() + other.split()),
             f"expected {names} {other}")
    for key in names.split():
        text = row[key]
        _require(type(text) is str and fullmatch(r"-?[0-9]+/[1-9][0-9]*", text), key)
        value = F(text)
        _require(text == f"{value.numerator}/{value.denominator}", key)
        yield value


def _rows(rows, count):
    _require(type(rows) is list and len(rows) == count, f"expected {count} rows")
    return rows


def _balance(k, voltage, current, r, shunt):
    _require(voltage + r * current == STEP * k, "junction voltage")
    # Check the implicit terminal equation after clearing the shunt denominator.
    _require((LIGHT - current) * shunt == DARK * ((1 << k) - 1) * shunt
             + voltage + current * r, "illuminated current balance")


def _verify_peak(peak, r, nodes, logs, interpolate=False):
    v, j, p, upper = _read(peak, "voltage current power ceiling", "k")
    k = peak["k"]
    _require(type(k) is int and 0 < k < 35, "interior peak")
    _balance(k, v, j, r, SHUNT)
    _require(p == v * j > 0 and j > 0, "peak power")
    for i, (u, current) in enumerate(nodes):
        _require(i == k or p + r * current**2 > u * current, "unique sampled maximum")
        if interpolate and abs(i - k) == 1:
            # Derivative of J V(J) on each adjacent chord at the shared knot.
            slope = (u - r * current - v) / (current - j)
            _require((i - k) * (v + j * slope) > 0, "interpolated maximum")
    # A concave residual in the slope magnitude has its minimum at an endpoint.
    residuals = []
    for log in logs:
        s = 1 / (1 / SHUNT + DARK * (1 << k) * log / STEP)
        residuals.append(4 * (r + s) * (upper - p) - (v - j * (r + s))**2)
    _require(min(residuals) == 0 and p < upper, "smooth power enclosure")
    return p, upper


def _verify_series(rows, nodes, voc, logs):
    previous_r, previous_ff = -1, 1
    for h, row in zip(SHORT_INDICES, _rows(rows, len(SHORT_INDICES))):
        r, jsc, ff, loss, upper = _read(row, "rs jsc ff ff_loss ff_ceiling", "peak")
        _balance(h, F(0), jsc, r, SHUNT)
        _require(previous_r < r and jsc > 0, "series sweep order")
        p, ceiling = _verify_peak(row["peak"], r, nodes, logs)
        _require(p == voc * jsc * ff and ceiling == voc * jsc * upper, "fill factor")
        _require(0 < ff < upper < previous_ff, "strict smooth fill-factor loss")
        if h == 0:
            reference = ff
        _require(ff + loss == reference, "sampled fill-factor loss")
        previous_r, previous_ff = r, ff


def _verify_defects(rows, nodes, logs):
    for i, row in enumerate(_rows(rows, 3)):
        r, low, high = _read(row, "rs ratio_lower ratio_upper", "nominal damaged")
        _require(1 <= r <= F(21, 20), "resistance bracket")
        a, b = _verify_peak(row["nominal"], r, nodes, logs, i == 1)
        c, d = _verify_peak(row["damaged"], 10 * r, nodes, logs, i == 1)
        _require(low * b == c and high * a == d, "smooth power ratio")
        if i == 0:
            _require(r == 1 and 2 * low > 1, "above half")
        elif i == 1:
            _require(a == 2 * c and (row["nominal"]["k"], row["damaged"]["k"]) == (31, 33),
                     "exact half power")
            _require(F(49, 100) < low < high < F(51, 100), "smooth ratio near half")
        else:
            _require(r == F(21, 20) and 2 * high < 1, "below half")


def _verify_shunts(rows, reference):
    for (n, h), row in zip(SHUNT_TESTS, _rows(rows, len(SHUNT_TESTS))):
        r, shunt, voc, jsc, bound = _read(row, "rs rsh voc jsc power_ceiling", "point")
        _require(r >= 0 and shunt > 0 and jsc > 0, "passive parasitics")
        _balance(n, voc, F(0), r, shunt)
        _balance(h, F(0), jsc, r, shunt)
        v, j, p = _read(row["point"], "voltage current power", "k")
        k = row["point"]["k"]
        _require(type(k) is int and k == (h + n) // 2, "interior shunt test")
        _balance(k, v, j, r, shunt)
        _require(0 < v < voc < shunt * LIGHT and 0 < j < jsc, "leakage limit")
        _require(4 * bound * (shunt + r) == (LIGHT * shunt)**2 and 0 < v * j == p < bound,
                 "power bound")
        if shunt < reference / LIGHT:
            _require(voc < reference and 4 * bound < reference * LIGHT, "reference crossing")
        if h == 0:
            _require(r == 0 and voc < shunt * jsc, "zero series resistance")
        else:
            _require(shunt * jsc < voc < (r + shunt) * jsc, "measured crossing")


def verify(data):
    step, dark, light, shunt, voc, lo, hi = _read(
        data, "step j0 jph rsh voc log_lower log_upper", "nodes series defects shunts")
    _require((step, dark, light, shunt, voc) == (STEP, DARK, LIGHT, SHUNT, 35 * STEP),
             "junction inputs")
    # Bound log(2) by two terms of twice atanh(1/3) and a geometric tail.
    partial = 2 * (F(1, 3) + F(1, 81))
    tail = F(2, 5 * 3**5) / (1 - F(1, 9))
    _require((lo, hi) == LOG_BOUNDS and lo < partial < partial + tail < hi, "log bounds")
    nodes = []
    exponential = 1
    for k, node in enumerate(_rows(data["nodes"], 36)):
        u, j = _read(node, "junction current", "exponential")
        _require(type(node["exponential"]) is int and node["exponential"] == exponential,
                 "exponential grid")
        _balance(k, u, j, F(0), shunt)
        nodes.append((u, j))
        exponential *= 2
    _require(nodes[0] == (0, light) and nodes[-1] == (voc, 0), "open and short circuit")
    for (_, a), (_, b), (_, c) in zip(nodes, nodes[1:], nodes[2:]):
        _require(0 < a - b < b - c, "strictly concave junction characteristic")
    _verify_series(data["series"], nodes, voc, (lo, hi))
    _verify_defects(data["defects"], nodes, (lo, hi))
    _verify_shunts(data["shunts"], voc)


def mutations(data):
    for name, path, replacement in (
        ("exponential step", ("nodes", 6, "exponential"), 63),
        ("omit diode and shunt losses", ("nodes", 1, "current"), data["nodes"][0]["current"]),
        ("omit short-circuit loss", ("series", 4, "jsc"), data["series"][0]["jsc"]),
        ("terminal voltage", ("series", 1, "peak", "voltage"), data["voc"]),
        ("unit fill factor", ("series", 3, "ff"), "1/1"),
        ("zero fill-factor loss", ("series", 2, "ff_loss"), "0/1"),
        ("inflated lower log bound", ("log_lower",), "7/10"),
        ("defect resistance", ("defects", 1, "rs"), "1/1"),
        ("missing peak shift", ("defects", 1, "damaged", "k"), 31),
        ("smooth peak at sample", ("defects", 0, "nominal", "ceiling"),
         data["defects"][0]["nominal"]["power"]),
        ("shunt power bound", ("shunts", 5, "power_ceiling"), "0/1"),
        ("shunt crossing", ("shunts", -1, "rs"), "0/1"),
    ):
        altered = deepcopy(data)
        target = altered
        for key in path[:-1]:
            target = target[key]
        target[path[-1]] = replacement
        yield name, altered
