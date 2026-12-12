"""Two sign reversals in the single-precision receptance test.

All inputs are dyadic and fit in binary32. Each arithmetic operation rounds
separately to nearest, ties to even. There is no fused multiply-add.
"""

from fractions import Fraction as F


STIFFNESS = 16384  # N/mm
GAIN = 2048  # N/mm²
DAMPING = F(1, 256)
CASES = (  # Frequency ratio and depth in mm
    (F(2051, 2048), F(12783409, 134217728)),
    (F(2057, 2048), F(265057, 4194304)),
)


def binary32(value):
    """Return the finite rounded value as a rational, identifying both zeros."""
    if type(value) not in (int, F):
        raise TypeError("exact input required")
    if value < 0:
        return -binary32(-value)
    if value == 0:
        return F(0)
    # The bit-length difference may overestimate floor(log2(value)) by one.
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    if value < F(2) ** exponent:
        exponent -= 1
    step = F(2) ** (max(-126, exponent) - 23)
    units = value / step
    whole, remainder = divmod(units.numerator, units.denominator)
    if 2 * remainder > units.denominator or (
        2 * remainder == units.denominator and whole % 2 == 1
    ):
        whole += 1
    result = whole * step
    if result >= 2**128:
        raise OverflowError("binary32 overflow")
    return result


def _trace(r, b):
    q = binary32
    t = {}
    t["r_squared"] = q(r * r)
    t["x"] = q(t["r_squared"] - 1)
    t["twice_damping"] = q(2 * DAMPING)
    t["y"] = q(t["twice_damping"] * r)
    t["x_squared"] = q(t["x"] * t["x"])
    t["y_squared"] = q(t["y"] * t["y"])
    t["sum"] = q(t["x_squared"] + t["y_squared"])
    t["denominator"] = q(STIFFNESS * t["sum"])
    t["minus_real"] = q(t["x"] / t["denominator"])
    t["twice_gain"] = q(2 * GAIN)
    t["gain_depth"] = q(t["twice_gain"] * b)
    t["ratio"] = q(t["gain_depth"] * t["minus_real"])
    return t


def _record(r, b, trace):
    x, y = r * r - 1, 2 * DAMPING * r
    denominator = STIFFNESS * (x * x + y * y)
    load = 2 * GAIN * b * x
    return {
        "stiffness": STIFFNESS, "cutting_gain": GAIN, "damping": str(DAMPING),
        "frequency_ratio": str(r), "depth": str(b),
        "exact_denominator": str(denominator),
        "exact_ratio": str(load / denominator),
        "exact_margin": str(denominator - load),
        "margin_with_rounded_denominator": str(trace["denominator"] - load),
        "binary32": {key: str(value) for key, value in trace.items()},
    }


def witnesses():
    return [_record(r, b, _trace(r, b)) for r, b in CASES]


def _nearest(value, candidate):
    """Check both neighbour midpoints independently of the rounding routine.

    These certificates use only positive values strictly inside normal range.
    The spacing below a power of two is half the spacing above it.
    """
    if not F(2) ** -125 <= candidate < 2**127:
        raise ValueError("expected an interior positive normal")
    # Normalise the proposed output to a 24-bit integer significand.
    shift = 24 - candidate.numerator.bit_length()
    unit = F(2) ** (-shift) / candidate.denominator
    significand = candidate / unit
    if (candidate.denominator & (candidate.denominator - 1)
            or significand.denominator != 1):
        raise ValueError("output is not representable")
    lower = candidate - unit / (4 if significand == 2**23 else 2)
    upper = candidate + unit / 2
    if lower < value < upper:
        return
    if value in (lower, upper) and significand % 2 == 0:
        return
    raise ValueError("incorrect binary32 rounding")


def verify(records):
    if type(records) is not list or len(records) != len(CASES):
        raise ValueError("missing binary32 witnesses")
    for i, ((r, b), row) in enumerate(zip(CASES, records)):
        for value in (STIFFNESS, GAIN, DAMPING, r, b):
            _nearest(F(value), F(value))
        if (type(row) is not dict or type(row.get("stiffness")) is not int
                or type(row.get("cutting_gain")) is not int
                or type(row.get("binary32")) is not dict
                or any(type(v) is not str for v in row["binary32"].values())):
            raise ValueError("invalid witness field type")
        t = {key: F(value) for key, value in row["binary32"].items()}
        if t.get("denominator", 0) <= 0:
            raise ValueError("missing or invalid rounded denominator")
        steps = {
            "r_squared": r**2, "x": t["r_squared"] - 1,
            "twice_damping": 2 * DAMPING, "y": r * t["twice_damping"],
            "x_squared": t["x"]**2, "y_squared": t["y"]**2,
            "sum": t["x_squared"] + t["y_squared"],
            "denominator": STIFFNESS * t["sum"],
            "minus_real": t["x"] / t["denominator"],
            "twice_gain": 2 * GAIN, "gain_depth": b * t["twice_gain"],
            "ratio": t["gain_depth"] * t["minus_real"],
        }
        if steps.keys() != t.keys() or row != _record(r, b, t):
            raise ValueError("inconsistent binary32 certificate")
        for name, value in steps.items():
            _nearest(value, t[name])

        # Hold every quantity except the denominator exact. That change alone
        # must reverse the strict decision, and the full trace must preserve it.
        x = (r - 1) * (r + 1)
        if t["x"] != x or t["y"] != 2 * DAMPING * r:
            raise ValueError("input or numerator drift")
        load = 2 * GAIN * b * x
        exact = STIFFNESS * (x**2 + 4 * DAMPING**2 * r**2)
        direction = -1 if i == 0 else 1
        if not (direction * (exact - load) > 0
                and direction * (t["denominator"] - load) < 0
                and direction * (t["ratio"] - 1) > 0):
            raise ValueError("strict decision reversal missing")


def self_test():
    half = F(1, 2**24)
    small = F(1, 2**149)
    for value, expected in (
        (1 + half, 1), (1 + 3 * half, 1 + 4 * half),
        (1 - half / 2, 1), (-1 - half, -1),
        (small / 2, 0), (3 * small / 2, 2 * small),
        (2**128 - 2**104, 2**128 - 2**104),
    ):
        if binary32(value) != expected:
            raise ValueError("binary32 edge test failed")
    try:
        binary32(2**128 - 2**103)
    except OverflowError:
        pass
    else:
        raise ValueError("binary32 overflow missed")
    _nearest(1 - half / 2, F(1))
    _nearest(1 + half, F(1))
    for value, candidate in ((1 - half, F(1)), (1 + half, 1 + 2 * half)):
        try:
            _nearest(value, candidate)
        except ValueError:
            continue
        raise ValueError("invalid midpoint accepted")
    verify(witnesses())


if __name__ == "__main__":
    self_test()
