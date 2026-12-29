"""Exact Stern–Geary coefficients and independently checked rational bounds."""

import re
from fractions import Fraction as Q

_GRID = 10**24
_SLOPES = ((60, 120), (120, 60), (90, 90))  # millivolts per decade
_CURRENTS = (Q(1, 100), Q(1, 10))  # amperes per square metre


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _series(y, n):
    """Bound log((1+y)/(1-y)) by summing n odd powers, for 0 < y < 1."""
    lower = sum(2 * y ** (2*k + 1) / (2*k + 1) for k in range(n))
    tail = 2 * y ** (2*n + 1) / ((2*n + 1) * (1 - y*y))
    return lower, lower + tail


def _ln_bounds():
    # 10 = 2^3 * (5/4). Round the combined bounds outwards.
    u, v = _series(Q(1, 3), 28)
    w, z = _series(Q(1, 9), 28)
    low = (3*u + w) * _GRID
    high = (3*v + z) * _GRID
    return Q(low // 1, _GRID), Q(-(-high // 1), _GRID)


def _case(a, c, current, low, high):
    # Store coefficients of the common logarithm factor before evaluation.
    derivative = current * (1/a + 1/c)
    b = a*c / (a + c)
    resistance = b / current
    return {
        "beta_a_V_per_decade": str(a),
        "beta_c_V_per_decade": str(c),
        "i_corr_A_per_m2": str(current),
        "harmonic_mean_V_per_decade": str(2*b),
        "derivative_over_ln_10": str(derivative),
        "B_times_ln_10": str(b),
        "Rp_times_ln_10": str(resistance),
        "derivative_A_per_m2_per_V": [str(derivative * low), str(derivative * high)],
        "B_V": [str(b / high), str(b / low)],
        "Rp_ohm_m2": [str(resistance / high), str(resistance / low)],
    }


def generate():
    """Generate six cases on one area basis, with SI units throughout."""
    low, high = _ln_bounds()
    cases = [
        _case(Q(a, 1000), Q(c, 1000), current, low, high)
        for a, c in _SLOPES for current in _CURRENTS
    ]
    return {"ln_10": [str(low), str(high)], "cases": cases}


def _rational(value):
    _require(type(value) is str and
             re.fullmatch(r"[1-9][0-9]{0,79}(/[1-9][0-9]{0,79})?", value),
             "expected a positive rational")
    q = Q(value)
    _require(str(q) == value, "unreduced fraction")
    return q


def _pair(value):
    _require(type(value) is list and len(value) == 2, "expected a pair of bounds")
    low, high = map(_rational, value)
    _require(low < high, "bounds must increase strictly")
    return low, high


def _check_ln(low, high):
    # Independent range reduction: 10 = 3^2 * (10/9). Use Horner's rule
    # and bound each omitted denominator below by one.
    _require(_GRID % low.denominator == 0 and (high - low) * _GRID == 1,
             "incorrect enclosure grid")
    total = error = Q(0)
    terms = 48
    for weight, m in ((2, 2), (1, 19)):
        polynomial = Q(0)
        for k in reversed(range(terms)):
            polynomial = Q(1, 2*k + 1) + polynomial / (m*m)
        total += 2 * weight * polynomial / m
        error += Q(2 * weight, m ** (2*terms - 1) * (m*m - 1))
    _require(low < total < total + error < high, "invalid ln(10) enclosure")


_FIELDS = {
    "beta_a_V_per_decade", "beta_c_V_per_decade", "i_corr_A_per_m2",
    "harmonic_mean_V_per_decade", "derivative_over_ln_10", "B_times_ln_10",
    "Rp_times_ln_10", "derivative_A_per_m2_per_V", "B_V", "Rp_ohm_m2",
}


def verify(record):
    """Check the series, balance identities and both ends of each interval."""
    _require(type(record) is dict and record.keys() == {"ln_10", "cases"},
             "invalid Stern–Geary certificate")
    low, high = _pair(record["ln_10"])
    _check_ln(low, high)
    rows = record["cases"]
    expected = [(u, v, i) for u, v in _SLOPES for i in _CURRENTS]
    _require(type(rows) is list and len(rows) == len(expected), "missing or extra case")
    coefficients = {}
    for row, inputs in zip(rows, expected):
        _require(type(row) is dict and row.keys() == _FIELDS, "invalid case fields")
        a = _rational(row["beta_a_V_per_decade"])
        c = _rational(row["beta_c_V_per_decade"])
        i = _rational(row["i_corr_A_per_m2"])
        _require((1000*a, 1000*c, i) == inputs, "unexpected polarisation inputs")
        d = _rational(row["derivative_over_ln_10"])
        b = _rational(row["B_times_ln_10"])
        r = _rational(row["Rp_times_ln_10"])
        h = _rational(row["harmonic_mean_V_per_decade"])
        _require(d*a*c == i*(a + c), "incorrect zero-bias derivative")
        _require(d*r == 1 and i*r == b, "incorrect inverse or product")
        _require(h/a + h/c == 2 and h == 2*b, "incorrect harmonic mean")
        dl, dh = _pair(row["derivative_A_per_m2_per_V"])
        bl, bh = _pair(row["B_V"])
        rl, rh = _pair(row["Rp_ohm_m2"])
        _require(dl/d == low and dh/d == high, "incorrect derivative bounds")
        _require(rl*dh == rh*dl == 1, "incorrect resistance bounds")
        _require(rl*i == bl and rh*i == bh, "incorrect B bounds")
        coefficients[a, c, i] = b, r, d
    for (a, c, i), values in coefficients.items():
        _require(values == coefficients[c, a, i], "slope exchange changed the result")
