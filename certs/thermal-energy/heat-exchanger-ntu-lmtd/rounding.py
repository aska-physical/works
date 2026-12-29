"""A counter-flow cancellation witness. All temperatures are in kelvin.

NTU = ntu_log_multiplier * ln(1/X) for the unequal case. No numerical
logarithm is needed, even to decide the correctly rounded mean.
"""

from fractions import Fraction


def _word(value):
    """Encode zero or a positive normal binary32, rounding ties to even."""
    if value == 0:
        return "0x00000000"
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    if value < Fraction(2) ** exponent:
        exponent -= 1
    significand = round(value * Fraction(2) ** (23 - exponent))
    if value < 0 or not -126 <= exponent <= 127:
        raise ValueError("outside the normal positive range")
    # Subtract the implicit leading bit. A carry increments the exponent.
    bits = ((127 + exponent) << 23) + (significand - (1 << 23))
    if bits >= 0x7f800000:
        raise ValueError("rounded result overflowed")
    return f"0x{bits:08x}"


def _normal(word):
    """Recover the exact dyadic value of a positive normal word."""
    exponent, mantissa = divmod(int(word, 16), 1 << 23)
    if not 0 < exponent < 255:
        raise ValueError("expected a positive normal word")
    return ((1 << 23) + mantissa) * Fraction(2) ** (exponent - 127 - 23)


def build():
    delta = Fraction(1, 1 << 21)
    ratio = 1 - delta / 40
    x = 20 / (20 + delta)
    epsilon = (1 - x) / (1 - ratio * x)
    duty = epsilon * (360 - 300)
    hot_out = 360 - duty
    cold_out = 300 + duty * ratio
    gap_1, gap_2 = 360 - cold_out, hot_out - 300
    a, b = _word(gap_1), _word(gap_2)
    first, second = _normal(a), _normal(b)
    difference, quotient = _word(first - second), _word(first / second)
    if _normal(quotient) != 1 or difference != _word(0):
        raise ValueError("the witness requires identical rounded inputs")
    # Equal positive normal operands subtract to zero and divide to one.
    # ln(1) is exactly zero, so the final division signals invalid operation.
    return {
        "delta": str(delta),
        "hot_in": "360", "hot_out": str(hot_out), "hot_rate": "1",
        "cold_in": "300", "cold_out": str(cold_out), "cold_rate": str(1 / ratio),
        "duty": str(duty), "epsilon": str(epsilon),
        "X": str(x), "ntu_log_multiplier": str(1 / (1 - ratio)),
        "gap_1": str(gap_1), "gap_2": str(gap_2),
        "rounded_gap_1": a, "rounded_gap_2": b,
        "rounded_difference": difference, "rounded_ratio": quotient,
        "rounded_log_ratio": _word(0), "naive_lmtd": "NaN",
        "rounded_lmtd": b,
        "balanced_ntu": str(epsilon / (1 - epsilon)),
        "balanced_lmtd": str(gap_2),
    }


def verify(record):
    """Check the heat balances and rounding cells independently of _word."""
    binary = {
        "rounded_gap_1": "0x41a00000", "rounded_gap_2": "0x41a00000",
        "rounded_difference": "0x00000000", "rounded_ratio": "0x3f800000",
        "rounded_log_ratio": "0x00000000", "naive_lmtd": "NaN",
        "rounded_lmtd": "0x41a00000",
    }
    physical = {
        "hot_in", "cold_in", "hot_out", "cold_out", "hot_rate", "cold_rate",
        "duty", "epsilon", "X", "ntu_log_multiplier", "gap_1", "gap_2",
        "delta", "balanced_ntu", "balanced_lmtd",
    }
    if type(record) is not dict or set(record) != physical | binary.keys():
        raise ValueError("unexpected rounding fields")
    if any(type(v) is not str for v in record.values()):
        raise ValueError("expected canonical text fields")
    if any(record[k] != v for k, v in binary.items()):
        raise ValueError("incorrect binary32 result")
    try:
        p = {k: Fraction(record[k]) for k in physical}
    except ZeroDivisionError as error:
        raise ValueError("invalid rational") from error
    if any(str(v) != record[k] for k, v in p.items()):
        raise ValueError("non-canonical rational")

    h, c, q = p["hot_in"], p["cold_in"], p["duty"]
    a, b = p["gap_1"], p["gap_2"]
    if (h, c, p["hot_rate"], q, p["delta"]) != (360, 300, 1, 40, Fraction(1, 2**21)):
        raise ValueError("changed operating point")
    if not (q == h - p["hot_out"] == p["cold_rate"] * (p["cold_out"] - c)
            == p["epsilon"] * (h - c)
            and a == h - p["cold_out"] == b + p["delta"]
            and b == p["hot_out"] - c and p["cold_rate"] > 1):
        raise ValueError("invalid stream balance")
    r = 1 / p["cold_rate"]
    if not (p["X"] * a == b and p["ntu_log_multiplier"] * (1 - r) == 1
            and p["epsilon"] * (1 - r * p["X"]) == 1 - p["X"]):
        raise ValueError("inconsistent counter-flow factor")

    # Decode the claimed word and its neighbours within this binade.
    # For a > b > 0, integrating 1/t from b to a gives
    # (a-b)/a < ln(a/b) < (a-b)/b, hence b < L < a. The entire
    # interval lies strictly inside a single nearest-rounding cell.
    word = int(binary["rounded_lmtd"], 16)
    exponent, mantissa = divmod(word, 1 << 23)
    unit = Fraction(2) ** (exponent - 127 - 23)
    centre = ((1 << 23) + mantissa) * unit
    if not (centre - unit / 2 < b < a < centre + unit / 2):
        raise ValueError("failed LMTD rounding enclosure")

    # With equal rates the same duty makes the two gaps exactly equal.
    n = p["balanced_ntu"]
    if not (q == n * b and b == h - (c + q) == p["balanced_lmtd"]
            and p["epsilon"] * (1 + n) == n):
        raise ValueError("incorrect balanced-flow control")
