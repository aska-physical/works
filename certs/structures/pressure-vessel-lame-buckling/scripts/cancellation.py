"""A binary32 cancellation witness with no dependence on host arithmetic modes."""

from fractions import Fraction


def _round_integer(value):
    """Round a positive integer in the witness range to 24 significant bits."""
    if type(value) is not int or not 0 < value < 1 << 126:
        raise ValueError("expected a positive integer in range")
    spacing = 1 << max(0, value.bit_length() - 24)
    quotient, remainder = divmod(value, spacing)
    if 2 * remainder > spacing or (2 * remainder == spacing and quotient % 2):
        quotient += 1
    rounded = quotient * spacing
    exponent = rounded.bit_length() - 1
    significand = (rounded << 23) >> exponent
    word = ((exponent + 127) << 23) | (significand - (1 << 23))
    return rounded, f"{word:08x}"


def generate():
    words = {}

    def record(name, value):
        rounded, words[name] = _round_integer(value)
        return rounded

    a = record("a", 70000)
    b = record("b", 70007)
    aa = record("a_squared", a * a)
    bb = record("b_squared", b * b)
    naive = record("naive", bb - aa)
    difference = record("difference", b - a)
    total = record("sum", b + a)
    factored = record("factored", difference * total)
    exact = b * b - a * a
    return {
        "a": a, "b": b, "words": words, "exact": exact,
        "naive": naive, "factored": factored,
        "relative_error": str(Fraction(naive - exact, exact)),
    }


def _decode(word):
    """Unpack a positive normal word as an exact rational."""
    significand = (1 << 23) + (word & 0x7fffff)
    return significand * Fraction(2) ** ((word >> 23) - 127 - 23)


def _check_rounding(token, target):
    """Certify rounding independently using midpoints to both neighbours."""
    if (type(token) is not str or len(token) != 8
            or any(c not in "0123456789abcdef" for c in token)):
        raise ValueError("invalid binary32 encoding")
    word = int(token, 16)
    if not 0x00800000 < word < 0x7f7fffff:
        raise ValueError("expected positive normal neighbours")
    result = _decode(word)
    lower = _decode(word - 1) + result
    upper = result + _decode(word + 1)
    twice = 2 * target
    if not lower <= twice <= upper or (word % 2 and twice in (lower, upper)):
        raise ValueError("incorrect nearest-even rounding")
    return result


def verify(data):
    integers = {"a", "b", "exact", "naive", "factored"}
    if (type(data) is not dict or set(data) != integers | {"words", "relative_error"}
            or any(type(data[k]) is not int for k in integers)):
        raise ValueError("invalid cancellation witness")
    words = data["words"]
    steps = {"a", "b", "a_squared", "b_squared", "naive", "difference", "sum", "factored"}
    if type(words) is not dict or set(words) != steps:
        raise ValueError("incomplete binary32 trace")
    a = _check_rounding(words["a"], data["a"])
    b = _check_rounding(words["b"], data["b"])
    if a != data["a"] or b != data["b"] or a != 70000 or (b - a) / a != Fraction(1, 10000):
        raise ValueError("incorrect radii or thickness ratio")
    aa = _check_rounding(words["a_squared"], a**2)
    bb = _check_rounding(words["b_squared"], b**2)
    naive = _check_rounding(words["naive"], bb - aa)
    difference = _check_rounding(words["difference"], b - a)
    total = _check_rounding(words["sum"], b + a)
    factored = _check_rounding(words["factored"], difference * total)
    exact = b**2 - a**2
    if (naive, factored, exact) != (data["naive"], data["factored"], data["exact"]):
        raise ValueError("inconsistent denominators")
    error = (naive - exact) / exact
    if factored != exact or error <= Fraction(7000, 1 << 24) or str(error) != data["relative_error"]:
        raise ValueError("cancellation error bound failed")
