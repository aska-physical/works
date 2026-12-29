"""Lever-rule counterexamples using only integer words and rational arithmetic.

These synthetic concentrations are solute mass fractions. The narrow corridors
are numerical stress tests, not measured phase boundaries. Each operation,
including each product before the final sum, rounds separately to nearest even.
"""

from fractions import Fraction as Q

_CASES = (
    ("narrow corridor mass drift", Q(6189993, 10**7), Q(619, 1000), Q(6190031, 10**7)),
    ("collapsed tie line", Q(61899999, 10**8), Q(619, 1000), Q(61900001, 10**8)),
)
_UNIT = 1 << 23


def _encode(x):
    """Encode zero or a positive normal value at most one."""
    if x == 0:
        return 0
    if not Q(1, 1 << 126) <= x <= 1:
        raise ValueError("outside the witness range")
    n, d = x.as_integer_ratio()
    shift = d.bit_length() - n.bit_length()
    if n << shift < d:
        shift += 1
    # x * 2**shift lies in [1, 2). Integer addition propagates a carry
    # from rounding a significand up to 2 into the biased exponent.
    significand = round(x * (_UNIT << shift))
    return (127 - shift) * _UNIT + (significand - _UNIT)


def _decode(word):
    """Recover the exact rational value, including adjacent subnormal words."""
    exponent, mantissa = divmod(word, _UNIT)
    if exponent == 0:
        return Q(mantissa, 1 << 149)
    return Q(_UNIT + mantissa, 1 << (150 - exponent))


def _generate(name, a, x, b):
    bits = {}

    def store(key, value):
        bits[key] = _encode(value)
        return _decode(bits[key])

    result = {
        "name": name, "domain": "binary32", "kind": "counterexample",
        "alpha": str(a), "bulk": str(x), "beta": str(b),
        "f_alpha": str((b - x) / (b - a)), "f_beta": str((x - a) / (b - a)),
        "bits": bits,
    }
    left = store("alpha", a)
    bulk = store("bulk", x)
    right = store("beta", b)
    width = store("width", right - left)
    if width:
        u = store("f_alpha", store("upper_gap", right - bulk) / width)
        v = store("f_beta", store("lower_gap", bulk - left) / width)
        mass = store("mass", store("left_mass", u * left) + store("right_mass", v * right))
        result["true_residual"] = str(u * a + v * b - x)
        result["mass_drift"] = str(mass - bulk)
    return result


def generate():
    return [_generate(*case) for case in _CASES]


def _nearest(word, exact, key):
    """Verify by comparing distances to adjacent words, without encoding."""
    if type(word) is not int or not 0 <= word <= 0x3F800000 or not 0 <= exact <= 1:
        raise ValueError(f"invalid binary32 word or operand at {key}")
    value = _decode(word)
    if value != exact:
        # On the non-negative half-line word order agrees with value order.
        neighbour = _decode(word + (1 if exact > value else -1))
        error = abs(value - exact)
        other = abs(neighbour - exact)
        if error > other or (error == other and word % 2):
            raise ValueError(f"incorrect nearest-even rounding at {key}")
    return value


def _verify(record, name, a, x, b):
    if type(record) is not dict or type(record.get("bits")) is not dict:
        raise ValueError("missing binary32 trace")
    fields = record.copy()
    bits = fields.pop("bits").copy()

    def check(key, value):
        return _nearest(bits.pop(key, None), value, key)

    # Independently pin the exact solution and prove both conservation laws.
    drift = name == _CASES[0][0]
    u, v = (Q(31, 38), Q(7, 38)) if drift else (Q(1, 2), Q(1, 2))
    if not (a < x < b and u + v == 1 and u * a + v * b == x):
        raise ValueError("invalid rational reference")
    expected = {
        "name": name, "domain": "binary32", "kind": "counterexample",
        "alpha": str(a), "bulk": str(x), "beta": str(b),
        "f_alpha": str(u), "f_beta": str(v),
    }
    left, bulk, right = check("alpha", a), check("bulk", x), check("beta", b)
    width = check("width", right - left)
    if drift:
        if not left < bulk < right or width != right - left:
            raise ValueError("expected distinct inputs and exact width subtraction")
        high = check("upper_gap", right - bulk)
        low = check("lower_gap", bulk - left)
        fa = check("f_alpha", high / width)
        fb = check("f_beta", low / width)
        first = check("left_mass", left * fa)
        second = check("right_mass", right * fb)
        total = check("mass", first + second)
        if (high + low != width or fa + fb != 1 or fa == u
                or fa * a + fb * b - x != Q(1, 80000000)
                or total - bulk != Q(1, 1 << 24)):
            raise ValueError("missing fraction error or one-ulp mass drift")
        expected.update(true_residual="1/80000000", mass_drift="1/16777216")
    elif not (left == bulk == right and width == 0):
        raise ValueError("expected both endpoints to round to the same word")
    if bits or fields != expected:
        raise ValueError("unexpected binary32 fields or values")


def verify(records):
    if type(records) is not list or len(records) != len(_CASES):
        raise ValueError("expected both binary32 counterexamples")
    for record, case in zip(records, _CASES):
        _verify(record, *case)


if __name__ == "__main__":
    verify(generate())
