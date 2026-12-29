"""Positive binary32 operations in SI units, certified by rational rounding cells."""

from fractions import Fraction as Q
from re import fullmatch


INF = 0x7f800000
A, X = Q(1, 10**7), Q(1, 10**8)
TINY_X = A / 2**22
R0, R, GAMMA = A, Q(8, 10**9), Q(1)
P0 = Q(128_000)
LOWER = P0 - Q(1, 64)


def _require(ok, field):
    if not ok:
        raise ValueError(f"invalid binary32 witness at {field}")


def _round_word(x):
    """Round a non-negative rational to nearest, ties to even, including gradual underflow."""
    _require(type(x) in (int, Q) and x >= 0, "operand")
    if x == 0:
        return 0
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2)**exponent:
        exponent -= 1
    exponent = max(-126, exponent)
    # Fraction.__round__ returns an integer. A carry increments the exponent.
    units = round(x * Q(2)**(23 - exponent))
    return min(INF, ((exponent + 126) << 23) + units)


def _decode(word):
    if word == INF:
        return None  # Overflow can only occur at the end of a calculation.
    exponent, significand = divmod(word, 1 << 23)
    if exponent == 0:
        return Q(significand, 1 << 149)
    return ((1 << 23) + significand) * Q(2)**(exponent - 150)


def _in_cell(word, x):
    """Use neighbouring midpoints, with 2^128 as the virtual successor of max finite."""
    if word == INF:
        return 2 * x >= _decode(INF - 1) + 2**128
    centre = _decode(word)
    left = centre + _decode(word - 1) if word else 0
    right = centre + (_decode(word + 1) if word + 1 < INF else 2**128)
    return left < 2 * x < right or (word % 2 == 0 and 2 * x in (left, right))


def _seventh(step, name, base):
    square = step(name + "2", base * base)
    cube = step(name + "3", square * base)
    fourth = step(name + "4", square * square)
    step(name + "7", cube * fourth)


def _separate_powers(step):
    a = step("a", A)
    x = step("x", X)
    _seventh(step, "a", a)
    _seventh(step, "x", x)
    _seventh(step, "inverse", step("inverse", 1 / a))
    _seventh(step, "y", step("y", x / a))


def _ratio_underflow(step):
    a = step("a", A)
    x = step("x", TINY_X)
    _seventh(step, "y", step("y", x / a))


def _pore_balance(step):
    r0 = step("r0", R0)
    r = step("r", R)
    twice_gamma = step("twice_gamma", 2 * step("gamma", GAMMA))
    step("cap", twice_gamma / r)
    ratio = step("ratio", r0 / r)
    cube = step("cube", step("square", ratio * ratio) * ratio)
    step("gas", step("p0", P0) * cube)
    step("gas_lower", step("p0_lower", LOWER) * cube)


def _record(operations, **exact):
    bits = {}

    def step(name, x):
        word = _round_word(x)
        bits[name] = f"0x{word:08x}"
        return _decode(word)

    operations(step)
    return {"exact": {name: str(q) for name, q in exact.items()}, "bits": bits}


def witnesses():
    return {
        "separate_powers": _record(
            _separate_powers, a=A, x=X, a4=A**4, a7=A**7, x7=X**7,
            inverse7=(1 / A)**7, y7=(X / A)**7),
        "ratio_underflow": _record(
            _ratio_underflow, a=A, x=TINY_X, y=TINY_X / A, y7=(TINY_X / A)**7),
        "pore_balance": _record(
            _pore_balance, r0=R0, r=R, gamma=GAMMA, p0=P0, p0_lower=LOWER,
            cap=2 * GAMMA / R, gas=P0 * (R0 / R)**3, gas_lower=LOWER * (R0 / R)**3),
    }


def _replay(record, operations, **exact):
    _require(type(record) is dict and record.keys() == {"exact", "bits"}, "case")
    _require(record["exact"] == {name: str(q) for name, q in exact.items()}, "exact")
    bits = record["bits"]
    _require(type(bits) is dict, "bits")
    values = {}

    def step(name, x):
        code = bits.get(name)
        _require(type(code) is str and fullmatch(r"0x[0-9a-f]{8}", code), name)
        word = int(code, 16)
        _require(word <= INF and _in_cell(word, x), name)
        values[name] = _decode(word)
        return values[name]

    operations(step)
    _require(bits.keys() == values.keys(), "trace fields")
    return values


def verify_witnesses(data):
    """Check the exact SI cases, every rounding cell and the resulting misclassifications."""
    _require(type(data) is dict and data.keys() == {
        "separate_powers", "ratio_underflow", "pore_balance"}, "cases")
    powers = _replay(
        data["separate_powers"], _separate_powers, a=Q(1, 10**7), x=Q(1, 10**8),
        a4=Q(1, 10**28), a7=Q(1, 10**49), x7=Q(1, 10**56),
        inverse7=10**49, y7=Q(1, 10**7))
    _require(powers["a4"] >= Q(1, 2**126), "normal fourth power")
    _require(powers["x7"] == powers["a7"] == 0, "indeterminate quotient")
    _require(powers["inverse7"] is None, "reciprocal overflow")
    _require(_in_cell(0x33d6bf95, Q(1, 10**7)) and
             powers["y7"] == _decode(0x33d6bf97), "direct ratio error")

    tiny = _replay(
        data["ratio_underflow"], _ratio_underflow, a=Q(1, 10**7),
        x=Q(1, 10**7 * 2**22), y=Q(1, 2**22), y7=Q(1, 2**154))
    _require(tiny["y"] == Q(1, 2**22) and tiny["y7"] == 0, "direct underflow")

    # At 8 nm, reducing the initial pressure by 1/64 Pa lowers the exact
    # gas pressure by (100/8)^3 / 64 Pa. The rounded comparison reverses.
    pressure = _replay(
        data["pore_balance"], _pore_balance, r0=Q(100, 10**9), r=Q(8, 10**9),
        gamma=1, p0=128_000, p0_lower=Q(8_191_999, 64),
        cap=250_000_000, gas=250_000_000, gas_lower=250_000_000 - Q(15625, 512))
    _require(pressure["cap"] == 250_000_000 and pressure["gas"] == 250_000_064,
             "lost equilibrium")
    _require(pressure["gas_lower"] == 250_000_032 > pressure["cap"], "sign reversal")
