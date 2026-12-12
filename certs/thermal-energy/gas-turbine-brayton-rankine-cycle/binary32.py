"""A positive-normal binary32 trace certified using rational midpoints."""

from fractions import Fraction as Q
from re import fullmatch


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _word(q):
    """Round a positive rational to nearest, breaking ties towards even."""
    _require(q > 0, "expected positive operand")
    exponent = q.numerator.bit_length() - q.denominator.bit_length()
    if q < Q(2) ** exponent:
        exponent -= 1
    _require(-126 <= exponent <= 127, "operand outside the normal range")
    units = q * Q(2) ** (23 - exponent)
    significand, remainder = divmod(units.numerator, units.denominator)
    if 2 * remainder > units.denominator or (
            2 * remainder == units.denominator and significand % 2):
        significand += 1
    # Subtract the hidden bit. A carry advances the exponent automatically.
    return ((exponent + 127) << 23) + significand - (1 << 23)


def _value(word):
    _require(0x00800000 <= word < 0x7f800000, "expected a positive normal word")
    exponent, fraction = divmod(word, 1 << 23)
    return ((1 << 23) + fraction) * Q(2) ** (exponent - 127 - 23)


def witness():
    """Round every operation separately, including the reciprocal."""
    scale = 512
    x, y, a, b = 1230, 1643, 443, 443
    t, h, c, d = (Q(n, scale) for n in (x, y, a, b))
    turbine = d * h * (1 - 1 / t)
    compressor = (t - 1) / c
    trace = {}

    def rnd(name, before):
        word = _word(before)
        after = _value(word)
        trace[name] = dict(before=str(before), bits=f"0x{word:08x}", after=str(after))
        return after

    inputs = dict(tau=str(t), theta=str(h), eta_c=str(c), eta_t=str(d))
    rt, rh, rc, rd = (rnd(k, Q(v)) for k, v in inputs.items())
    factor = rnd("factor", rd * rh)
    drop = rnd("drop", 1 - rnd("reciprocal", 1 / rt))
    output = rnd("turbine", factor * drop)
    demand = rnd("compressor", rnd("rise", rt - 1) / rc)
    rnd("net", output - demand)
    return dict(
        inputs=inputs,
        exact=dict(turbine=str(turbine), compressor=str(compressor),
                   net=str(turbine - compressor), ceiling=str(c * d * h)),
        scaled=dict(scale=scale, numerator=(x - scale) * (a * b * y - x * scale**2),
                    denominator=a * x * scale**2),
        trace=trace,
    )


def verify_witness(record):
    """Check the exact balance and each rounding interval without calling _word."""
    _require(type(record) is dict and set(record) == {"inputs", "exact", "scaled", "trace"},
             "binary32 record fields")
    t, h, c, d = Q(615, 256), Q(1643, 512), Q(443, 512), Q(443, 512)
    inputs = dict(tau=t, theta=h, eta_c=c, eta_t=d)
    _require(record["inputs"] == {k: str(v) for k, v in inputs.items()}, "binary32 inputs")
    ceiling = c * d * h
    net = (t - 1) * (ceiling - t) / (c * t)
    compressor = (t - 1) / c
    _require(record["exact"] == dict(turbine=str(net + compressor), compressor=str(compressor),
                                     net=str(net), ceiling=str(ceiling)), "exact work")
    scaled = record["scaled"]
    _require(type(scaled) is dict and set(scaled) == {"scale", "numerator", "denominator"}
             and all(type(n) is int for n in scaled.values()), "scaled work fields")
    # Clear the four powers of the common scale in (t - 1) * (ceiling - t).
    scale = scaled["scale"]
    _require(scale == 512 and scaled["denominator"] == c * t * scale**4
             and scaled["numerator"] == net * scaled["denominator"] < 0, "scaled work")

    trace = record["trace"]
    _require(type(trace) is dict and len(trace) == 11, "binary32 trace length")

    def check(name, before):
        row = trace.get(name)
        _require(type(row) is dict and set(row) == {"before", "bits", "after"}
                 and type(row["bits"]) is str and fullmatch(r"0x[0-9a-f]{8}", row["bits"]),
                 f"invalid binary32 row for {name}")
        word = int(row["bits"], 16)
        after = _value(word)
        _require(row["before"] == str(before) and row["after"] == str(after),
                 f"inconsistent rational for {name}")
        left = _value(word - 1) + after
        right = after + _value(word + 1)
        twice = 2 * before
        _require(left < twice < right or (word % 2 == 0 and twice in (left, right)),
                 f"incorrect rounding of {name}")
        return after

    for key, value in inputs.items():
        _require(check(key, value) == value, f"inexact input {key}")
    reciprocal = check("reciprocal", 1 / t)
    drop = check("drop", 1 - reciprocal)
    turbine = check("turbine", check("factor", d * h) * drop)
    demand = check("compressor", check("rise", t - 1) / c)
    rounded = check("net", turbine - demand)
    _require(net < 0 < rounded, "missing shaft work sign reversal")
