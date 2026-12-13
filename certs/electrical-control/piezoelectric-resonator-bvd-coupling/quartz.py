"""One lossy quartz sign reversal with exactly representable SI inputs.

Use exp(jωt), Z = 1/Y and separate binary32 operations, round to nearest,
ties to even. All values in this example are finite, non-zero normals.
The series load specifies a separate, lossless frequency-pulling check.
"""

from fractions import Fraction as F
from operator import add, mul, sub, truediv


# The dimensionless unit is the numerator in the motional capacitor's reactance.
_INPUTS = {
    "one": F(1),
    "omega_rad_s": F(60_000_004),
    "C0_F": F(1, 2**38),
    "Cm_F": F(1, 2**49),
    "Lm_H": F(2_623_537, 2**24),
    "Rm_ohm": F(75),
    "CL_F": F(1, 2**36),
}

# Each row takes operands from earlier rows or the inputs. Im Y uses the
# rounded motional susceptance magnitude.
_STEPS = (
    ("XL", mul, "omega_rad_s", "Lm_H"),
    ("omega_Cm", mul, "omega_rad_s", "Cm_F"),
    ("XC", truediv, "one", "omega_Cm"),
    ("X", sub, "XL", "XC"),
    ("R2", mul, "Rm_ohm", "Rm_ohm"),
    ("X2", mul, "X", "X"),
    ("D", add, "R2", "X2"),
    ("Re_Y", truediv, "Rm_ohm", "D"),
    ("B0", mul, "omega_rad_s", "C0_F"),
    ("X_over_D", truediv, "X", "D"),
    ("Im_Y", sub, "B0", "X_over_D"),
    ("G2", mul, "Re_Y", "Re_Y"),
    ("B2", mul, "Im_Y", "Im_Y"),
    ("norm_Y2", add, "G2", "B2"),
    ("minus_Im_Z", truediv, "Im_Y", "norm_Y2"),
)


def _require(condition, reason):
    if not condition:
        raise ValueError(reason)


def _round_word(value):
    """Round a signed rational to a normal binary32 word using long division."""
    a, b = abs(value.numerator), value.denominator
    power = a.bit_length() - b.bit_length()
    if a < b * F(2)**power:
        power -= 1
    _require(a and -126 <= power <= 127, "outside normal input range")
    a <<= max(0, 23 - power)
    b <<= max(0, power - 23)
    m, rem = divmod(a, b)
    if 2 * rem > b or (2 * rem == b and m % 2):
        m += 1
    if m == 1 << 24:
        m >>= 1
        power += 1
    _require(power <= 127, "binary32 overflow")
    return ((value < 0) << 31) | ((power + 127) << 23) | (m - (1 << 23))


def _decode(word):
    """Read a normal binary32 word as an exact rational."""
    exponent = (word >> 23) & 255
    _require(0 < exponent < 255, "expected a normal binary32 word")
    mantissa = (1 << 23) + (word & 0x7fffff)
    return (-1 if word >> 31 else 1) * mantissa * F(2)**(exponent - 150)


def _in_cell(value, word):
    """Check the two adjacent midpoints independently of the rounding routine."""
    centre = _decode(word)
    left, right = sorted((_decode(word - 1), _decode(word + 1)))
    low, high = left + centre, centre + right
    return low < 2 * value < high or (word % 2 == 0 and 2 * value in (low, high))


def _trace(words=None):
    """Generate words, or validate a supplied transcript using rounding cells."""
    values, trace = {}, {}

    def step(key, value):
        if words is None:
            word = _round_word(value)
        else:
            token = words.get(key)
            _require(isinstance(token, str) and len(token) == 8, "missing word for " + key)
            word = int(token, 16)
            _require(f"{word:08x}" == token and 0 <= word < 2**32, "invalid word")
            _require(_in_cell(value, word), "incorrect rounding of " + key)
        values[key] = _decode(word)
        trace[key] = f"{word:08x}"

    for name, exact in _INPUTS.items():
        step(name, exact)
        _require(values[name] == exact, "input conversion error")
    for name, op, left, right in _STEPS:
        step(name, op(values[left], values[right]))
    # Negation changes only the sign bit.
    step("Im_Z", -values["minus_Im_Z"])
    return trace, values


def _strings(values):
    return {key: str(value) for key, value in values.items()}


def witness():
    """Return a serialisable certificate with rational strings and hex words."""
    w, c0, cm = _INPUTS["omega_rad_s"], _INPUTS["C0_F"], _INPUTS["Cm_F"]
    lm, rm, cl = _INPUTS["Lm_H"], _INPUTS["Rm_ohm"], _INPUTS["CL_F"]
    x = w * lm - 1 / (w * cm)
    d = rm**2 + x**2
    g, b = rm / d, w * c0 - x / d
    s = 1 / (lm * cm)
    trace, rounded = _trace()
    return {
        "inputs": _strings(_INPUTS),
        "exact": _strings({
            "Qm_squared": lm / (cm * rm**2),
            "omega_s_squared": s,
            "omega_p_squared": s * (1 + cm / c0),
            "omega_L_squared": s * (1 + cm / (c0 + cl)),
            "X_ohm": x,
            "Im_Y_S": b,
            "Im_Z_ohm": -b / (g**2 + b**2),
        }),
        "binary32": trace,
        "rounded_Im_Z_ohm": str(rounded["Im_Z"]),
    }


def verify(record):
    """Check the exact circuit and pulling laws, then every rounded operation."""
    _require(isinstance(record, dict) and set(record) == {
        "inputs", "exact", "binary32", "rounded_Im_Z_ohm"
    }, "bad quartz certificate fields")
    _require(record["inputs"] == _strings(_INPUTS), "unexpected quartz design")
    w, c0, cm = _INPUTS["omega_rad_s"], _INPUTS["C0_F"], _INPUTS["Cm_F"]
    lm, rm, cl = _INPUTS["Lm_H"], _INPUTS["Rm_ohm"], _INPUTS["CL_F"]
    # Compute Z directly as (R+jX) / (1+jωC0(R+jX)).
    x = (w**2 * lm * cm - 1) / (w * cm)
    b0 = w * c0
    d = rm**2 + x**2
    z_im = (x - b0 * d) / ((1 - b0 * x)**2 + (b0 * rm)**2)
    s = 1 / (lm * cm)
    p, loaded = s + 1 / (lm * c0), s + 1 / (lm * (c0 + cl))
    q2 = s * (lm / rm)**2
    _require(q2 > 125_000**2 and c0 / cm == 2048, "quartz regime")
    _require(s < w**2 < p and z_im > 0, "expected an inductive crystal")
    _require(s < loaded < p and 5 * (loaded - s) == p - s, "load pulling")
    _require(record["exact"] == _strings({
        "Qm_squared": q2,
        "omega_s_squared": s,
        "omega_p_squared": p,
        "omega_L_squared": loaded,
        "X_ohm": x,
        "Im_Y_S": (b0 * d - x) / d,
        "Im_Z_ohm": z_im,
    }), "incorrect exact quartz values")
    _require(isinstance(record["binary32"], dict), "missing binary32 transcript")
    trace, rounded = _trace(record["binary32"])
    _require(trace == record["binary32"], "unexpected binary32 fields")
    _require(rounded["X"] == 1 and rounded["Im_Z"] < 0, "expected sign reversal")
    _require(record["rounded_Im_Z_ohm"] == str(rounded["Im_Z"]), "rounded reactance")


if __name__ == "__main__":
    # Midpoints either side of a binade boundary and above an odd significand.
    for argument, expected, odd in (
        (1 - F(1, 2**25), 0x3f800000, 0x3f7fffff),
        (1 + F(1, 2**24), 0x3f800000, 0x3f800001),
        (1 + F(3, 2**24), 0x3f800002, 0x3f800001),
        (-1 - F(1, 2**24), 0xbf800000, 0xbf800001),
    ):
        _require(_round_word(argument) == expected and _in_cell(argument, expected),
                 "round-to-even self-test")
        _require(not _in_cell(argument, odd), "odd midpoint self-test")
    certificate = witness()
    verify(certificate)
    print("Quartz sign reversal verified, rounded Im Z =",
          certificate["rounded_Im_Z_ohm"], "ohm")
