"""A binary32 subtraction witness proved with integers and rational midpoints."""

from copy import deepcopy
from fractions import Fraction as Q

THEOREMS = (
    "The half-spacing bound for loss of a normal binary32 subtraction",
)
COUNTEREXAMPLES = (
    "Two low-voltage diode increments disappear from a binary32 current trace",
)

LIGHT, DARK = Q(1, 25), Q(1, 10**12)
STEP, SHUNT = Q(18, 1000), Q(1000)


def encode(x):
    """Round a positive normal value to nearest, breaking ties to even."""
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2) ** exponent:
        exponent -= 1
    scaled = x * Q(2) ** (23 - exponent)
    q, r = divmod(scaled.numerator, scaled.denominator)
    if 2 * r > scaled.denominator or (2 * r == scaled.denominator and q % 2):
        q += 1
    bits = ((exponent + 126) << 23) + q
    if not -126 <= exponent <= 127 or bits >= 0x7f800000:
        raise ValueError("operand outside positive normal range")
    return bits


def decode(bits):
    exponent, fraction = divmod(bits, 1 << 23)
    if not 1 <= exponent <= 254:
        raise ValueError("expected a positive normal encoding")
    return Q((1 << 23) + fraction) * Q(2) ** (exponent - 150)


def generate():
    light, dark = encode(LIGHT), encode(DARK)
    half = (decode(light) - decode(light - 1)) / 2
    last = half // decode(dark)
    subtractions = []
    for factor in (1, 3, last, last + 1):
        loss = encode(decode(dark) * factor)
        result = encode(decode(light) - decode(loss))
        subtractions.append(dict(factor=factor, loss_bits=loss, current_bits=result))
    samples = []
    for k in range(3):
        v = k * STEP
        current = LIGHT - DARK * (2**k - 1) - v / SHUNT
        samples.append(dict(millivolts=18 * k, exponential=2**k, current=current,
                            picoamps=(current * 10**12).numerator))
    return dict(photocurrent=LIGHT, saturation=DARK, shunt=SHUNT, voltage_step=STEP,
                light_bits=light, dark_bits=dark, half_spacing=half,
                subtractions=subtractions, samples=samples)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rounded(target, bits):
    """Check two adjacent midpoints without calling the rounding algorithm."""
    require(type(bits) is int, "encoding type")
    value = decode(bits)
    low, high = decode(bits - 1) + value, value + decode(bits + 1)
    require(low <= 2 * target <= high, "outside rounding interval")
    if 2 * target in (low, high):
        require(bits % 2 == 0, "odd significand at tie")
    return value


def verify(data):
    require(set(data) == {"photocurrent", "saturation", "shunt", "voltage_step",
                          "light_bits", "dark_bits", "half_spacing", "subtractions",
                          "samples"}, "precision fields")
    require((data["photocurrent"], data["saturation"], data["shunt"],
             data["voltage_step"]) == ("1/25", "1/1000000000000", "1000/1", "9/500"),
            "cell parameters")
    a, b = data["light_bits"], data["dark_bits"]
    base, unit = rounded(LIGHT, a), rounded(DARK, b)
    half = Q(1, 1 << 29)
    require(data["half_spacing"] == "1/536870912" and base - decode(a - 1) == 2 * half,
            "lower spacing")
    require(rounded(base - half, a) == base, "even lower midpoint")
    subtractions = data["subtractions"]
    require(len(subtractions) == 4, "boundary coverage")
    for row, factor in zip(subtractions, (1, 3, 1862, 1863)):
        require(set(row) == {"factor", "loss_bits", "current_bits"}
                and row["factor"] == factor, "diode factor")
        loss = rounded(unit * factor, row["loss_bits"])
        result = rounded(base - loss, row["current_bits"])
        require((loss < half) == (result == base) == (factor <= 1862),
                "cancellation threshold")
        require(row["current_bits"] == a - int(factor == 1863), "adjacent code")

    rows = data["samples"]
    require(len(rows) == 3, "sample count")
    previous = 0
    for row, mv, e in zip(rows, (0, 18, 36), (1, 2, 4)):
        require(set(row) == {"millivolts", "exponential", "current", "picoamps"}
                and (row["millivolts"], row["exponential"]) == (mv, e), "voltage grid")
        p = row["picoamps"]
        require(type(p) is int and p + (e - 1) + mv * 10**6 == 40 * 10**9,
                "integer current balance")
        j = Q(p, 10**12)
        require(row["current"] == f"{j.numerator}/{j.denominator}", "rational current")
        if mv:
            require(previous - p == 18_000_000 + e // 2, "shunt and diode increments")
        previous = p


def mutations(data):
    for field in ("light_bits", "dark_bits"):
        bad = deepcopy(data)
        bad[field] ^= 1
        yield "change least significant bit of " + field, bad
    for i in (0, 3):
        bad = deepcopy(data)
        bad["subtractions"][i]["current_bits"] -= 1 if i == 0 else -1
        yield f"wrong subtraction at factor {bad['subtractions'][i]['factor']}", bad
    bad = deepcopy(data)
    bad["samples"][1]["picoamps"] += 1
    yield "drop the first picoamp", bad
