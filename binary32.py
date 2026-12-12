"""A rational proof of cancellation under correctly rounded binary32 operations."""

from fractions import Fraction as Q
from math import factorial


ETA, I_CORR = Q(1, 10_000), Q(1, 1024)
A, C = Q(1, 2048), Q(1, 4096)
CONTROL_A, CONTROL_C = Q(32), Q(16)
SCALE = 10**20
SIGN, INF = 1 << 31, 255 << 23
FIELDS = {"eta", "a", "c", "i_corr", "a_eta", "neg_c_eta", "exp_a",
          "exp_c", "difference", "current", "apparent_R"}


def _check(ok, detail):
    if not ok:
        raise ValueError(f"binary32 witness failed at {detail}")


def _exp_bounds(x):
    """The absolute Taylor tail is bounded by a geometric series."""
    _check(abs(x) < 1, "Taylor domain")
    centre = sum(x**k / factorial(k) for k in range(4))
    radius = x**4 / (24 * (1 - abs(x)))
    return centre - radius, centre + radius


def _enclose(x):
    """Independent check via positive terms, then reciprocation for x < 0."""
    t = abs(x)
    _check(t < 1, "series domain")
    term = lower = Q(1)
    for k in range(1, 5):
        term *= t / k
        lower += term
    upper = lower + (term * t / 5) / (1 - t / 6)
    return (1 / upper, 1 / lower) if x < 0 else (lower, upper)


def _decode(word):
    """Only signed normals and positive zero occur in the finite calculations."""
    if word == 0:
        return Q(0)
    exponent = (word >> 23) & 255
    _check(0 < exponent < 255, "normal exponent")
    significand = (1 << 23) + (word & ((1 << 23) - 1))
    value = significand * Q(2) ** (exponent - 150)
    return -value if word & SIGN else value


def _round(x):
    """Round a rational in the test range to nearest with ties to even."""
    if not x:
        return 0
    if x < 0:
        return SIGN | _round(-x)
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2)**e:
        e -= 1
    _check(-126 <= e <= 126, "rounding range")
    scaled = x * Q(2)**(23 - e)
    n, remainder = divmod(scaled.numerator, scaled.denominator)
    if 2 * remainder > scaled.denominator or (
            2 * remainder == scaled.denominator and n % 2):
        n += 1
    return ((e + 126) << 23) + n


def _trace(a, c):
    words = {}

    def put(name, lo, hi=None):
        word = _round(lo)
        if hi is not None:
            _check(_round(hi) == word, name)
        words[name] = word
        return _decode(word)

    h, i = put("eta", ETA), put("i_corr", I_CORR)
    x = put("a_eta", put("a", a) * h)
    y = put("neg_c_eta", -put("c", c) * h)
    forward = put("exp_a", *_exp_bounds(x))
    backward = put("exp_c", *_exp_bounds(y))
    current = put("current", i * put("difference", forward - backward))
    words["apparent_R"] = _round(h / current) if current else INF
    return {key: f"0x{word:08x}" for key, word in words.items()}


def generate():
    slope = I_CORR * (A + C)
    lo, _ = _exp_bounds(A * ETA)
    _, hi = _exp_bounds(-C * ETA)
    n = (I_CORR * (lo - hi) * SCALE) // 1
    return {
        "eta": str(ETA), "i_corr": str(I_CORR), "a": str(A), "c": str(C),
        "slope": str(slope), "R_p": str(1 / slope),
        "linear_current": str(slope * ETA),
        "exact_current_bounds": [str(Q(n, SCALE)), str(Q(n + 1, SCALE))],
        "bits": _trace(A, C),
        "control": {"a": str(CONTROL_A), "c": str(CONTROL_C),
                    "bits": _trace(CONTROL_A, CONTROL_C)},
    }


def _verify_trace(bits, a, c, cancellation):
    """Prove each recorded word by its rounding cell, independently of _round."""
    _check(type(bits) is dict and bits.keys() == FIELDS, "trace fields")

    def read(name, lo, hi=None):
        encoded = bits[name]
        _check(type(encoded) is str and len(encoded) == 10, name)
        word = int(encoded, 16)
        _check(0 <= word < 2**32 and encoded == f"0x{word:08x}", name)
        hi = lo if hi is None else hi
        if word == 0:
            _check(lo == hi == 0, name)
            return Q(0)
        value = _decode(word)
        if word & SIGN:
            lo, hi, word = -hi, -lo, word ^ SIGN
        left = (_decode(word - 1) + abs(value)) / 2
        right = (_decode(word + 1) + abs(value)) / 2
        _check(left <= lo <= hi <= right, name)
        _check(word % 2 == 0 or (left < lo and hi < right), name)
        return value

    h, i = read("eta", ETA), read("i_corr", I_CORR)
    x = read("a_eta", h * read("a", a))
    y = read("neg_c_eta", -h * read("c", c))
    positive = read("exp_a", *_enclose(x))
    negative = read("exp_c", *_enclose(y))
    diff = read("difference", positive - negative)
    current = read("current", diff * i)
    if cancellation:
        _check(positive == negative == 1 and current == 0, "zero")
        _check(h > 0 and bits["apparent_R"] == "0x7f800000", "positive infinity")
    else:
        _check(positive > 1 > negative and current > 0, "control")
        read("apparent_R", h / current)


def verify(record):
    expected = {"eta": str(ETA), "a": str(A), "c": str(C), "i_corr": str(I_CORR),
                "slope": "3/4194304", "R_p": "4194304/3",
                "linear_current": "3/41943040000"}
    fields = expected.keys() | {"bits", "control", "exact_current_bounds"}
    _check(type(record) is dict and record.keys() == fields, "fields")
    for key, value in expected.items():
        _check(record[key] == value, key)
    slope = Q(record["slope"])
    _check(slope == (A + C) * I_CORR and Q(record["R_p"]) * slope == 1, "slope")
    # Integer units of 2^-10 for current and 2^-12 for both coefficients.
    scaled = (I_CORR * 2**10, A * 2**12, C * 2**12)
    _check(scaled == (1, 2, 1), "integer scale")
    i, a, c = map(int, scaled)
    _check(i * (a + c) == slope * 2**22, "scaled slope")
    _check(Q(record["linear_current"]) == ETA * slope, "linear current")

    # Bound the unrounded nonlinear current independently of the bit trace.
    a_lo, a_hi = _enclose(A * ETA)
    c_lo, c_hi = _enclose(-C * ETA)
    lower, upper = I_CORR * (a_lo - c_hi), I_CORR * (a_hi - c_lo)
    n = (upper * SCALE) // 1
    _check(0 < ETA * slope < Q(n, SCALE) < lower <= upper < Q(n + 1, SCALE),
           "nonlinear current enclosure")
    _check(record["exact_current_bounds"] == [str(Q(k, SCALE)) for k in (n, n + 1)],
           "current endpoints")
    _verify_trace(record["bits"], A, C, True)
    control = record["control"]
    _check(type(control) is dict and control.keys() == {"a", "c", "bits"},
           "control fields")
    _check((control["a"], control["c"]) == (str(CONTROL_A), str(CONTROL_C)),
           "control coefficients")
    _verify_trace(control["bits"], CONTROL_A, CONTROL_C, False)
