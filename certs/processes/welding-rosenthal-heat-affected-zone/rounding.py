"""Two decision reversals under binary32 round-to-nearest, ties to even.

The scope is positive normal values well inside the exponent limits. Every
input conversion and each indicated operation rounds once. No contraction,
reassociation, excess precision or hardware floating-point is used.
"""

from fractions import Fraction as F


def _require(condition):
    if not condition:
        raise ValueError("invalid rounding certificate or operand")


def _encode(x):
    """Produce the word by integer division in units of the last place."""
    _require(type(x) in (int, F) and F(1, 2**125) <= x < 2**126)
    x = F(x)
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < F(2)**exponent:
        exponent -= 1
    step = x * F(2)**(23 - exponent)
    significand, remainder = divmod(step.numerator, step.denominator)
    if 2 * remainder > step.denominator or (
        2 * remainder == step.denominator and significand & 1
    ):
        significand += 1
    # Addition carries a rounded significand of 2^24 into the next binade.
    return ((exponent + 126) << 23) + significand


def _value(word):
    exponent, fraction = divmod(word, 1 << 23)
    _require(0 < exponent < 255)
    return F((1 << 23) + fraction) * F(2)**(exponent - 150)


def _cell(x, word):
    """Check both exact midpoints independently of the encoding algorithm."""
    centre = _value(word)
    left = _value(word - 1) + centre
    right = centre + _value(word + 1)
    twice = 2 * x
    _require(left < twice < right or (word % 2 == 0 and twice in (left, right)))
    return centre


def _wall(i, store):
    """SI units. Evaluate 2 π k (ρc) h² ΔT³ / H² from left to right."""
    net = store("net_W", i["efficiency"] * i["power_W"])
    heat = store("heat_J_per_m", net / i["speed_m_per_s"])
    delta = store("rise_K", i["critical_C"] - i["preheat_C"])
    a = store("two_pi", 2 * i["pi"])
    b = store("two_pi_k", a * i["k_W_per_m_K"])
    c = store("times_capacity", b * i["capacity_J_per_m3_K"])
    d = store("times_h", c * i["wall_m"])
    e = store("times_h_squared", d * i["wall_m"])
    f = store("times_rise", e * delta)
    g = store("times_rise_squared", f * delta)
    numerator = store("numerator", g * delta)
    denominator = store("denominator", heat * heat)
    return store("rate_K_per_s", numerator / denominator)


def _powder(i, store):
    """Length in millimetres. Form the denominator before dividing."""
    area = store("area_mm2_per_s", i["speed_mm_per_s"] * i["hatch_mm"])
    volume = store("volume_mm3_per_s", area * i["layer_mm"])
    return store("energy_J_per_mm3", i["power_W"] / volume)


_WALL = {
    "pi": F(355, 113),
    "k_W_per_m_K": F(40),
    "capacity_J_per_m3_K": F(4_000_000),
    "wall_m": F(2, 1000),
    "critical_C": F(800),
    "preheat_C": F(93),
    "efficiency": F(4, 5),
    "power_W": F(2015),
    "speed_m_per_s": F(8, 1000),
    "limit": F(35),
}
_POWDER = {
    "power_W": F(368),
    "speed_mm_per_s": F(1583),
    "hatch_mm": F(123, 1000),
    "layer_mm": F(30, 1000),
    "limit": F(63),
}
_CASES = (
    ("Thin-wall preheat rounding", _WALL, _wall),
    ("Energy density rounding", _POWDER, _powder),
)


# The Machin certificate proves that both endpoints enclose π.
_PI_INTERVAL = (F(3141592653589793238, 10**18), F(3141592653589793239, 10**18))


def _trace(inputs, evaluate):
    words = {}

    def store(key, x):
        word = _encode(x)
        words[key] = f"{word:08x}"
        return _value(word)

    rounded = evaluate({k: store(k, v) for k, v in inputs.items()}, store)
    return words, rounded


def build():
    records = []
    for name, inputs, evaluate in _CASES:
        exact = evaluate(inputs, lambda key, x: x)
        words, rounded = _trace(inputs, evaluate)
        record = {
            "name": name,
            "kind": "counterexample",
            "inputs": {k: str(x) for k, x in inputs.items()},
            "words": words,
            "exact": str(exact),
            "binary32": str(rounded),
            "cleared_margin": exact.numerator - int(inputs["limit"]) * exact.denominator,
        }
        if evaluate is _wall:
            heat = inputs["efficiency"] * inputs["power_W"] / inputs["speed_m_per_s"]
            rise = inputs["critical_C"] - inputs["preheat_C"]
            tau2 = inputs["wall_m"]**2 * inputs["capacity_J_per_m3_K"] * rise / heat
            record["tau_squared"] = str(tau2)
            # The two ways to round the coefficient start one word apart.
            record["pi_words"], _ = _trace(dict(inputs, pi=_PI_INTERVAL[0]), evaluate)
        records.append(record)
    return records


def _replay(words, inputs, evaluate):
    _require(type(words) is dict)
    remaining = words.copy()

    def replay(key, x):
        token = remaining.pop(key, None)
        _require(type(token) is str and len(token) == 8)
        word = int(token, 16)
        _require(token == f"{word:08x}")
        return _cell(x, word)

    converted = {k: replay(k, v) for k, v in inputs.items()}
    result = evaluate(converted, replay)
    _require(not remaining)
    return converted, result


def verify(records):
    """Replay every rounding cell and check the physical inequalities separately."""
    _require(type(records) is list and len(records) == len(_CASES))
    for record, (name, inputs, evaluate) in zip(records, _CASES):
        fields = {"name", "kind", "inputs", "words", "exact", "binary32", "cleared_margin"}
        if evaluate is _wall:
            fields.update(("tau_squared", "pi_words"))
        _require(type(record) is dict and record.keys() == fields)
        _require(record["kind"] == "counterexample" and record["name"] == name)
        _require(record["inputs"] == {k: str(x) for k, x in inputs.items()})
        rounded_inputs, rounded = _replay(record["words"], inputs, evaluate)
        _require(str(rounded) == record["binary32"])
        if evaluate is _wall:
            # Prove that the whole enclosure rounds to one input word and
            # replay the resulting arithmetic independently of the surrogate.
            for endpoint in _PI_INTERVAL:
                _, result = _replay(record["pi_words"], dict(inputs, pi=endpoint), evaluate)
                _require(result == rounded)
            # H = 201500 J/m. The thin and thick rates are in ratio τ².
            tau2 = F(4_000_000 * 707 * 2**2, 1000**2 * 201500)
            _require(0 < tau2 < F(1, 4) and record["tau_squared"] == str(tau2))
            exact = F(710 * 40 * 707**2, 113 * 201500) * tau2
            # The surrogate is an upper bound on π, so the true π rate
            # is on the same side of this illustrative limit.
            _require(exact < 35 == rounded_inputs["limit"] < rounded)
        else:
            exact = F(368 * 1000**2, 1583 * 123 * 30)
            _require(exact < 63 == rounded_inputs["limit"] == rounded)
        _require(record["exact"] == str(exact))
        margin = exact.numerator - inputs["limit"] * exact.denominator
        _require(type(record["cleared_margin"]) is int and record["cleared_margin"] == margin < 0)


def self_test():
    """Exercise asymmetric spacing at one, tie parity and significand carry."""
    one = 0x3F800000
    for x, word in (
        (1 - F(1, 2**25), one),
        (1 - F(3, 2**26), one - 1),
        (1 + F(1, 2**24), one),
        (1 + F(3, 2**24), one + 2),
        (2 - F(1, 2**24), one + (1 << 23)),
    ):
        _require(_encode(x) == word)
        _cell(x, word)
        try:
            _cell(x, word + 1)
        except ValueError:
            continue
        raise ValueError("accepted an adjacent binary32 word")
    verify(build())
