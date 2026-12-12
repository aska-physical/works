"""An exact binary32 false-cooling witness. All words used are positive normals."""

from copy import deepcopy
from fractions import Fraction as F


def _word(x):
    """Encode a positive rational, rounding the significand to nearest, ties to even."""
    if x <= 0:
        raise ValueError("expected a positive intermediate")
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < F(2) ** exponent:
        exponent -= 1
    if not -126 <= exponent <= 127:
        raise ValueError("outside the normal range")
    scaled = x * F(2) ** (23 - exponent)
    significand, remainder = divmod(scaled.numerator, scaled.denominator)
    twice = 2 * remainder
    if twice > scaled.denominator or (twice == scaled.denominator and significand & 1):
        significand += 1
    # A carry from the significand increments the stored exponent.
    return ((exponent + 126) << 23) + significand


def _value(bits):
    if not (1 << 23) <= bits < (255 << 23):
        raise ValueError("expected a positive normal binary32 word")
    exponent, trailing = divmod(bits, 1 << 23)
    return ((1 << 23) + trailing) * F(2) ** (exponent - 150)


def make_witness():
    inputs = dict(S=F(419441, 8388608), R=F(6291615, 4194304),
                  K=F(5243013, 4194304), Tc=F(300), Th=F(360), I=F(10))
    words = {}

    def store(name, x):
        bits = _word(x)
        words[name] = f"{bits:08x}"
        return _value(bits)

    s, r, k, tc, th, i = (store(key, x) for key, x in inputs.items())
    span = store("span", th - tc)
    voltage = store("voltage", s * tc)
    peltier = store("peltier", voltage * i)
    square = store("current_squared", i * i)
    joule = store("joule", square * r)
    half = store("half_joule", joule / 2)
    balance = store("balance", peltier - half)
    conducted = store("conducted", k * span)
    rounded = store("Qc", balance - conducted)

    limit = s * s * tc * tc / (2 * r * k)
    return {
        "inputs": {key: str(x) for key, x in inputs.items()},
        "binary32": words,
        "span_max": str(limit),
        "span_excess": str(th - tc - limit),
        "exact_Qc": str(s * tc * i - i * i * r / 2 - k * (th - tc)),
        "binary32_Qc": str(rounded),
    }


def verify_witness(record):
    """Check the two neighbouring midpoints of every result, without encoding."""
    fields = {"inputs", "binary32", "span_max", "span_excess", "exact_Qc", "binary32_Qc"}
    names = {"S", "R", "K", "Tc", "Th", "I"}
    steps = {"span", "voltage", "peltier", "current_squared", "joule",
             "half_joule", "balance", "conducted", "Qc"}
    if not isinstance(record, dict) or record.keys() != fields:
        raise ValueError("invalid witness fields")
    inputs, trace = record["inputs"], record["binary32"]
    if not isinstance(inputs, dict) or inputs.keys() != names:
        raise ValueError("invalid input fields")
    if not isinstance(trace, dict) or trace.keys() != names | steps:
        raise ValueError("invalid trace fields")

    values = {}
    for name, word in trace.items():
        if not isinstance(word, str) or len(word) != 8 or f"{int(word, 16):08x}" != word:
            raise ValueError("invalid binary32 word")
        values[name] = _value(int(word, 16))
    if any(inputs[key] != str(values[key]) for key in names):
        raise ValueError("input not represented exactly")

    s, r, k, tc, th, i = (values[key] for key in ("S", "R", "K", "Tc", "Th", "I"))
    operations = {
        "span": th - tc,
        "voltage": s * tc,
        "peltier": values["voltage"] * i,
        "current_squared": i ** 2,
        "joule": r * values["current_squared"],
        "half_joule": values["joule"] / 2,
        "balance": values["peltier"] - values["half_joule"],
        "conducted": k * values["span"],
        "Qc": values["balance"] - values["conducted"],
    }
    for name, x in operations.items():
        bits = int(trace[name], 16)
        centre = values[name]
        low = (_value(bits - 1) + centre) / 2
        high = (centre + _value(bits + 1)) / 2
        if not low <= x <= high or (bits & 1 and x in (low, high)):
            raise ValueError(f"incorrect nearest-even result for {name}")

    if r * i != s * tc:
        raise ValueError("current differs from the peak cooling current")
    limit = r * i ** 2 / (2 * k)
    excess = th - tc - limit
    exact = -k * excess
    if not 0 < excess < F(1, 100000) or not exact < 0 < values["Qc"]:
        raise ValueError("expected a sign reversal within ten microkelvin of the limit")
    if (record["span_max"], record["span_excess"], record["exact_Qc"],
            record["binary32_Qc"]) != tuple(map(str, (limit, excess, exact, values["Qc"]))):
        raise ValueError("incorrect span or cooling power")


def mutations(record):
    for step in ("voltage", "peltier", "joule", "conducted", "Qc"):
        changed = deepcopy(record)
        bits = int(changed["binary32"][step], 16)
        changed["binary32"][step] = f"{bits - 1:08x}"
        yield f"binary32 {step} one word lower", changed
    for key, value in (("span_max", "60"), ("exact_Qc", record["binary32_Qc"]),
                       ("binary32_Qc", "0")):
        yield f"incorrect {key}", {**record, key: value}


if __name__ == "__main__":
    witness = make_witness()
    verify_witness(witness)
    for label, mutant in mutations(witness):
        try:
            verify_witness(mutant)
        except ValueError:
            continue
        raise RuntimeError(f"accepted {label}")
    print(f"Cooling power in W, exact {witness['exact_Qc']}, binary32 {witness['binary32_Qc']}")
