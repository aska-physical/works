"""Propose binary32 witnesses using rational approximants and a U recurrence."""

import json
import sys
from fractions import Fraction as Q
from pathlib import Path


PI = Q("3.1415926535897932384626433832795")
OFFSET = Q(1, 100000)


def rounded(x):
    """Return a normal binary32 encoding and its exact signed dyadic value."""
    magnitude = abs(x)
    exponent = magnitude.numerator.bit_length() - magnitude.denominator.bit_length()
    if Q(2) ** exponent > magnitude:
        exponent -= 1
    unit = Q(2) ** (exponent - 23)
    significand = round(magnitude / unit)
    if not -126 <= exponent <= 126:
        raise ValueError("unexpected binary32 exponent")
    # A significand rounded up to 2**24 carries into the next exponent.
    code = ((126 + exponent) << 23) + significand
    if x < 0:
        return code | (1 << 31), -significand * unit
    return code, significand * unit


def witness(m, n):
    # The half-angle tangent of the nearby exact phase offset is OFFSET / 2.
    t = OFFSET / 2
    cosine = (-1)**m * (1 - t*t) / (1 + t*t)
    prev, value = 0, 1
    for _ in range(n - 1):
        prev, value = value, 2 * cosine * value - prev
    row = {"m": m, "n": n, "cos": str(cosine), "u": str(value)}
    row["peak32"], _ = rounded(m * PI)
    row["b32"], b = rounded(m * PI + OFFSET)
    row["nb32"], nb = rounded(n * b)

    def estimate(label, x, k):
        z = x - k * PI
        row["sin_" + label], sine = rounded((-1)**k * (z - z**3 / 6 + z**5 / 120))
        row["cos_2" + label], _ = rounded(1 - 2 * z**2)
        return sine

    denominator = estimate("b32", b, m)
    numerator = estimate("nb32", nb, n * m)
    row["ratio32"], _ = rounded(numerator / denominator)
    return row


if __name__ == "__main__":
    data = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("data")
    data.mkdir(parents=True, exist_ok=True)
    with (data / "drift.jsonl").open("w", encoding="ascii", newline="\n") as output:
        for order in (1, 4, 16, 64):
            for size in (3, 7, 9):
                print(json.dumps(witness(order, size), sort_keys=True, separators=(",", ":")),
                      file=output)
