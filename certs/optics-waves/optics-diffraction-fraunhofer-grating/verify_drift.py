"""Prove the stored binary32 results by enclosing exact values in rounding cells."""

import json
import sys
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def atan_bounds(q):
    # Even partial sums underestimate atan(1/q). The next term bounds the tail.
    partial = sum(Q((-1)**i, (2*i + 1) * q**(2*i + 1)) for i in range(16))
    return partial, partial + Q(1, 33 * q**33)


# Machin identity. The difference 4 atan(1/5) - atan(1/239) lies in (0, pi/2)
# and has tangent 1 by the tangent addition rule.
a_lo, a_hi = atan_bounds(5)
b_lo, b_hi = atan_bounds(239)
PI_LO, PI_HI = 16*a_lo - 4*b_hi, 16*a_hi - 4*b_lo


def dyadic(bits):
    """Decode a positive normal binary32 word exactly."""
    exponent, trailing = divmod(bits, 1 << 23)
    return ((1 << 23) + trailing) * Q(2)**(exponent - 150)


def certify(bits, lo, hi):
    """Check nearest-even rounding for an entire closed interval."""
    require(type(bits) is int and 0 <= bits < 2**32, "bad binary32 word")
    sign, index = divmod(bits, 1 << 31)
    require((2 << 23) <= index < (254 << 23), "expected normal neighbors")
    if sign:
        lo, hi = -hi, -lo
    x = dyadic(index)
    left = (dyadic(index - 1) + x) / 2
    right = (x + dyadic(index + 1)) / 2
    require(left <= lo <= hi <= right, "outside rounding cell")
    require(index % 2 == 0 or (left < lo and hi < right), "tie to odd")
    return -x if sign else x


def trig(x, k, sine_bits, cosine_bits):
    # Reduce by the true k*pi. All residuals are positive and below 0.001.
    lo, hi = x - k*PI_HI, x - k*PI_LO
    require(0 < lo <= hi < Q(1, 1000), "unexpected phase")
    # cos(2x) = 1 - 2 sin(x)^2. Doubling these normal inputs is exact.
    cosine = certify(cosine_bits, 1 - 2*hi**2, Q(1))
    require(cosine == 1, "cosine subtraction survived")
    lower, upper = lo - lo**3 / 6, hi - hi**3 / 6 + hi**5 / 120
    if k % 2:
        lower, upper = -upper, -lower
    return certify(sine_bits, lower, upper)


FIELDS = {"m", "n", "cos", "u", "b32", "nb32", "peak32", "ratio32",
          "sin_b32", "sin_nb32", "cos_2b32", "cos_2nb32"}


def check(row, m, n):
    require(type(row) is dict and row.keys() == FIELDS, "invalid drift schema")
    require(type(row["m"]) is int and type(row["n"]) is int and
            (row["m"], row["n"]) == (m, n), "unexpected drift case")
    # Both delta and 2 atan(delta/2) belong to [delta - delta^3/12, delta].
    delta = Q(1, 100000)
    peak = certify(row["peak32"], m*PI_LO, m*PI_HI)
    b = certify(row["b32"], m*PI_LO + delta - delta**3 / 12, m*PI_HI + delta)
    require((b == peak) == (m == 64), "unexpected phase cancellation")
    nb = certify(row["nb32"], n*b, n*b)
    denominator = trig(b, m, row["sin_b32"], row["cos_2b32"])
    numerator = trig(nb, n*m, row["sin_nb32"], row["cos_2nb32"])
    exact_division = numerator / denominator
    ratio = certify(row["ratio32"], exact_division, exact_division)

    # Independent closed form for U at the rational-cosine phase.
    c = (-1)**m * Q(200000**2 - 1, 200000**2 + 1)
    u = sum((-1)**j * comb(n - 1 - j, j) * (2*c)**(n - 1 - 2*j)
            for j in range((n + 1) // 2))
    require((row["cos"], row["u"]) == (str(c), str(u)), "bad reference")
    # For odd n both exact ratios are positive. Bound them from below by
    # sin(n*t) >= n*t - (n*t)^3/6 and sin(t) <= t, from above by n.
    lower = n * (1 - (n * delta)**2 / 6)
    require(lower < u < n, "reference outside central lobe bound")
    require(200*ratio < 199*lower or 200*ratio > 201*n, "drift at most 0.5%")


def verify(path):
    lines = path.read_bytes().splitlines(keepends=True)
    cases = list(product((1, 4, 16, 64), (3, 7, 9)))
    require(len(lines) == len(cases), "wrong drift row count")
    rejected = 0
    for line, (m, n) in zip(lines, cases):
        row = json.loads(line)
        canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
        require(line == canonical.encode("ascii"), "noncanonical drift record")
        check(row, m, n)
        for key, x in row.items():
            changed = x ^ 1 if type(x) is int else str(Q(x) + 1)
            try:
                check({**row, key: changed}, m, n)
            except ValueError:
                rejected += 1
            else:
                raise ValueError(f"accepted corrupted {key} at m={m} n={n}")
    print(f"drift PASS rows={len(cases)} cosine_0/0={len(cases)} "
          f"phase_0/0={sum(m == 64 for m, _ in cases)} "
          f"mutations={rejected}/{len(cases)*len(FIELDS)}")


if __name__ == "__main__":
    data = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("data")
    verify(data / "drift.jsonl")
