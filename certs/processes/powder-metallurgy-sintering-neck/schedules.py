"""Deterministic scaled schedules. The oracle compares unscaled rational laws."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations

COUNT = 16387
RADIUS_POWER = {2: 1, 3: 2, 5: 3, 6: 4, 7: 4}
PAIRS = tuple(combinations(RADIUS_POWER, 2))


def sign(value):
    return (value > 0) - (value < 0)


def oracle(a2, a1, p, ks, kb, x, a, rho, rho0, length, green, r, r0, p0, gamma,
           n_hi, n_lo, c_hi, c_lo, u, v):
    y = Q(x, a)
    surface_rate = Q(ks, 7 * a**4) / y**6
    boundary_rate = Q(kb, 6 * a**4) / y**5
    density_ratio = Q(rho, rho0)
    contraction = Q(green, length)**3
    capillary = Q(2 * gamma, r)
    gas = p0 * Q(r0, r)**3

    # Independent pair probe with y = u/v. Restore each physical K at
    # radius v from the scaled rate coefficient K/(n*a^p).
    def rate(n, c):
        k = c * n * v**RADIUS_POWER[n]
        t = Q(u, v)**n * v**RADIUS_POWER[n] / k
        return Q(u, n*v) / t

    # Use the same neck target and K for both sizes. Restore the common
    # power-of-length scale so even unreduced pairs are checked bit for bit.
    n = (0, 2, 3, 5, 6)[p]
    factor = y**n / kb
    first, second = factor * a1**p, factor * a2**p
    top, bottom = second / factor, first / factor
    if top.denominator != 1 or bottom.denominator != 1:
        raise ValueError("unexpected fractional time scale")
    return (top.numerator, bottom.numerator,
            sign(surface_rate - boundary_rate), sign(density_ratio - contraction),
            sign(capillary - gas), sign(rate(n_hi, c_hi) - rate(n_lo, c_lo)))


def base_inputs():
    # Explicit arithmetic limits, near ties and simultaneous equalities.
    yield (214, 215, 4, 10000, 10000, 9999, 10000,
           1000, 1000, 128, 128, 128, 128, 1000, 60000)
    yield (1, 215, 4, 10000, 1, 1, 10000, 1000, 1, 128, 128,
           1, 128, 1000, 1)
    yield (1, 2, 1, 1, 10000, 9999, 10000, 1000, 1000, 1, 128,
           128, 128, 1, 60000)
    for delta in (-1, 0, 1):
        yield (2, 4, 3, 7, 60, 10 - delta, 100, 729 + delta, 512, 80, 90,
               4, 8, 10 - delta, 160)
    # Indexed modular sweeps interleaved with exact and adjacent balances.
    for i in range(COUNT - 7):
        a1 = 2 + 47 * i % 214
        a2 = 1 + (31 * i + i // 17) % (a1 - 1)
        p = 1 + i % 4
        a = 2 + 2179 * i % 9999
        x = 1 + 173 * i % (a - 1)
        ks, kb = 1 + 307 * i % 10000, 1 + 71 * i % 10000
        if i % 3 == 0:
            ks, kb = 7 * (1 + i % 101), 60 * (1 + i % 101)
            x = 2 + 13 * i % 990
            a = 10 * x + i // 3 % 3 - 1

        rho = 1 + 67 * i % 1000
        rho0 = 1 + 37 * i % rho
        green = 1 + 41 * i % 128
        length = 1 + 29 * i % green
        if i % 5 == 0:
            q = 3 + i % 7
            green = q * (1 + i % 13)
            length = green - green // q
            rho, rho0 = q**3 + i // 5 % 3 - 1, (q - 1)**3

        r0, p0 = 1 + 53 * i % 128, 1 + 317 * i % 1000
        r, gamma = 1 + 79 * i % r0, 1 + 2447 * i % 60000
        if i % 7 == 0:
            r, p0 = 1 + i % 64, 1 + i % 117
            r0 = 2 * r
            gamma = 4 * p0 * r + i // 7 % 3 - 1
        yield (a2, a1, p, ks, kb, x, a, rho, rho0, length, green,
               r, r0, p0, gamma)


def inputs():
    # Halved radius, exact growth-rate ties, 25 to 20 mm, and the 8 nm
    # equilibrium from the rounding witness in units of 4 nm and 16 kPa.
    yield (6, 12, 4, 7, 150, 1, 25, 1000, 512, 20, 25, 2, 25, 8, 15625,
           7, 6, 1, 6, 1, 6)
    for i, row in enumerate(base_inputs()):
        lo, hi = PAIRS[i % len(PAIRS)]
        j = i // len(PAIRS)
        if j % 4 == 0:
            # Include an exact crossing and both neighbours for every pair.
            u, v = 1, 6
            c_hi, c_lo = 1, 6**(hi-lo) + j // 4 % 3 - 1
        elif j % 4 == 1:
            u, v = 11, 12
            c_hi, c_lo = 8192, 8192
        else:
            v = 2 + 13 * i % 11
            u = 1 + 23 * i % (v-1)
            c_hi, c_lo = 1 + 811 * i % 8192, 1 + 389 * i % 8192
        yield row + (hi, lo, c_hi, c_lo, u, v)


def corpus():
    payload = bytearray()
    counts = [Counter() for _ in range(4)]
    for row in inputs():
        result = oracle(*row)
        for counter, value in zip(counts, result[2:]):
            counter[value] += 1
        payload.extend((" ".join(map(str, row + result)) + "\n").encode("ascii"))
    if any(sum(c.values()) != COUNT or set(c) != {-1, 0, 1} for c in counts):
        raise ValueError("missing schedule or sign class")
    record = {"rows": COUNT, "sha256": sha256(payload).hexdigest()}
    for name, counter in zip(("surface_minus_boundary", "mass_change", "capillary_minus_gas",
                              "higher_minus_lower"),
                             counts):
        record[name] = {str(s): counter[s] for s in (-1, 0, 1)}
    return bytes(payload), record
