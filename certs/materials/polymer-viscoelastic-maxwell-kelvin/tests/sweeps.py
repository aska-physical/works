"""Write decimal input and reference words for the native DMA kernels."""

from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
import sys


# Synthetic temperature in degrees Celsius and relaxation time shift.
SHIFTS = ((0, Q(2)), (20, Q(1)), (40, Q(1, 2)))
FREQUENCIES = sorted(
    Q(a, b) for a in range(9) for b in range(1, 9) if gcd(a, b) == 1
)


def word(value):
    if value.denominator != 1 or not 0 <= value < 2**32:
        raise ValueError(f"not an exact unsigned 32-bit word: {value}")
    return value.numerator


def reference(p, q, scale, count, x, strains):
    """Sum individual rational moduli before scaling to a common denominator."""
    rubber = scale * p**2
    h = scale * p * q
    weights = (scale * (q**2 - p**2), scale * q, scale * p)
    times = (Q(1), Q(1, 2), Q(2))
    storage, loss, denominator = Q(rubber), Q(0), 1
    inputs = [rubber, h]
    for k, (weight, tau) in enumerate(zip(weights, times)):
        g, y = (weight, x * tau) if k < count else (0, Q(0))
        a, b = y.numerator, y.denominator
        inputs.extend((g, a, b))
        storage += g * y**2 / (1 + y**2)
        loss += g * y / (1 + y**2)
        denominator *= a**2 + b**2
        if k == 0:
            dz = denominator
            sz, lz = word(storage * dz), word(loss * dz)
            gap = scale * g * (q * a - p * b)**2
            if gap != word(g * sz) - word(2 * h * lz):
                raise ValueError("inconsistent Zener peak certificate")

    # All terms are non-negative. This also bounds each partial scaled sum.
    word((rubber + sum(weights[:count])) * denominator)
    for strain in strains:
        energy = strain**2 * loss  # W/pi in micro-units of the modulus
        results = (sz, lz, dz, gap, storage * denominator, loss * denominator,
                   denominator, energy * denominator)
        yield tuple(map(word, (*inputs, strain, *results)))


def sweep():
    # Exercise the upper unsigned range and a narrow, non-zero peak gap.
    for x in (Q(18918), Q(1, 32767), Q(8460, 16921)):
        yield from reference(1, 2, 1, 1, x, (1,))

    ratios = ((p, q) for q in range(2, 6) for p in range(1, q) if gcd(p, q) == 1)
    grid = product(ratios, (1, 2), (1, 2, 3), SHIFTS, FREQUENCIES)
    for (p, q), scale, count, (_, shift), omega in grid:
        yield from reference(p, q, scale, count, omega * shift, (0, 1, 2))


def main(destination):
    rows = list(sweep())
    peaks = sum(row[15] == 0 for row in rows)
    static = sum(row[3] == 0 for row in rows)
    if (len(rows), peaks, static) != (21387, 450, 486):
        raise ValueError("incomplete frequency sweep")
    with Path(destination).open("w", encoding="ascii", newline="\n") as output:
        print(len(rows), file=output)
        for row in rows:
            print(*row, file=output)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: sweeps.py OUTPUT_FILE")
    main(sys.argv[1])
