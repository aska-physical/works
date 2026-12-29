"""Generate a little-endian test fixture independently of the packed formulae."""

import struct
import sys
from fractions import Fraction as Q
from pathlib import Path

ROWS = 8203
SCALE = 1 << 20
PPM = 10**6


def series(x):
    """Two adjacent partial sums enclose atan(x) for 0 <= x <= 1/2."""
    if not 0 <= x <= Q(1, 2):
        raise ValueError("arctangent reduction failed")
    total = Q(0)
    power = x
    for i in range(20):
        total += power / (2 * i + 1)
        power *= -x * x
    return total, total + power / 41


# Machin's formula gives an enclosure of pi/4.
a, b = series(Q(1, 5))
c, d = series(Q(1, 239))
QUARTER = 4 * a - d, 4 * b - c


def angle(z):
    """atan(50/z) with its right limit at zero, rounded outwards."""
    low, high = QUARTER
    if z < 25:
        x, y = series(Q(z, 50))
        low, high = 2 * low - y, 2 * high - x
    else:
        x, y = series(Q(abs(50 - z), 50 + z))
        if z <= 50:
            low, high = low + x, high + y
        else:
            low, high = low - y, high - x
    lower = low * SCALE // 1
    upper = -((-high * SCALE) // 1)
    if upper != lower + 1:
        raise ArithmeticError("ambiguous angular grid cell")
    return lower, upper


ANGLES = tuple(angle(z) for z in range(151))


def scaled(value, denominator):
    product = value * denominator
    if product.denominator != 1 or not 0 <= product < 2**64:
        raise ArithmeticError("inexact or unrepresentable scaled value")
    return product.numerator


def oracle(force, modulus, radius, length, area, hardness, slide, ppm,
           capacity, load, nu, z, low, high):
    cube = Q(3 * force * radius, 4 * modulus)
    pressure = Q(3 * force, 2)**3 / cube**2
    line_load = Q(force, length)
    width = 4 * line_load * radius / modulus
    line_pressure = (2 * line_load)**2 / width

    t = Q(z, 50)
    axial = -1 / (1 + t*t)

    def shear(angle_bound):
        radial = (-(1 + Q(nu, 100)) * (1 - t * Q(angle_bound, SCALE))
                  - axial / 2)
        return (radial - axial) / 2

    lower, upper = shear(low), shear(high)
    if not 0 <= lower <= upper:
        raise ArithmeticError("invalid shear bounds")
    shear_den = 4 * (2500 + z*z) * 100 * 50 * SCALE
    yield from pair(cube, 4 * modulus)
    yield from pair(pressure, radius**2)
    yield from pair(width, length * modulus)
    yield from pair(line_pressure, length * radius)
    yield scaled(lower, shear_den)
    yield scaled(upper, shear_den)
    yield shear_den

    wear = Q(ppm, PPM) * slide / hardness
    yield from pair(wear * force, PPM * hardness)
    yield from pair(wear * Q(force, area), PPM * hardness * area)
    ratio = Q(capacity, load)
    yield from pair(ratio**3, load**3)
    yield from pair(ratio**10, load**10)


def pair(value, denominator):
    yield scaled(value, denominator)
    yield denominator


def cases():
    # Explicit corners include the largest intermediates and zero wear.
    yield (1, 50000, 2, 1, 1, 100, 0, 0, 1, 1, 0, 0)
    yield (2500, 250000, 500, 200, 200, 10000, 10**6, 10000, 80, 80, 49, 150)
    yield (1000, 115000, 10, 40, 5, 6000, 100000, 1, 40, 20, 30, 24)
    for i in range(1, ROWS - 2):
        yield (1 + 743*i % 2500, 50000 + 3571*i % 200001,
               2 + 211*i % 499, 1 + 23*i % 200, 1 + 37*i % 200,
               100 + 71*i % 9901, 3157*i % 1000001, 331*i % 10001,
               1 + 29*i % 80, 1 + (i // 80) % 80, 43*i % 50, 97*i % 151)


def generate():
    inputs = [(*row, *ANGLES[row[-1]]) for row in cases()]
    expected = [tuple(oracle(*row)) for row in inputs]
    if len(set(inputs)) != ROWS or any(len(row) != 19 for row in expected):
        raise ValueError("fixture dimensions")
    columns = zip(*[x + y for x, y in zip(inputs, expected)])
    return b"".join(struct.pack(f"<{ROWS}Q", *column) for column in columns)


if __name__ == "__main__":
    fixture = generate()
    if len(sys.argv) == 2:
        Path(sys.argv[1]).write_bytes(fixture)
    elif len(sys.argv) == 3 and sys.argv[1] == "--check":
        if Path(sys.argv[2]).read_bytes() != fixture:
            raise ValueError("native fixture regeneration mismatch")
    elif len(sys.argv) != 1:
        raise SystemExit("expected [--check] path")
