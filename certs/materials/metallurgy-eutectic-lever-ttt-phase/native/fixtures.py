"""Write little-endian test rows with independently derived exact answers."""

from fractions import Fraction as Q
from pathlib import Path
from struct import Struct
import sys


def exact(value):
    if value.denominator != 1:
        raise ArithmeticError(f"invalid scale for {value}")
    return value.numerator


def answer(a, b, x, e, c, k, r, p, q):
    span = b - a
    beta = Q(x - a, span)
    alpha = 1 - beta
    valid = int(0 <= alpha <= 1 and 0 <= beta <= 1)

    # First balance the parent liquid and the primary solid. Decompose the
    # parent at e and add the primary fraction to just one product.
    solid = b if x > e else a
    side = abs(e - solid)
    liquid = Q(x - solid, e - solid)
    primary = 1 - liquid
    final_beta = liquid * Q(e - a, span) + (primary if solid == b else 0)
    final_alpha = 1 - final_beta
    if final_beta != beta or a * final_alpha + b * final_beta != x:
        raise ArithmeticError("phase balance")

    # A single unit parcel. Infer the residual concentration from the solute
    # balance, then solve the lever problem with the new solid boundary.
    coefficient = Q(k, 100)
    frozen = Q(r, 100)
    deposit = coefficient * c
    after = (c - frozen * deposit) / (1 - frozen)
    scale = 100 * (100 - r)
    boundary = coefficient * after
    eq = (c - boundary) / (after - boundary)
    eq_den = (100 - k) * (10000 - k * r)
    excess = 1 - frozen - eq
    if not (0 < boundary < c < after <= 10000 and 0 < eq < 1 and excess > 0):
        raise ArithmeticError("enrichment or liquid excess")

    root = Q(p, q)
    classical = 100 + 300 / root
    capped = min(classical, 100 + 300 * root / Q(1, 100))
    denominator = q if root**2 < Q(1, 100) else p
    return tuple(map(exact, (
        alpha * span, beta * span, span, valid,
        primary * side, liquid * side, side, final_alpha * side * span,
        final_beta * side * span,
        100 * deposit, after * scale, scale, (after - c) * scale,
        eq * eq_den, eq_den, excess * (100 * eq_den),
        classical * p, capped * denominator, denominator, int(classical > Q(26000, 6)),
    )))


def states():
    # Include both sides of each endpoint, a two-unit corridor, limiting
    # coefficients, the crossover and both sides of the sufficient wall test.
    yield 1830, 9780, 4000, 6190, 1, 1, 1, 1, 15
    yield 165, 9983, 1260, 1260, 5000, 99, 50, 1, 10
    yield 214, 670, 500, 430, 100, 10, 50, 1, 14
    yield 0, 10000, 0, 1, 5000, 1, 50, 1000, 1
    yield 0, 10000, 10000, 9999, 1, 99, 1, 1, 1000
    yield 5000, 5002, 0, 5001, 700, 50, 20, 2, 21
    yield 5000, 5002, 10000, 5001, 701, 51, 21, 2, 19
    for i in range(8190):
        a = 1 + (983 * i % 4999)
        b = a + 2 + (193 * i % (9998 - a))
        e = a + 1 + (71 * i % (b - a - 1))
        boundaries = (a - 1, a, e, b, b + 1)
        x = boundaries[i % 19] if i % 19 < len(boundaries) else a + 89 * i % (b - a + 1)
        c = 1 + 497 * i % 5000
        k = 1 + 67 * i % 99
        r = 1 + 23 * i % 50
        p = 1 + 593 * i % (100 if i % 3 == 0 else 1000)
        q = 1 + 877 * i % 1000
        yield a, b, x, e, c, k, r, p, q


def write_rows(path):
    row = Struct("<29i")
    with path.open("wb") as output:
        for inputs in states():
            output.write(row.pack(*inputs, *answer(*inputs)))


if __name__ == "__main__":
    write_rows(Path(sys.argv[1]))
