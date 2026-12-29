"""Construct deterministic native test vectors from the fraction oracle."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vessels import stress
from columns import envelope


def scaled(value):
    if value.denominator != 1 or not -(2**31) <= value < 2**31:
        raise ValueError(f"invalid scaled value {value}")
    return value.numerator


def vessel_words(a, b, p_i, p_o, y):
    d = b*b - a*a
    inner = stress(a, b, p_i, p_o, a)
    outer = stress(a, b, p_i, p_o, b)
    tresca, mises = inner.margins(y)
    linear = (*inner[:2], *outer[:2], inner.axial, inner.tresca, tresca)
    return [d, *(scaled(d*v) for v in linear), scaled(d*d*mises)]


def column_words(m, x, q, y):
    slenderness = Q(q, 10)*x
    result = envelope(10*m, y, x, Q(q, 10))
    low, high = result.stress
    scale = 1000*slenderness**2
    mode = {"yield": 1, "Euler": -1, "unresolved": 0}[result.governs]
    return [scaled(v*scale) for v in (low, high, y)] + [mode]


def fixtures():
    # Include all four unresolved crossings and both sides of first yield.
    vessels = [(1, 16, 32, 0, 128), (15, 16, 1, 32, 1), (1, 2, 3, 0, 8),
               (1, 16, 32, 32, 128), (1, 16, 32, 0, 1)]
    columns = [(563, 126, 5, 14), (566, 151, 7, 5), (349, 83, 10, 5),
               (4047, 158, 20, 4), (20000, 160, 20, 20), (1, 1, 5, 1)]
    columns.extend([(m+step, x, q, y) for m, x, q, y in columns[:4] for step in (-1, 1)])
    pairs = [(a, b) for a in range(1, 16) for b in range(a+1, 17)]
    ends = list(product((5, 7, 10, 20), range(1, 161)))
    count = 8195
    for i in range(count):
        if i < len(vessels):
            v = vessels[i]
        else:
            v = (*pairs[i % len(pairs)], 1 + (17*i + i//5) % 32,
                 (19*i + i//13) % 33, 1 + (23*i + i//11) % 128)
        if i < len(columns):
            c = columns[i]
        else:
            q, x = ends[137*i % len(ends)]
            c = (1 + (733*i) % 20000, x, q, 1 + (13*i + i//7) % 20)
        yield (*v, *vessel_words(*v), *c, *column_words(*c))


def main():
    rows = list(fixtures())
    if any(len({row[start:stop] for row in rows}) != len(rows)
           for start, stop in ((0, 5), (14, 18))):
        raise ValueError("duplicate design")
    def signs(i):
        return {(r[i] > 0) - (r[i] < 0) for r in rows}

    if signs(12) != {-1, 0, 1} or signs(13) != {-1, 1} or signs(21) != {-1, 0, 1}:
        raise ValueError("missing margin or envelope sign")
    print(len(rows))
    for row in rows:
        print(*row)


if __name__ == "__main__":
    main()
