"""Produce deterministic rational and integer certificates, without a verifier dependency."""

import argparse
import json
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import chain, product
from math import comb, gcd, lcm
from pathlib import Path


def transpose(matrix):
    return tuple(zip(*matrix))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def apply(matrix, x):
    return tuple(dot(row, x) for row in matrix)


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return b * f - c * e, c * d - a * f, a * e - b * d


def determinant(matrix):
    a, b, c = matrix
    return dot(a, cross(b, c))


def reciprocal(matrix):
    a, b, c = transpose(matrix)
    normals = cross(b, c), cross(c, a), cross(a, b)
    volume = dot(a, normals[0])
    return transpose(tuple(tuple(Q(x, volume) for x in v) for v in normals))


def diagonal(x, y, z):
    return (x, 0, 0), (0, y, 0), (0, 0, z)


def symmetric(x, y):
    return (x, y, y), (y, x, y), (y, y, x)


def bases():
    bcc = symmetric(Q(-1, 2), Q(1, 2))
    fcc = symmetric(0, Q(1, 2))
    height = Q(3, 2)
    cells = {
        "sc": diagonal(1, 1, 1),
        "bcc": bcc,
        "fcc": fcc,
        "diamond": fcc,
        "tetragonal": diagonal(1, 1, height),
        "bct": (*bcc[:2], tuple(height * x for x in bcc[2])),
        "orthorhombic": diagonal(1, height, 2),
        "rhombohedral": symmetric(1, Q(1, 5)),
        "monoclinic": ((1, 0, Q(1, 3)), (0, height, 0), (0, 0, 2)),
    }
    for name, rows in cells.items():
        yield name, tuple(tuple(map(Q, row)) for row in rows)


def lattices():
    n, h = (-2, 3, 5), (3, -1, 2)
    for name, direct in bases():
        dual = reciprocal(direct)
        columns = transpose(dual)
        gram = [apply(columns, v) for v in columns]
        motif = [(Q(0),) * 3]
        if name == "diamond":
            motif.append((Q(1, 4),) * 3)
        r, g = apply(direct, n), apply(dual, h)
        phase = dot(r, g)
        if phase.denominator != 1:
            raise ArithmeticError("nonintegral Laue phase")
        yield {
            "name": name,
            "A": direct, "B": dual, "gram": gram, "motif": motif,
            "volume": abs(determinant(direct)),
            "dual_volume": abs(determinant(dual)),
            "n": n, "h": h, "phase": phase.numerator, "d_inv2": dot(g, g),
        }


def shells():
    radius = 2
    for name, direct in bases():
        if name not in ("sc", "bcc", "fcc"):
            continue
        counts = Counter()
        for n in product(range(-radius, radius + 1), repeat=3):
            if any(n):
                r = apply(direct, n)
                counts[dot(r, r)] += 1
        r2 = sorted(counts)[:3]
        # Outside the cube some |n_i| = |b_i . r| is at least radius + 1.
        max_dual2 = max(dot(b, b) for b in transpose(reciprocal(direct)))
        if max_dual2 * r2[-1] >= (radius + 1) ** 2:
            raise ArithmeticError("shell enumeration might be incomplete")
        yield {
            "name": name, "r2": r2, "counts": [counts[x] for x in r2],
            "eta2_over_pi2": r2[0] ** 3 / (36 * determinant(direct) ** 2),
        }


# Conventional coordinates in quarter units. Empty species contribute zero.
ORIGIN = ((0, 0, 0),)
CENTER = ((2, 2, 2),)
FACE = ORIGIN + ((0, 2, 2), (2, 0, 2), (2, 2, 0))


def shifted(sites, offset):
    return tuple(tuple((x + offset) % 4 for x in v) for v in sites)


SITES = {
    "sc": (ORIGIN, ()),
    "bcc": (ORIGIN + CENTER, ()),
    "fcc": (FACE, ()),
    "diamond": (FACE + shifted(FACE, 1), ()),
    "nacl": (FACE, shifted(FACE, 2)),
    "cscl": (ORIGIN, CENTER),
    "zincblende": (FACE, shifted(FACE, 1)),
}


def amplitude(hkl, sites):
    populations = [0, 0, 0, 0]
    for site in sites:
        populations[dot(hkl, site) % 4] += 1
    return populations[0] - populations[2], populations[1] - populations[3]


def structures():
    for name, (first, second) in SITES.items():
        for hkl in product(range(4), repeat=3):
            a, b = amplitude(hkl, first), amplitude(hkl, second)
            yield {
                "name": name, "hkl": hkl, "a": a, "b": b,
                "intensity": [dot(a, a), 2 * dot(a, b), dot(b, b)],
            }


def monic_quotient(coeffs, divisor):
    """Divide in Z[x], storing coefficients from the constant term up."""
    work = list(coeffs)
    result = [0] * (len(work) - len(divisor) + 1)
    for k in reversed(range(len(result))):
        result[k] = work[k + len(divisor) - 1]
        for j, c in enumerate(divisor):
            work[j + k] -= result[k] * c
    if any(work):
        raise ArithmeticError("inexact polynomial division")
    return tuple(result)


@lru_cache(maxsize=None)
def cyclotomic(n):
    poly = (-1,) + (0,) * (n - 1) + (1,)
    for d in range(1, n):
        if n % d == 0:
            poly = monic_quotient(poly, cyclotomic(d))
    return poly


def real_polynomial(phi):
    """Recover P from phi(x) = x^m P(x + x^(-1)) by triangular elimination."""
    m = len(phi) // 2
    work = list(phi)
    real = [0] * (m + 1)
    for k in reversed(range(m + 1)):
        real[k] = work[m + k]
        for j in range(k + 1):
            work[m - k + 2 * j] -= real[k] * comb(k, j)
    if any(work):
        raise ArithmeticError("nonreciprocal cyclotomic")
    return real


def rotations():
    for n, trace in ((1, 2), (2, -2), (3, -1), (4, 0), (6, 1)):
        if n in (1, 2):
            matrix = diagonal(trace // 2, trace // 2, 1)
        else:
            matrix = ((0, -1, 0), (1, trace, 0), (0, 0, 1))
        metric = diagonal(1, 1, 1)
        if n in (3, 6):
            metric = ((2, trace, 0), (trace, 2, 0), (0, 0, 1))
        yield {"n": n, "M": matrix, "metric": metric}
    for n in (5, 7, 8, 10, 12):
        phi = cyclotomic(n)
        yield {"n": n, "phi": phi, "real": real_polynomial(phi)}


TRANSFORMS = (
    ((1, 2, 0), (0, 1, -3), (0, 0, 1)),
    ((0, 1, 0), (1, 0, 0), (0, 0, 1)),
    diagonal(2, 1, 1),
    ((1, 1, 0), (1, -2, 0), (0, 0, 1)),
    ((1, 0, 1), (0, 1, 1), (0, 0, 6)),
)


def changes():
    for u in TRANSFORMS:
        det = determinant(u)
        inverse = transpose(reciprocal(u))
        missing = next((v for v in diagonal(1, 1, 1)
                        if any(x.denominator != 1 for x in apply(inverse, v))), None)
        yield {"U": u, "det": det, "index": abs(det), "inverse": inverse,
               "missing": missing}


def primitive_integer(matrix):
    entries = tuple(chain.from_iterable(matrix))
    scale = lcm(*(x.denominator for x in entries))
    scaled = tuple((scale * x).numerator for x in entries)
    common = gcd(*scaled)
    return tuple(x // common for x in scaled)


def native():
    matrices = [primitive_integer(reciprocal(a)) for _, a in bases()]
    transforms = TRANSFORMS + (
        diagonal(1000, -999, 998),
        ((1000, 1000, 1000), (-1000, 1000, 1000), (-1000, -1000, 1000)),
    )
    grid = product(range(-4, 5), repeat=3)
    extremes = ((1000000, -999999, 999998), (-999997, 1000000, -1000000))
    for i, hkl in enumerate(chain(grid, extremes)):
        m = matrices[i % len(matrices)]
        u = transforms[i % len(transforms)]
        amps = [amplitude(hkl, SITES[name][0]) for name in ("sc", "bcc", "fcc", "diamond")]
        g = tuple(dot(m[j:j + 3], hkl) for j in (0, 3, 6))
        yield [*hkl, *m, *chain.from_iterable(u), *(dot(a, a) for a in amps),
               dot(g, g), determinant(u)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    directory = parser.parse_args().directory
    directory.mkdir(parents=True, exist_ok=True)
    for family in (lattices, shells, structures, rotations, changes, native):
        path = directory / (family.__name__ + ".jsonl")
        with path.open("w", encoding="ascii", newline="\n") as output:
            for record in family():
                line = json.dumps(record, sort_keys=True, separators=(",", ":"), default=str)
                output.write(line + "\n")


if __name__ == "__main__":
    main()
