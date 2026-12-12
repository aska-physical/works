"""Validate cutoff ordering and enumerate the lattice by column."""

from copy import deepcopy
from fractions import Fraction
from math import isqrt


def _positive(text):
    if type(text) is not str:
        raise ValueError("expected a rational string")
    try:
        x = Fraction(text)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    if x <= 0 or str(x) != text:
        raise ValueError("nonpositive or noncanonical rational")
    return x


def _indices(items, size):
    if type(items) is not list or any(
        type(item) is not list or len(item) != size or any(type(i) is not int for i in item)
        for item in items
    ):
        raise ValueError("malformed index list")


def _check_band(row):
    """All nonzero indices other than 10, 01, 20 dominate 30, 02 or 11."""
    if set(row) != {"kind", "a", "b", "first", "second", "aspect", "ratio",
                    "dominant", "runners_up"}:
        raise ValueError("bandwidth schema")
    _indices(row["dominant"], 2)
    _indices(row["runners_up"], 2)
    a, b, first, second, aspect, ratio = (
        _positive(row[k]) for k in ("a", "b", "first", "second", "aspect", "ratio")
    )
    if a <= b or aspect * b != a or not first < second:
        raise ValueError("aspect or cutoff ordering")

    # Compare squared cutoffs in units of 1/(ab)^2.
    low, high = (first * a * b) ** 2, (second * a * b) ** 2
    x, y = b * b, a * a
    if low != x or row["dominant"] != [[1, 0]]:
        raise ValueError("dominant TE mode")
    if high > y or high > 4 * x or any(z <= high for z in (9 * x, 4 * y, x + y)):
        raise ValueError("lower bound on the remaining spectrum")
    tied = [ij for ij, z in (([0, 1], y), ([2, 0], 4 * x)) if z == high]
    if not tied or row["runners_up"] != tied or (len(tied) == 2) != (aspect == 2):
        raise ValueError("incomplete second cutoff")
    if first * ratio != second or ratio > 2 or (ratio == 2) != (aspect >= 2):
        raise ValueError("single-mode ratio")


def _check_ellipse(row):
    """Clear denominators, then count each column using an integer square root."""
    if set(row) != {"kind", "a", "b", "k0", "semiaxes", "modes", "cutoff",
                    "points", "te", "tm", "total"}:
        raise ValueError("lattice schema")
    _indices(row["modes"], 3)
    _indices(row["cutoff"], 2)
    a, b, k = (_positive(row[name]) for name in ("a", "b", "k0"))
    u = a.denominator * b.numerator * k.denominator
    v = b.denominator * a.numerator * k.denominator
    t = k.numerator * a.numerator * b.numerator
    if row["semiaxes"] != [str(Fraction(t, u)), str(Fraction(t, v))]:
        raise ValueError("ellipse semiaxes")
    # Every positive m <= t/u contributes an axis point in the closed ellipse.
    if t // u + t // v > len(row["modes"]) + len(row["cutoff"]):
        raise ValueError("missing axis points")
    te = tm = 0
    edge = []
    for m in range(t // u + 1):
        remaining = t * t - (m * u) ** 2
        top = isqrt(remaining) // v
        if (top * v) ** 2 == remaining:
            edge.append([m, top])
            top -= 1
        for n in range(int(m == 0), top + 1):
            interior = int(min(m, n) > 0)
            if te >= len(row["modes"]) or row["modes"][te] != [m, n, 1 + interior]:
                raise ValueError("incorrect propagating pair or multiplicity")
            te += 1
            tm += interior
    if row["cutoff"] != edge or len(row["modes"]) != te:
        raise ValueError("ellipse boundary or extra modes")
    for name, expected in (("te", te), ("tm", tm), ("points", te), ("total", te + tm)):
        if type(row[name]) is not int or row[name] != expected:
            raise ValueError("incorrect mode count")


def verify(row):
    if type(row) is not dict:
        raise ValueError("expected a spectrum record")
    if row.get("kind") == "bandwidth":
        _check_band(row)
    elif row.get("kind") == "lattice":
        _check_ellipse(row)
    else:
        raise ValueError("unknown spectrum record")


def mutations(row):
    """Try a spurious tie, an illicit TM axis mode or a closed ellipse."""
    if row["kind"] == "bandwidth":
        bad = deepcopy(row)
        bad["runners_up"] = [[0, 1]] if len(row["runners_up"]) == 2 else [[0, 1], [2, 0]]
        yield bad
        bad = deepcopy(row)
        bad["dominant"].append([0, 1])
        yield bad
        return
    bad = deepcopy(row)
    bad["modes"].insert(0, [0, 0, 1])
    for key in ("points", "te", "total"):
        bad[key] += 1
    yield bad
    if row["modes"]:
        bad = deepcopy(row)
        bad["modes"][0][2] = 2
        bad["tm"] += 1
        bad["total"] += 1
        yield bad
    if row["cutoff"]:
        bad = deepcopy(row)
        m, n = bad["cutoff"].pop()
        weight = 2 if m and n else 1
        bad["modes"].append([m, n, weight])
        bad["modes"].sort()
        bad["te"] += 1
        bad["points"] += 1
        bad["tm"] += weight - 1
        bad["total"] += weight
        yield bad
