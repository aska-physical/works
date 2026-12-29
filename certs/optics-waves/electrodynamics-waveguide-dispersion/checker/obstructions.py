"""Validate longitudinal and TEM obstructions."""

from copy import deepcopy
from fractions import Fraction


# Verification uses parity, a circulation balance and an edge incidence matrix.
# It does not invoke the mode constructors or the grid solver.


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _fraction(s):
    _check(type(s) is str, "expected rational string")
    try:
        value = Fraction(s)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    _check(str(value) == s, "noncanonical fraction")
    return value


def _verify_tm(r):
    _check(r.keys() == {"kind", "m", "n", "terms"}, "TM schema")
    m, n = r["m"], r["n"]
    _check(type(m) is int and type(n) is int and min(m, n) == 0, "TM axis")
    # On a zero axis each sign pair has the same exponent and opposite
    # coefficient. Hence the Laurent polynomial and both derivatives vanish.
    support = [(p, q) for p in sorted({-m, m}) for q in sorted({-n, n})]
    terms = r["terms"]
    _check(type(terms) is list and len(terms) == len(support), "TM support")
    for term, (p, q) in zip(terms, support):
        _check(type(term) is list and all(type(v) is int for v in term)
               and term == [p, q, 0], "TM sine cancellation")


def _verify_te(r):
    _check(r.keys() == {"kind", "m", "n", "a", "b", "omega_mu", "flux_factor",
                        "circulation", "hz"}, "TE schema")
    _check(all(type(r[k]) is int and r[k] == 0 for k in ("m", "n")), "TE indices")
    a, b, om, factor, loop, h = map(_fraction, (
        r["a"], r["b"], r["omega_mu"], r["flux_factor"], r["circulation"], r["hz"]))
    _check(min(a, b, om, factor) > 0 and factor / om == a * b, "TE flux factor")
    _check(loop == 0 and factor * h == loop, "PEC circulation excludes nonzero H_z")
    # With H_z = E_z = 0 any surviving field would be TEM.


def _verify_tem(r):
    _check(r.keys() == {"kind", "nx", "ny", "v0", "minors", "phi", "energy"}, "TEM schema")
    width, height = r["nx"], r["ny"]
    _check(all(type(v) is int and 1 <= v <= 6 for v in (width, height)), "mesh size")
    grid = r["phi"]
    _check(type(grid) is list and len(grid) == height + 2 and
           all(type(line) is list and len(line) == width + 2 for line in grid), "mesh shape")
    size = width * height
    minors = r["minors"]
    _check(type(minors) is list and len(minors) == size and
           all(type(m) is int and m > 0 for m in minors), "positive leading minors")

    wall = _fraction(r["v0"])
    nodes = {(x, y): _fraction(value) for y, line in enumerate(grid)
             for x, value in enumerate(line)}
    interior = {}
    for x, y in nodes:
        if 1 <= x <= width and 1 <= y <= height:
            interior[x, y] = len(interior)
        else:
            _check(nodes[x, y] == wall, "nonconstant conductor potential")

    # Accumulate D^T D and D^T grad(phi), restricting D to interior columns.
    gram = [[Fraction(0)] * size for _ in range(size)]
    div = [Fraction(0)] * size
    energy = Fraction(0)
    for (x, y), value in nodes.items():
        for end in ((x + 1, y), (x, y + 1)):
            if end not in nodes:
                continue
            drop = value - nodes[end]
            energy += drop * drop
            edge = [(interior[p], s) for p, s in (((x, y), 1), (end, -1)) if p in interior]
            for i, si in edge:
                div[i] += si * drop
                for j, sj in edge:
                    gram[i][j] += si * sj
    _check(not any(div), "interior potential is not harmonic")
    _check(_fraction(r["energy"]) == energy == 0, "nonzero transverse field")

    # Symmetric Schur complements give the pivots of LDL^T. Their cumulative
    # products are the leading principal minors, strictly positive for uniqueness.
    det = Fraction(1)
    for k, minor in enumerate(minors):
        pivot = gram[k][k]
        det *= pivot
        _check(pivot > 0 and det == minor, "incorrect Dirichlet minor")
        live = [i for i in range(k + 1, size) if gram[i][k]]
        for i in live:
            factor = gram[i][k] / pivot
            for j in live:
                gram[i][j] -= factor * gram[k][j]


def verify(row):
    """Validate one obstruction or raise ValueError."""
    _check(type(row) is dict and type(row.get("kind")) is str, "missing kind")
    handlers = {"tm_axis": _verify_tm, "te00": _verify_te, "tem": _verify_tem}
    _check(row["kind"] in handlers, "unknown obstruction")
    handlers[row["kind"]](row)


def mutations(row):
    """Yield invalid physical records without changing the source."""
    if row["kind"] == "tm_axis":
        bad = deepcopy(row)
        bad["terms"][0][2] = 1
        yield bad
        yield dict(row, m=1, n=1)
    elif row["kind"] == "te00":
        yield dict(row, hz="1", circulation=row["flux_factor"])
        yield dict(row, omega_mu="0", flux_factor="0")
    else:
        for x, y in ((0, 1), (1, 1)):
            bad = deepcopy(row)
            bad["phi"][y][x] = str(Fraction(row["v0"]) + 1)
            yield bad
        bad = deepcopy(row)
        bad["minors"][-1] += 1
        yield bad
