"""Verify supplied witnesses by substitution, sign tests and conservation laws."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import binary32
import schedules
from identities import check_identities


# Independent of the calculations used to construct the records.
EXPONENTS = dict(viscous=(2, 1), evaporation=(3, 2), lattice=(5, 3),
                 boundary=(6, 4), surface=(7, 4))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fields(row, keys):
    require(type(row) is dict and set(row) == set(keys), f"invalid fields, expected {keys}")


def count(rows, n):
    require(type(rows) is list and len(rows) == n, f"expected {n} rows")


def fraction(value):
    require(type(value) is str, "rational fields must be strings")
    try:
        result = Q(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("invalid fraction") from exc
    require(str(result) == value, f"noncanonical fraction {value}")
    return result


def numbers(row, names, other=""):
    keys = names.split()
    fields(row, keys + other.split())
    return tuple(fraction(row[k]) for k in keys)


def check_growth(rows):
    count(rows, 15)
    for i, row in enumerate(rows):
        a, b, x, z, y, k, t, u, lam, ratio, speed = numbers(
            row, "a1 a2 x1 x2 y K t1 t2 radius_ratio time_ratio acceleration",
            "mechanism n p")
        m = tuple(EXPONENTS)[i // 3]
        n, p = EXPONENTS[m]
        require(row["mechanism"] == m and type(row["n"]) is type(row["p"]) is int
                and (row["n"], row["p"]) == (n, p), "mechanism exponents")
        require(a == 12 and k == Q(i // 3 + 1, 125) and
                (lam, y) == ((Q(1, 2), Q(1, 10)), (Q(2, 3), Q(3, 20)),
                             (Q(7, 8), Q(1, 20)))[i % 3], "growth inputs")
        require(b == a*lam and x/a == z/b == y, "geometric similarity")
        require(k*t == y**n * a**p and k*u == y**n * b**p, "neck law")
        require(0 < ratio == u/t == lam**p < 1 and ratio*speed == 1, "Herring law")


def check_dominance(table):
    fields(table, ("a", "coefficients", "pairs", "probes"))
    a = table["a"]
    require(type(a) is int and a == 10, "crossover radius")
    k = dict(zip(EXPONENTS, numbers(table["coefficients"], " ".join(EXPONENTS))))
    require(k["viscous"] == Q(1, 500) and min(k.values()) > 0, "rate coefficients")
    count(table["pairs"], 10)
    count(table["probes"], 9)
    thresholds = {}
    for row, (lo, hi) in zip(table["pairs"], combinations(EXPONENTS, 2)):
        b, = numbers(row, "threshold", "higher lower exponent")
        n, p = EXPONENTS[hi]
        m, q = EXPONENTS[lo]
        require((row["higher"], row["lower"]) == (hi, lo) and
                type(row["exponent"]) is int and row["exponent"] == n-m, "pair exponents")
        require(b * n * a**p * k[lo] == m * a**q * k[hi], "crossover threshold")
        thresholds[hi, lo] = n-m, b

    descending = list(reversed(EXPONENTS))
    for j, probe in enumerate(table["probes"], 1):
        y, = numbers(probe, "y", "rates leaders")
        require(y == Q(j, 50), "rate probe")
        rates = dict(zip(EXPONENTS, numbers(probe["rates"], " ".join(EXPONENTS))))
        for name, (n, p) in EXPONENTS.items():
            require(n * y**(n-1) * rates[name] * a**p == k[name], "differential neck law")
        for (hi, lo), (d, b) in thresholds.items():
            require((rates[hi] - rates[lo]) * y**d == rates[lo] * (b-y**d),
                    "rate ordering")
        leaders = [m for m in rates if rates[m] == max(rates.values())]
        require(probe["leaders"] == leaders == descending[(j-1)//2:j//2+1][::-1],
                "dominance sequence")


def check_transport(rows):
    count(rows, 2)
    for row, m in zip(rows, ("surface", "evaporation")):
        a, k, gamma, transfer, shrink, load, drop = numbers(
            row, "a K gamma transferred shrinkage load_ratio stress_drop", "mechanism start end")
        require(row["mechanism"] == m and (a, k, gamma) == (10, Q(1, 1000), 1),
                "surface source")
        n, p = EXPONENTS[m]
        for key, target in (("start", Q(1, 20)), ("end", Q(3, 20))):
            y, t, pitch, deposited, outside, bulk, rho, area, b, stress = numbers(
                row[key], "y time pitch deposited outside bulk density area curvature_radius capillary")
            require(y == target and t*k == a**p * y**n, "transfer time")
            require(pitch == 2*a and bulk == 5*a**3, "fixed centres")
            require(area == (a*y)**2 == 2*a*b and deposited == b*area, "neck geometry")
            require(3*(outside+deposited) == 8*a**3 and outside > 0, "source mass")
            require(rho * bulk == outside+deposited and rho == Q(8, 15), "constant density")
            require(stress*a*y**2 == gamma*(2-y), "curvature")
        start, end = row["start"], row["end"]

        def increase(field):
            return fraction(end[field]) - fraction(start[field])

        require(increase("time") > 0 and transfer == increase("deposited") ==
                -increase("outside") > 0, "conservative transfer")
        require(shrink == increase("pitch") == increase("density") == 0, "zero shrinkage")
        require(load == fraction(end["area"])/fraction(start["area"]) == 9, "bond area")
        require(drop == -increase("capillary") > 0, "capillary drop")


def check_dimensions(rows):
    count(rows, 4)
    samples = [(Q(1, 2), 25, 20, 20, Q(1, 20)), (Q(3, 5), 48, 42, Q(841, 20), Q(1, 20)),
               (Q(3, 5), 48, 42, Q(421, 10), Q(1, 20)), (Q(4, 5), 15, 15, 15, 0)]
    for row, sample in zip(rows, samples):
        d, rho, green, length, nominal, tol, shrink, tool, low, high = numbers(
            row, "rho0 rho green length target tolerance shrinkage tool_factor rho_min rho_max",
            "within")
        require((d, green, length, nominal, tol) == sample, "dimension inputs")
        mass = d * green**3
        require(d <= rho <= 1 and rho*length**3 == mass, "mass conservation")
        require((1-shrink)*green == length and length*tool == green, "shrinkage or tooling")
        require(low == max(d, mass/(nominal+tol)**3) and
                high == min(1, mass/(nominal-tol)**3), "density tolerance interval")
        require(row["within"] is (low <= rho <= high) and
                row["within"] is (nominal-tol <= length <= nominal+tol), "tolerance decision")


def check_warp(row):
    h, sag, volume, d, rho, iso = numbers(
        row, "h midspan_sag volume rho0 rho isotropic_scale", "stretches axial_cubes bottom")
    count(row["stretches"], 3)
    count(row["axial_cubes"], 3)
    sx, sy, sz = map(fraction, row["stretches"])
    require((sx, sy, sz, h, d) == (Q(8, 9), Q(9, 10), Q(16, 25), Q(1, 25), Q(1, 2)),
            "bridge geometry")
    count(row["bottom"], 5)
    for j, elevation in enumerate(row["bottom"]):
        require(16*fraction(elevation) == h*j*(j-4), "support and span heights")
    require(sag == h/4 > 0 and sx*sy*sz == volume == iso**3 and volume*rho == d,
            "bridge Jacobian or mass")
    for s, cube in zip((sx, sy, sz), row["axial_cubes"]):
        require(fraction(cube) == s**3 != volume, "axial cube cannot recover volume")


def check_pores(rows):
    count(rows, 4)
    samples = [(Q(10), Q(j, 20), Q(9, 10)) for j in (1, 4, 9)]
    samples.append((Q(1, 10), Q(16, 125), Q(19, 20)))
    for row, sample in zip(rows, samples):
        r0, p0, g, d, square, r, pressure, rho, ceiling, initial, below, at, above = numbers(
            row, "r0 p0 gamma rho0 equilibrium_squared equilibrium pressure density_at_balance "
                 "ceiling initial below at above")
        require((r0, p0, d) == sample and g == 1 and r > 0, "pore inputs")
        gas = p0*r0**3
        require(r**2 == square and 2*g == pressure*r and gas == pressure*r**3,
                "Laplace balance")
        for u, margin in ((r0, initial), (r/2, below), (r, at), (2*r, above)):
            require(u**3 * margin == 2*g*u**2-gas, "pressure residual")
        require(below < at == 0 < above, "stability")
        require((1-rho)*d*r0**3 == (1-d)*rho*r**3 and 0 < rho <= ceiling < 1,
                "residual porosity")
        require(ceiling == (rho if initial > 0 else d), "density ceiling")


def check_corpus(payload, summary):
    """Recheck all oracle outputs with denominators cleared, before exporting to C."""
    rows = payload.splitlines()
    require(len(rows) == 16387 and len(set(rows)) == len(rows), "schedule coverage")
    tests = ("surface_minus_boundary", "mass_change", "capillary_minus_gas", "higher_minus_lower")
    fields(summary, ("rows", "sha256", *tests))
    require(type(summary["rows"]) is int and summary["rows"] == len(rows) and
            summary["sha256"] == sha256(payload).hexdigest(), "schedule digest or size")
    totals = [Counter() for _ in tests]
    pair_coverage = set()
    for line in rows:
        (a2, a1, p, ks, kb, x, a, d, d0, length, green, r, r0, p0, g,
         hi, lo, ch, cl, u, v, top, bottom, *decisions) = (
            int(word) for word in line.split())
        require(top == a2**p and bottom == a1**p and len(decisions) == 4, "time powers")
        for total, s, diff in zip(totals, decisions, (
                6*ks*a - 7*kb*x, d*length**3 - d0*green**3, 2*g*r**2 - p0*r0**3,
                ch*v**(hi-lo) - cl*u**(hi-lo))):
            require(s == (diff > 0) - (diff < 0), "schedule sign")
            total[str(s)] += 1
        pair_coverage.add((lo, hi, decisions[-1]))
    require(pair_coverage == {(lo, hi, s) for lo, hi in combinations((2, 3, 5, 6, 7), 2)
                              for s in (-1, 0, 1)}, "pairwise sign coverage")
    for name, total in zip(tests, totals):
        fields(summary[name], ("-1", "0", "1"))
        require(all(type(n) is int and n > 0 for n in summary[name].values())
                and summary[name] == dict(total), "schedule sign counts")


def reject(token):
    raise ValueError(f"invalid non-integer token {token}")


def unique_fields(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate field")
    return result


def parse(data):
    return json.loads(data, parse_float=reject, parse_constant=reject, object_pairs_hook=unique_fields)


CHECKS = dict(growth=check_growth, dominance=check_dominance, transport=check_transport,
              dimensions=check_dimensions, warp=check_warp, pores=check_pores,
              binary32=binary32.verify_witnesses)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export-schedules", action="store_true")
    args = parser.parse_args()
    check_identities()
    directory = ROOT / "certificates"
    for name, check in CHECKS.items():
        check(parse((directory / f"{name}.json").read_bytes()))
    payload, _ = schedules.corpus()
    check_corpus(payload, parse((directory / "schedules.json").read_bytes()))
    if args.export_schedules:
        (ROOT / "build").mkdir(exist_ok=True)
        (ROOT / "build" / "schedules.txt").write_bytes(payload)
    print("Verified 9 theorems, 4 counterexamples and 16387 scaled schedules")


if __name__ == "__main__":
    main()
