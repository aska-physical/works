"""Verify the exact certificates from their physical and algebraic constraints."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import re


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def rational(value):
    require(type(value) is str and re.fullmatch(r"-?[0-9]+(?:/[0-9]+)?", value),
            "expected a rational string")
    try:
        x = Fraction(value)
    except (ValueError, ZeroDivisionError) as exc:
        raise ValueError("invalid rational") from exc
    require(str(x) == value, "noncanonical rational")
    return x


def integer(value):
    require(type(value) is int, "expected an integer")
    return value


def vector(value, length):
    require(type(value) is list and len(value) == length, "invalid vector length")
    return [rational(x) for x in value]


def fields(row, names):
    require(type(row) is dict and set(row) == set(names.split()), "invalid fields")


def read_q(row, names):
    return tuple(rational(row[key]) for key in names.split())


def flux_bound(n, r, ratio):
    """Check the finite geometric sum and the sign of its next decrement."""
    u = r**n
    prefactor = (1 + r) / (1 - r)
    require(n * ratio * (1 + u) == prefactor * (1 - u), "geometric flux sum")
    require(0 < ratio < min(1, prefactor / n), "flux or thickness bound")

    # Pair reciprocal terms around the middle power in sum(r^j, j=0..2n).
    # Each square is positive, so the ratio decreases for every n at fixed r.
    positive = sum(r**(n - k) * (1 - r**k)**2 for k in range(1, n + 1))
    decrease = (n + 1) * (1 - u) * (1 + u * r) - n * (1 - u * r) * (1 + u)
    require(decrease == (1 - r) * positive > 0, "flux monotonicity")


def interior_bound(n, r, interior, following, alpha):
    """Exclude both endpoints to obtain a mesh-independent thickness bound."""
    m = n - 1
    require(m * interior * (1 - r) * (1 + r**n) == 2 * r * (1 - r**m),
            "interior geometric sum")
    factor = Fraction(n, m) * (1 - r**m) / (1 + r**n)
    require((n * interior)**2 * alpha == 4 * r * factor**2 < 16, "interior thickness bound")
    require(0 < following < interior < 1, "strict interior decrease")
    squares = sum((r**k - r**(m - k))**2 for k in range(m + 1))
    decrease = ((m + 1) * (1 - r**m) * (1 + r**(m + 2))
                - m * (1 - r**(m + 1)) * (1 + r**(m + 1)))
    require(decrease == (1 - r**2) * squares / 2 > 0, "interior monotonicity")


def slab(row):
    fields(row, "m mu ns q h b0 N inv r B J ratio next_ratio bound interior next_interior")
    m, mu, ns, q, h, b0 = read_q(row, "m mu ns q h b0")
    inv, r, ratio, following, bound = read_q(row, "inv r ratio next_ratio bound")
    interior, next_interior = read_q(row, "interior next_interior")
    n = integer(row["N"])
    require(2 <= n <= 256, "slab mesh")
    b = vector(row["B"], n + 1)
    j = vector(row["J"], n)
    require(min(m, mu, q, h, b0) > 0 and ns >= 0, "slab parameters")
    require(m * inv == mu * ns * q**2, "London inverse depth squared")
    require(0 < r <= 1 and (1 - r)**2 == h**2 * inv * r, "decay equation")

    # The two endpoints and tridiagonal stencil determine a unique field.
    require(b[0] == b[-1] == b0 and b == b[::-1], "slab boundary or symmetry")
    for k in range(1, n):
        require(b[k - 1] + b[k + 1] == (2 + h**2 * inv) * b[k], f"stencil {k}")
        require((1 + r**n) * b[k] == b0 * (r**k + r**(n - k)), f"profile {k}")
    for k, current in enumerate(j):
        require(mu * h * current == b[k] - b[k + 1], f"Ampere edge {k}")
        require(current == -j[-k - 1], f"current reflection {k}")
    require(h * sum(j) == 0, "total screening current")
    require(sum(b) - b0 == n * b0 * ratio, "trapezoidal flux")
    require(sum(b[1:-1]) == (n - 1) * b0 * interior, "interior flux")
    require(n * next_interior + 1 == (n + 1) * following, "next interior flux")
    if ns == 0:
        require(r == 1 and all(x == b0 for x in b) and not any(j), "normal field")
        require(ratio == following == bound == interior == next_interior == 1, "normal flux")
        return {"normal"}

    require(0 < r < 1 and all(0 < x < b0 for x in b[1:-1]), "Meissner field")
    require(all(x > 0 for x in j[:n // 2]), "surface current orientation")
    require(bound * n * (1 - r) == 1 + r, "inverse thickness bound")
    require((bound * n)**2 == 1 + 4 / (h**2 * inv), "mesh and thickness bound")
    require((n + 1) * following * (1 + r**(n + 1)) * (1 - r)
            == (1 + r) * (1 - r**(n + 1)), "next slab flux")
    require(0 < following < ratio, "strict flux decrease")
    flux_bound(n, r, ratio)
    interior_bound(n, r, interior, next_interior, h**2 * inv)
    return {"screened"}


def gl(row):
    fields(row, "lambda2 xi2 hc2 k2 upper2 ratio2 gap tag")
    depth, coherence, hc2, k2, upper2, ratio2, gap = read_q(
        row, "lambda2 xi2 hc2 k2 upper2 ratio2 gap")
    require(min(depth, coherence, hc2) > 0, "GL scales")
    require(k2 * coherence == depth, "kappa squared")
    require(upper2 * coherence == 2 * hc2 * depth, "upper critical field")
    require(upper2 == ratio2 * hc2 and ratio2 == 2 * k2, "field ratio")
    require(gap == hc2 - upper2 == (1 - 2 * k2) * hc2, "critical field gap")
    if 2 * depth < coherence:
        tag = "I"
        require(upper2 < hc2 and gap > 0, "Type-I obstruction")
    elif 2 * depth == coherence:
        tag = "boundary"
        require(upper2 == hc2 and gap == 0, "critical boundary")
    else:
        tag = "II"
        require(upper2 > hc2 and gap < 0, "Type-II ordering")
    require(row["tag"] == tag, "GL classification")
    cases = {tag}
    if 0 < abs(2 * k2 - 1) <= Fraction(1, 100):
        cases.add("near-" + tag)
    return cases


def junction(row):
    fields(row, "t c s ic ib hplanck e voltage phi0 ej current u0 tilt slope margin freq tag")
    t, c, s, ic, ib = read_q(row, "t c s ic ib")
    planck, e, voltage, quantum = read_q(row, "hplanck e voltage phi0")
    ej, current, u0, tilt, slope = read_q(row, "ej current u0 tilt slope")
    margin, freq = read_q(row, "margin freq")
    require(min(ic, planck, e) > 0, "junction scales")
    require(c + t * s == 1 and s == t * (1 + c), "stereographic projection")
    require(c**2 + s**2 == 1 and current == ic * s, "DC relation")
    require(quantum * 2 * e == planck, "pair flux quantum")
    require(freq * quantum == voltage and freq * planck == 2 * e * voltage,
            "signed AC frequency")

    # Differentiate both projection equations using dt/dphi=(1+t^2)/2.
    # Solve the resulting linear system for dc/dphi and ds/dphi.
    dc = -(s + t * (1 + c)) / 2
    ds = (1 + c - t * s) / 2
    require(dc == -s and ds == c, "phase derivative")
    require(ej == ic and u0 + ej * c == ej and tilt == -ib, "washboard coefficients")
    require(-ej * dc == current and slope == current - ib == -ej * dc + tilt,
            "washboard derivative")

    # At equilibrium margin is the required squared real cosine.
    require(ic**2 * margin + ib**2 == ic**2, "equilibrium circle")
    require(ic**2 * margin == (ic * c)**2 + slope * (current + ib), "bias residual")
    if abs(ib) > ic:
        tag = "over"
        require(margin < 0, "static obstruction")
        # Unit ohmic shunt without capacitance. The AC probe above is independent.
        drop = ib - current
        require(abs(drop) >= abs(ib) - ic > 0 and ib * drop > 0 and abs(drop / quantum) > 0,
                "running state bound")
    elif abs(ib) == ic:
        tag = "critical"
        require(margin == 0, "critical bias")
    else:
        tag = "sub"
        require(0 < margin <= 1, "static branch")
    require(row["tag"] == tag, "bias classification")
    cases = {tag, "V+" if voltage > 0 else "V-" if voltage < 0 else "V0"}
    if ib:
        cases.add("I+" if ib > 0 else "I-")
    if abs(abs(ib) / ic - 1) == Fraction(1, 100000):
        cases.add("near-" + tag)
    return cases


def circle(t):
    c = 2 / (1 + t**2) - 1
    return c, t * (1 + c)


def squid(row):
    fields(row, "a d i1 i2 c1 s1 c2 s2 diff current sym peak2 sym2 min2 max2 span")
    a, d, i1, i2 = read_q(row, "a d i1 i2")
    c1, s1, c2, s2, diff = read_q(row, "c1 s1 c2 s2 diff")
    current, sym, peak2, sym2 = read_q(row, "current sym peak2 sym2")
    low, high, span = read_q(row, "min2 max2 span")
    require(min(i1, i2) > 0, "SQUID scales")
    ca, sa = circle(a)
    cd, sd = circle(d)
    require(c1**2 + s1**2 == c2**2 + s2**2 == 1, "unit junction phasors")
    # Undo the two opposite rotations to recover the common mean phase.
    require(c1 * cd + s1 * sd == c2 * cd - s2 * sd == ca, "mean cosine")
    require(s1 * cd - c1 * sd == s2 * cd + c2 * sd == sa, "mean sine")
    require(diff == c1 * c2 + s1 * s2 == 2 * cd**2 - 1, "flux cosine")
    require(sym == i1 * (s1 + s2) == 2 * i1 * sa * cd, "symmetric current")
    require(sym2 == sym**2 + (i1 * (c1 + c2))**2 == 4 * i1**2 * cd**2,
            "symmetric peak")

    # Common phase rotation preserves the phasor norm. For positive peak2
    # the rotation (cos,sin)=(current,in_phase)/sqrt(peak2) attains it.
    in_phase = i1 * c1 + i2 * c2
    require(current == i1 * s1 + i2 * s2, "weighted current")
    require(peak2 == current**2 + in_phase**2 == i1**2 + i2**2 + 2 * i1 * i2 * diff,
            "phasor norm")
    require(low == (i1 - i2)**2 and high == (i1 + i2)**2, "extrema")
    require(span == high - low == 4 * i1 * i2 > 0, "modulation span")
    require(peak2 - low == span * cd**2 and high - peak2 == span * sd**2,
            "modulation law")
    if sd == 0:
        flux = "integer"
        require(peak2 == high and sym2 == 4 * i1**2, "constructive peak")
    elif cd == 0:
        flux = "half"
        require(s1 == -s2 and sym == sym2 == 0 and peak2 == low, "half flux")
        require((peak2 > 0) == (i1 != i2), "asymmetric residual")
    else:
        flux = "between"
        require(low < peak2 < high, "intermediate flux")
    return {("equal-" if i1 == i2 else "unequal-") + flux}


def nearest(f, lo, hi, e0, energy):
    # For all more distant integers, squared distances increase outwards.
    require(hi - lo in (0, 1), "nearest winding range")
    require(energy == e0 * (lo - f)**2 == e0 * (hi - f)**2, "kinetic energy")
    require(e0 * (lo - 1 - f)**2 > energy < e0 * (hi + 1 - f)**2, "adjacent branches")
    require(0 <= 4 * energy <= e0 and (4 * energy == e0) == (hi != lo),
            "half-flux frustration")


def ring(row):
    fields(row, "m ns q hplanck e0 n phi0 f flux circulation fluxoid lo hi energy shift shifted")
    m, ns, q, planck, e0 = read_q(row, "m ns q hplanck e0")
    quantum, f, flux, circulation, fluxoid = read_q(row, "phi0 f flux circulation fluxoid")
    n, lo, hi, shift = (integer(row[key]) for key in ("n", "lo", "hi", "shift"))
    energy, shifted = read_q(row, "energy shifted")
    require(min(m, ns, q, planck, e0) > 0 and shift != 0, "ring scales or shift")
    require(q * quantum == planck and flux == f * quantum, "ring flux units")
    require(q * flux + m * circulation / (ns * q) == n * planck, "winding condition")
    require(fluxoid == flux + m * circulation / (ns * q**2) == n * quantum,
            "fluxoid quantization")
    nearest(f, lo, hi, e0, energy)
    nearest(f + shift, lo + shift, hi + shift, e0, shifted)
    require(shifted == energy, "periodicity")
    cases = {"integer" if energy == 0 else "half" if lo != hi else "between"}
    cases.add("shift+" if shift > 0 else "shift-")
    if n:
        cases.add("n+" if n > 0 else "n-")
    if f < 0:
        cases.add("negative")
    return cases


SCHEMAS = {
    "slab": (slab, {"normal", "screened"}),
    "gl": (gl, {"I", "II", "boundary", "near-I", "near-II"}),
    "junction": (junction, {"sub", "critical", "over", "I+", "I-", "V+", "V-", "V0",
                            "near-sub", "near-over"}),
    "squid": (squid, {a + "-" + b for a in ("equal", "unequal")
                      for b in ("integer", "half", "between")}),
    "ring": (ring, {"integer", "half", "between", "shift+", "shift-", "negative", "n+", "n-"}),
}


def check_record(kind, row):
    require(type(kind) is str and kind in SCHEMAS, "unknown certificate kind")
    return SCHEMAS[kind][0](row)


def verify_file(directory, kind):
    path = directory / (kind + ".jsonl")
    seen = set()
    covered = set()
    families = {}
    with path.open("rb") as stream:
        for line, raw in enumerate(stream, 1):
            try:
                row = json.loads(raw)
                canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
                require(raw == canonical.encode("ascii"), "noncanonical JSON line")
                require(raw not in seen, "duplicate record")
                seen.add(raw)
                covered.update(check_record(kind, row))
                if kind == "slab" and row["ns"] != "0":
                    key = tuple(row[name] for name in ("m", "mu", "ns", "q", "h", "b0"))
                    family = families.setdefault(key, {})
                    family[row["N"]] = rational(row["ratio"])
            except ValueError as exc:
                raise ValueError(f"{path.name} line {line}: {exc}") from exc
    missing = SCHEMAS[kind][1] - covered
    require(not missing, f"{path.name} missing cases {sorted(missing)}")
    if kind == "slab":
        adequate = False
        for family in families.values():
            sizes = sorted(family)
            for i, j in zip(sizes, sizes[1:]):
                require(family[i] > family[j], "slab family monotonicity")
            if sizes[-1] >= 128 and {n % 2 for n in sizes} == {0, 1}:
                adequate = True
        require(adequate, "missing extended thickness sequence")
    return len(seen)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parent / "data")
    args = parser.parse_args()
    try:
        counts = {key: verify_file(args.data, key) for key in SCHEMAS}
    except (OSError, ValueError) as exc:
        raise SystemExit(f"FAIL {exc}") from exc
    print("exact PASS", *(f"{k}={v}" for k, v in counts.items()), f"total={sum(counts.values())}")


if __name__ == "__main__":
    main()
