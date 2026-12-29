"""Prove the planar square completion and check field and binary32 witnesses."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rational(value):
    require(type(value) is str, "expected a string")
    try:
        x = Q(value)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    require(value == str(x), "noncanonical fraction")
    return x


def planar_identity():
    # Variables (f, f', a, a', y=1/(2*kappa^2)) have degrees <= (4,2,2,2,1).
    # Evaluation at degree+1 distinct points per variable proves the polynomial
    # identity by repeated univariate interpolation. Check twice the density.
    grid = product(range(-2, 3), range(-1, 2), range(-1, 2), range(-1, 2), (1, 2))
    for f, df, a, b, y in grid:
        density = 2*y*df**2 + 2*a**2*f**2 + (1 - f**2)**2 + b**2 - 2*b
        derivative = b*f**2 + 2*a*f*df
        squares = 2*(df + a*f)**2 + (b + f**2 - 1)**2
        require(density + 2*derivative == squares + 2*(y-1)*df**2,
                "planar GL square completion")


def check_entry(row):
    keys = "line phi0 lower hc ratio ratio2 gibbs_below gibbs_above".split()
    require(set(row) == set(keys), "vortex-entry fields")
    line, quantum, h1, hc, ratio, square, below, above = map(rational, map(row.get, keys))
    require(min(line, quantum, h1, hc) > 0, "field domain")
    require(line - quantum*h1 == 0, "vortex Gibbs balance")
    require(below == line - quantum*h1/2 > 0, "below entry")
    require(above == line - quantum*3*h1/2 < 0, "above entry")
    require(hc*ratio == h1 <= hc and hc**2*square == h1**2, "lower field ratios")
    return "boundary" if h1 == hc else "below"


def magnitude(bits):
    """Exact nonnegative dyadic value of a finite binary32 magnitude."""
    exponent, mantissa = divmod(bits, 1 << 23)
    if exponent == 0:
        return Q(mantissa, 1 << 149)
    return (mantissa + (1 << 23)) * Q(2)**(exponent - 150)


def nearest(word, exact):
    # For the finite magnitudes used here, the two adjacent bit patterns
    # delimit the rounding cell. This proof uses no floating-point arithmetic.
    require(type(word) is str and len(word) == 8, "word size")
    raw = int(word, 16)
    require(f"{raw:08x}" == word, "hex encoding")
    sign, code = divmod(raw, 1 << 31)
    require(sign == (exact < 0) and code < 0x7f7fffff, "sign or range")
    result = magnitude(code)
    error = abs(abs(exact) - result)
    for other in (code - 1, code + 1):
        if other >= 0:
            alternative = abs(abs(exact) - magnitude(other))
            require(error < alternative or (error == alternative and code % 2 == 0),
                    "not nearest with ties to even")
    return -result if sign else result


def check_trace(row):
    keys = "ic ib offset exact total_bits bias_bits critical_bits ratio_bits square_bits margin_bits"
    require(set(row) == set(keys.split()), "trace fields")
    ic, ib, base, margin = (rational(row[key]) for key in ("ic", "ib", "offset", "exact"))
    require(ic > 0 and ib > 0 and base in (0, 1024), "trace domain")
    require(ic**2 * margin == (ic - ib)*(ic + ib) != 0, "exact margin")
    total = nearest(row["total_bits"], base + ib)
    bias = nearest(row["bias_bits"], total - base)
    critical = nearest(row["critical_bits"], ic)
    require(critical > 0, "critical current rounded to zero")
    measured = nearest(row["ratio_bits"], bias / critical)
    squared = nearest(row["square_bits"], measured**2)
    output = nearest(row["margin_bits"], 1 - squared)

    sign = 1 if ib > ic else -1
    delta = abs(ib/ic - 1)
    half_ulp = Q(1, 2**(24 if sign > 0 else 25))
    if delta == Q(1, 100000):
        if base:
            mode = "lost" if ic == 1 else "reversed"
        else:
            mode = "control" if ic == 1 else "subnormal"
            require(ic == 1 or ic < Q(1, 2**126), "expected a tiny current")
    else:
        require(base == 0 and ic == 1, "direct probe")
        cases = {Q(1, 10**8): "near", half_ulp: "tie", half_ulp*5/4: "outside"}
        require(delta in cases, "unexpected perturbation")
        mode = cases[delta]
    if mode in ("control", "outside"):
        require(output * margin > 0, "expected sign retention")
    elif mode == "reversed":
        require(output * margin < 0, "expected sign reversal")
    else:
        require(output == 0, "expected classification loss")
    return sign, mode


def check_record(kind, row):
    require(type(row) is dict, "expected object")
    if kind == "lower":
        return check_entry(row)
    require(kind == "binary32", "unknown kind")
    return check_trace(row)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent / "data")
    data = parser.parse_args().data
    planar_identity()
    modes = "control lost reversed subnormal near tie outside".split()
    for name, expected in (("lower", {"boundary", "below"}),
                           ("binary32", set(product((-1, 1), modes)))):
        lines = (data / f"{name}.jsonl").read_bytes().splitlines(keepends=True)
        require(len(lines) == len(set(lines)), "duplicate record")
        seen = set()
        for number, line in enumerate(lines, 1):
            try:
                row = json.loads(line)
                canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
                require(line == canonical.encode("ascii"), "noncanonical record")
                seen.add(check_record(name, row))
            except ValueError as exc:
                raise ValueError(f"{name} row {number} failed ({exc})") from exc
        require(seen == expected, f"coverage failure in {name}")
        print(f"{name}={len(lines)}", end=" ")
    print("planar GL identity PASS")


if __name__ == "__main__":
    main()
