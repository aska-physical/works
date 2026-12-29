"""Check the stored witnesses from the equations and independent enclosures."""

from fractions import Fraction as Q
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import algebra
import chart
import crosscheck
import rounding


def require(condition, message):
    if not condition:
        raise ValueError(message)


def exact_only(token):
    raise ValueError(f"non-integral JSON number {token}")


def read(name):
    path = ROOT / "data" / (name + ".json")
    return json.loads(path.read_bytes(), parse_float=exact_only, parse_constant=exact_only)


def interval(values, units=10**6):
    lo, hi = map(Q, values)
    require(0 < lo <= hi and hi-lo <= Q(1, units), "invalid or loose enclosure")
    return lo, hi


def check_speed(values, r, z, n):
    lo, hi = interval(values)
    a, b = crosscheck.speed(r, z, n, 1000, 4)
    require(lo <= a <= b <= hi, "speed does not enclose phase solution")


def verify_cases(rows):
    ratios = ("1/2", "127/128", "1", "201/200", "9/8", "3/2", "2")
    damping = ("0", "1/256", "401/80400", "17/128", "3/4")
    expected = [(r, z) for z in damping for r in ratios if (r, z) != ("1", "0")]
    require([(row["r"], row["zeta"]) for row in rows] == expected, "frequency coverage")
    for i, row in enumerate(rows):
        r, z = Q(row["r"]), Q(row["zeta"])
        a, h = 1-r*r, 2*z*r
        re, im = Q(row["re"]), Q(row["im"])
        require(16384*(a*re-h*im) == 1 and h*re+a*im == 0, "incorrect complex inverse")
        require((re < 0) == (r > 1) and (not re) == (r == 1), "receptance sign")
        require(row["tangent"] == (str(h/(-a)) if a else None), "tangent")
        require(type(row["active"]) is int and row["active"] == 1+i%4, "active teeth")
        gain = 2048*row["active"]
        floor = Q(row["floor_mm"])
        require(gain*floor == 32768*z*(1+z), "floor scaling")
        if z:
            r2, least = Q(row["minimum"]["r_squared"]), Q(row["minimum"]["re"])
            require(r2-1 == 2*z and 1+2*gain*floor*least == 0, "minimum value")
            require(re >= least and (re == least) == (r*r == r2), "minimum equality")
        else:
            require("minimum" not in row, "unattained infimum")
        if r <= 1:
            require(row["limit_mm"] is None and "branch" not in row, "sub-resonant branch")
            continue
        depth = Q(row["limit_mm"])
        require(depth > 0 and 1+2*gain*depth*re == 0, "branch depth")
        q = gain*depth/16384
        branch = row["branch"]
        c, s = Q(branch["cos"]), Q(branch["sin"])
        require(c*c+s*s == 1 and a+q*(1-c) == h+q*s == 0, "delay equation")
        require(branch["index"] == i%5, "lobe index")
        check_speed(branch["rpm"], r, z, i%5)


def check_pocket(data):
    z, q = Q(data["zeta"]), Q(data["gain"])
    depth, floor = Q(data["depth_mm"]), Q(data["floor_mm"])
    require((z, q) == (Q(401, 80400), Q(1, 5)), "example parameters")
    require(depth == 4*q and floor == 8*z*(1+z), "physical depths")
    require(Q(data["multiple"]) == depth/floor > 19, "depth ratio")

    def margin(r):
        x = r*r-1
        return x*x + 4*z*z*r*r - 2*q*x

    left, right = (interval(pair, 10**17) for pair in data["edge_ratios"])
    a, b = left
    c, d = right
    require(1 < a < b < c < d, "disjoint root brackets")
    require(margin(a) > 0 > margin(b) and margin(c) < 0 < margin(d), "root signs")
    bands = data["forbidden_rpm"]
    require(len(bands) == 4, "band count")
    for n, band in enumerate(bands):
        require(band["index"] == n, "band index")
        for label, (lo, hi) in zip(("low", "high"), (left, right)):
            bottom, top = interval(band[label])
            # Speed increases with r. Check both ends of each root bracket.
            require(bottom <= crosscheck.speed(lo, z, n, 1000, 4)[0]
                    and crosscheck.speed(hi, z, n, 1000, 4)[1] <= top, "band edge")

    # A single proof for the continuum of speeds, including unlisted lobes.
    slow, fast = data["stable_rpm"]
    require((slow, fast) == (12000, 15000), "window endpoints")
    require(Q(6, 5)**2-1 > 2*q and
            1 <= Q(15000, fast) < Q(15000, slow) <= Q(3, 2)/Q(6, 5), "phase gap")
    expected = {str(v): "stable" for v in (slow, 13500, fast)}
    r = Q(201, 200)
    require(r*r-1 == 2*z*r and margin(r) < 0, "unstable flanks")
    for n in (0, 1):
        rpm = 15000*r/(n+Q(3, 4))
        expected[str(rpm)] = "unstable"
    require(expected == data["decisions"], "fixed-speed decisions")


def check_rounding(rows):
    rounding.self_test()
    rounding.verify([row["witness"] for row in rows])
    for row in rows:
        witness = row["witness"]
        r, z = Q(witness["frequency_ratio"]), Q(witness["damping"])
        q = Q(witness["depth"])*witness["cutting_gain"]/witness["stiffness"]
        require(row["lobe"] == 0 and 0 < z <= Q(1, 100), "light damping")
        check_speed(row["rpm"], r, z, 0)
        # t < 1 forces r > 3/2 on every higher branch, hence qcrit > 5/8.
        require(Q(row["rpm"][0]) > 15000 and q < Q(5, 8), "competing branch")


def main():
    checks = algebra.certify()
    require(read("algebra") == checks and len(checks) == 8, "algebra coverage")
    verify_cases(read("frequencies"))
    check_pocket(read("pocket"))
    require(chart.render(crosscheck.chart_band) == (ROOT / "data/lobes.svg").read_bytes(),
            "independent chart reconstruction")
    reversals = read("binary32")
    check_rounding(reversals)
    report = read("grid")
    if sys.argv[1:] == ["--grid"]:
        samples = (ROOT / "build/grid.txt").read_bytes()
        speeds = (ROOT / "build/speeds.tsv").read_bytes()
    elif not sys.argv[1:]:
        import grid
        _, samples, speeds = grid.build()
    else:
        raise SystemExit("usage: verify.py [--grid]")
    crosscheck.verify_grid(report, samples, speeds)
    print(f"Verified {len(checks)} theorems ({sum(checks.values())} polynomial identities), "
          f"{len(reversals)} binary32 reversals, {report['rows']} rows, "
          f"{report['speed_intervals']} speed enclosures")


if __name__ == "__main__":
    main()
