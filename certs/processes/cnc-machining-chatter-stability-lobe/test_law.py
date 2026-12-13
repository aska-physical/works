"""Exercise generated certificates, limit cases and domain guards."""

from fractions import Fraction as Q
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))

import algebra
import dynamics as law
import generate
import verify
from verify import require


def test_boundaries():
    z = Q(401, 80400)
    # x=y gives an exact three-quarter cycle plus any whole number of cycles.
    for n in (0, 1, 31, 10**12):
        rpm = Q(15000*201, 200)/(n+Q(3, 4))
        require(law.speed_bounds(Q(201, 200), z, n, 1000, 4) == (rpm, rpm), "exact phase")
    for m in (1, 2, 5, 16):
        floor = law.floor_depth(Q(17, 128), 10000, 1000, m)
        require(law.limit_depth(Q(9, 8), Q(17, 128), 10000, 1000, m) == floor,
                "attained floor")
    q = Q(1, 5)
    for rpm, expected in ((11757, "unstable"), (11758, "stable"),
                          (15121, "stable"), (15122, "unstable"),
                          (5000, "unstable"), (40000, "stable")):
        require(law.classify(rpm, z, q, 1000, 4) == expected, "fixed-speed decisions")
    require(law.classify(12000, z, 0, 1000, 4) == "stable", "zero gain")
    require(law.classify(20100, z, Q(401, 40000), 1000, 4) == "boundary unresolved",
            "cannot accept equality")
    (_, inner), (outer, _) = law.forbidden_band(z, q, 0, 1000, 4)
    for rpm in (inner, outer):
        require(law.classify(rpm, z, q, 1000, 4) == "boundary unresolved",
                "cannot accept equality")
    critical = 2*z*(1+z)
    a, b = law.edge_ratios(z, critical)
    require(a == b and a[0]**2 <= 1+2*z <= a[1]**2, "double root")
    for j in (1, 8, 64, 1024):
        r = 1+Q(1, j)
        require(law.limit_depth(r, 0, 1, 1) == (r*r-1)/2, "undamped limit")


def test_domains():
    for function, args in (
        (law.receptance, (1, 0, 1)), (law.receptance, (1, 1, 1)),
        (law.receptance, (0, 0, 1)), (law.receptance, (1, -1, 1)),
        (law.receptance, ("2", 0, 1)), (law.receptance, (True, 0, 1)),
        (law.limit_depth, (1, 0, 1, 1)), (law.limit_depth, (2, 0, 0, 1)),
        (law.floor_depth, (0, 1, 0)), (law.floor_depth, (0, 1, 1, 0)),
        (law.floor_depth, (0, 1, 1, Q(1, 2))), (law.phase, (1, Q(1, 4))),
        (law.speed_bounds, (2, 0, -1, 1, 1)), (law.speed_bounds, (2, 0, 0, 1, 0)),
        (law.edge_ratios, (Q(1, 4), Q(1, 2))), (law.classify, (100, 0, 1, 1, 1)),
        (law.classify, (100, Q(1, 5), -1, 1, 1)),
    ):
        try:
            function(*args)
        except (TypeError, ValueError):
            continue
        raise ValueError(f"invalid input accepted by {function.__name__}")


def main():
    algebra.certify()
    verify.verify_cases(generate.cases())
    verify.check_pocket(generate.pocket())
    verify.check_rounding(generate.reversals())
    test_boundaries()
    test_domains()
    print("Boundary and domain tests passed")


if __name__ == "__main__":
    main()
