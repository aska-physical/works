"""Proof hygiene, input validation and boundary tests."""

import ast
from fractions import Fraction as F
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import laws
import rounding
from verify import require, invalid, unique


def rejects(fn, *args):
    try:
        fn(*args)
    except (TypeError, ValueError):
        return
    raise ValueError(f"accepted invalid input to {fn.__name__}")


def check_sources():
    for path in [*ROOT.glob("*.py"), *(ROOT / "native").glob("*.py")]:
        for node in ast.walk(ast.parse(path.read_bytes())):
            if (isinstance(node, ast.Assert)
                or (isinstance(node, ast.Constant) and type(node.value).__name__ in ("float", "complex"))
                or (isinstance(node, ast.Name) and node.id in ("float", "complex"))):
                raise ValueError(f"unsafe proof syntax in {path.name}:{node.lineno}")


def check_domain():
    weld = laws.Weld(3000, F(4, 5), F(1, 250), 35, 50)
    track = laws.Track(200, 400, F(1, 10), F(1, 20), 9)
    for value in (0, -1, True, "1", None):
        rejects(weld.rise_times_pi, value)
        rejects(weld.thickness_squared, 800, value)
        rejects(weld.critical_heat_over_pi, 800, value)
        rejects(laws.Weld, 10, value, 1, 1, 0)
        rejects(laws.Weld, 10, 1, value, 1, 0)
        rejects(laws.Track, 1, 1, 1, value, 1)
        rejects(track.aspect, value)
        rejects(track.obstructions, 1, value, 3, 4)
    rejects(laws.Weld, 3000, F(101, 100), 1, 35, 0)
    rejects(weld.rate_over_pi, 50)
    rejects(weld.rate_over_pi, 49)
    rejects(laws.Weld(1, 1, 1, 1, 500).t85_times_pi)
    rejects(invalid, "NaN")
    rejects(unique, [("test", 1), ("test", 2)])
    require(laws.interval_test(1, laws.PI_LO) == "above", "lower endpoint")
    require(laws.interval_test(1, laws.PI_HI) == "below", "upper endpoint")
    require(laws.interval_test(1, (laws.PI_LO + laws.PI_HI) / 2) == "unresolved",
            "insufficient precision must not decide a strict sign")
    require(track.obstructions(track.hatch, track.layer, 100, 30) == [], "inclusive window")
    require(track.energy == 100 and track.enthalpy_squared == 900, "powder units")
    # Independent of the front law, the Rosenthal rate stays invariant at fixed H.
    doubled = laws.Weld(6000, F(4, 5), F(2, 250), 35, 50)
    require(weld.rate_over_pi(800) == doubled.rate_over_pi(800), "fixed heat input")


if __name__ == "__main__":
    check_sources()
    check_domain()
    rounding.self_test()
    print("Domain, boundary and binary32 midpoint tests passed")
