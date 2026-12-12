"""Exercise invariants and boundary cases outside the published examples."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from check_laminate import reduced, rotated
from clt import (Ply, assemble, direction, identity, inverse, leading_minors,
                 matvec, multiply, require)
from evidence import decode
from failure import coefficients, envelope, positive_root, terms
from laminate import CARBON, COOLING, GLASS, schedules
from verify import FAILURE, read
import failure


def rejects(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise ValueError(f"{function.__name__} accepted invalid input")


def validation():
    for bad in (b'{"x": 1.5}', b'{"x": NaN}', b'{"x": true}', b'{"x": "1/0"}',
                b'{\n  "x": 1,\n  "x": 2\n}\n', b'{\n  "x": "2/4"\n}\n'):
        rejects(decode, bad)
    rejects(assemble, [], 0)
    rejects(Ply, CARBON, 0, 0)
    rejects(direction, (0, 0))
    rejects(direction, True)
    rejects(direction, 30)
    rejects(inverse, [[1, 2], [2, 4]])
    rejects(leading_minors, [])
    rejects(leading_minors, [[1, 2], [2, 1]])
    rejects(coefficients, [10, 20, 30, 0, 5], 0)
    rejects(positive_root, 0, 1)
    records = read()
    subset = {k: records[k] for k in FAILURE}
    for row in [*subset.values(), subset["first_ply_failure"]["faces"][0]]:
        row["extra"] = 1
        rejects(failure.verify, subset)
        del row["extra"]


def mechanics():
    for u, v in product(range(-5, 6), repeat=2):
        if u or v:
            ply = Ply(CARBON, (u, v), 1)
            require(ply.qbar == rotated(reduced(CARBON), (u, v)), "rotation")
            require(direction((u, v)) == direction((3*u, 3*v)), "angle scaling")
            require(multiply(ply.transform, Ply(CARBON, (u, -v), 1).transform)
                    == identity(3), "inverse rotation")
    off_axis = schedules()["ply_rotation_and_integration"]
    for n, centre in enumerate([Ply(GLASS, (4, -1), F(1, 7)), *off_axis]):
        half = off_axis[:n]
        k, load = assemble(half + [centre] + half[::-1], COOLING)
        require(all(row[3:] == [0]*3 for row in k[:3]), "odd stack coupling")
        require(matvec(inverse(k), [x+y for x, y in zip(load, [2, 3, 5, 0, 0, 0])])[3:]
                == [0]*3, "odd stack curvature")
    k, load = assemble(off_axis, COOLING)
    reverse, opposite = assemble(off_axis[::-1], COOLING)
    sign = [1]*3 + [-1]*3
    for i, row in enumerate(k):
        require(reverse[i] == [sign[i]*s*v for s, v in zip(sign, row)], "reflection of ABD")
        require(opposite[i] == sign[i]*load[i], "reflection of thermal load")


def envelopes():
    for m in range(-36, 37):
        item = envelope([1600, 900, 50, 200, 80], F(m, 1440000))
        require(item["determinant"] == 144 - m*m, "stability margin")
        if abs(m) >= 12:
            a, b = terms(item["coefficients"], item["ray"])
            require(a <= 0 and b <= 0, "unbounded direction")
    for p, q, d in product(range(1, 9), range(-17, 18), range(1, 8)):
        a, b = F(p, d), F(q, d)
        lo, hi = positive_root(a, b)
        require(0 < lo <= hi and lo*(a*lo+b) <= 1 <= hi*(a*hi+b)
                and hi-lo <= F(1, 2**24), "root isolation")


if __name__ == "__main__":
    validation()
    mechanics()
    envelopes()
    print("Verified input rejection, ply transformations, reflections, walls and roots")
