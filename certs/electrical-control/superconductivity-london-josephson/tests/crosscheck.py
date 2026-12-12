"""Replay exact certificates and adversarial integer rows through the native CLI."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import gcd, lcm
from pathlib import Path
import subprocess


DATA = Path(__file__).resolve().parents[1] / "data"


def records(kind):
    with (DATA / f"{kind}.jsonl").open(encoding="ascii") as stream:
        yield from map(json.loads, stream)


def sign(n):
    return (n > 0) - (n < 0)


def integral(values):
    factor = lcm(*(x.denominator for x in values))
    scaled = [int(x * factor) for x in values]
    common = gcd(*scaled)
    return tuple(x // common for x in scaled)


def london_rows():
    # Multiplying a field triple by a common factor preserves the stencil.
    gl = [(Q(r["k2"]), {"boundary": 0, "I": -1, "II": 1}[r["tag"]])
          for r in records("gl")]
    index = 0
    for row in records("slab"):
        alpha = Q(row["inv"]) * Q(row["h"])**2
        fields = list(map(Q, row["B"]))
        for triple in zip(fields, fields[1:], fields[2:]):
            values = integral(triple)
            if max(values) > 400000000:
                continue
            k, tag = gl[index % len(gl)]
            args = (*values, alpha.numerator, alpha.denominator, k.numerator, k.denominator)
            yield ("L", *args), (0, tag)
            index += 1
    if index < len(gl):
        raise ValueError("incomplete GL replay")
    # Exercise signed residuals well outside a 32-bit lane.
    limit = 400000000
    scale = 1000000000
    for left, mid, right in product((-limit, 0, limit), repeat=3):
        result = (3*mid - left - right)*scale
        yield ("L", left, mid, right, scale, scale, scale, 1), (result, 1)


def parameter(c, s):
    if c == -1:
        return 1, 0
    tangent = s/(1+c)
    return tangent.numerator, tangent.denominator


def junction_rows():
    for index, row in enumerate(records("squid")):
        c1, s1, c2, s2, i1, i2 = (Q(row[key]) for key in "c1 s1 c2 s2 i1 i2".split())
        p, q = parameter(c1, s1)
        s, t = parameter(c2, s2)
        scale = lcm(i1.denominator, i2.denominator)
        a, b = int(scale*i1), int(scale*i2)
        ib = (a - 1, a, a + 1, -a, -a - 1, 0)[index % 6]
        den1 = p**2 + q**2
        den = den1*(s**2 + t**2)
        yield ("J", p, q, s, t, a, b, ib), (
            a*s1*den1, den1, Q(row["current"])*den*scale, den,
            Q(row["peak2"])*den*scale**2, sign(ib**2 - a**2))

    # Arbitrary phase pairs, including the omitted stereographic point.
    phases = ((100, 0), (0, 100), (-100, 100), (100, 100), (-97, 99), (7, 13))
    a, b = 20000, 19999
    for (p, q), (s, t), ib in product(phases, phases, (-20000, 0, 19999, 20000)):
        d1, d2 = p*p + q*q, s*s + t*t
        x = a*Q(q*q - p*p, d1) + b*Q(t*t - s*s, d2)
        first = a*Q(2*p*q, d1)
        y = first + b*Q(2*s*t, d2)
        yield ("J", p, q, s, t, a, b, ib), (
            first*d1, d1, y*d1*d2, d1*d2, (x*x + y*y)*d1*d2, sign(ib**2-a**2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    binary = parser.parse_args().binary.resolve()
    london = list(london_rows())
    junction = list(junction_rows())
    rows = london + junction
    payload = "".join(" ".join(map(str, args)) + "\n" for args, _ in rows)
    run = subprocess.run([binary, "--stream"], input=payload, text=True,
                         stdout=subprocess.PIPE, check=True)
    lines = run.stdout.splitlines()
    if len(lines) != len(rows):
        raise ValueError("native output length")
    for line, (args, expected) in zip(lines, rows):
        if tuple(map(int, line.split())) != expected:
            raise ValueError(f"native mismatch for {args} got {line} expected {expected}")

    invalid = (
        "L 0 1 0 1 0 1 2", "L 400000001 1 0 0 1 1 2", "L 0 1 0 -1 1 1 1",
        "L 0 0 0 1 1 1 1000000001", "J 0 0 1 1 1 2 3", "J 1 1 0 0 1 2 3",
        "J 1 2 1 2 0 1 2", "J 0 1 1 1 1 2 -20001", "J 101 1 0 1 1 1 0",
        "L 1 2", "J 1 2 3 4 5 6 7 extra", "L 9223372036854775808 1 1 1 1 1 1",
    )
    for bad in invalid:
        proc = subprocess.run([binary, "--stream"], input=bad+"\n", text=True,
                              capture_output=True)
        if proc.returncode != 1 or proc.stdout:
            raise ValueError(f"expected clean rejection of {bad!r}, got {proc}")
    print(f"native replay London={len(london)} Josephson={len(junction)} "
          f"invalid={len(invalid)} differing_words=0")


if __name__ == "__main__":
    main()
