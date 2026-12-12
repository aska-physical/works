"""Construct exact optical examples and their byte-for-byte manifest."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path


DATA = Path(__file__).resolve().parent / "data"
ZERO, ONE = Q(0), Q(1)


def angle(u):
    return 2 * u / (1 + u * u), (1 - u * u) / (1 + u * u)


def fermat():
    # Choose directions before the endpoints. Solve Snell for the second index.
    for i, j in [(0, 0), *product(range(1, 13), repeat=2)]:
        u, v = Q(i, 13), Q(j, 13)
        s, c = angle(u)
        t, k = angle(v)
        n1 = 1 + Q(j, 16)
        n2 = n1 * s / t if t else Q(3, 2)
        r1, r2 = Q(17 + i, 5), Q(23 + j, 7)
        x, a, b = r1 * s, r1 * c, r2 * k
        yield dict(u=u, v=v, n1=n1, n2=n2, x=x, a=a, L=x + r2 * t, b=b,
                   r1=r1, r2=r2, T=n1 * r1 + n2 * r2,
                   curvature=n1 * c**2 / r1 + n2 * k**2 / r2)


def snell():
    indices = (ONE, Q(5, 4), Q(4, 3), Q(3, 2), Q(5, 3), Q(2))
    angles = (ZERO, Q(1, 10), Q(1, 5), Q(1, 4), Q(1, 3), Q(1, 2),
              Q(2, 3), Q(3, 4), Q(9, 10), ONE)
    for n1, n2, u in product(indices, indices, angles):
        s, c = angle(u)
        z = (n1 * s / n2)**2
        yield dict(u=u, n1=n1, n2=n2, s1=s, c1=c, s2sq=z, c2sq=1 - z,
                   tir=int(z > 1))


def brewster():
    indices = (ONE, Q(9, 8), Q(6, 5), Q(5, 4), Q(4, 3), Q(3, 2),
               Q(11, 7), Q(8, 5), Q(5, 3), Q(12, 7), Q(7, 4), Q(2))
    for n1, n2 in permutations(indices, 2):
        # Omit the common normalization sqrt(n1^2 + n2^2) in both amplitudes.
        si, ci, st, ct = n2, n1, n1, n2
        norm2 = si**2 + ci**2
        yield dict(n1=n1, n2=n2, sisq=si**2 / norm2, cisq=ci**2 / norm2,
                   stsq=st**2 / norm2, ctsq=ct**2 / norm2,
                   rp=(n2 * ci - n1 * ct) / (n2 * ci + n1 * ct),
                   rs=(n1 * ci - n2 * ct) / (n1 * ci + n2 * ct))


def cascade(n, elements):
    a, b, c, d = ONE, ZERO, ZERO, ONE
    for kind, *params in elements:
        z = params[-1]
        if kind == "P":
            a, b = a + z * c, b + z * d
        else:
            # Change slope at a fixed ray height.
            if kind == "L":
                power, ratio = 1 / z, ONE
            elif kind == "K":
                power, ratio = 2 / z, ONE
            elif kind == "R":
                ratio = n / params[0]
                power = (1 - ratio) / z
                n = params[0]
            else:
                raise ValueError(kind)
            c, d = ratio * c - power * a, ratio * d - power * b
    return n, (a, b, c, d)


def train_design(length, k, pattern):
    if length == 3 and k == 0:
        return ONE, [("P", Q(3)), ("L", Q(2)), ("P", Q(6))]
    if length == 5 and k < 2:
        # Two reciprocal telescopes between conjugate focal planes.
        a, b = Q(2 + 2 * k), Q(4 - 2 * k)
        return ONE, [("P", a), ("L", a), ("P", a + b), ("L", b), ("P", b)]

    media = (ONE, Q(3, 2), Q(4, 3), Q(5, 4))
    nin, other = media[k % 4], media[(k + 1) % 4]
    medium = nin
    elements = []
    for i in range(length):
        kind = pattern[i % 4]
        z = Q(k + i + 3, 1 + i % 3)
        if kind != "P" and (k + i) % 2:
            z = -z
        if kind == "R":
            elements.append((kind, other, z))
            medium, other = other, medium
        else:
            elements.append((kind, z))
    return nin, elements


def trains():
    for length in range(2, 13):
        for k, pattern in enumerate(permutations("PLKR")):
            nin, elements = train_design(length, k, pattern)
            nout, matrix = cascade(nin, elements)
            a, b, c, d = matrix
            y, t = Q(k + 1, 5), Q(1, 100 + length)
            z, w = Q(-length, 3), Q(1, 101 + k)
            yield dict(nin=nin, nout=nout, elements=elements, matrix=matrix,
                       in1=(y, t), in2=(z, w),
                       out1=(a * y + b * t, c * y + d * t),
                       out2=(a * z + b * w, c * z + d * w),
                       invariant=nin * (y * w - z * t))


def lenses():
    foci = (Q(-4), Q(-3, 2), ONE, Q(5, 2), Q(3), Q(7, 2))
    objects = (Q(1, 2), Q(3, 4), Q(2), Q(4), Q(7))
    designs = (
        (Q(3, 2), Q(3), Q(-3), ZERO),
        (Q(3, 2), Q(3), Q(-3), ONE),
        (Q(4, 3), Q(-5), Q(4), Q(3, 4)),
        (Q(5, 4), Q(4), Q(4), ZERO),
        (Q(8, 5), Q(3, 2), Q(7, 2), Q(3, 2)),
        (Q(9, 8), Q(-2), Q(-3), Q(1, 2)),
    )
    for f, so, (n, r1, r2, d) in product(foci, objects, designs):
        si = so * f / (so - f)
        elements = [("R", n, r1), ("P", d), ("R", ONE, r2)]
        _, (_, _, c, _) = cascade(ONE, elements)
        yield dict(f=f, so=so, si=si, m=f / (f - so), n=n, R1=r1, R2=r2,
                   d=d, power=-c)


def cavities():
    lengths = (Q(1, 2), ONE, Q(3, 2), Q(7))
    ratios = (Q(-2), Q(-1), Q(1, 2), Q(2, 3), ONE, Q(3, 2), Q(2), Q(3))
    for d, a, b in product(lengths, ratios, ratios):
        r1, r2 = d * a, d * b
        elements = [("P", d), ("K", r2), ("P", d), ("K", r1)]
        _, matrix = cascade(ONE, elements)
        trace = matrix[0] + matrix[3]
        yield dict(d=d, R1=r1, R2=r2, g1=1 - d / r1, g2=1 - d / r2,
                   matrix=matrix, trace=trace, stable=int(abs(trace) <= 2))


def mirrors():
    # Reflect (-1, 0) at the parabola using a scaled normal (-1, slope).
    for i, j in product(range(1, 13), repeat=2):
        s, c = angle(Q(i, 13))
        radius = Q(j + 5, 3)
        delta = radius * (1 / c - 1) / 2
        f, y = Q(i + 1, 4), Q((-1)**j * j, 3)
        slope = y / (2 * f)
        vx, vy = 1 - slope**2, -2 * slope
        focus = y**2 / (4 * f) - y * vx / vy
        yield dict(R=radius, h=s * radius, c=c, x=radius / 2 - delta,
                   delta=delta, f=f, y=y, focus=focus)


def render():
    files = {}
    for family in (brewster, cavities, fermat, lenses, mirrors, snell, trains):
        lines = (json.dumps(row, sort_keys=True, separators=(",", ":"), default=str)
                 for row in family())
        files[family.__name__ + ".jsonl"] = ("\n".join(lines) + "\n").encode("ascii")
    sums = (f"{hashlib.sha256(blob).hexdigest()}  {name}\n"
            for name, blob in sorted(files.items()))
    files["SHA256SUMS"] = "".join(sums).encode("ascii")
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="compare without writing")
    args = parser.parse_args()
    files = render()
    if args.check:
        changed = {p.name for p in DATA.glob("*.jsonl")} - files.keys()
        for name, expected in files.items():
            path = DATA / name
            if not path.is_file() or path.read_bytes() != expected:
                changed.add(name)
        if changed:
            raise SystemExit("Dataset mismatch in " + ", ".join(sorted(changed)))
        print("Dataset and manifest reproduced byte for byte")
    else:
        DATA.mkdir(exist_ok=True)
        for name, blob in files.items():
            (DATA / name).write_bytes(blob)


if __name__ == "__main__":
    main()
