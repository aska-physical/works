"""Generate the corpus and independent rational reference values in row order."""

from fractions import Fraction as F
from functools import cache
from itertools import product

HALF = F(1, 2)
ANGLES = ((1, 0), (0, 0), (HALF, HALF), (HALF, -HALF),
          (F(9, 25), F(12, 25)), (F(9, 25), F(-12, 25)),
          (F(16, 25), F(12, 25)), (F(16, 25), F(-12, 25)))
Q = ((140, 3, 0), (3, 10, 0), (0, 0, 5))
COMPONENTS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
STRENGTHS = (1500, 1000, 50, 150, 75)


def integer(value):
    if value.denominator != 1:
        raise ValueError("inexact grid conversion")
    return value.numerator


def product_matrix(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col, strict=True))
                       for col in zip(*b, strict=True)) for row in a)


@cache
def transform(angle):
    c, p = angle
    s = 1 - c
    rotation = ((c, s, p), (s, c, -p), (-2 * p, 2 * p, c - s))
    local = product_matrix(Q, rotation)
    global_q = product_matrix(tuple(zip(*rotation)), local)
    return global_q, tuple(tuple(integer(50 * x) for x in row) for row in local)


@cache
def integral(angle, bottom, top):
    qbar, _ = transform(angle)
    a, b = F(bottom, 16), F(top, 16)
    moments = tuple((b**n - a**n) / n for n in (1, 2, 3))
    return tuple(integer(qbar[i][j] * moment * scale)
                 for moment, scale in zip(moments, (40000, 1280000, 30720000), strict=True)
                 for i, j in COMPONENTS)


def failure(stress):
    x, y, t = (F(v, 50) for v in stress)
    xt, xc, yt, yc, shear = STRENGTHS
    index = ((F(1, xt) - F(1, xc)) * x + (F(1, yt) - F(1, yc)) * y
             + x*x / (xt * xc) + y*y / (yt * yc) + (t / shear)**2
             - 2 * x*y / 300000)
    return integer(index * 11250000000), -int(index > 1)


def loading(i):
    if i == 0:
        # Pure shear at the lower face reaches the threshold exactly.
        return (0, 0, 7), (0, 0, -1), 0
    code = (7907 * i) % (15**3 * 3**3 * 6)
    strain = tuple((code // 15**k) % 15 - 7 for k in range(3))
    curvature = tuple((code // (15**3 * 3**k)) % 3 - 1 for k in range(3))
    return strain, curvature, -(code // (15**3 * 3**3))


def schedules():
    loads, states = set(), set()
    below = equal = above = 0
    for i, angles in enumerate(product(ANGLES, repeat=4)):
        halves = tuple(1 + (((2654435761 * i + 983040) >> (16 + k)) & 1) for k in range(4))
        strain, curvature, thermal = loading(i)
        loads.add((strain, curvature, thermal))
        row = []
        for (c, p), h in zip(angles, halves, strict=True):
            row.extend((integer(50 * c), integer(50 * p), h))
        row.extend((*strain, *curvature, thermal))
        z = -sum(halves)
        stiffness, faces = [], []
        for angle, h in zip(angles, halves, strict=True):
            stiffness.append(integral(angle, z, z + 2*h))
            _, local = transform(angle)
            for face in (z, z + 2*h):
                e = tuple(a + k*face for a, k in zip(strain, curvature, strict=True))
                stress = tuple(sum(a*b for a, b in zip(e, r, strict=True))
                               - 50 * q[1] * thermal for r, q in zip(local, Q, strict=True))
                index, mask = failure(stress)
                states.add(stress)
                below += index < 11250000000
                equal += index == 11250000000
                above += index > 11250000000
                faces.extend((*stress, index, mask))
            z += 2*h
        row.extend(map(sum, zip(*stiffness, strict=True)))
        print(*row, *faces)
    if (len(loads), len(states), below, equal, above) != (4096, 23472, 16930, 1, 15837):
        raise ValueError("corpus coverage failed")


if __name__ == "__main__":
    schedules()
