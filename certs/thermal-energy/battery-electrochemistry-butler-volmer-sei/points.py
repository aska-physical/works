"""Deterministic integer operating points and exact answers for the C engines."""

from fractions import Fraction as Q
from hashlib import shake_256
from struct import unpack

COUNT = 16387


def cases():
    # Simultaneous equalities, then both extremes of the cleared polarisation.
    yield (1, 1, 1, 1, 1, 10, 2, 3, 4, 5, 3, 8, 1, 1, 4)
    yield (1000, 1, 2000, 1000000, 1, 1000000, 0, 1, 0,
           30000, 0, 0, 0, 1, 2000000000)
    yield (1, 1000, 2000, 1, 1000000, 0, 1000, 2000, 1000000,
           0, 30000, 1000, 500000, 2000, 0)

    for i in range(COUNT - 3):
        # Independent, reproducible draws. Interleave random cases with small
        # perturbations about the decision boundaries, including in the tail.
        w = unpack("<15I", shake_256(i.to_bytes(4, "little")).digest(60))
        p, q, j0 = 1 + w[0] % 1000, 1 + w[1] % 1000, w[2] % 2001
        n, pos = 1 + w[3] % 1000000, 1 + w[4] % 1000000
        u, amps = w[5] % 1000001, w[6] % 1001
        ra, eta = 1 + w[7] % 2000, w[8] % 1000001
        length, initial = w[9] % 30001, w[10] % 30001
        k, t = w[11] % 1001, w[12] % 500001
        r, cooling = 1 + w[13] % 2000, w[14] % 2000000001
        if i % 2 == 1:
            if i % 5 == 0:
                j0 = 0
            if i % 7 == 0:
                q = p
            pos = 2 + pos % 999998
            n = pos + i % 3 - 1
            eta, amps = 1 + eta % 300, amps % 31
            u = amps * ra + eta + (i // 3) % 3 - 1
            a, b = 1 + k % 10, 1 + t % 599
            length, initial = 5 * a * b + (i // 9) % 3 - 1, 3 * a * b
            k, t = 8 * a * a, b * b
            cooling = max(0, r * amps**2 + (i // 27) % 3 - 1)
        yield (p, q, j0, n, pos, u, amps, ra, eta, length, initial, k, t, r, cooling)


def oracle(row):
    p, q, j0, n, pos, u, amps, ra, eta, length, initial, k, t, r, cooling = row
    factor = Q(p, q)
    current = j0 * (factor - 1 / factor)
    den = p * q
    num = current * den
    if num.denominator != 1:
        raise ArithmeticError("uncleared current")
    margin = (u - eta) - ra * amps
    growth = (length - initial) * (length + initial)
    heating = (amps * r) * amps
    mask = (int(Q(n, pos) >= 1) | (int(amps < Q(u - eta, ra)) << 1)
            | (int(growth == 2 * k * t) << 2) | (int(amps**2 <= Q(cooling, r)) << 3))
    return (num.numerator, den, n - pos, margin, growth - 2 * k * t, cooling - heating, mask)


def render():
    lines = []
    masks = set()
    for row in cases():
        result = oracle(row)
        masks.add(result[-1])
        lines.append("\t".join(map(str, row + result)) + "\n")
    if len(lines) != COUNT or masks != set(range(16)):
        raise ValueError("incomplete native corpus")
    return "".join(lines).encode("ascii")
