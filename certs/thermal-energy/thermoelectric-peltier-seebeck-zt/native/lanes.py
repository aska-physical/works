"""Write the bounded native test vectors and an independent rational reference."""

from fractions import Fraction
from math import gcd
import struct
import sys

COUNT = 8207
LIMITS = ((1, 8), (20, 400), (1, 300), (240, 320), (1, 100), (1, 40),
          (2, 32), (1, 31), *((1, 7),) * 4, (1, 64), (1, 64))


def devices():
    """Factor R K after choosing m = p/q and h = 2 T_c + delta T."""
    factors = {}
    for r in range(20, 401):
        for k in range(1, 301):
            factors.setdefault(r * k, []).append((r, k))

    for p in range(2, 33):
        for q in range(1, p):
            if gcd(p, q) != 1:
                continue
            for s in range(1, 9):
                for h in range(481, 741):
                    rk, rem = divmod((s * q)**2 * h, 2 * (p*p - q*q))
                    if not rem:
                        for r, k in factors.get(rk, ()):
                            yield s, r, k, h, p, q


def operating_points():
    # Current sweeps through a double root at 4 A and simple roots at 2 and 14 A.
    for i in range(1, 41):
        yield 1, 75, 15, 300, 40, i, 17, 15
        yield 4, 150, 21, 300, 100, i, 5, 3

    # A coprime stride mixes impedances without relying on a random generator.
    pool = list(devices())
    if len(pool) < COUNT or gcd(7919, len(pool)) != 1:
        raise ValueError("invalid device sampling stride")
    for j in range(COUNT - 80):
        s, r, k, h, p, q = pool[7919 * j % len(pool)]
        lo = max(240, (h - 99) // 2)
        hi = min(320, (h - 1) // 2)
        tc = lo + (31 * j) % (hi - lo + 1)
        yield s, r, k, tc, h - 2*tc, 1 + j % 40, p, q


def geometry(j):
    """Sweep material roots in base seven. Every fourth pair is matched."""
    a, b, c, d = (1 + j // 7**n % 7 for n in range(4))
    if j % 4 == 0:
        x, y = b*c, a*d
    else:
        x, y = 1 + j % 64, 1 + j // 64 % 64
    return a, b, c, d, x, y


def integral(value):
    if value.denominator != 1:
        raise ValueError(f"non-integral scaled quantity {value}")
    return value.numerator


def reference(row):
    """Recover unreduced output words by scaling physical ratios."""
    if len(row) != len(LIMITS) or any(not lo <= v <= hi for v, (lo, hi) in zip(row, LIMITS)):
        raise ValueError(f"input outside native bounds {row}")
    s, r, k, tc, dt, i, p, q, a, b, c, d, x, y = row
    seebeck, resistance, conductance = (Fraction(v, 100) for v in (s, r, k))
    th = tc + dt
    m = Fraction(p, q)
    z = seebeck**2 / (resistance * conductance)
    if m <= 1 or m**2 != 1 + z * (th + tc) / 2:
        raise ValueError(f"invalid efficiency optimum {row}")

    def cooler(current):
        joule = resistance * current**2
        cold = seebeck * tc * current - joule / 2 - conductance * dt
        hot = seebeck * th * current + joule / 2 - conductance * dt
        return cold, hot - cold

    def generator(ratio):
        load = ratio * resistance
        current = seebeck * dt / (resistance + load)
        delivered = load * current**2
        absorbed = seebeck * th * current - resistance * current**2 / 2 + conductance * dt
        return delivered, delivered / absorbed

    qc, work = cooler(i)
    cold, drive = cooler(seebeck * dt / (resistance * (m - 1)))
    power, eta = generator(1)
    _, best_eta = generator(m)

    cop_den = dt * (p + q)
    power_den = 400 * r
    eta_den = s*s * (4*th - dt) + 8*r*k
    best_den = p*th + q*tc
    thermal = a*a*x + c*c*y
    electrical = Fraction(b*b, x) + Fraction(d*d, y)
    kr = thermal * electrical
    excess = (a*d*x - b*c*y)**2
    optimum = kr - Fraction(excess, x*y)
    return tuple(map(integral, (
        qc * 200, work * 200, cold / drive * cop_den, cop_den,
        power * power_den, power_den, eta * eta_den, eta_den,
        best_eta * best_den, best_den, 0, kr * x*y, x*y, optimum, excess,
    )))


def main():
    rows = [point + geometry(j) for j, point in enumerate(operating_points())]
    if len(rows) != COUNT or len({row[:8] for row in rows}) != COUNT:
        raise ValueError("wrong number of distinct test vectors")
    results = [reference(row) for row in rows]
    # All inputs come first, then all results. Each column is contiguous.
    for table in (rows, results):
        for column in zip(*table):
            sys.stdout.buffer.write(struct.pack(f"<{COUNT}i", *column))


if __name__ == "__main__":
    main()
