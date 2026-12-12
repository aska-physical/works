"""Produce the native test vectors by solving each case in SI units."""

import argparse
from fractions import Fraction as Q
from hashlib import shake_256

F = Q("96485.3321233100184")
COUNT = 16399
# Illustrative metal equivalents (0.1 g/mol, charge number, kg/m³).
METALS = (
    (558, 2, 7870), (654, 2, 7140), (270, 3, 2700), (635, 2, 8960),
    (243, 2, 1740), (587, 2, 8910), (479, 4, 4500), (520, 3, 7190),
)


def designs():
    # Include stresses that need not be realisable material properties.
    yield (1, 1, 1, 1, 1, 1, -5000, -5000, -5000, 1, 1, 1, 1)
    yield (1000, 1000, 1000, 2000, 8, 20000, 5000, 5000, 5000,
           500, 4000, 1000, 20000)
    yield (1000, 1000, 1, 2000, 1, 1, 5000, 0, -5000, 500, 4000, 1000, 1)
    for index in range(COUNT - 3):
        # Independent reproducible columns without a random generator state.
        data = shake_256(index.to_bytes(4, "big")).digest(52)

        def column(k, limit):
            return int.from_bytes(data[4*k:4*k+4], "big") % limit

        material = METALS[index % len(METALS)]
        if index % 5 == 4:
            material = (1 + column(3, 2000), 1 + column(4, 8), 1 + column(5, 20000))
        lower = column(6, 1501) - 1250
        upper = lower + 1 + column(8, 1200)
        potential = (lower, lower - 1, lower + 1, upper, upper - 1,
                     upper + 1, column(7, 3001) - 1500)[index % 7]
        yield (1 + column(0, 1000), 1 + column(1, 1000), 1 + column(2, 1000),
               *material, lower, potential, upper, 1 + column(9, 500),
               1 + column(10, 4000), 1 + column(11, 1000), 1 + column(12, 20000))


def exact_word(value):
    if value.denominator != 1 or not 0 <= value < 2**31:
        raise ValueError("output cannot be encoded as a non-negative signed word")
    return int(value)


def expected(row):
    limit, ac, aa, molar, n, rho, pp, e, pit, mass, capacity, u, current = row
    # SI current, mass flux and volume spread uniformly over the anode.
    amps = Q(limit, 100) * Q(ac, 10000)
    area = Q(aa, 10000)
    density = amps / area
    kg_s = amps / (F * n) * Q(molar, 10000)
    depth_s = kg_s / rho / area
    life_s = mass * capacity * 3600 * Q(u, 1000) / Q(current, 1000)
    state = 2 if pit <= e else int(pp < e < pit)
    # Convert back to the unreduced rational pairs of the kernel interface.
    numerator = exact_word(kg_s * 10**10 * F * n)
    denominator = aa * n * rho
    if Q(numerator, denominator) / (10**6 * F) != depth_s:
        raise ValueError("inconsistent Faraday scales")
    return (exact_word(density * 100 * aa), aa, numerator, n, denominator, state,
            exact_word(life_s * current / 3600), current)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true", required=True)
    parser.parse_args()
    rows = list(designs())
    if len(rows) != COUNT or len(set(rows)) != COUNT:
        raise ValueError("wrong number of distinct designs")
    print(COUNT)
    for row in rows:
        print(*row, *expected(row))


if __name__ == "__main__":
    main()
