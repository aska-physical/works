"""Produce exact input and reference columns for the C11 checks."""

from fractions import Fraction as Q
from pathlib import Path

# Synthetic photon counts per equal area and time, at energies in meV.
SPECTRUM = (
    (320, 1620), (450, 5910), (600, 9830), (780, 15700),
    (900, 15040), (1100, 20000), (1250, 19110), (1390, 14410),
    (1500, 18300), (1660, 17100), (1800, 12470), (2020, 10820),
    (2300, 9100), (2600, 7150), (3200, 4100), (4000, 1),
)


def inputs():
    # Exact extrema, a zero current, both mismatch directions and a tie.
    yield 0, 2000, 1, 4, 16, 100, 10000, 2000, 2000, 0, 64
    yield 5000, 2000, 64, 1, 0, 0, 10000, 2000, 2000, 64, 0
    yield 4000, 540, 10, 1, 1, 100, 60, 1, 1, 64, 64
    yield 1, 0, 40, 1, 0, 0, 1, 1000, 700, 0, 0

    # A common thermal scale 540 mV / log(1 + 10^9). Choose junction
    # voltage first, so E and the terminal voltage are consistent by design.
    for i in range(2800):
        rsh = (60, 90, 108, 135, 180, 270, 540)[i % 7]
        rs, j0, light = (i // 7) % 8, 1 + (i // 56) % 4, 15 + i % 50
        current = light - j0 - 540 // rsh
        yield (i, 540 - rs * current, light, j0, 1, rs, rsh,
               950 + i % 300, 590 + i % 200, i % 41, 40 - i % 41)

    # Stress the conditional solve at independently specified inputs.
    # A permutation covers every integer bandgap, including each bin edge.
    for i in range(5387):
        yield ((i * 1237) % 5001, (79 * i) % 2001, 1 + (59 * i) % 64,
               1 + (i // 29) % 4, (13 * i) % 17, (61 * i) % 101,
               1 + (1091 * i) % 10000, 1 + (227 * i) % 2000,
               1 + (599 * i) % 2000, (19 * i) % 65, (7 * i + 3) % 65)


def reference(gap, mv, light, dark, d, rs, rsh, vt, vb, jt, jb):
    incident = sum(energy * count for energy, count in SPECTRUM)
    absorbed = sum(e * f for e, f in SPECTRUM if e >= gap)
    useful = gap * sum(f for e, f in SPECTRUM if e >= gap)
    partition = incident, incident - absorbed, absorbed - useful, useful

    # Work in V and A/cm². Check the implicit equation before converting
    # the exact current and power to the engine's common denominator.
    v = Q(mv, 1000)
    available = Q(light, 1000) - Q(dark, 10**12) * (d * 10**9)
    j = (available - v / rsh) / (1 + Q(rs, rsh))
    if j + (v + j * rs) / rsh != available:
        raise ValueError("current balance")
    den = rs + rsh
    numerator, power = j * 1000 * den, v * j * 10**6 * den
    if numerator.denominator != 1 or power.denominator != 1:
        raise ValueError("inexact scaling")

    # Only one of the two subcells can have unused current.
    surplus_top, surplus_bottom = max(jt - jb, 0), max(jb - jt, 0)
    gain = vt * surplus_top + vb * surplus_bottom
    independent = vt * jt + vb * jb
    series = independent - gain
    mismatch = (vt + vb) * (surplus_top + surplus_bottom)
    tandem = jt - surplus_top, series, mismatch, independent, gain
    return *partition, numerator.numerator, den, power.numerator, *tandem


def main():
    rows = [(*row, *reference(*row)) for row in inputs()]
    if len(rows) != 8191 or {r[0] for r in rows} != set(range(5001)):
        raise ValueError("incomplete sweep")
    for row in rows[4:2804]:
        voltage, excess, rs = row[1], row[4], row[5]
        current = Q(row[15], row[16])
        if voltage + rs * current != 540 or excess != 1:
            raise ValueError("inconsistent exponential and junction voltage")
    for field in (lambda r: r[15], lambda r: r[9] - r[10]):
        if {(field(r) > 0) - (field(r) < 0) for r in rows} != {-1, 0, 1}:
            raise ValueError("missing sign case")
    path = Path(__file__).resolve().parent / "build" / "vectors.txt"
    path.parent.mkdir(exist_ok=True)
    with path.open("w", encoding="ascii", newline="\n") as stream:
        for row in (*SPECTRUM, *rows):
            print(*row, file=stream)
    print("Native reference: 16 bins, 5001 gaps, 8191 operating points")


if __name__ == "__main__":
    main()
