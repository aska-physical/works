"""Compare full native rows to the general MPa/mm formulation across the corpus."""

from fractions import Fraction as F
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from clt import Material, Ply, assemble, interfaces, recover, require
from evidence import ROOT
from failure import coefficients, terms


def check(row):
    # Invert the prescribed reduced Q to recover engineering constants.
    material = Material(139100, F(1391000, 140), F(3, 10), 5000, 0, F(1, 1000))
    angles = {(50, 0): 0, (0, 0): 90, (25, 25): 45, (25, -25): -45,
              (18, 24): (2, 1), (18, -24): (2, -1), (32, 24): (3, 1), (32, -24): (3, -1)}
    stack = [Ply(material, angles[row[i], row[i+1]], F(row[i+2], 8)) for i in range(0, 12, 3)]
    delta_t = row[18]
    abd, _ = assemble(stack, delta_t)
    packed = []
    for r, c, scale in ((0, 0, 40), (0, 3, 1280), (3, 3, 30720)):
        packed.extend(scale*abd[r+i][c+j] for i in range(3) for j in range(i, 3))
    coeff = coefficients([1500, 1000, 50, 150, 75], F(-1, 300000))
    state = [F(v, 1000) for v in row[12:15]] + [F(16*v, 1000) for v in row[15:18]]
    z = interfaces(stack)
    for i, ply in enumerate(stack):
        for height in z[i:i+2]:
            stress = recover(ply, height, state, delta_t)
            index = sum(terms(coeff, stress))
            packed.extend(50*x for x in stress)
            packed.extend([11250000000*index, -int(index > 1)])
    require(packed == row[19:], "disagreement between exact formulations")


if __name__ == "__main__":
    with (ROOT / "native" / ".build" / "vectors").open(encoding="ascii") as rows:
        count = 0
        for number, line in enumerate(rows):
            if number % 64 == (37*(number // 64)) % 64:
                check(list(map(int, line.split())))
                count += 1
        require(count == 64, "missing schedules")
        print(f"General rational formulation checked {count} full native rows")
