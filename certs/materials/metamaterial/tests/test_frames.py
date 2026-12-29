"""Independent checks of the frame fixtures and their emitted witnesses."""
import sys
import unittest
from fractions import Fraction as F
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
import frames


def claims(index):
    data = frames.check('frame', (index,))
    d, v, p, e, pins = data[:5]
    return data[5 + d*(1 + v + p) + pins + (2 + p)*e:]


def determinant(a):
    """Laplace expansion with exact scalar entries."""
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**i * x * determinant([r[:i] + r[i+1:] for r in a[1:]])
               for i, x in enumerate(a[0]) if x)


def symbol(index, z, w):
    cell = frames.fixture(index)
    rows = []
    for i, j, a, b in cell.edges:
        row = [0]*6
        for k in (0, 1):
            start = cell.points[i][k]
            end = cell.points[j][k] + a*cell.lattice[0][k] + b*cell.lattice[1][k]
            row[2*i+k] = (start - end) * (1 + 2*k)
            row[2*j+k] = -row[2*i+k] * F(z)**a * F(w)**b
        rows.append(row)
    return w * determinant(rows)


class FrameTests(unittest.TestCase):
    def test_rank_nullity(self):
        expected = [(4, 1, 0), (5, 0, 0), (5, 0, 1), (4, 4, 4), (3, 3, 3),
                    (4, 2, 2), (2, 2, 1), (6, 0, 0), (9, 3, 15), (4, 2, 2), (4, 2, 2)]
        for index, (r, n, s) in enumerate(expected, start=1):
            with self.subTest(index=index):
                self.assertEqual(claims(index)[:4], [r, n, s, n-s])

    def test_pins_and_diagonals(self):
        self.assertEqual(claims(1)[4:], [0, 1, 0, 1, 0])
        self.assertEqual(claims(2)[4:], [])
        self.assertEqual(claims(3)[4:], [-1, -1, -1, -1, 1, 1])

    def test_reentrant_stress_balance(self):
        stress = claims(7)[-3:]
        self.assertEqual(stress, [F(-4, 5), 1, 1])
        self.assertEqual(2*stress[0] + F(4, 5)*(stress[1]+stress[2]), 0)
        self.assertEqual(F(3, 5)*(stress[1]-stress[2]), 0)

    def test_fcc_nearest_neighbors(self):
        cell = frames.fixture(9)
        expected = {v for v in product((-1, 0, 1), repeat=3) if sum(x*x for x in v)==2}
        neighbors = [set() for _ in cell.points]
        for i, j, *shift in cell.edges:
            bar = tuple(y - x + 2*s for x, y, s in zip(cell.points[i], cell.points[j], shift))
            neighbors[i].add(bar)
            neighbors[j].add(tuple(-x for x in bar))
        self.assertEqual(neighbors, [expected]*4)

    def test_guest_displacements(self):
        for index in (5, 6):
            tail = claims(index)[-16:] if index == 5 else claims(index)[-18:]
            lines, rank, strain, *velocity = tail[:9]
            self.assertEqual(rank, 4)
            self.assertEqual(lines, 3 if index == 5 else 0)
            self.assertEqual(strain, 0 if index == 5 else F(-12, 11))
            cell = frames.fixture(index)
            for i, j, a, b in cell.edges:
                shift = [a*x + b*y for x, y in zip(*cell.lattice)]
                dx, dy = (cell.points[j][k] + shift[k] - cell.points[i][k] for k in (0, 1))
                vx, vy = (velocity[2*j+k] + strain*shift[k] - velocity[2*i+k] for k in (0, 1))
                self.assertEqual(dx*dx + 3*dy*dy, 4)
                self.assertEqual(dx*vx + 3*dy*vy, 0)

    def test_laurent_expansion(self):
        z, w = F(2, 3), F(-5, 7)
        for index in (5, 6, 10, 11):
            terms = claims(index)[-7:] if index == 5 else claims(index)[-9:-2]
            powers = [1, z, 1/z, w, 1/w, z/w, w/z]
            self.assertEqual(symbol(index, z, w), sum(a*b for a, b in zip(terms, powers)))
        for z, w in [(1, -1), (-1, 1), (-1, -1)]:
            self.assertEqual(symbol(5, z, w), 0)

    def test_winding_orientation(self):
        for index, expected in ((6, 0), (10, -1), (11, 1)):
            # At z = -1 the sine coefficient has the sign of D(2) - D(1/2).
            left, right = symbol(index, -1, -1), symbol(index, -1, 1)
            sine = symbol(index, -1, 2) - symbol(index, -1, F(1, 2))
            self.assertNotEqual(left*right*sine, 0)
            self.assertEqual(left*right < 0, expected != 0)
            if expected:
                self.assertGreater(expected*right*sine, 0)
            self.assertEqual(claims(index)[-2:], [0, expected])

    def test_invalid_frame(self):
        for index in (0, 12, F(3, 2)):
            with self.assertRaises(ValueError):
                frames.check('frame', (index,))


if __name__ == '__main__':
    unittest.main()
