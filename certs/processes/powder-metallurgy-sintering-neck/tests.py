"""Domain guards, precision boundaries and additional exact engineering cases."""

import ast
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import binary32 as fp
import sintering as m
import verify


class ExactTests(unittest.TestCase):
    def test_integer_arithmetic(self):
        for path in (*ROOT.glob("*.py"), *(ROOT / "native").glob("*.py")):
            tree = ast.parse(path.read_bytes())
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant):
                    self.assertNotIn(type(node.value), (float, complex), path.name)
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                    self.assertNotIn(node.func.id, ("float", "complex"), path.name)

    def test_records(self):
        for text in ('{"n":1,"n":2}', '1.0', '1e0', 'NaN', 'Infinity', '-Infinity'):
            self.assertRaises(ValueError, verify.parse, text)
        for value in (True, 1, "1/1", "2/4", "3/0", " 1", "0.5"):
            self.assertRaises(ValueError, verify.fraction, value)

    def test_restricted_inputs(self):
        for value in ("1", True, None):
            self.assertRaises(TypeError, m.neck_time, "surface", value, 1, Q(1, 8))
        self.assertRaises(ValueError, m.neck_time, "lattice", 1, 0, Q(1, 8))
        self.assertRaises(ValueError, m.neck_time, "unknown", 1, 1, Q(1, 8))
        self.assertRaises(ValueError, m.herring, "surface", 10, 10, 1, Q(1, 8))
        self.assertRaises(ValueError, m.herring, "surface", 10, 5, 1, 1)
        self.assertRaises(ValueError, m.crossover, "boundary", "surface", 1, 1, 1)
        self.assertRaises(ValueError, m.surface_transfer, "boundary", 10, 1, Q(1, 10), Q(1, 8), 1)
        self.assertRaises(ValueError, m.dimensions, Q(1, 2), 1, 2, 1, 0)
        self.assertRaises(ValueError, m.dimensions, 1, 1, 1, 1, 1)
        self.assertRaises(ValueError, m.closed_pore, 1, 0, 1, Q(1, 2))
        self.assertRaises(ValueError, m.closed_pore, 1, 1, 1, 1)
        self.assertRaises(ValueError, m.closed_pore, 1, 1, 1, Q(1, 2))

    def test_roots(self):
        for degree in (2, 3):
            q = Q(2**256 + 1, 3**107)
            self.assertEqual(m.exact_root(q**degree, degree), q)
            self.assertRaises(ValueError, m.exact_root, Q(1, 2), degree)
            self.assertRaises(ValueError, m.exact_root, 2, degree)

    def test_pairwise_order(self):
        for r in (Q(1, 10), Q(11, 3), 17):
            for hi, (n, _) in m.LAWS.items():
                for lo, (j, _) in m.LAWS.items():
                    if n <= j:
                        continue
                    d, b = m.crossover(hi, lo, r, Q(3, 7), Q(8, 3))
                    for y in (Q(1, 1000), Q(3, 25), Q(7, 40)):
                        ratio = m.rate(hi, r, Q(3, 7), y) / m.rate(lo, r, Q(8, 3), y)
                        self.assertEqual(ratio, b/y**d)

    def test_dimensions(self):
        d = Q(1, 2)
        for target, ok in ((Q(399, 20), True), (Q(401, 20), True), (Q(201, 10), False)):
            row = m.dimensions(d, Q(125, 128), 25, target, Q(1, 20))
            self.assertIs(row["within"], ok)
        impossible = m.dimensions(d, Q(125, 128), 25, 10, 1)
        self.assertGreater(impossible["rho_min"], impossible["rho_max"])
        self.assertFalse(impossible["within"])

    def test_pore_neighbours(self):
        for step in (-1, 0, 1):
            r = 5 + Q(step, 10**70)
            margin = m.pressure_margin(r, 10, Q(1, 20), 1)
            self.assertEqual((margin > 0) - (margin < 0), step)

    def test_scaled_equilibrium(self):
        row = next(verify.schedules.inputs())
        self.assertEqual(verify.schedules.oracle(*row), (1296, 20736, 0, 0, 0, 0))
        r, r0, p0, g = row[11:15]
        length, pressure = Q(4, 10**9), 16000
        self.assertEqual((r*length, r0*length, p0*pressure, g*length*pressure),
                         (fp.R, fp.R0, fp.P0, fp.GAMMA))

    def test_binary_midpoints(self):
        # Straddle zero, the first normal, every binade and overflow.
        edges = [0, 1, 2, fp.INF - 1]
        edges.extend((e << 23) + offset for e in range(1, 255) for offset in (-1, 0, 1))
        for lower in edges:
            upper = lower + 1
            x = fp._decode(lower)
            y = fp._decode(upper) if upper != fp.INF else Q(2**128)
            for q, word in (((3*x+y)/4, lower), ((x+y)/2, lower+(lower % 2)),
                            ((x+3*y)/4, upper)):
                self.assertEqual(fp._round_word(q), word)
                self.assertTrue(fp._in_cell(word, q))
                self.assertFalse(fp._in_cell(upper if word == lower else lower, q))


if __name__ == "__main__":
    unittest.main()
