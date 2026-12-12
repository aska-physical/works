"""Independent identities for the geometric form and first-root witnesses."""

from fractions import Fraction as Q
from math import factorial, prod
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import buckling as column


def form(a, v):
    return sum(v[i]*x*v[j] for i, row in enumerate(a) for j, x in enumerate(row))


def evaluate(poly, x):
    return sum(c*x**i for i, c in enumerate(poly))


class ColumnTests(unittest.TestCase):
    def test_polynomial_patch(self):
        h, ei = Q(7, 3), Q(17, 5)
        k, g = column.element(h, ei)
        for degree in range(4):
            # Nodal samples and derivatives of w=x^degree.
            v = [int(degree == 0), int(degree == 1), h**degree, degree*h**(degree-1)]
            bending = degree**2 * (degree-1)**2 * h**(2*degree-3) / (2*degree-3)
            slope = degree**2 * h**(2*degree-1) / (2*degree-1)
            self.assertEqual(form(k, v), ei*bending)
            self.assertEqual(form(g, v), slope)

    def test_middle_node(self):
        k, g = column.assemble("fixed-fixed", 2)
        self.assertEqual(k, [[192, 0], [0, 16]])
        self.assertEqual(g, [[Q(24, 5), 0], [0, Q(2, 15)]])
        self.assertEqual(column.characteristic(k, g), [4800, -160, 1])

    def test_supports_and_parameters(self):
        for support, count in zip(column.ENDS, [6, 6, 5, 4]):
            self.assertEqual(len(column.assemble(support, 3)[0]), count)
        for args in (("fixed-fixed", 1), ("free-free", 2), ("fixed-free", 0),
                     ("fixed-free", True), ("fixed-free", 3, 0),
                     ("fixed-free", 3, 1, -1), ("fixed-free", 3, 1.5)):
            with self.assertRaises(ValueError):
                column.assemble(*args)

    def test_dimensionless_load(self):
        for length, ei in [(1, 1), (Q(3, 7), 3), (7, Q(19, 2))]:
            k, g = column.assemble("pinned-pinned", 1, length, ei)
            poly = column.characteristic(k, g)
            for load in (12, 60):
                self.assertEqual(evaluate(poly, Q(ei*load, length**2)), 0)

    def test_ldl_inertia(self):
        a = [[2, -2, 3], [-2, 1, 2], [3, 2, 5]]
        lower, d = column.ldl(a)
        self.assertEqual(d, [2, -1, Q(51, 2)])
        for i, row in enumerate(a):
            for j, x in enumerate(row):
                self.assertEqual(sum(lower[i][p]*lower[j][p]*d[p] for p in range(3)), x)

    def test_ldl_rejects_uncertified_inputs(self):
        for matrix in ([], [[1, 2]], [[1, 2], [1, 3]], [[1.5]]):
            with self.assertRaises(ValueError):
                column.ldl(matrix)
        for matrix in ([[0, 1], [1, 0]], [[1, 1], [1, 1]]):
            with self.assertRaises(ArithmeticError):
                column.ldl(matrix)

    def test_interpolant_against_ldl_determinant(self):
        for ends in column.ENDS:
            k, g = column.assemble(ends, 3)
            poly = column.characteristic(k, g)
            self.assertEqual(len(poly), 1+len(k))
            base = prod(column.ldl(k)[1])
            for p in (Q(1, 3), Q(197, 11), Q(914, 3)):
                shifted = [[x-p*y for x, y in zip(a, b)] for a, b in zip(k, g)]
                det = prod(column.ldl(shifted)[1])
                self.assertEqual(evaluate(poly, p) * base, poly[0] * det)

    def test_sturm_distinct_and_repeated(self):
        # (x−2)²(x−3), with a repeated first root.
        chain = column.sturm([-12, 16, -7, 1])
        self.assertEqual([column.variations(chain, x) for x in (0, Q(5, 2), 4)], [2, 1, 0])
        # The derivative of x²−1 vanishes at the middle evaluation point.
        chain = column.sturm([-1, 0, 1])
        self.assertEqual([column.variations(chain, x) for x in (-2, 0, 2)], [2, 1, 0])

    def test_exact_grid_root(self):
        row = column.certificate("fixed-fixed", 2)
        self.assertEqual(row["rayleigh"], 40)
        self.assertEqual(row["negative_index"], 0)
        self.assertLess(row["loads"][0], 40)
        self.assertGreater(row["loads"][1], 40)

    def test_continuum_signs(self):
        lengths = column.effective_lengths()
        self.assertEqual(lengths["nominal_ratios"], [1, 4, 8, 16])
        pin = lengths["continuum"]["pinned-pinned"]
        prop = lengths["continuum"]["fixed-pinned"]
        self.assertGreater(prop[0], 2*pin[1])
        self.assertEqual(lengths["continuum"]["fixed-free"], [x/4 for x in pin])
        self.assertEqual(lengths["continuum"]["fixed-fixed"], [4*x for x in pin])
        # Check signs independently with longer sine and cosine series.
        for bounds in (pin, prop):
            lo, hi = bounds
            self.assertLess(hi-lo, Q(1, 10**8))
            # Subtraction cancels the constant and reverses the phase.
            first = 17 if bounds == pin else 18
            for y, n in [(lo, first), (hi, first+1)]:
                sine = sum((-y)**i / factorial(2*i+1) for i in range(n+1))
                cosine = sum((-y)**i / factorial(2*i) for i in range(n+1))
                value = sine if bounds == pin else sine - cosine
                self.assertGreater(value if y == lo else -value, 0)

    def test_negative_direction(self):
        for ends in column.ENDS:
            row = column.certificate(ends, 4)
            k, g = column.assemble(ends, 4)
            v = row["trial"]
            a, b = form(k, v), form(g, v)
            lo, hi = row["loads"]
            self.assertGreater(b, 0)
            self.assertLess(lo, a/b)
            self.assertLess(a/b, hi)
            self.assertEqual(a-hi*b, row["pivots_above"][row["negative_index"]])
            self.assertGreater(min(row["pivots_below"]), 0)
            self.assertEqual(sum(x < 0 for x in row["pivots_above"]), 1)
            self.assertEqual(row["variations"], [len(k), len(k), len(k)-1])


if __name__ == "__main__":
    unittest.main()
