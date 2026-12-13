"""Independent determinant, polarisation and strain-energy checks."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from elasticerts.elasticity import (
    acoustic, christoffel, cubic, hexagonal, isotropic, ldl, orthotropic,
    speed_ratio, stiffness,
)


def determinant(a):
    """Cofactor expansion, independent of elimination."""
    if not a:
        return 1
    return sum((-1)**k * x * determinant([row[:k] + row[k+1:] for row in a[1:]])
               for k, x in enumerate(a[0]) if x)


def form(a, u, v):
    return sum(u[i] * a[i][j] * v[j] for i in range(len(u)) for j in range(len(v)))


def strain(n, u):
    a, b, c = n
    x, y, z = u
    return a*x, b*y, c*z, b*z+c*y, c*x+a*z, a*y+b*x


AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


class Stability(unittest.TestCase):
    def check_ldl(self, a, certificate):
        lower = certificate["lower"]
        pivots = certificate["pivots"]
        for i, minor in enumerate(certificate["minors"]):
            self.assertEqual(minor, determinant([r[:i+1] for r in a[:i+1]]))
            self.assertEqual(lower[i][i], 1)
            self.assertFalse(any(lower[i][i+1:]))
            for j in range(len(pivots)):
                self.assertEqual(a[i][j], sum(lower[i][k] * d * lower[j][k]
                                              for k, d in enumerate(pivots)))
        self.assertTrue(all(d > 0 for d in pivots[:-1]))
        if certificate["positive"]:
            self.assertEqual(len(pivots), len(a))
            self.assertGreater(pivots[-1], 0)
            self.assertEqual(certificate["obstruction"], ())
        else:
            v = certificate["obstruction"]
            self.assertEqual(len(v), len(a))
            self.assertTrue(any(v))
            self.assertEqual(form(a, v, v), pivots[-1])
            self.assertLessEqual(pivots[-1], 0)

    def test_born(self):
        cases = (
            ("isotropic", (-1, 2), True),
            ("isotropic", (-2, 3), False),
            ("isotropic", (-2, 2), False),
            ("isotropic", (1, 0), False),
            ("cubic", (10, -4, 1), True),
            ("cubic", (2, 3, 4), False),
            ("cubic", (6, -3, 2), False),
            ("cubic", (6, -4, 2), False),
            ("cubic", (7, 3, 0), False),
            ("hexagonal", (9, 1, 3, 5, 2), True),
            ("hexagonal", (9, 1, 6, 5, 2), False),
            ("hexagonal", (7, 1, 4, 4, 2), False),
            ("hexagonal", (9, 9, 2, 5, 2), False),
            ("orthotropic", (12, 13, 17, -3, 4, 1, 2, 3, 5), True),
            ("orthotropic", (4, 4, 4, -3, 3, 3, 1, 1, 1), False),
            ("orthotropic", (5, 6, 7, 1, 2, 1, 1, 1, 0), False),
        )
        for family, inputs, stable in cases:
            with self.subTest(family=family, inputs=inputs):
                result = stiffness(family, inputs)
                self.assertIs(result["stable"], stable)
                self.assertIs(result["ldl"]["positive"], stable)
                self.assertIs(all(m > 0 for m in result["margins"].values()), stable)
                self.check_ldl(result["matrix"], result["ldl"])

    def test_borderline_cubic(self):
        delta = Q(1, 2**100)
        for epsilon in (-delta, Q(0), delta):
            result = stiffness("cubic", (1, 1 - epsilon, 2))
            self.assertIs(result["stable"], epsilon > 0)
            self.assertEqual(result["ldl"]["minors"][1], epsilon * (2 - epsilon))

    def test_speed_ratio(self):
        eps = Q(1, 10**80)
        values = (-1 + eps, Q(-1, 2), 0, Q(1, 4), Q(1, 2) - Q(1, 10**9), Q(1, 2) - eps)
        previous, ratio = Q(-1), Q(4, 3)
        for nu in values:
            result = speed_ratio(nu)
            self.assertEqual(result["ratio"] - ratio,
                             2 * (nu - previous) / ((1 - 2 * nu) * (1 - 2 * previous)))
            self.assertGreater(result["ratio"], ratio)
            self.assertEqual(result["ratio"], Q(4, 3) + result["gap"])
            self.assertEqual(result["derivative"], Q(2) / (1 - 2 * nu)**2)
            self.assertLess(result["gamma2"], Q(3, 4))
            self.assertEqual(result["ratio"] * result["gamma2"], 1)
            lam = 2 * Q(nu) / (1 - 2 * nu)
            m = stiffness("isotropic", (lam, 1))["margins"]
            self.assertEqual((m["1+nu"], m["1/2-nu"]), (1 + nu, Q(1, 2) - nu))
            previous, ratio = nu, result["ratio"]
        self.assertEqual(speed_ratio(Q(-1, 2))["ratio"], Q(3, 2))

    def test_domain(self):
        for nu in (-2, -1, Q(1, 2), 1):
            self.assertRaises(ValueError, speed_ratio, nu)
        for x in (True, 1.0, "1", None):
            self.assertRaises(TypeError, speed_ratio, x)
            self.assertRaises(TypeError, isotropic, x, 2)
            self.assertRaises(TypeError, ldl, [[x]])
        for a in ([], [[1, 2]], [[1, 2], [1, 0]]):
            self.assertRaises(ValueError, ldl, a)
        self.assertRaises(ValueError, stiffness, "unknown", ())


class Propagation(unittest.TestCase):
    def test_dense_anisotropy(self):
        c = [[(i+1)**2 * (j+1)**2 + (i+1 if i == j else 0) for j in range(6)]
             for i in range(6)]
        self.assertTrue(ldl(c)["positive"])
        for n in ((1, -2, Q(1, 3)), (Q(2, 7), Q(3, 7), Q(6, 7))):
            result = acoustic(c, n)
            self.assertTrue(result["positive"])
            for i, u in enumerate(AXES):
                for j, v in enumerate(AXES):
                    self.assertEqual(result["matrix"][i][j],
                                     form(c, strain(n, u), strain(n, v)))

    def test_isotropic_unit_and_scaled(self):
        for n in ((Q(3, 5), Q(4, 5), 0), (Q(2, 7), Q(3, 7), Q(6, 7)), (-2, -3, -6)):
            result = acoustic(isotropic(-1, 2), n, rho=Q(3, 2))
            self.assertEqual(result["norm2"], 49 if n[0] == -2 else 1)
            self.assertEqual([m["speed2"] for m in result["modes"]], [2, Q(4, 3), Q(4, 3)])
            for mode in result["modes"]:
                v = mode["vector"]
                self.assertIs(sum(x*y for x, y in zip(v, n)) == 0, mode["kind"] == "T")
                for row, x in zip(result["matrix"], v):
                    self.assertEqual(sum(a*b for a, b in zip(row, v)), mode["eigenvalue"] * x)

    def test_crystal_axes(self):
        cases = (
            (cubic(11, 2, 3), [(11, 3, 3)] * 3),
            (hexagonal(11, 2, 3, 17, 2), [(11, 2, Q(9, 2))] * 2 + [(17, 2, 2)]),
            (orthotropic(12, 13, 17, -3, 4, 1, 2, 3, 5),
             [(12, 3, 5), (13, 2, 5), (17, 2, 3)]),
        )
        for c, expected in cases:
            for n, (p, s1, s2) in zip(AXES, expected):
                modes = acoustic(c, n)["modes"]
                self.assertEqual([m["kind"] for m in modes], ["L", "T", "T"])
                self.assertEqual(modes[0]["speed2"], p)
                self.assertEqual(sorted(m["speed2"] for m in modes[1:]), [s1, s2])

    def test_cubic_diagonals(self):
        c = cubic(11, 2, 3)
        self.assertEqual(sorted(m["speed2"] for m in acoustic(c, (1, 1, 0))["modes"]),
                         [3, Q(9, 2), Q(19, 2)])
        self.assertEqual([m["speed2"] for m in acoustic(c, (1, 1, 1))["modes"]], [9, 4, 4])

    def test_indefinite_obstruction(self):
        c = cubic(2, 3, 4)
        self.assertTrue(acoustic(c, AXES[0])["positive"])
        result = acoustic(c, (1, 1, 0))
        self.assertFalse(result["positive"])
        self.assertLess(result["ldl"]["minors"][-1], 0)
        self.assertEqual(min(m["speed2"] for m in result["modes"]), Q(-1, 2))

    def test_domain(self):
        c = isotropic(1, 1)
        for n in ((), (0, 0, 0), (1, 2), (0, 0, 1, 2)):
            self.assertRaises(ValueError, christoffel, c, n)
        for rho in (-1, 0):
            self.assertRaises(ValueError, acoustic, c, AXES[0], rho)
        self.assertRaises(TypeError, acoustic, c, (1, False, 0))
        self.assertRaises(ValueError, christoffel, [[1]], AXES[0])


if __name__ == "__main__":
    unittest.main()
