"""Reference values, limits and invalid inputs for the elasticity records."""

import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from elastic import check


class HingeTests(unittest.TestCase):
    def test_directional_ratios(self):
        examples = (
            (F(3, 5), F(4, 5), F(-3, 8), F(9, 56)),
            (F(5, 13), F(12, 13), F(-25, 168), F(25, 456)),
        )
        for c, s, reentrant, convex in examples:
            for kind, ratio in ((-1, reentrant), (0, -1), (1, convex)):
                with self.subTest(c=c, kind=kind):
                    out = check("hinge", (kind, c, s, 2, 1))
                    self.assertEqual(out[-1], ratio)

    def test_compliance_and_stiffness_scaling(self):
        args = (-1, F(3, 5), F(4, 5), 2)
        out = check("hinge", args + (1,))
        self.assertEqual(out[:4], [F(6, 5), F(12, 5), F(4, 3), F(1, 2)])
        self.assertEqual(out[4:7], [F(128, 25), F(48, 25), F(18, 25)])
        scaled = check("hinge", args + (7,))
        self.assertEqual(out[4:7], [7 * value for value in scaled[4:7]])
        self.assertEqual(out[-1], scaled[-1])

    def test_rotating_square_compliance(self):
        out = check("hinge", (0, F(3, 5), F(4, 5), 2, 1))
        self.assertEqual(out[:4], [F(28, 5)] * 2 + [F(-1, 7)] * 2)
        self.assertEqual(out[4:7], [F(16, 25)] * 3)

    def test_clearance(self):
        args = (-1, F(3, 5), F(4, 5))
        for h in (F(8, 5), F(7, 5)):
            with self.assertRaises(ValueError):
                check("hinge", args + (h, 1))

    def test_invalid_hinge(self):
        args = [-1, F(3, 5), F(4, 5), 2, 1]
        for i, value in ((0, 2), (1, 1), (2, F(-4, 5)), (3, -1), (4, 0)):
            bad = args.copy()
            bad[i] = value
            with self.subTest(index=i), self.assertRaises(ValueError):
                check("hinge", bad)


class MixtureTests(unittest.TestCase):
    phases = (2, 1, 11, 6, F(2, 5), F(3, 5))

    def test_planar_brackets(self):
        out = check("mixture", (2,) + self.phases + (5, 3))
        self.assertEqual(out[:5], [F(55, 14), F(49, 11), F(166, 29), F(37, 5), F(793, 140)])
        self.assertEqual(out[5:10], [2, F(16, 7), F(134, 45), 4, 3])
        self.assertEqual(out[-2:], [1, 0])  # Hill shear is above HS+.

    def test_spatial_brackets(self):
        out = check("mixture", (3,) + self.phases + (5, 3))
        self.assertEqual(out[:5], [F(55, 14), F(239, 52), F(203, 34), F(37, 5), F(793, 140)])
        self.assertEqual(out[5:10], [2, F(124, 49), F(121, 36), 4, 3])
        self.assertEqual(out[10:13], [6, 2, F(2, 7)])
        self.assertEqual(out[-5:], [15, 6, F(1, 4), 1, 1])

    def test_closed_bounds_and_near_misses(self):
        args = (3,) + self.phases
        eps = F(1, 10**7)
        for k, g, direction in ((F(239, 52), F(124, 49), -1), (F(203, 34), F(121, 36), 1)):
            offset = direction * eps
            self.assertEqual(check("mixture", args + (k, g))[-2:], [1, 1])
            self.assertEqual(check("mixture", args + (k + offset, g))[-2:], [0, 1])
            self.assertEqual(check("mixture", args + (k, g + offset))[-2:], [1, 0])

    def test_crossed_phases_and_relabeling(self):
        first = (2, F(3, 2), 5, 7, F(3, 4), F(1, 3), F(2, 3), 4, 1)
        second = (2, 7, F(3, 4), F(3, 2), 5, F(2, 3), F(1, 3), 4, 1)
        a, b = check("mixture", first), check("mixture", second)
        self.assertEqual(a[1:3], [F(345, 98), F(109, 25)])
        self.assertEqual(a[6:8], [F(219, 190), F(1675, 1151)])
        self.assertEqual(a, b[:10] + b[13:16] + b[10:13] + b[16:])

    def test_equal_shear(self):
        # Common shear collapses both bulk endpoints even with unequal bulk.
        out = check("mixture", (2, 2, 1, 5, 1, F(1, 2), F(1, 2), 3, 1))
        self.assertEqual(out[1:3], [3, 3])
        self.assertEqual(out[5:10], [1] * 5)

    def test_identical_auxetic_phases(self):
        out = check("mixture", (3, 1, 3, 1, 3, F(1, 7), F(6, 7), 1, 3))
        self.assertEqual(out[:10], [1] * 5 + [3] * 5)
        self.assertEqual(out[10:-2], [3, 6, F(-1, 4)] * 8)

    def test_invalid_mixture(self):
        args = [3, *self.phases, 5, 3]
        for i, value in ((0, 4), (1, 0), (2, -1), (5, F(1, 5)), (7, 0), (8, -1)):
            bad = args.copy()
            bad[i] = value
            with self.subTest(index=i), self.assertRaises(ValueError):
                check("mixture", bad)
        with self.assertRaises(ValueError):
            check("mixture", [3, 2, 1, 11, 6, 0, 1, 5, 3])


class StabilityTests(unittest.TestCase):
    def test_strict_limits(self):
        eps = F(1, 10**7)
        for d, upper in ((2, 1), (3, F(1, 2))):
            for x in (-1, upper, -1 - eps, upper + eps):
                self.assertEqual(check("stable", (d, x))[-1], 0)
            for x in (-1 + eps, upper - eps):
                self.assertEqual(check("stable", (d, x))[-1], 1)
        self.assertEqual(check("stable", (3, F(1, 2) + eps))[:2], [-2*eps, F(3, 2) + eps])

    def test_malformed(self):
        for args in ((), (2,), (2, 0, 1), (F(5, 2), 0), (3, "0")):
            with self.subTest(args=args), self.assertRaises(ValueError):
                check("stable", args)


if __name__ == "__main__":
    unittest.main()
