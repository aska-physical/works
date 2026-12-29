"""Checks against direct compliance formulas and actual single-precision storage."""

from fractions import Fraction as Q
from pathlib import Path
import struct
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import shear


def single(value):
    return struct.unpack(">f", struct.pack(">f", value))[0]


class ShearTests(unittest.TestCase):
    def test_one_element(self):
        # Invert the full 2x2 matrix and compare its force compliance.
        for r in (1, 7, 33, 1000, 100000):
            s = Q(4 * r * r, 3)
            c = Q(1, 3) + s / 3
            result = shear.locking(r, 1)
            self.assertEqual(result["tip_force_full"], c / (s * c - (s / 2) ** 2))
            self.assertEqual(result["tip_force_reduced"], Q(3, 4) + 1 / s)

    def test_quadratic_penalty(self):
        for n in (1, 3, 17):
            r = shear.locking(1000, n)["stiffness_ratio"]
            s = shear.locking(10000, n)["stiffness_ratio"]
            self.assertEqual(s - 1, 100 * (r - 1))
        self.assertLess(shear.locking(1000, 1)["tip_force_full"], Q(3, 10**6))

    def test_refinement(self):
        prev = Q(1)
        for n in (1, 2, 4, 8, 16, 32, 64, 128):
            row = shear.locking(10000, n)
            error = row["tip_force_continuum"] - row["tip_force_reduced"]
            self.assertEqual(error, prev / 4)
            self.assertEqual(error, 1 - row["reduced_thin_limit"])
            self.assertEqual(row["tip_moment_reduced"], [Q(3, 2), 3])
            prev = error

    def test_input_validation(self):
        for bad in (0, -1, True, 1.0):
            with self.assertRaises(ValueError):
                shear.locking(1, bad)
            with self.assertRaises(ValueError):
                shear.drift(bad)

    def test_rounding_boundaries(self):
        half = Q(1, 2**24)
        for x in (1 + half, 1 + 3 * half, Q(1, 2**150), Q(-3, 2**150),
                  0, Q(1, 3), 2**128 - 2**104):
            self.assertEqual(shear.binary32(x), Q(single(x)))
        with self.assertRaises(OverflowError):
            shear.binary32(2**128 - 2**103)

    def test_storage_and_elimination(self):
        for r in (1000, 2000, 4000, 7000, 10000):
            row = shear.drift(r)
            a, b, c = map(single, row["entries"])
            d = single(c - single(b * single(b / a)))
            self.assertEqual(row["rounded_pivot"], Q(d))
            if d:
                w = single(single(1 - single(b * single(0.5 / d))) / a)
                self.assertEqual(row["rounded_tip"], Q(w))
            else:
                self.assertNotIn("rounded_tip", row)
        self.assertGreater(shear.drift(1000)["relative_error"], Q(1, 16))
        self.assertGreater(shear.drift(2000)["relative_error"], Q(1, 4))
        self.assertEqual(shear.drift(4000)["status"], "zero pivot")


if __name__ == "__main__":
    unittest.main()
