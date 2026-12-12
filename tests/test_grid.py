"""Full-field differential tests, including both periodic seams and vector tails."""

import sys
import unittest
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from elasticerts.grid import courant2, pattern, rollout
from elasticerts.native import Native


class GridTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.native = Native()

    def test_rollouts(self):
        for nx, ny in ((1, 1), (1, 7), (9, 1), (3, 2), (8, 4), (10, 5), (16, 2),
                       (18, 8), (19, 7), (31, 3), (34, 4), (50, 7), (67, 11)):
            for coeffs in ((47, 97, 45), (69, -21, 53), (127, 128, 64)):
                initial = pattern(nx, ny, nx*ny + sum(coeffs))
                for steps in (0, 1, 2, 9):
                    args = (initial, nx, ny, steps, *coeffs)
                    result = rollout(*args)
                    for path in self.native.paths:
                        with self.subTest(nx=nx, ny=ny, coeffs=coeffs, steps=steps, path=path):
                            self.assertEqual(self.native.run(*args, path), result)

    def test_impulse_and_floor(self):
        # Two periodic cells. Force -257/256 must round down to -2.
        args = ([0]*4 + [257, 0] + [0]*4, 2, 1, 1, 1, 8, 4)
        expected = [-2, 1, 0, 0, 256, 0, -1, 0, 0, 0]
        self.assertEqual(rollout(*args), expected)
        for path in self.native.paths:
            self.assertEqual(self.native.run(*args, path), expected)

    def test_marginal_cfl(self):
        self.assertEqual(courant2(1, 1, 16383), Fraction(32767, 32768))
        for coeffs in ((1, 1, 16383), (16383, 0, 1)):
            args = ([0]*90, 18, 1, 4, *coeffs)
            for path in self.native.paths:
                self.assertEqual(self.native.run(*args, path), rollout(*args))

    def test_rejected_inputs(self):
        for coeffs in ((128, 128, 64), (129, 128, 64), (0, 2, 3), (1, -2, 3),
                       (1, 1, 0), (1, -2**31, 2**31-1), (2**31-1,)*3):
            args = ([0]*90, 18, 1, 0, *coeffs)
            self.assertRaises(ValueError, rollout, *args)
            for path in self.native.paths:
                self.assertRaises(ValueError, self.native.run, *args, path)
        for nx, ny, steps in ((0,1,1), (1,0,1), (2,1,1), (1,1,-1)):
            args = ([0]*5, nx, ny, steps, 1, 2, 3)
            self.assertRaises(ValueError, rollout, *args)
            self.assertRaises(ValueError, self.native.run, *args, 1)
        self.assertRaises(ValueError, self.native.run, [0]*5, 1, 1, 1, 1, 2, 3, 3)
        self.assertRaises(ValueError, self.native.run, [2**32]*5, 1, 1, 1, 1, 2, 3, 1)
        self.assertRaises(TypeError, rollout, [False]*5, 1, 1, 1, 1, 2, 3)

    def test_field_guards(self):
        n = 19 * 3
        vlim, slim = (2**31-1)//384, (2**31-1)//128
        for plane, limit in enumerate((vlim, vlim, slim, slim, slim)):
            # Isolated bad lane, both signs, before taking any step.
            for sign in (-1, 1):
                fields = [0] * (5*n)
                fields[plane*n+9] = sign*(limit+1)
                self.reject_range(fields, 0)
        # Inputs fit, but an interior velocity or stress leaves its domain.
        fields = [0] * (5*n)
        fields[9], fields[2*n+10] = vlim, 256
        self.reject_range(fields, 1)
        fields = [0] * (5*n)
        fields[2*n:3*n] = [slim]*n
        fields[9] = 256
        self.reject_range(fields, 1)

    def reject_range(self, fields, steps):
        args = (fields, 19, 3, steps, 32, 32, 64)
        self.assertRaises(OverflowError, rollout, *args)
        for path in self.native.paths:
            self.assertRaises(OverflowError, self.native.run, *args, path)


if __name__ == "__main__":
    unittest.main()
