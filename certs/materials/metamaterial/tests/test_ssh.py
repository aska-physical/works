"""Checks against small explicit chains and analytic energies."""

import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'python'))
import ssh


def four_site_action(psi):
    a, b, c, d = psi
    return [2 * b, 2 * a + 3 * c, 3 * b + 2 * d, 2 * c]


class ChiralChains(unittest.TestCase):
    def test_trivial_and_crossing(self):
        trivial = ssh.check("ssh", (2, 1, 2, F(3, 2), F(8, 5)))
        self.assertEqual(trivial[:8], [3, 1, 1, 0, 2, 2, -2, 16])
        critical = ssh.check("ssh", (1, 1, 2, F(3, 5), F(5, 8)))
        self.assertEqual(critical[:8], [2, 0, 0, -1, 0, 1, -1, 1])

    def test_rational_pair(self):
        out = ssh.check("ssh", (2, 3, 2, 1, 1))
        self.assertEqual(out[7:14], [16, -17, 1, 0, 1, 0, 1])
        for energy, psi in ((1, out[14:18]), (-1, out[18:22])):
            self.assertEqual(psi[0], 1)
            self.assertEqual(four_site_action(psi), [energy * x for x in psi])

    def test_edge_trial_residual(self):
        out = ssh.check("ssh", (2, 3, 2, 1, 1))
        self.assertEqual(out[2:7], [-1, 1, 2, 6, F(-2, 3)])
        self.assertEqual(out[22], F(9, 5))
        left, right, leak = out[23:27], out[27:31], out[31]
        self.assertEqual(four_site_action(left), [0, 0, 0, F(-4, 3)])
        self.assertEqual(four_site_action(right), [F(-4, 3), 0, 0, 0])
        self.assertEqual(leak, F(-4, 3))
        self.assertEqual(out[32:36], [0, F(-8, 9), F(-8, 9), 0])
        self.assertEqual(out[36:40], [0, F(-8, 9), F(8, 9), 0])

    def test_irrational_pair(self):
        lo, hi = F(2, 5), F(5, 12)
        out = ssh.check("ssh", (1, 2, 2, lo, hi))
        self.assertEqual(out[7:10], [1, -6, 1])
        # The inner energy is sqrt(2) - 1.
        self.assertLess((1 + lo) ** 2, 2)
        self.assertGreater((1 + hi) ** 2, 2)
        self.assertEqual(out[11:14:2], [2, 1])

    def test_single_dimer(self):
        out = ssh.check("ssh", (1, 2, 1, 1, 1))
        self.assertEqual(out[-5:], [1, 0, 0, 0, 0])

    def test_reject_false_or_noncentral_claim(self):
        for lo, hi in ((F(4, 3), F(4, 3)), (4, 4), (3, 5),
                       (F(1, 2), 5), (1, 3), (0, 2), (2, 1)):
            with self.subTest(lo=lo, hi=hi), self.assertRaises(ValueError):
                ssh.check("ssh", (2, 3, 2, lo, hi))

    def test_reject_parameter_boundaries(self):
        for v, w, n in ((0, 3, 2), (2, 0, 2), (-2, 3, 2),
                        (2, 3, 0), (2, 3, F(5, 2)), (2, 3, 9)):
            with self.subTest(v=v, w=w, n=n), self.assertRaises(ValueError):
                ssh.check("ssh", (v, w, n, 1, 1))

    def test_asymmetric_interface(self):
        out = ssh.check("wall", (5, 2, 3, 4, 1))
        self.assertEqual(out[:3], [F(-2, 5), F(-3, 4), F(52, 21)])
        a, b, c, d, e = out[3:8]
        self.assertEqual((b, c, d), (0, 1, 0))
        self.assertEqual(5 * a + 2 * c, 0)
        self.assertEqual(3 * c + 4 * e, 0)
        self.assertEqual(out[8:], [0] * 5)

    def test_reject_interface_boundaries(self):
        for args in ((2, 2, 1, 2, 1), (2, 1, 2, 2, 1), (1, 2, 2, 1, 1),
                     (2, 0, 1, 2, 1), (2, 1, 0, 2, 1), (2, 1, 1, 2, 13)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                ssh.check("wall", args)


if __name__ == "__main__":
    unittest.main()
