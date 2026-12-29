"""Numerical counterexamples and independent native proof checks."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from elasticerts.elasticity import acoustic, ldl, stiffness
from elasticerts.native import Native
from elasticerts.records import CORPUS, cases, replay, verify
from elasticerts.roundoff import contrasts, locking
from elasticerts.waves import rayleigh


class RoundoffTests(unittest.TestCase):
    def test_exact_patch(self):
        case = locking()
        self.assertEqual(case["lam"], 499999999)
        self.assertEqual(case["penalty"], Q(499999999, 6))
        self.assertEqual(case["amplitude"], Q(18, 500000017))
        self.assertEqual(case["drift"], Q(-228415245, 2**24))
        self.assertEqual(rayleigh(case["nu"])["gamma2"], Q(1, 500000001))
        control = contrasts()["nearly_incompressible"]
        self.assertTrue(control["stable"] and control["cholesky"])

    def test_hexagonal_false_positive(self):
        soft = contrasts()["soft_axis"]
        self.assertEqual(soft["minor"], -4)
        self.assertEqual(soft["exact_pivot"], Q(-1, 500000000))
        self.assertEqual(soft["rounded_pivot"], 2**-26)
        self.assertFalse(soft["stable"])
        self.assertTrue(soft["cholesky"])

    def test_rounded_spectral_gaps(self):
        results = contrasts()
        for name, gap in (("lost_positive", Q(1, 2**54)), ("false_positive", Q(-1, 2**55)),
                          ("lost_shear", 2)):
            case = results[name]
            self.assertEqual(case["exact_mode"], gap)
            self.assertEqual(case["rounded_mode"], 0)
            self.assertEqual(case["stable"], gap > 0)
            self.assertNotEqual(case["cholesky"], case["stable"])


class NativeChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.native = Native()

    def test_corpus(self):
        self.assertEqual(len(tuple(cases())), 72)
        with CORPUS.open("rb") as stream:
            self.assertEqual(verify(stream, replay(self.native)), 72)

    def test_dense_contraction(self):
        for sign in (-1, 1):
            c = [[(i+1)*(j+1) + sign*(i == j) for j in range(6)] for i in range(6)]
            proof = dict(matrix=c, ldl=ldl(c))
            n = (-3, 4, 1)
            self.native.elastic(proof, n, acoustic(c, n))

    def test_forged_matrices(self):
        material = stiffness("cubic", (11, 2, 3))
        n = (1, 1, 0)
        sound = acoustic(material["matrix"], n)
        for key in ("matrix", "ldl"):
            forged = sound.copy()
            if key == "matrix":
                forged[key] = [[0]*3]*3
            else:
                forged[key] = dict(sound[key], minors=(1, 2, 3))
            with self.assertRaises(ArithmeticError):
                self.native.elastic(material, n, forged)

    def test_native_endpoints(self):
        for k in range(-30, 16):
            nu = Q(k, 31)
            lo, hi = rayleigh(nu)["interval"]
            self.native.rayleigh(nu, (lo, hi))
            for interval in ((hi, hi + (hi-lo)), (lo, hi + (hi-lo)), (0, 1)):
                self.assertRaises(ValueError, self.native.rayleigh, nu, interval)

    def test_native_scattering_rejections(self):
        # First forgery violates energy, second has the wrong phase.
        for t in ((1, 0), (0, Q(-3, 2))):
            self.assertRaises(ValueError, self.native.scattering, 4, 9, ((6, 0, 1),), (0, 0), t)
        self.assertRaises(ValueError, self.native.scattering, 4, 9, ((6, 1, 1),),
                          (0, 0), (0, Q(3, 2)))


if __name__ == "__main__":
    unittest.main()
