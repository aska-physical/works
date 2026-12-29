"""Exercise the signed remainder sequence, root bounds and pressure transfer."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from elasticerts.waves import rayleigh, scattering, sturm, verify_scattering


class RayleighTests(unittest.TestCase):
    def test_physical_root(self):
        edge = Q(1, 10**30)
        for nu in (-1 + edge, Q(-3, 5), Q(-1, 2), 0, Q(2, 5), Q(1, 2) - edge):
            with self.subTest(nu=nu):
                cert = rayleigh(nu, 40)
                lo, hi = cert["interval"]
                a, b = cert["speed_interval"]
                self.assertLessEqual(a*a, lo)
                self.assertGreater(b*b, hi)
                self.assertLess(b-a, Q(1, 10**12))
                self.assertLess(0, lo)
                self.assertLess(hi, 1)
                self.assertLess(hi - lo, Q(1, 10**12))
                self.assertEqual(hi - lo, Q(1, 2**40))
                self.assertEqual((hi * 2**40).denominator, 1)
                v0, v1 = cert["variations"]
                self.assertEqual(v0 - v1, 1)
                g = cert["gamma2"]
                self.assertEqual(g * (2 - 2 * nu), 1 - 2 * nu)
                # Squaring the physical secular equation and canceling its
                # trivial zero gives r P(r) on the subsonic interval.
                for x, value in zip((lo, hi), cert["values"]):
                    self.assertEqual(x * value, (2 - x)**4 - 16 * (1 - x) * (1 - g * x))
                a, b = cert["values"]
                self.assertLess(a, 0)
                self.assertGreater(b, 0)

    def test_poisson_identity(self):
        cert = rayleigh(Q(1, 4))
        self.assertEqual(cert["gamma2"], Q(1, 3))
        self.assertEqual(cert["poisson_factor"], (Q(8, 3), -4, 1))
        self.assertEqual(cert["sturm"], (
            (Q(-32, 3), Q(56, 3), -8, 1),
            (Q(56, 3), -16, 3),
            (Q(-160, 27), Q(16, 9)),
            (Q(4, 3),),
        ))
        self.assertEqual(cert["variations"], (3, 2))
        lo, hi = cert["interval"]
        self.assertLess(3 * (2 - hi)**2, 4)
        self.assertGreater(3 * (2 - lo)**2, 4)

    def test_zero_derivative_at_endpoint(self):
        cert = rayleigh(Q(-3, 5))
        self.assertEqual(sum(cert["sturm"][1]), 0)
        self.assertEqual(cert["variations"], (3, 2))

    def test_constant_second_remainder(self):
        cert = rayleigh(Q(2, 5))
        self.assertEqual(len(cert["sturm"]), 3)
        self.assertEqual(cert["sturm"][2], (Q(-152, 27),))
        self.assertEqual(cert["variations"], (2, 1))

    def test_exact_dyadic_hit(self):
        cert = rayleigh(Q(-5, 123), 80)
        self.assertEqual(cert["gamma2"], Q(133, 256))
        lo, hi = cert["interval"]
        self.assertEqual((lo + hi) / 2, Q(3, 4))
        self.assertEqual(hi - lo, Q(1, 2**80))

    def test_repeated_root_stops_at_gcd(self):
        # (x - 1)^2 (x + 2)
        self.assertEqual(sturm((2, -3, 0, 1)), ((2, -3, 0, 1), (-3, 0, 3), (-2, 2)))

    def test_invalid_polynomial(self):
        for p in ((), (1,), (0, 0), (1, 2, 0)):
            with self.assertRaises(ValueError):
                sturm(p)
        with self.assertRaises(TypeError):
            sturm((0, 1.0))

    def test_invalid_material_or_precision(self):
        for nu in (-2, -1, Q(1, 2), 1):
            with self.assertRaises(ValueError):
                rayleigh(nu)
        for nu in (0.25, False):
            with self.assertRaises(TypeError):
                rayleigh(nu)
        for bits in (0, 39, True, 41.0):
            with self.assertRaises(ValueError):
                rayleigh(0, bits)


class ScatteringTests(unittest.TestCase):
    def test_interface(self):
        cert = scattering(4, 9)
        self.assertEqual(cert["R"], (Q(5, 13), 0))
        self.assertEqual(cert["T"], (Q(18, 13), 0))
        self.assertEqual(cert["reflected"], Q(25, 169))
        self.assertEqual(cert["transmitted"], Q(144, 169))
        self.assertEqual(cert["total"], 1)
        self.assertEqual(scattering(9, 4)["R"], (Q(-5, 13), 0))

    def test_quarter_wavelength(self):
        for z1, z2, z in ((4, 9, 6), (Q(1, 3), Q(3, 4), Q(1, 2))):
            cert = scattering(z1, z2, ((z, 0, 1),))
            self.assertEqual(cert["R"], (0, 0))
            self.assertEqual(cert["T"], (0, Q(z) / z1))
            self.assertEqual(cert["transmitted"], 1)

    def test_quarter_identity(self):
        for z1, z2 in ((Q(2, 3), Q(5, 7)), (Q(4), Q(9))):
            for z in (Q(1, 5), Q(6), Q(19, 2)):
                result = scattering(z1, z2, ((z, 0, 1),))
                den = z*z + z1*z2
                self.assertEqual(result["R"], ((z*z - z1*z2) / den, 0))
                self.assertEqual(result["T"], (0, 2*z*z2 / den))

    def test_layer_order(self):
        layers = ((2, 0, 1), (3, 0, 1))
        cert = scattering(1, 4, layers)
        self.assertEqual(cert["R"], (Q(7, 25), 0))
        self.assertEqual(cert["T"], (Q(-48, 25), 0))
        self.assertEqual(scattering(1, 4, reversed(layers))["R"], (Q(4, 5), 0))

    def test_uniform_propagation(self):
        layer = (2, Q(3, 5), Q(4, 5))
        cert = scattering(2, 2, (layer, layer))
        self.assertEqual(cert["R"], (0, 0))
        self.assertEqual(cert["T"], (Q(-7, 25), Q(24, 25)))

    def test_reciprocity(self):
        layers = ((6, Q(3, 5), Q(4, 5)), (8, Q(5, 13), Q(-12, 13)))
        fwd = scattering(4, 9, layers)
        rev = scattering(9, 4, reversed(layers))
        self.assertEqual(fwd["transmitted"], rev["transmitted"])
        self.assertEqual(fwd["transmitted"], Q(24336, 25789))
        self.assertEqual(fwd["T"], tuple(Q(9, 4) * t for t in rev["T"]))
        self.assertTrue(verify_scattering(4, 9, layers, fwd["R"], fwd["T"]))

    def test_forged_scattering(self):
        with self.assertRaisesRegex(ValueError, "energy"):
            verify_scattering(4, 9, (), (0, 0), (1, 0))
        # Conserve flux while reversing the transmitted phase.
        with self.assertRaisesRegex(ValueError, "exit"):
            verify_scattering(4, 9, ((6, 0, 1),), (0, 0), (0, Q(-3, 2)))

    def test_malformed_scattering(self):
        for args in ((0, 1), (2, -1), (1, 1, ((0, 0, 1),)), (1, 1, ((1, 1, 1),))):
            with self.assertRaises(ValueError):
                scattering(*args)
        for args in ((1.0, 2), (1, False), (1, 1, ((2, True, 0),))):
            with self.assertRaises(TypeError):
                scattering(*args)
        with self.assertRaises(ValueError):
            verify_scattering(1, 1, (), (0,), (1, 0))
        with self.assertRaises(TypeError):
            verify_scattering(1, 1, (), (0, 0), (1, 0.0))


if __name__ == "__main__":
    unittest.main()
