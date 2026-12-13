"""Bit comparisons against the independent face-transfer oracle."""

import ctypes as ct
from fractions import Fraction
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import fixed
import heat


def profile(n):
    return tuple((i * 271 + 13 * i * i + n * 7) % 997 - 500 for i in range(n))


def cases():
    for h in (1, 5):
        for w in (1, 2, 3, 6, 7, 8, 9, 10, 13, 16, 17, 18, 31, 32, 65):
            for steps in (0, 1, 2, 17):
                yield w, h, steps, profile(w * h)
        # Tick sums can exceed int64; the Python reference sums without wrap.
        extremes = (-fixed.LIMIT, fixed.LIMIT, -13, 0, fixed.LIMIT)
        yield 25, h, 47, extremes * (5 * h)
        yield 19, h, 2049, tuple(x << 48 for x in profile(19 * h))


class FixedPoint(unittest.TestCase):
    def test_toward_zero(self):
        self.assertEqual(fixed.evolve((0, 7, -4), 3, 1, 1, 2, "neumann"), (1, 4, -2))
        self.assertEqual(fixed.evolve((0, 7, -4), 3, 1, 1, 3, "periodic"), (0, 6, -3))
        self.assertEqual(fixed.evolve((-2, 2), 2, 1, 1, 2, "periodic"), (0, 0))

    def test_invalid(self):
        args = [(0, 1), 2, 1, 1, 3, "neumann"]
        for index, value in ((0, (1, 1.0)), (0, (1, -fixed.LIMIT - 1)),
                             (1, 0), (1, 3), (2, -1), (3, -1), (4, 1),
                             (4, 4), (4, True), (5, "open")):
            bad = args.copy()
            bad[index] = value
            with self.assertRaises((ValueError, TypeError)):
                fixed.evolve(*bad)

    def test_divisible_flux_matches_exact_stencil(self):
        for h in (1, 4):
            for shift in (2, 3):
                for boundary in ("neumann", "periodic"):
                    steps = 9
                    scale = 1 << (shift * steps)
                    grid = profile(11 * h)
                    r = Fraction(1, 1 << shift)
                    exact = heat.trajectory("ftcs", grid, 11, h, boundary, r,
                                            r if h > 1 else 0, steps=steps)
                    ticks = tuple(x * scale for x in grid)
                    for state in exact[1:]:
                        ticks = fixed.evolve(ticks, 11, h, 1, shift, boundary)
                        self.assertEqual(ticks, tuple(x * scale for x in state))

    def test_mass_drift(self):
        self.assertEqual(fixed.drift_witness(), (Fraction(19, 33554432), 0))


class NativeParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        lib = ct.CDLL(str(ROOT / "build" / "libheat.so"))
        cls.run_heat = lib.heat_run
        ptr = ct.POINTER(ct.c_int64)
        cls.run_heat.argtypes = [ptr, ptr, ct.c_size_t, ct.c_size_t, ct.c_size_t,
                                 ct.c_int, ct.c_int, ct.c_int]
        cls.run_heat.restype = ct.c_int
        lib.heat_supported.argtypes = [ct.c_int]
        lib.heat_supported.restype = ct.c_int
        cls.paths = [i for i in range(4) if lib.heat_supported(i)]

    def compare(self, u, w, h, steps, shift, boundary):
        reference = fixed.evolve(u, w, h, steps, shift, boundary)
        array = ct.c_int64 * len(u)
        for isa in self.paths:
            with self.subTest(isa=isa, width=w, height=h, steps=steps,
                              shift=shift, boundary=boundary):
                actual = array(*u)
                status = self.run_heat(actual, array(), w, h, steps, shift,
                                       int(boundary == "periodic"), isa)
                self.assertEqual(status, 0)
                self.assertEqual(bytes(actual), bytes(array(*reference)))

    def test_all_supported_paths(self):
        self.assertIn(0, self.paths)
        self.assertIn(1, self.paths)
        count = 0
        for w, h, steps, u in cases():
            for shift in (2, 3):
                for boundary in ("neumann", "periodic"):
                    self.compare(u, w, h, steps, shift, boundary)
                    count += 1
        self.assertEqual(count, 496)

    def test_drift_control(self):
        self.compare((1 << 48,) + (0,) * 60, 61, 1, 4096, 2, "periodic")


if __name__ == "__main__":
    unittest.main()
