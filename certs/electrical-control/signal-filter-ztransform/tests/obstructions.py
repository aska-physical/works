"""Exact coefficient and state quantization regression tests."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import obstructions as obs


class Rounding(unittest.TestCase):
    def test_fixed_grid_and_limits(self):
        for i in (-2048, -401, 0, 401, 2047):
            x = Q(i, 256)
            self.assertEqual(obs.fixed12(x), x)
        for x in (8, Q(-2049, 256), Q(4095, 512)):
            with self.assertRaises(ValueError):
                obs.fixed12(x)

    def test_halfway_to_even(self):
        for fn, unit in ((obs.binary32, Q(1, 2**23)), (obs.fixed12, Q(1, 256))):
            for sign in (-1, 1):
                self.assertEqual(fn(sign * (1 + unit/2)), sign)
                self.assertEqual(fn(sign * (1 + 3*unit/2)), sign * (1 + 2*unit))

    def test_binary32_subnormals(self):
        unit = Q(1, 2**149)
        self.assertEqual(obs.binary32(unit/2), 0)
        self.assertEqual(obs.binary32(-3*unit/2), -2*unit)
        smallest = Q(1, 2**126)
        self.assertEqual(obs.binary32(smallest - unit/2), smallest)

    def test_binary32_near_power_of_two(self):
        gap = Q(1, 2**24)
        self.assertEqual(obs.binary32(1 - gap), 1 - gap)
        self.assertEqual(obs.binary32(1 - gap/2), 1)
        # Preserve information finer than the precision of a binary64 conversion.
        self.assertEqual(obs.binary32(1 + gap + Q(1, 2**100)), 1 + 2*gap)

    def test_binary32_overflow(self):
        large = 2**128 - 2**104
        self.assertEqual(obs.binary32(large), large)
        for sign in (-1, 1):
            with self.assertRaises(ValueError):
                obs.binary32(sign * (large + 2**103))


class Obstructions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = obs.records()

    def test_pole_escape(self):
        expected = {
            "escape-fixed12-4": "-1/256", "escape-fixed12-6": "-1/256",
            "escape-binary32-4": "-1/4194304", "escape-binary32-6": "-15/16777216",
        }
        for case in self.cases[:-1]:
            with self.subTest(case=case["id"]):
                obs.verify(case)
                self.assertEqual(case["p1"], expected.pop(case["id"]))
                lo, hi = map(Q, case["bracket"])
                a = list(map(Q, case["direct"]))
                # Evaluate by direct powers, independently of Horner evaluation.
                n = case["order"]
                self.assertGreater(lo, 1)
                self.assertLess(sum(v * lo**(n-j) for j, v in enumerate(a)), 0)
                self.assertGreater(sum(v * hi**(n-j) for j, v in enumerate(a)), 0)
                _, b, c = map(Q, case["section"])
                self.assertLess(abs(c), 1)
                self.assertLess(abs(b), 1 + c)
                self.assertTrue(all(abs(Q(v)) < 1 for v in case["k"]))
        self.assertEqual(expected, {})

    def test_integer_response_matches_rational_recurrence(self):
        for case in self.cases[:-1]:
            a = list(map(Q, case["direct"]))
            h = [Q(1)]
            for t in range(1, 40):
                h.append(-sum(v * x for v, x in zip(a[1:], reversed(h))))
            times = [1, 2, 10, 24, 39]
            self.assertEqual(obs._impulse_floors(a, times), [h[t] // 1 for t in times])

    def test_limit_cycle(self):
        record = self.cases[-1]
        obs.verify(record)
        self.assertEqual(record["states"], [[4, -4], [-3, 4], [2, -3], [-1, 2],
                                            [1, -1], [-1, 1], [1, -1]])
        self.assertEqual(record["weights"], ["9/2", "-1/2"])
        self.assertEqual(record["start"], 4)
        self.assertEqual(record["period"], 2)

    def test_reject_false_contrasts(self):
        with self.assertRaises(ValueError):
            obs.escape(4, Q(1, 2), "fixed12")
        for initial in ([0, 0], [2048, 0], [-2048, -2048]):
            with self.assertRaises(ValueError):
                obs.cycle(initial)

    def test_reject_bad_records(self):
        for field, value in (("pole", "12/14"), ("order", True), ("pole", "1e10000000"),
                             ("format", "unknown"), ("new", 1)):
            with self.assertRaises(ValueError):
                obs.verify({**self.cases[0], field: value})
        for field, value in (("period", True), ("initial", [True, -4]), ("start", 5)):
            with self.assertRaises(ValueError):
                obs.verify({**self.cases[-1], field: value})


if __name__ == "__main__":
    unittest.main()
