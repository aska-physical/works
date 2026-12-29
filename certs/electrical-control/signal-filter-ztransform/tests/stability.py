"""Exact examples, endpoint degeneracies and bilinear identities."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import stability as st


class Stability(unittest.TestCase):
    def test_step_down(self):
        self.assertEqual(st.jury([8, -4, 5])["k"], ["5/8", "-4/13"])
        for factor in (Q(-3, 7), Q(5), Q(1, 1000000)):
            table = st.jury([factor*x for x in (8, -4, 5)])
            self.assertEqual(table["rows"][0]["pivot"], "39/64")
            self.assertEqual(table["rows"][1]["reverse"], ["-4/13", "1"])
            self.assertEqual(st.step_up(reversed(table["k"])), [1, Q(-1, 2), Q(5, 8)])

    def test_strictness(self):
        n = 10**100
        for sign in (1, -1):
            for difference, status in ((-1, "stable"), (0, "singular"), (1, "unstable")):
                self.assertEqual(st.jury([n, sign*(n+difference)])["status"], status)
        self.assertEqual(st.jury([2, -3, 1])["k"], ["1/2", "-1"])
        self.assertEqual(st.jury([8, -14, 3])["k"], ["3/8", "-14/11"])

    def test_reciprocal_pair(self):
        # Roots are 2 and 1/2. Equality of the first and last coefficient
        # does not supply a valid boundary-pole witness.
        a = [2, -5, 2]
        self.assertEqual(st.jury(a)["status"], "singular")
        with self.assertRaises(ValueError):
            st._schur_record("invalid", a, (1, 0))

    def test_routh_pivots(self):
        self.assertEqual(st.routh([1, 2, 2, 1])["pivots"], ["1", "2", "3/2", "1"])
        for a in ([1, 0, 4], [1, 2, 1, 2], [1, 1, 1, 2], [1, -1], [2, 1, 0]):
            with self.assertRaises(ValueError):
                st.routh(a)

    def test_bilinear_poles(self):
        for a, d in (([1, 3], [5, 1]), ([1, 2], [4, 0]), ([1, 3, 2], [12, -4, 0])):
            self.assertEqual(st.tustin(a, 1), d)
            self.assertEqual(st.inverse_tustin(d, 1), a)
        r = st._map_record("pair", [1, 2, 5], 1, [(-1, 2)])
        self.assertEqual(r["poles"][0]["z"], ["-1/13", "8/13"])
        self.assertEqual(r["poles"][0]["margin"], "8/13")
        with self.assertRaises(ValueError):
            st._map_record("forged", [1, 2, 5], 1, [(-1, 1)])

    def test_frequency_warp(self):
        self.assertEqual(st.warp("2/3", "1/2"),
                         {"tan_half": "1/2", "z": ["3/5", "4/5"], "omega_analog": "3/2"})
        self.assertEqual(st.warp("1/80", -1)["omega_analog"], "-160")
        self.assertEqual(st.warp(1, 0)["z"], ["1", "0"])

    def test_all_pass_reciprocity(self):
        for r in st.records():
            if "allpass" not in r:
                continue
            a = list(map(Q, r.get("a", r.get("digital"))))
            b = list(map(Q, r["allpass"]["numerator"]))
            self.assertEqual(len(r["allpass"]["residual"]), 2*len(a)-1)
            for lag in range(len(a)):
                self.assertEqual(sum(p*q for p, q in zip(a, a[lag:])),
                                 sum(p*q for p, q in zip(b, b[lag:])))
            self.assertEqual(b, a[::-1])
        for a in ([2, -3, 1], [4, -5]):
            with self.assertRaises(ValueError):
                st.allpass(a)

    def test_forged_allpass(self):
        record = st.noncausal(2)
        self.assertEqual(record["causal"], ["-2", "-3", "-6", "-12", "-24", "-48", "-96", "-192"])
        self.assertEqual(record["left_energy"], "1")
        self.assertEqual(record["jury"]["k"], ["-2"])
        self.assertEqual(record["tail_factor"], "3/2")
        with self.assertRaises(ValueError):
            st.noncausal(1)

    def test_invalid_domains(self):
        for p in (0, -1):
            for fn in (st.tustin, st.inverse_tustin):
                with self.assertRaises(ValueError):
                    fn([1, 1], p)
        for a in ([], [0], [0, 1]):
            with self.assertRaises(ValueError):
                st.jury(a)
        r = st.records()[0]
        for a in (["02", "-1"], ["1e999999999", "0"], [True, 1], [0, 0], ["1"]*10):
            with self.assertRaises(ValueError):
                st.verify({**r, "a": a})


if __name__ == "__main__":
    unittest.main()
