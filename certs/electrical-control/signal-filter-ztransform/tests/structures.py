"""Exact response identities, endpoint constraints and forged filter tests."""

import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import structures as st
from stability import jury


class Structures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.items = {r["id"]: r for r in st.records()}

    def test_fir_types(self):
        cases = (("I", "2", [], "1", "1/2"), ("II", "3/2", ["-1"], "1", "0"),
                 ("III", "2", ["1", "-1"], "0", "0"), ("IV", "3/2", ["1"], "0", "1"))
        for phase, delay, zeros, dc, nyquist in cases:
            r = self.items["fir-" + phase.lower()]
            self.assertEqual((r["phase"], r["delay"], r["forced_zeros"], r["dc"], r["nyquist"]),
                             (phase, delay, zeros, dc, nyquist))
            h = list(map(Q, r["taps"]))
            sign = 1 if phase in ("I", "II") else -1
            self.assertEqual(h, [sign * v for v in reversed(h)])

    def test_fir_degenerate_inputs(self):
        for taps in ([], [0, 0], [1, 1, -1], [1, 2, 3, 1]):
            with self.assertRaises(ValueError):
                st.fir(taps, [1, 2])
        self.assertEqual(st.fir([-1], [1, 2])["convolution"], ["-1", "-2"])

    def test_convolution_is_polynomial_product(self):
        def value(p, q):
            return sum(Q(v) * q**i for i, v in enumerate(p))

        for record in self.items.values():
            if record["kind"] == "fir":
                x, h, y = record["samples"], record["taps"], record["convolution"]
                self.assertEqual(len(y), len(x) + len(h) - 1)
                for i in range(len(y)):
                    q = Q(i - 3, 2)
                    self.assertEqual(value(y, q), value(x, q) * value(h, q))

    def test_parseval_convolutions(self):
        for bank, phase, energy in (("hadamard", "i", "37/16"), ("haar", "ii", "409/288"),
                                    ("chebyshev", "iii", "89/128")):
            record = self.items["parseval-" + bank]
            self.assertEqual(record["samples"], self.items["fir-" + phase]["convolution"])
            self.assertEqual(record["reconstruction"], record["samples"])
            self.assertEqual(record["time_energy"], energy)
            self.assertEqual(record["spectral_energy"], energy)

    def test_bank_unit_columns(self):
        for bank, n in (("hadamard", 8), ("haar", 8), ("chebyshev", 6)):
            for i in range(n):
                x = [0] * n
                x[i] = 1
                r = st.parseval(bank, x)
                self.assertEqual(r["coefficients"], [row[i] for row in r["matrix"]])
                self.assertEqual(r["spectral_energy"], "1")

    def test_invalid_banks(self):
        for name in ("haar", "hadamard", "chebyshev", "unknown"):
            with self.assertRaises(ValueError):
                st.parseval(name, [1, 0, 0])

    def test_alias_loss(self):
        r = st.alias([1 - (-1)**k for k in range(8)])
        self.assertEqual(r["time_energy"], "16")
        self.assertEqual(r["forged_energy"], "0")
        self.assertEqual(r["odd"], ["2"] * 4)
        for signal in ([0, 0], [0, 1, 0], [1, 0], [0, 2, 0, 3]):
            with self.assertRaises(ValueError):
                st.alias(signal)

    def test_lattice_jury_recovery(self):
        for n in (2, 3, 4):
            r = self.items[f"lattice-{n}"]
            table = jury(r["denominator"])
            self.assertEqual(table["status"], "stable")
            self.assertEqual(table["k"][::-1], r["reflection"])
            for k, c in zip(r["reflection"], r["cosine"]):
                self.assertEqual(Q(k)**2 + Q(c)**2, 1)

    def test_first_order_allpass(self):
        k = Q(3, 5)
        r = st.lattice([k], [k, 1])
        self.assertEqual(r["ladder"], ["0", "1"])
        h = [k] + [(1 - k*k) * (-k)**j for j in range(15)]
        self.assertEqual(list(map(Q, r["impulse"])), h)
        self.assertEqual(list(map(Q, r["step"])), [sum(h[:j+1]) for j in range(16)])

    def test_lattice_pure_delay(self):
        r = st.lattice([0] * 6, [0] * 6 + [1])
        self.assertEqual(r["impulse"], ["0"] * 6 + ["1"] + ["0"] * 12)
        self.assertEqual(r["step"], ["0"] * 6 + ["1"] * 13)

    def test_lattice_mixed_signal(self):
        x = [Q((i * i) % 11 - 5, i + 1) for i in range(31)]
        for n in (2, 3, 4):
            r = self.items[f"lattice-{n}"]
            a, b, k, c, ladder = (list(map(Q, r[name])) for name in
                                  ("denominator", "numerator", "reflection", "cosine", "ladder"))
            y = st.normalized_lattice(k, c, ladder, x)
            self.assertEqual(y, st.transposed_ii(a, b, x))
            self.assertEqual(y, st.direct_i(a, b, x))

    def test_normalization_domain(self):
        for k in (-1, 1, Q(-3, 2), Q(1, 2)):
            with self.assertRaises(ValueError):
                st.lattice([k], [1, 0])
        with self.assertRaises(ValueError):
            st.normalized_lattice([Q(3, 5)], [Q(3, 4)], [1, 0], [1])
        with self.assertRaises(ValueError):
            st.lattice([0, 0], [1])

    def test_canonical_records(self):
        for r in self.items.values():
            st.verify(r)
        r = self.items["fir-i"]
        for change in ({"id": "fir-ii"}, {"extra": []}, {"delay": 2}, {"samples": [False]},
                       {"taps": ["1/0"]}, {"samples": ["1e10000000"]},
                       {"taps": ["2/16", *r["taps"][1:]]}):
            with self.assertRaises(ValueError):
                st.verify({**r, **change})


if __name__ == "__main__":
    unittest.main()
