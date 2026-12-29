"""Cross-check the published rational claims with the independent C verifier."""

import ctypes as ct
import subprocess
import sys
import unittest
from fractions import Fraction as Q
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import stability
from verify import CATALOG, verify_catalog

LIB = ROOT / "build" / "libdsp.so"
subprocess.run(["make", "-s", "build/libdsp.so"], cwd=ROOT, check=True)
native = ct.CDLL(str(LIB))
V, N = ct.POINTER(ct.c_char_p), ct.c_int
native.cert_schur.argtypes = [V, N]
native.cert_hurwitz.argtypes = [V, N]
native.cert_reflections.argtypes = [V, N, V, V]
native.cert_tustin.argtypes = [V, V, N, N, N]
native.cert_response.argtypes = [V, V, N, V, V, N]
native.cert_bank.argtypes = [V, ct.c_char_p, V, V, N]


def integers(values):
    encoded = [str(v).encode("ascii") for v in values]
    return (ct.c_char_p * len(encoded))(*encoded)


def clear(*groups):
    """Serialize exactly, with the same positive denominator for all groups."""
    groups = [list(map(Q, group)) for group in groups]
    scale = lcm(*(v.denominator for group in groups for v in group))
    return [integers(v * scale for v in group) for group in groups]


class Certificates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.items = verify_catalog(CATALOG.read_bytes())

    def check_table(self, a, table):
        n = len(a) - 1
        coeff, = clear(a)
        status = {"stable": 1, "singular": 0, "unstable": -1}[table["status"]]
        self.assertEqual(native.cert_schur(coeff, n), status)
        if status == 1:
            k = list(map(Q, reversed(table["k"])))
            self.assertEqual(len(k), n)
            num, den = (integers(getattr(x, attr) for x in k)
                        for attr in ("numerator", "denominator"))
            self.assertEqual(native.cert_reflections(coeff, n, num, den), 1)
            num[n-1] = str(k[-1].numerator + 1).encode()
            self.assertEqual(native.cert_reflections(coeff, n, num, den), 0)

    def test_schur_minors(self):
        count = 0
        for r in self.items:
            if r["kind"] == "escape":
                for field, table in r["jury"].items():
                    self.check_table(r[field], table)
                    count += 1
            elif "jury" in r:
                self.check_table(r.get("a", r.get("digital")), r["jury"])
                count += 1
            elif r["kind"] == "lattice":
                self.check_table(r["denominator"], {"status": "stable", "k": r["reflection"][::-1]})
                count += 1
        self.assertEqual(count, 38)

    def test_hurwitz_and_substitution(self):
        for r in self.items:
            if r["kind"] != "tustin":
                continue
            p = Q(r["period"])
            a, d = clear(r["analog"], r["digital"])
            n = len(r["analog"]) - 1
            self.assertEqual(native.cert_hurwitz(a, n), 1)
            self.assertEqual(native.cert_tustin(a, d, n, p.numerator, p.denominator), 1)
            d[n] = str(int(d[n]) + 1).encode()
            self.assertEqual(native.cert_tustin(a, d, n, p.numerator, p.denominator), 0)

    def check_response(self, a, b, x, y):
        a, b = clear(a, b)
        x, y = clear(x, y)
        self.assertEqual(native.cert_response(a, b, len(a)-1, x, y, len(y)), 1)
        y[-1] = str(int(y[-1]) + 1).encode()
        self.assertEqual(native.cert_response(a, b, len(a)-1, x, y, len(y)), 0)

    def test_rational_filter_responses(self):
        for r in self.items:
            if r["kind"] == "noncausal":
                self.check_response(r["a"], r["b"], [1] + [0]*7, r["causal"])
            elif r["kind"] == "fir":
                pad = [0] * (len(r["taps"]) - 1)
                self.check_response([1] + pad, r["taps"], r["samples"] + pad, r["convolution"])
            elif r["kind"] == "lattice":
                for mode, value in (("impulse", 0), ("step", 1)):
                    x = [1] + [value] * (len(r[mode]) - 1)
                    self.check_response(r["denominator"], r["numerator"], x, r[mode])

    def test_orthogonal_transforms_and_alias(self):
        for r in self.items:
            if r["kind"] == "parseval":
                m, scale = clear(sum(r["matrix"], []), [1])
                x, y = clear(r["samples"], r["coefficients"])
                self.assertEqual(native.cert_bank(m, scale[0], x, y, len(x)), 1)
                m[0] = str(int(m[0])+1).encode()
                self.assertEqual(native.cert_bank(m, scale[0], x, y, len(x)), 0)
            elif r["kind"] == "alias":
                x, y = clear(r["samples"], r["even"] * 2)
                n = len(x)
                m = integers(int(2*i % n == j) for i in range(n) for j in range(n))
                self.assertEqual(native.cert_bank(m, b"1", x, y, n), 0)

    def test_determinant_stress(self):
        for n in range(1, 9):
            for i in range(30):
                a = [1 + i] + [(19*i + j*j + 5*j) % 41 - 20 for j in range(n)]
                self.check_table(a, stability.jury(a))
                k = [Q((11*i + j*j + 7*j) % 35 - 17, 18) for j in range(n)]
                d = stability.step_up(k)
                self.check_table(d, stability.jury(d))
                h = stability.inverse_tustin(d, "3/7")
                self.assertEqual(native.cert_hurwitz(clear(h)[0], n), 1)
                self.assertTrue(stability.routh(h))
                self.assertEqual(stability.tustin(h, "3/7"), d)

    def test_integer_limits(self):
        for text in ("", "-", "0", "-0", "+1", "00", "1/2", " 1", "1x", "1"*73):
            self.assertEqual(native.cert_schur(integers([text, 1]), 1), -2)
        self.assertEqual(native.cert_schur(None, 2), -2)
        self.assertEqual(native.cert_hurwitz(integers([-1, -1]), 1), -2)
        self.assertEqual(native.cert_hurwitz(integers([1, 2, 1, 2]), 3), 0)
        self.assertEqual(native.cert_reflections(integers([1, 0]), 1, integers([0]), integers([0])), -2)
        for n in range(1, 9):
            unit = 10**72-1
            a = [unit] + [0]*(n-1)
            for diff in (0, 1, 2):
                self.assertEqual(native.cert_schur(integers(a + [unit-diff]), n), int(diff > 0))
            self.assertEqual(native.cert_schur(integers([unit-1] + a[1:] + [unit]), n), -1)


if __name__ == "__main__":
    unittest.main()
