"""Inventory, framing and canonical representation tests."""

from fractions import Fraction
from io import BytesIO
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import certificates as cert


class Corpus(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = cert.recompute()
        cls.data = cert.DATA.read_bytes()

    def test_inventory(self):
        self.assertEqual(len(self.reference), 100)
        self.assertEqual(len(cert.INVENTORY), 10)
        cert.check_stream(BytesIO(self.data), self.reference)

    def test_framing(self):
        a, b, *rest = self.reference
        for corrupt in (b"", self.data[:-1], self.data[len(a):], self.data + a,
                        a + self.data, b + a + b"".join(rest), self.data + b"\n",
                        self.data.replace(b"\n", b"\r\n")):
            with self.assertRaises(cert.InvalidRecord):
                cert.check_stream(BytesIO(corrupt), self.reference)

    def test_bounded_input(self):
        stream = BytesIO(b"[" * 1000000)
        with self.assertRaises(cert.InvalidRecord):
            cert.check_stream(stream, self.reference)
        self.assertLessEqual(stream.tell(), len(self.reference[0]) + 1)

    def test_encoding(self):
        self.assertEqual(cert.encode({"z": [1, Fraction(4, 6)], "a": "x"}),
                         b'{"a":"x","z":[1,"2/3"]}\n')
        for invalid in (True, 1.0, [float("nan")], {0: "v"}, None):
            with self.assertRaises(TypeError):
                cert.encode({"x": invalid})


if __name__ == "__main__":
    unittest.main()
