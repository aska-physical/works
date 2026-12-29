"""Canonical framing, type restrictions, and the independent C digest."""
import ast
from fractions import Fraction as F
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import verify


def single(tag, args):
    key, output = verify.render(tag, args)
    return f"certs 1 1\n{key} {output}\n".encode("ascii")


class StreamTests(unittest.TestCase):
    def test_digest_binds_bytes(self):
        data = b"certs 1 1\nstable 3 1/2 0 3/2 0\n"
        self.assertEqual(single("stable", (3, F(1, 2))), data)
        self.assertEqual(verify.verify(BytesIO(data)), sha256(data).hexdigest())

    def test_type_and_range(self):
        for arg in (True, "1", 2**127, -(2**127), F(1, 2**127)):
            with self.assertRaises(ValueError):
                single("stable", (2, arg))
        for arg in (2**127 - 1, 1 - 2**127, F(1, 2**127 - 1)):
            self.assertEqual(verify.parse(str(arg)), arg)

    def test_signed_boundary(self):
        # Both compliance components fit while twice nu would exceed IMAX.
        data = single("stable", (3, 2**126))
        expected = verify.verify(BytesIO(data))
        with TemporaryDirectory(dir=ROOT/"build") as temp:
            path = Path(temp)/"probe"
            path.write_bytes(data)
            result = subprocess.run([ROOT/"build/verify", path], capture_output=True, check=True)
            self.assertEqual(result.stdout, (expected+"\n").encode("ascii"))
            self.assertEqual(result.stderr, b"")

    def test_noncanonical(self):
        for token in ("-0", "+1", "00", "-01", "3/1", "0/2", "4/8", "2/-3", "-1/02"):
            with self.assertRaises(ValueError):
                verify.parse(token)

    def test_sort_order(self):
        rows = [single("stable", (2, n)).splitlines()[1] for n in (10, 2)]
        for order in (rows[::-1], rows[:1]*2):
            with self.assertRaises(ValueError):
                verify.verify(BytesIO(b"certs 1 2\n"+b"\n".join(order)+b"\n"))
        valid = b"certs 1 2\n"+b"\n".join(rows)+b"\n"
        self.assertEqual(verify.verify(BytesIO(valid)), sha256(valid).hexdigest())

    def test_exact_source(self):
        for path in (ROOT/"python").glob("*.py"):
            for node in ast.walk(ast.parse(path.read_text())):
                self.assertNotIsInstance(node, ast.Assert, path)
                if isinstance(node, ast.Constant):
                    self.assertNotIn(type(node.value).__name__, ("float", "complex"), path)
                if isinstance(node, ast.Name):
                    self.assertNotIn(node.id, ("float", "complex"), path)

    def test_sha_padding(self):
        # Every residue mod 64, including both SHA length-field boundaries.
        lines = [single("stable", (2, i)).splitlines()[1] for i in range(2, 200)]
        cases = {}
        for n in range(1, len(lines)+1):
            data = f"certs 1 {n}\n".encode() + b"\n".join(sorted(lines[:n])) + b"\n"
            cases.setdefault(len(data) % 64, data)
        self.assertEqual(len(cases), 64)
        with TemporaryDirectory(dir=ROOT/"build") as temp:
            path = Path(temp)/"probe"
            for data in cases.values():
                path.write_bytes(data)
                result = subprocess.run([ROOT/"build/verify", path], capture_output=True, check=True)
                self.assertEqual(result.stdout, (sha256(data).hexdigest()+"\n").encode())
                self.assertEqual(result.stderr, b"")


if __name__ == "__main__":
    unittest.main()
