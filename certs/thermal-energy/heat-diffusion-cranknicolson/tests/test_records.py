"""Reproducibility and common-domain edge cases for certificate streams."""

from collections import Counter
import io
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import records


class Records(unittest.TestCase):
    def test_reproduce(self):
        serialized = (ROOT / "data/steps.txt").read_bytes()
        lines = serialized.splitlines(keepends=True)
        self.assertEqual(lines, list(records.generate()))
        self.assertEqual(len(set(lines)), len(lines))
        self.assertEqual(Counter(raw.split()[0] for raw in lines),
                         {b"ftcs": 299, b"be": 56, b"cn": 56})

    def check_stream(self, data, count):
        if count:
            self.assertEqual(records.verify_stream(io.BytesIO(data)), count)
        else:
            with self.assertRaises(ValueError):
                records.verify_stream(io.BytesIO(data))
        proc = subprocess.run([ROOT / "build/verify", "-"], input=data, capture_output=True)
        self.assertEqual(proc.returncode, 0 if count else 1, proc.stderr)
        if count:
            self.assertEqual(proc.stdout, f"verified {count} records\n".encode("ascii"))

    def test_inclusive_limits(self):
        self.check_stream(
            b"be neumann 1 1 1000000000 0 1/9223372036854775807 1/9223372036854775807\n"
            b"ftcs periodic 2 1 1/1000000000 0 0 1000000000 2 999999998\n"
            b"cn neumann 3 1 999999999/1000000000 0"
            b" -1000000000 -1000000000 -1000000000 -1000000000 -1000000000 -1000000000\n",
            3,
        )

    def test_middle_record(self):
        good = b"ftcs periodic 2 1 1/2 0 1 2 2 1\n"
        bad = b"ftcs periodic 2 1 1/2 0 1 2 1 2\n"
        self.check_stream(good + bad + good, 0)
        self.check_stream(good + good[:-1], 0)
        self.check_stream(good + b"\x00" + good, 0)

    def test_cn_obstruction_is_valid(self):
        self.check_stream(b"cn neumann 5 1 2 0 0 0 1 0 0 2/11 4/11 -1/11 4/11 2/11\n", 1)


if __name__ == "__main__":
    unittest.main()
