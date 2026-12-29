"""Compare every native lane and scalar output with the quadrature oracle."""

from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import beam
import buckling
import oracle


PROGRAM = ROOT / "build" / "beam"
SIZES = (*range(1, 18), 31, 32, 33, 63, 64, 65, 127, 128, 129, 257, 511,
         1024, 2049, 4096, 16383)


def trials():
    for row in oracle.records():
        yield row["x"], row["p"], row["q"]
    for n in SIZES:
        width = 2 * (n + 1)
        yield [-2**20, 0] * (n + 1), 2**63-1, 2**63-1
        yield [x for i in range(n+1) for x in (31-5*i, -5)], 9, 2
        extremes = [2**20 * (-1 if j % 7 < 3 else 1) for j in range(width)]
        # Stress cancellation between the two largest safe products.
        a, b = oracle.forms(extremes, 0, 1)[:2]
        yield extremes, (2**63-1) // b, (2**63-1) // a
        yield [((j+31)**3 + n*83*j) % 32767 - 16383 for j in range(width)], 11, 67


def encode(values):
    return (" ".join(map(str, values)) + "\n").encode("ascii")


def execute(*args, data=b"", check=True):
    return subprocess.run([PROGRAM, *args], input=data, capture_output=True,
                          check=check, timeout=30)


class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["make", "-s", str(PROGRAM.relative_to(ROOT))], cwd=ROOT, check=True)
        cls.paths = execute("list").stdout.decode("ascii").split()

    def test_dispatch(self):
        self.assertIn("scalar", self.paths)
        self.assertLessEqual(set(self.paths), {"scalar", "avx2", "avx512f"})
        self.assertEqual(len(set(self.paths)), len(self.paths))
        for name in {"avx2", "avx512f", "unknown"} - set(self.paths):
            self.assertNotEqual(execute("batch", name, check=False).returncode, 0)

    def test_exact_parity(self):
        batch, reference = bytearray(), bytearray()
        count = words = 0
        for x, p, q in trials():
            n = len(x) // 2 - 1
            num, den, margin, ax, bx = oracle.forms(x, p, q)
            batch.extend(encode([n, p, q, *x]))
            reference.extend(encode([num, den, margin, *ax, *bx]))
            count += 1
            words += 3 + 2*len(x)
        for path in self.paths + ["auto"]:
            result = execute("batch", path, data=batch).stdout
            if result != reference:
                for i, (got, expected) in enumerate(zip(result.splitlines(),
                                                        reference.splitlines())):
                    if got != expected:
                        self.fail(f"{path} first mismatch at trial {i+1}")
                self.fail(f"{path} invalid output length or terminator")
        print(f"{count} trials, {len(SIZES)} meshes, {words} integers per path, "
              f"0 differing bits ({', '.join(self.paths + ['auto'])})")

    def test_structural_cases(self):
        # Transfer the exact unit-span beam solutions to ticks. The slope
        # covector maps back with a factor ell by virtual work.
        batch = bytearray()
        reference = bytearray()

        def append(x, ratio):
            p, q = ratio.numerator, ratio.denominator
            batch.extend(encode([len(x)//2 - 1, p, q, *x]))
            a, b, margin, ax, bx = oracle.forms(x, p, q)
            reference.extend(encode([a, b, margin, *ax, *bx]))
            return a, margin, ax

        for row in beam.records():
            if row["kind"] != "beam" or row["ei"] != 1:
                continue
            ell = Q(1, 4)
            ticks = [z * (ell if i%2 else 1) for i, z in enumerate(row["u"])]
            scale = lcm(*(v.denominator for v in ticks))
            x = [int(v * scale) for v in ticks]
            a, _, ax = append(x, Q(0))
            self.assertEqual(a / (2 * ell**3 * scale**2), row["U_fem"])
            for i, force in enumerate(ax):
                physical = force / (ell**(2 if i%2 else 3) * scale)
                self.assertEqual(physical, row["f"][i] + row["reactions"][i])

        # Rounding an LDL witness need not preserve the sign. Certify both
        # margins again on the actual ticks, including the constrained DOFs.
        for row in buckling.records():
            if row["kind"] != "buckling":
                continue
            n = row["elements"]
            vector = [0] * (2*n + 2)
            for i, v in zip(row["free"], row["trial"], strict=True):
                vector[i] = v / (n if i%2 else 1)
            scale = 2**(17 if n == 8 else 16) / max(map(abs, vector))
            ticks = [round(v*scale) for v in vector]
            divisor = gcd(*ticks)
            x = [t // divisor for t in ticks]
            lo, hi = row["loads"]
            self.assertGreater(append(x, lo / (30*n*n))[1], 0)
            self.assertLess(append(x, hi / (30*n*n))[1], 0)
        for path in self.paths + ["auto"]:
            result = execute("batch", path, data=batch).stdout
            self.assertTrue(result == reference, f"physical case mismatch for {path}")
        print(f"{len(reference.splitlines())} structural trials, "
              f"{len(reference.split())} integers per path, 0 differing bits")

    def test_reject_bad_batches(self):
        invalid = (
            b"0 1 1", b"-1 1 1", b"16384 1 1", b"1 -1 1 0 0 0 0",
            b"1 1 0 0 0 0 0", b"1 0 1 0 0 0", b"1 0 1 0 0 0 -",
            b"1 0 1 0 0 0 2.0", b"1 0 1 0 0 0 0\x00", b"1e0 0 1 0 0 0 0",
            b"1 0 1 0 0 0 -1048577", b"1 0 1 0 1048577 0 0",
            b"1 9223372036854775808 1 0 0 0 0", b"1 0 9999999999999999999 0 0 0 0",
            b"1 9223372036854775807 1 0 0 1 2", b"1 0 9223372036854775807 0 0 1 2",
        )
        # Even a small net margin must be refused if either product overflows.
        p, q = (2**63 - 1) // 40, (2**63 - 1) // 4
        invalid += (encode([1, p+1, q, 0, 0, 1, 2]), encode([1, p, q+1, 0, 0, 1, 2]))
        for data in invalid:
            with self.subTest(data=data):
                proc = execute("batch", "auto", data=data, check=False)
                self.assertEqual(proc.returncode, 1)
                self.assertEqual(proc.stdout, b"")
                self.assertIn(b"invalid or out-of-range", proc.stderr)

    def test_physical_scaling(self):
        for row in oracle.records():
            if row["margin"] == 0:
                # w(x) = x² / (ell² S). Direct curvature and slope integrals.
                ell, ei, n = row["ell"], row["ei"], row["elements"]
                self.assertEqual(row["energy"], 2*ei*n / (ell**3 * row["scale"]**2))
                self.assertEqual(row["rayleigh"], 3*ei / (n*ell)**2)
        self.assertEqual(oracle.forms([0, 0, 1, 2], 1, 10)[:3], (4, 40, 0))
        for x, p, q in [([0, 0], 0, 1), ([0]*5, 0, 1), ([0.5]*4, 0, 1),
                        ([0]*4, Q(1, 2), 1), ([0]*4, 1, 0)]:
            with self.assertRaises(ValueError):
                oracle.forms(x, p, q)


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] in ("build/beam-san", "build/beam-scalar"):
        PROGRAM = ROOT / sys.argv.pop()
    unittest.main()
