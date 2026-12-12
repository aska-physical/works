"""Independent formulas and small transfer matrices."""
import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
import bloch


class BlochTests(unittest.TestCase):
    def test_polynomial(self):
        for args in ((1, 2, 3, 4), (F(3, 2), F(1, 7), F(3, 4), F(4, 5))):
            m, n, k, h = map(F, args)
            row = bloch.check("chain", (*args, 1, 1))
            self.assertEqual(row[12:16], [1, 2, -(m+n)*(k+h)/(k*h), m*n/(k*h)])
            self.assertEqual(row[0:3], [1, -m/k-(m+n)/h, m*n/(k*h)])

    def test_equal_springs(self):
        for m, n, k in ((3, 5, 1), (7, 1, 2), (1, 1, 3)):
            lo, hi = F(2*k, max(m,n)), F(2*k, min(m,n))
            row = bloch.check("gap", (m, n, k, k, lo, hi))
            self.assertEqual(row[-3], hi-lo)
            self.assertEqual(row[-2] < -2, m != n)
            for x in (lo, hi, 0, hi+lo):
                self.assertEqual(bloch.check("chain", (m, n, k, k, x, 2))[-10], 0)

    def test_staggered_springs(self):
        for k, h in ((1, 4), (4, 1)):
            gap = bloch.check("gap", (3, 3, k, h, F(2,3), F(8,3)))
            self.assertEqual(gap[-3:], [2, F(-17,4), F(10,3)])
        with self.assertRaises(ValueError):
            bloch.check("gap", (1, 2, 1, 1, 1, 1))

    def test_mixed_cell(self):
        gap = bloch.check("gap", (1, 4, 1, 6, F(3,4), 8))
        self.assertEqual(gap[-3], F(29,4))
        self.assertEqual(gap[-1], F(35,4))

    def test_layer_product(self):
        row = bloch.check("layers", (2, 0, 1, 0, 0, 1, 3))
        self.assertEqual(row[:12], [5,-5,1, -3,1,0, 2,-1,0, -1,0,0])
        self.assertEqual(row[12:19], [1, 4,-5,1, 0,-4,-1])
        self.assertEqual(row[-3:], [7, 7, F(4,9)])

    def test_passband_and_edges(self):
        for n in (1, 2, 3, 13, 64):
            for x in (0, 2, 4):
                row = bloch.check("layers", (1, 0, 0, 0, 0, x, n))
                norm = 2 if x == 2 else 2+4*n*n
                self.assertEqual(row[-3:], [norm, norm, F(4, norm+2)])
                self.assertEqual(row[-10], -1 if x == 2 else 0)

    def test_rational_stopband(self):
        old = 0
        for n in range(1, 21):
            row = bloch.check("chain", (1, 2, 1, 1, F(3,2), n))
            self.assertEqual(row[16:19], [F(-5,2), F(9,4), 1])
            self.assertEqual(row[19], F(-1,2)**n)
            self.assertEqual(row[21:23], [0, (-2)**n])
            self.assertGreater(row[-3], old)
            self.assertGreaterEqual(row[-3], row[-2])
            old = row[-3]

    def test_forty(self):
        row = bloch.check("layers", (1, 0, 0, 0, 0, 5, 40))
        a, b, c, d = row[-9:-5]
        # Powers of this matrix involve the even-indexed Fibonacci numbers.
        fib = [0, 1]
        for _ in range(81):
            fib.append(fib[-1]+fib[-2])
        self.assertEqual([a,b,c,d], [fib[82], fib[80], -fib[80], -fib[78]])
        self.assertEqual(a*d-b*c, 1)

    def test_internal_gap_forty(self):
        row = bloch.check("chain", (1, 3, 1, 1, 1, 40))
        self.assertEqual(row[16:19], [-3, 5, 1])
        self.assertEqual(row[19:23], [14472334024676221, 23416728348467685,
                                     23416728348467685, 37889062373143906])
        self.assertEqual(row[-3], row[19]**2 + 2*row[20]**2 + row[22]**2)
        self.assertEqual(row[-1], F(4, 2+row[-3]))

    def test_integer_inputs(self):
        identity = (1, 0, 0, 1)
        for matrix, delta in ((identity, 2), ((1, -1, 1, 0), 1)):
            output = bloch.supercell(matrix, delta, 1)
            self.assertTrue(all(type(x) in (int, F) for x in output))
        self.assertEqual(bloch.power(identity, 0), identity)
        for n in (-1, F(1, 2)):
            with self.assertRaises(ValueError):
                bloch.power(identity, n)

    def test_reject_invalid(self):
        for tag, args in (
            ("chain", (0, 2, 1, 1, 3, 4)), ("chain", (1, 2, 1, 0, 3, 4)),
            ("chain", (1, 2, 1, 1, -1, 4)), ("chain", (1, 2, 1, 1, 3, F(1,2))),
            ("gap", (1, 2, 1, 1, 2, 1)), ("gap", (1, 2, 1, 1, 0, 2)),
            ("layers", (1, 1, 1, 0, 0, 3, 4)), ("layers", (5, 0, 0, 0, 0, 3, 4)),
            ("chain", (1, 2, 1, 1, 1, 0)), ("chain", (1, 2, 1, 1, 1, 65))
        ):
            with self.subTest(tag=tag, args=args), self.assertRaises(ValueError):
                bloch.check(tag, args)


if __name__ == "__main__":
    unittest.main()
