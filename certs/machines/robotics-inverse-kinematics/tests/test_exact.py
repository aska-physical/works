"""Independent fixtures, differential identities and boundary cases."""

import sys
import unittest
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src import certificates as c, drift, kinematics as k
from src.exact import (
    IrrationalRoot, add, det, dot, eye, inverse, mm, mv, rank, root, scale, subtract,
    transpose,
)

A, B, O, T = c.A, c.B, k.ZERO, k.RIGHT


class LinearAlgebra(unittest.TestCase):
    def test_exact_square(self):
        x = Q(2**155 + 3, 2**107 - 1)
        self.assertEqual(root(x*x), x)
        self.assertRaises(IrrationalRoot, root, Q(5, 4))
        self.assertRaises(ValueError, root, -1)

    def test_row_exchange(self):
        a = ((0, 1), (3, 4))
        self.assertEqual(det(a), -3)
        self.assertEqual(mm(inverse(a), a), eye(2))

    def test_rank_and_singularity(self):
        self.assertEqual(rank(((0, 1, 2), (0, 3, 6))), 1)
        self.assertRaises(ValueError, inverse, ((1, 2), (2, 4)))
        self.assertRaises(ValueError, k.projector, ((1, 2, 3), (3, 6, 9)))
        self.assertRaises(ValueError, dot, (1, 2), (1,))

    def test_redundant_projection(self):
        j = ((1, 0, 1), (0, 1, 1))
        null = (1, 1, -1)
        # Independent outer product for this one-dimensional kernel.
        expected = tuple(scale(Q(s, 3), null) for s in null)
        self.assertEqual(k.projector(j), expected)
        self.assertEqual(mv(expected, null), null)


class Kinematics(unittest.TestCase):
    def test_homes(self):
        for n, p in ((2, (5, 0, 0)), (3, (5, 0, 1)),
                     (6, (5, 0, Q(3, 2))), (7, (6, 0, Q(3, 2)))):
            self.assertEqual(k.forward((O,)*n)[0], (eye(3), p))
            self.assertEqual(k.poe((O,)*n), (eye(3), p))

    def test_validity(self):
        self.assertRaises(ValueError, k.cayley, 0.5)
        for q in ((O,), (O, (1, 1)), (O, (1.0, 0)), (O, (True, 0))):
            self.assertRaises(ValueError, k.forward, q)
        for r in (eye(2), ((-1, 0, 0), k.Y, k.Z), (k.X, k.X, k.Z)):
            self.assertRaises(ValueError, k.solve, 2, (3, 2, 0), r)
        self.assertRaises(ValueError, k.solve, 2, (3.0, 2, 0))
        self.assertRaises(ValueError, k.solve, 6, (3, 2, 0))
        self.assertRaises(ValueError, k.solve, 7, (3, 2, 0), eye(3))

    def test_space_screws(self):
        # Includes negative cosines, half turns, poles and large denominators.
        angles = (O, A, (-1, 0), k.neg(B), k.cayley(Q(47, 17)))
        for n in (2, 3, 6, 7):
            for a, b in product(angles, repeat=2):
                q = (a, b, A, b, a, T, B)[:n]
                self.assertEqual(k.forward(q)[0], k.poe(q))

    def test_sinusoidal_derivatives(self):
        # Each entry is K + C cos(q_i) + S sin(q_i), hence the quarter-turn
        # central difference divided by two equals its derivative exactly.
        for n in (2, 3, 6, 7):
            q = (A, B, T, k.neg(B), A, T, B)[:n]
            for i, differential in enumerate(k.derivatives(q)):
                def shifted(angle):
                    changed = q[:i] + (k.turn(q[i], angle),) + q[i+1:]
                    return c.block(k.poe(changed))

                delta = subtract(shifted(T), shifted(k.neg(T)))
                self.assertEqual(tuple(scale(Q(1, 2), row) for row in delta), c.block(differential))

    def test_planar_position_and_orientation(self):
        q = (O, T)
        r, p = k.forward(q)[0]
        self.assertEqual(p, (3, 2, 0))
        self.assertEqual(len(k.solve(2, p)), 2)
        self.assertEqual(k.solve(2, list(p), list(map(list, r))), (q,))
        self.assertFalse(k.solve(2, p, eye(3)))
        self.assertFalse(k.solve(2, (3, 2, 1)))

    def test_close_boundaries(self):
        delta = Q(1, 2**120)
        for x in (1 - delta, 5 + delta):
            self.assertFalse(k.solve(2, (x, 0, 0)))
            self.assertFalse(k.solve(3, (x, 0, 1)))
        for x in (1, 5):
            self.assertEqual(len(k.solve(2, (x, 0, 0))), 1)
        self.assertRaises(IrrationalRoot, k.solve, 2, (5 - delta, 0, 0))

    def test_spatial_position(self):
        q = (B, T, A)
        r, p = k.forward(q)[0]
        self.assertEqual(len(k.solve(3, p)), 4)
        self.assertEqual(k.solve(3, p, r), (q,))
        self.assertRaisesRegex(ValueError, "shoulder axis", k.solve, 3, (0, 0, 4))
        self.assertRaises(IrrationalRoot, k.solve, 3, (1, 1, 2))

    def test_rational_subset(self):
        q = (O, O, A, A, B, A)
        r, p = k.forward(q)[0]
        self.assertRaises(IrrationalRoot, k.solve, 6, p, r)
        subset = k.solve(6, p, r, rational_wrists_only=True)
        self.assertEqual(len(subset), 4)
        self.assertIn(q, subset)
        for branch in subset:
            self.assertEqual(k.poe(branch), (r, p))

    def test_zyz(self):
        r = mm(mm(k.rz(A), k.ry(B)), k.rz(T))
        for flip in (1, -1):
            a, b, d = k.zyz(r, flip)
            self.assertEqual(mm(mm(k.rz(a), k.ry(b)), k.rz(d)), r)
            self.assertEqual(det(k.euler_map(a, b)), -b[1])
        for b in (O, (-1, 0)):
            self.assertRaisesRegex(ValueError, "Euler pole", k.zyz, k.ry(b), 1)
            self.assertEqual(rank(k.euler_map(A, b)), 2)

    def test_quaternion(self):
        q = c.qmul(c.quaternion(k.Y, A), c.quaternion(k.Z, B))
        r = mm(k.ry(k.turn(A, A)), k.rz(k.turn(B, B)))
        self.assertEqual(c.quaternion_matrix(q), r)
        self.assertEqual(c.quaternion_matrix(scale(-1, q)), r)
        self.assertRaises(ValueError, c.quaternion_matrix, (0, 0, 0, 0))


class Witnesses(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = list(c.records())

    def test_coverage(self):
        self.assertEqual(len(self.rows), 71)
        self.assertEqual(len({rec["id"] for rec in self.rows}), 71)
        for n, count in ((2, 8), (3, 16), (6, 32), (7, 4)):
            regular = [r for r in self.rows if r["kind"] == "regular" and r["n"] == n]
            self.assertEqual(len(regular), count)
            self.assertTrue(all(Q(r["w2"]) > 0 for r in regular))

    def test_branch_labels(self):
        for case in range(1, 5):
            group = [r for r in self.rows if r["id"].startswith(f"6r-{case}-")]
            labels = {tuple(r["branch"][key] for key in ("shoulder", "elbow", "wrist"))
                      for r in group}
            self.assertEqual(labels, set(product("+-", repeat=3)))
            self.assertTrue(all(r["pose"] == group[0]["target"] for r in group))
            self.assertEqual(len({str(r["q"]) for r in group}), 8)

    def test_lost_directions(self):
        for row in self.rows:
            if row["kind"] == "elbow":
                radial = tuple(map(Q, row["left_null"]))
                j = tuple(tuple(map(Q, r)) for r in row["J"])
                self.assertEqual(dot(radial, radial), 1)
                self.assertFalse(any(mv(transpose(j), radial)))
            if row["kind"] == "gimbal":
                h = tuple(tuple(map(Q, r)) for r in row["tangent"])
                locked = tuple(tuple(map(Q, r)) for r in row["locked_map"])
                self.assertEqual((rank(h), rank(locked), rank(mm(h, locked))), (3, 2, 2))

    def test_outside(self):
        outside = [r for r in self.rows if r["kind"] == "unreachable"]
        self.assertEqual(len(outside), 6)
        for row in outside:
            p = tuple(map(Q, row["position"]))
            if row["n"] == 6:
                r = tuple(tuple(map(Q, v)) for v in row["orientation"])
                p = add(p, scale(-k.TOOL, mv(r, k.Z)))
            if row["n"] != 2:
                p = add(p, (0, 0, -1))
            self.assertEqual(dot(p, p), Q(row["distance2"]))
            self.assertFalse(1 <= dot(p, p) <= 25)

    def test_inverse_command(self):
        for row, precision in zip(drift.records(), (24, 53), strict=True):
            command = Q(float.fromhex(row["rounded_torque_hex"][1]))
            self.assertEqual(command, -(2**precision))
            self.assertEqual(command / Q(row["inverse_torque"][1]), Q(25, 16))
            self.assertGreater(Q(row["rounded_to_damped_peak_ratio"]), 10**10)
            self.assertLess(max(map(abs, map(Q, row["static_torque"]))), Q(1, 1000))


if __name__ == "__main__":
    unittest.main()
