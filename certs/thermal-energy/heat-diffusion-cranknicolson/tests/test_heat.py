"""Exact examples and rejection tests for the rational solver."""

import sys
import unittest
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import heat


class ExplicitTests(unittest.TestCase):
    def test_periodic_line(self):
        v = heat.step("ftcs", (1, 2, 3, 4), 4, 1, "periodic", F(1, 4))
        self.assertEqual(v, (2, 2, 3, 3))
        self.assertTrue(all(type(x) is F for x in v))

    def test_two_cell_edge_multiplicity(self):
        u = (0, 1)
        self.assertEqual(heat.step("ftcs", u, 2, 1, "periodic", F(1, 2)), (1, 0))
        self.assertEqual(heat.step("ftcs", u, 2, 1, "neumann", F(1, 2)), (F(1, 2),) * 2)

    def test_corner_weights(self):
        u = (8,) + (0,) * 8
        rx, ry = F(1, 8), F(1, 4)
        for boundary, expected in (
            ("periodic", (2, 1, 1, 2, 0, 0, 2, 0, 0)),
            ("neumann", (5, 1, 0, 2, 0, 0, 0, 0, 0)),
        ):
            v = heat.step("ftcs", u, 3, 3, boundary, rx, ry)
            self.assertEqual(v, expected)

    def test_single_column(self):
        v = heat.step("ftcs", (5, 0, 0), 1, 3, "neumann", F(1, 7), F(1, 5))
        self.assertEqual(v, (4, 1, 0))

    def test_zero_ratio_and_zero_steps(self):
        u = (F(1, 11), F(-3, 7))
        self.assertEqual(heat.trajectory("ftcs", u, 2, 1, "periodic", 0, steps=3), (u,) * 4)
        self.assertEqual(heat.trajectory("ftcs", u, 2, 1, "neumann", 0, steps=0), (u,))

    def test_checkerboard_at_cfl_equality(self):
        u = tuple((-1) ** (x + y) for y in range(4) for x in range(6))
        history = heat.trajectory("ftcs", u, 6, 4, "periodic", F(1, 6), F(1, 3), steps=4)
        self.assertEqual(history, (u, tuple(-a for a in u), u, tuple(-a for a in u), u))

    def test_trajectory_invariants(self):
        for w, h in ((7, 1), (7, 4)):
            for boundary in ("neumann", "periodic"):
                u = tuple(F(i % 5 - 2, i + 1) for i in range(w * h))
                ry = 0 if h == 1 else F(2, 7)
                history = heat.trajectory("ftcs", u, w, h, boundary, F(1, 5), ry, steps=12)
                self.assertEqual(len(history), 13)
                for before, after in zip(history, history[1:]):
                    self.assertEqual(sum(after), sum(u))
                    self.assertLessEqual(heat.energy(after), heat.energy(before))
                    self.assertGreaterEqual(min(after), min(u))
                    self.assertLessEqual(max(after), max(u))

    def test_reject_invalid_weights(self):
        tiny = F(1, 10**60)
        pairs = ((-tiny, 0), (0, -tiny), (F(1, 2) + tiny, 0),
                 (F(1, 4), F(1, 4) + tiny), (F(1, 2) + tiny, -tiny))
        for rx, ry in pairs:
            with self.subTest(rx=rx, ry=ry), self.assertRaises(ValueError):
                heat.step("ftcs", (1,) * 6, 3, 2, "neumann", rx, ry)

    def test_reject_nonzero_vertical_ratio_on_line(self):
        with self.assertRaises(ValueError):
            heat.step("ftcs", (1, 2), 2, 1, "periodic", 0, F(1, 8))


class ImplicitTests(unittest.TestCase):
    def test_nonsymmetric_thomas(self):
        x = heat.thomas((-2, -1), (2, 3, 4), (-1, -1), (F(4, 3), -4, F(25, 3)))
        self.assertEqual(x, (F(1, 2), F(-1, 3), 2))

    def test_thomas_failures(self):
        for args in (
            ((), (), (), ()),
            ((), (1,), (), (1, 2)),
            ((1,), (1, 2), (), (1, 2)),
            ((), (1, 2), (1,), (1, 2)),
            ((1,), (0, 1), (1,), (1, 1)),
            ((1,), (1, 1), (1,), (1, 1)),
        ):
            with self.subTest(args=args), self.assertRaises(ValueError):
                heat.thomas(*args)

    def test_m_matrix(self):
        lower, diagonal, upper = heat.neumann_matrix(5, 100)
        self.assertEqual(lower, upper)
        self.assertEqual(lower, (-100,) * 4)
        self.assertEqual(diagonal, (101, 201, 201, 201, 101))
        self.assertEqual(heat.neumann_matrix(1, 100), ((), (1,), ()))
        for n, t in ((0, 1), (False, 1), (2, 0), (3, -1)):
            with self.assertRaises(ValueError):
                heat.neumann_matrix(n, t)

    def test_be_inverse_columns(self):
        for r in (F(1, 13), 100, 10**70):
            matrix = heat.neumann_matrix(6, r)
            columns = []
            for i in range(6):
                unit = (0,) * i + (1,) + (0,) * (5 - i)
                column = heat.thomas(*matrix, unit)
                self.assertEqual(column, heat.step("be", unit, 6, 1, "neumann", r))
                self.assertTrue(all(0 < x < 1 for x in column))
                self.assertEqual(sum(column), 1)
                columns.append(column)
            self.assertEqual(tuple(map(sum, zip(*columns))), (1,) * 6)

    def test_single_cell(self):
        for method in ("be", "cn"):
            u = (F(-4, 7),)
            self.assertEqual(heat.step(method, u, 1, 1, "neumann", 10**40), u)

    def test_two_cells_large_ratio(self):
        be = heat.step("be", (1, 0), 2, 1, "neumann", 100)
        cn = heat.step("cn", (1, 0), 2, 1, "neumann", 100)
        self.assertEqual(be, (F(101, 201), F(100, 201)))
        self.assertEqual(cn, (F(1, 101), F(100, 101)))

    def test_implicit_balances(self):
        for method in ("be", "cn"):
            for r in (F(2, 9), 1, 2, 100):
                u = (0, F(13, 5), F(2, 3), 0, 8)
                history = heat.trajectory(method, u, 5, 1, "neumann", r, steps=8)
                for a, b in zip(history, history[1:]):
                    self.assertEqual(sum(b), sum(u))
                    if method == "be" or r <= 1:
                        self.assertGreaterEqual(min(b), min(a))
                        self.assertLessEqual(max(b), max(a))
                    probe = b if method == "be" else tuple(x + y for x, y in zip(a, b))
                    form = sum((x - y) ** 2 for x, y in zip(probe, probe[1:]))
                    if method == "be":
                        loss = 2 * r * form + sum((x - y) ** 2 for x, y in zip(a, b))
                    else:
                        loss = r * form / 2
                    self.assertEqual(heat.energy(a) - heat.energy(b), loss)
                    self.assertGreaterEqual(loss, 0)

    def test_positive_rate_required_for_claims(self):
        for method in ("be", "cn"):
            with self.assertRaises(ValueError):
                heat.certify_step(method, (2, 1), (2, 1), 2, 1, "neumann", 0)

    def test_implicit_scope(self):
        for method in ("be", "cn"):
            for h, boundary, r in (
                (2, "neumann", 1), (1, "periodic", 1), (1, "neumann", 0), (1, "neumann", -1)
            ):
                with self.assertRaises(ValueError):
                    heat.step(method, (1,) * (2 * h), 2, h, boundary, r)


class ModalTests(unittest.TestCase):
    def test_exact_modes(self):
        for method, expected in (
            ("ftcs", (1, 0, -1)),
            ("be", (1, F(1, 2), F(1, 3))),
            ("cn", (1, F(1, 3), 0)),
        ):
            gains = tuple(heat.certify_mode(method, F(1, 2), s) for s in (0, F(1, 2), 1))
            self.assertEqual(gains, expected)

    def test_neumann_eigenmode(self):
        u = (1, -1, -1, 1)
        for method in ("ftcs", "be", "cn"):
            for r in (F(1, 3), F(1, 2), 100):
                if method == "ftcs" and r == 100:
                    continue
                v = heat.step(method, u, 4, 1, "neumann", r)
                g = heat.certify_mode(method, r, F(1, 2))
                self.assertEqual(v, tuple(g * a for a in u))

    def test_cn_contraction(self):
        for r in (F(1, 2**128), 2, 100, 10**80):
            for s in (0, F(1, 3), F(9, 11), 1):
                g = heat.amplification("cn", r, s)
                self.assertEqual((1 + 2 * r * s) * g, 1 - 2 * r * s)
                self.assertLessEqual(abs(g), 1)

    def test_invalid_mode(self):
        for method, r, s in (("bad", 1, 1), ("cn", 1, -1), ("be", 1, 2), ("ftcs", -1, 0)):
            with self.assertRaises(ValueError):
                heat.amplification(method, r, s)
        with self.assertRaises(ValueError):
            heat.certify_mode("cn", 1, F(1, 3))


class ObstructionTests(unittest.TestCase):
    def test_supercritical_ftcs(self):
        states = heat.cfl_witness()
        self.assertEqual(len(states), 13)
        self.assertEqual(states[1], (F(-1, 5), F(6, 5)) * 2)
        self.assertEqual(states[-1][0] - states[-1][1], F(7, 5) ** 12)
        self.assertGreater(heat.energy(states[-1]), 3000)
        with self.assertRaises(ValueError):
            heat.certify_step("ftcs", states[0], states[1], 4, 1, "periodic", F(3, 5))

    def test_cn_negative_temperature(self):
        u, v = heat.cn_witness()
        self.assertEqual(u, (0, 0, 1, 0, 0))
        self.assertEqual(v, tuple(F(x, 11) for x in (2, 4, -1, 4, 2)))
        self.assertEqual(heat.energy(v), F(41, 121))
        self.assertEqual(sum(v), 1)

    def test_lost_mass(self):
        u, v = heat.leak_witness()
        self.assertEqual(heat.step("ftcs", u, 3, 1, "neumann", F(1, 4)), (3, 1, 0))
        self.assertEqual(v, (2, 1, 0))
        self.assertEqual(sum(u) - sum(v), 1)
        with self.assertRaises(ValueError):
            heat.certify_step("ftcs", u, v, 3, 1, "neumann", F(1, 4))


class InputTests(unittest.TestCase):
    def test_preserved_invariants_do_not_imply_solution(self):
        for method in ("ftcs", "be", "cn"):
            u = (1, 0, 0)
            v = heat.step(method, u, 3, 1, "neumann", F(1, 4))
            with self.assertRaisesRegex(ValueError, "residual"):
                heat.certify_step(method, u, v[::-1], 3, 1, "neumann", F(1, 4))

    def test_reject_inexact_inputs(self):
        for bad in (True, 0.25, "1/4", 1j):
            with self.assertRaises(TypeError):
                heat.step("ftcs", (bad,), 1, 1, "periodic", 0)
            with self.assertRaises(TypeError):
                heat.step("ftcs", (1,), 1, 1, "periodic", bad)
        with self.assertRaises(TypeError):
            heat.energy(b"123")

    def test_invalid_metadata(self):
        for w, h, name, boundary in (
            (True, 1, "be", "neumann"), (1, 0, "cn", "neumann"),
            (2, 1, "ftcs", "neumann"), (1, 1, "bad", "neumann"),
            (1, 1, "ftcs", "unknown"),
        ):
            with self.assertRaises(ValueError):
                heat.step(name, (1,), w, h, boundary, F(1, 4))
        for steps in (-1, True, F(1, 2)):
            with self.assertRaises(ValueError):
                heat.trajectory("be", (1,), 1, 1, "neumann", 100, steps=steps)


if __name__ == "__main__":
    unittest.main()
