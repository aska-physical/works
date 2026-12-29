"""Closed forms and adverse cases for the bending certificates."""
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import beam


def evaluate(poly, x):
    y = Q(0)
    for coefficient in reversed(poly):
        y = x*y + coefficient
    return y


class Bending(unittest.TestCase):
    def test_element(self):
        k, f = beam.element(2, 4, 3)
        self.assertEqual(k, [[6, 6, -6, 6], [6, 8, -6, 4],
                             [-6, -6, 6, -6], [6, 4, -6, 8]])
        self.assertEqual(f, [3, 1, 3, -1])

    def test_reference_deflections(self):
        # Independent unit-span reference values at the applied force.
        cases = [("cantilever", 2, Q(1, 3), Q(1, 8), Q(1, 40)),
                 ("simply-supported", 1, Q(1, 48), Q(5, 384), Q(1, 240)),
                 ("fixed-fixed", 1, Q(1, 192), Q(1, 384), Q(1, 1440)),
                 ("propped-cantilever", 1, Q(7, 768), Q(1, 192), Q(1, 640))]
        for support, index, point_w, uniform_w, uniform_energy in cases:
            with self.subTest(support=support):
                args = ([0, Q(1, 2), 1], 1, support, index)
                point = beam.solve_beam(*args, p=1)
                uniform = beam.solve_beam(*args, q=1)
                self.assertEqual(point["u"][2*index], point_w)
                self.assertEqual(uniform["u"][2*index], uniform_w)
                self.assertEqual(point["integral_w"], uniform_w)
                self.assertEqual(point["U_fem"], point_w/2)
                self.assertEqual(uniform["U_continuum"], uniform_energy)

    def test_cantilever_fields_off_grid(self):
        length, ei, p, q = Q(8, 3), Q(5, 9), Q(-7, 4), Q(11, 2)
        nodes = [0, Q(1, 4), 2, length]
        row = beam.solve_beam(nodes, ei, "cantilever", 3, p, q)
        for i, field in enumerate(row["fields"]):
            t = (nodes[i+1]-nodes[i]) / 3
            x = nodes[i]+t
            remaining = length-x
            w = p*x*x*(3*length-x)/(6*ei)
            w += q*x*x*(6*length**2-4*length*x+x*x)/(24*ei)
            self.assertEqual(evaluate(field["w"], t), w)
            self.assertEqual(evaluate(field["M"], t), p*remaining+q*remaining**2/2)
            self.assertEqual(evaluate(field["V"], t), p+q*remaining)

    def test_propped_reactions_and_shear_jump(self):
        half = Q(1, 2)
        row = beam.solve_beam([0, half, 1], 1, "propped-cantilever", 1, p=16, q=8)
        self.assertEqual(row["reactions"], [-16, -4, 0, 0, -8, 0])
        left, right = row["fields"]
        self.assertEqual(evaluate(left["V"], half)-right["V"][0], 16)
        self.assertEqual(evaluate(left["M"], half), right["M"][0])

    def test_fully_constrained_single_span(self):
        # A purely cubic displacement cannot represent this exact solution.
        row = beam.solve_beam([0, 1], 1, "fixed-fixed", 0, q=1)
        self.assertEqual(row["u"], [0]*4)
        self.assertEqual(row["U_fem"], 0)
        self.assertEqual(row["U_continuum"], Q(1, 1440))
        self.assertEqual(evaluate(row["fields"][0]["w"], Q(1, 2)), Q(1, 384))

    def test_castigliano_by_exact_polarization(self):
        args = ([1, Q(4, 3), 3], 5, "simply-supported", 1)
        p, q, h = Q(5, 3), Q(-7), Q(3, 7)
        row = beam.solve_beam(*args, p, q)

        def energy(a, b):
            return beam.solve_beam(*args, a, b)["U_continuum"]

        # The energy is quadratic, so these centered differences are exact.
        self.assertEqual((energy(p+h, q)-energy(p-h, q))/(2*h), row["u"][2])
        self.assertEqual((energy(p, q+h)-energy(p, q-h))/(2*h), row["dU_dq"])

    def test_load_at_support(self):
        row = beam.solve_beam([0, 2], 3, "simply-supported", 1, p=-5)
        self.assertEqual(row["reactions"], [0, 0, 5, 0])
        self.assertEqual(row["U_continuum"], 0)

    def test_singular_systems(self):
        k, _ = beam.element(1, 1)
        with self.assertRaises(ValueError):
            beam._inverse(k)
        with self.assertRaises(ValueError):
            beam._inverse([row[1:] for row in k[1:]])

    def test_obstructions(self):
        translation, rotation, asymmetric = beam._obstructions()
        self.assertEqual(translation["v"], [1, 0]*3)
        self.assertEqual(rotation["v"], [0, 1, Q(1, 3), 1, 1, 1])
        self.assertEqual((asymmetric["forward"], asymmetric["reverse"]), (Q(5, 18), Q(1, 3)))

    def test_invalid_inputs(self):
        for bad in (False, 1.0, "1"):
            with self.assertRaises(TypeError):
                beam.element(bad, 1)
        for nodes, ei, support, index in [([1], 1, "cantilever", 0),
                                          ([1, 1], 1, "cantilever", 0),
                                          ([1, 0], 1, "cantilever", 0),
                                          ([0, 1], 0, "cantilever", 0),
                                          ([0, 1], 1, "floating", 0),
                                          ([0, 1], 1, "cantilever", -1)]:
            with self.assertRaises(ValueError):
                beam.solve_beam(nodes, ei, support, index)


if __name__ == "__main__":
    unittest.main()
