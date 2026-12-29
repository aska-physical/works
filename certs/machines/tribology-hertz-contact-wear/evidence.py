"""Build exact evidence, retaining powers of irrational quantities."""

from dataclasses import asdict
from fractions import Fraction as Q

import mechanics as law


def record(result):
    return {name: str(value) if isinstance(value, Q) else value
            for name, value in asdict(result).items()}


def rejected(operation, *inputs):
    try:
        operation(*inputs)
    except ValueError:
        return True
    return False


def powers(*terms):
    """Multiply monomials raised to signed powers by adding exponent vectors."""
    weights, vectors = zip(*terms)
    return [sum(n * e for n, e in zip(weights, column))
            for column in zip(*vectors, strict=True)]


def contact():
    materials = []
    for inputs in [(210000, Q(3, 10), 210000, Q(3, 10)),
                   (70000, Q(1, 3), 210000, Q(3, 10)),
                   (120000, Q(-1, 5), 100000, Q(1, 4))]:
        materials.append({"E1_nu1_E2_nu2": list(map(str, inputs)),
                          "modulus": str(law.reduced_modulus(*inputs))})

    radii = []
    for r2 in (None, 10, -103, Q(-103, 20), -5 - Q(1, 10**9)):
        radii.append({"first": "5", "second": None if r2 is None else str(r2),
                      "radius": str(law.effective_radius(5, r2))})

    # Exponents of (force, reduced radius, reduced modulus), at fixed length.
    f, r, e = [1, 0, 0], [0, 1, 0], [0, 0, 1]
    a3 = powers((1, f), (1, r), (-1, e))
    scales = {"a_cubed": a3, "approach_cubed": powers((2, a3), (-3, r)),
              "pi_peak_cubed": powers((3, f), (-2, a3)),
              "pi_half_width_squared": a3,
              "pi_peak_squared": powers((2, f), (-1, a3))}

    modulus = Q(materials[0]["modulus"])
    radius = Q(radii[0]["radius"])
    point, line = [], []
    for force in (Q(1, 2), 10, 80):
        point.append({"force": str(force), **record(law.sphere(force, radius, modulus))})
        line.append({"force": str(force), **record(law.cylinder(force, 12, radius, modulus))})

    def obstruction(r2):
        return {"r1": "5", "r2": str(r2), "curvature": str(Q(1, 5) + Q(1, r2)),
                "rejected": rejected(law.effective_radius, 5, r2)}

    return {
        "theorems": {
            "Composite compliance": materials,
            "Signed curvature and internal clearance": radii,
            "Circular pressure and approach": {"peak_over_mean": "3/2", "cases": point},
            "Line pressure and half-width": {"length": "12", "pi_peak_over_mean": "4",
                                             "cases": line},
            "Hertz scaling in force, radius and modulus": scales,
        },
        "counterexamples": {
            "An exact fit has no finite effective radius": obstruction(-5),
            "An undersized race gives negative curvature": obstruction(-4),
        },
    }


def service():
    k, area = Q(1, 10**5), 25
    wear = []
    for w, s, h in [(500, 1000, 2000), (1000, 1000, 2000), (500, 2000, 2000),
                    (500, 1000, 4000), (500, 0, 2000)]:
        wear.append({"force": w, "distance": s, "hardness": h, "pressure": str(Q(w, area)),
                     **record(law.archard(k, w, area, s, h))})

    # Exponents of (coefficient, force, area, distance, hardness).
    coeff, load, patch, travel, strength = [
        [int(i == j) for j in range(5)] for i in range(5)]
    volume = powers((1, coeff), (1, load), (1, travel), (-1, strength))
    scaling = {"volume": volume, "depth": powers((1, volume), (-1, patch))}

    operating = []
    for eta, n, p in [(Q(1, 20), 40, 10**6), (Q(1, 10), 20, 10**6),
                      (Q(1, 20), 80, 2 * 10**6), (Q(1, 20), 0, 10**6)]:
        operating.append({"viscosity": str(eta), "frequency": n, "pressure": p,
                          "Hersey": str(law.hersey(eta, n, p))})

    def surface(h, u, v):
        return {"minimum": str(h), "rq1": u, "rq2": v, **record(law.film(h, u, v))}

    films = [surface(edge + Q(offset, 10**9), 3, 4)
             for edge in (5, 15) for offset in (-1, 0, 1)]
    films.extend(surface(h, 1, 1) for h in (1, 2, 5))

    base, double = (law.rating_life(30, p) for p in (7, 14))
    return {
        "theorems": {
            "Volume balance and wear depth": {"K": str(k), "area": area, "cases": wear},
            "Archard scaling": scaling,
            "Dimensionless Hersey number": operating,
            "Film ratio partition": films,
            "Ball life under doubled load": {
                "life": str(base.ball), "at_double_load": str(double.ball),
                "reduction": str(base.ball / double.ball)},
            "Roller life under doubled load": {
                "life_cubed": str(base.roller_cubed),
                "at_double_load_cubed": str(double.roller_cubed),
                "reduction_cubed": str(base.roller_cubed / double.roller_cubed),
                "ten_cubed": 10**3},
        },
        "counterexamples": {
            "Zero hardness obstructs finite wear": {
                "K_W_s": str(k * 500 * 1000), "H_V": 0,
                "rejected": rejected(law.archard, k, 500, area, 1000, 0)},
            "Zero film precludes fluid separation": surface(0, 3, 4),
            "Two smooth surfaces leave the ratio undefined": {
                "roughness_squared": 0, "rejected": rejected(law.film, 1, 0, 0)},
        },
    }
