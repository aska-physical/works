"""Generate certificates for exact laminae, schedules and free thermal states."""

from dataclasses import replace
from fractions import Fraction as F

from clt import Material, Ply, assemble, interfaces, inverse, leading_minors, matvec, recover


CARBON = Material(160000, 8000, F(7, 25), 4500, F(-1, 2000000), F(3, 100000))
GLASS = Material(42000, 13000, F(13, 50), 4200, F(6, 1000000), F(23, 1000000))
THICKNESS = F(1, 8)
COOLING = -120


def uniform(angles, material=CARBON):
    return [Ply(material, angle, THICKNESS) for angle in angles]


def mirror(half):
    return half + half[::-1]


def schedules():
    off_axis = [
        Ply(CARBON, (2, 1), F(1, 10)),
        Ply(GLASS, (3, -1), F(3, 20)),
        Ply(CARBON, -45, F(1, 5)),
    ]
    equal = replace(CARBON, alpha2=CARBON.alpha1)
    changed = replace(CARBON, alpha2=2*CARBON.alpha2)
    return {
        "ply_rotation_and_integration": off_axis,
        "mirror_symmetry": mirror(off_axis),
        "cross_ply_saddle": uniform([0, 90]),
        "quasi_isotropic_membrane": mirror(uniform([0, 45, -45, 90])),
        "matched_expansion": uniform([0, 90], equal),
        "thermal_mismatch": uniform([0]) + uniform([0], changed),
    }


def specification(ply):
    m = ply.material
    return {
        "constants": [m.e1, m.e2, m.nu12, m.g12, m.alpha1, m.alpha2],
        "angle": list(ply.angle) if isinstance(ply.angle, tuple) else ply.angle,
        "thickness": ply.thickness,
    }


def free_state(plies):
    k, thermal = assemble(plies, COOLING)
    state = matvec(inverse(k), thermal)
    z = interfaces(plies)
    return {
        "schedule": [specification(p) for p in plies],
        "z": z,
        "delta_t": COOLING,
        "abd": k,
        "thermal": thermal,
        "state": state,
        "face_stresses": [[recover(ply, h, state, COOLING) for h in z[i:i+2]]
                          for i, ply in enumerate(plies)],
    }


def certificates():
    stacks = schedules()
    out = {name: free_state(plies) for name, plies in stacks.items()}
    off_axis = stacks["ply_rotation_and_integration"]
    out["ply_rotation_and_integration"]["qbar"] = [p.qbar for p in off_axis]
    out["laminate_stability"] = {
        name: leading_minors(record["abd"]) for name, record in out.items()
    }
    first = assemble(mirror(uniform([0, 90])), 0)[0]
    second = assemble(mirror(uniform([90, 0])), 0)[0]
    out["stacking_order"] = {
        "outer_0": first, "outer_90": second,
        "ratios": [k[3][3] / k[4][4] for k in (first, second)],
    }

    # The in-plane normal compliance still exists at the singular wall,
    # although no finite reduced stiffness can then be assigned.
    invalid = []
    for nu in [F(1, 2), F(3, 5)]:
        e1, e2 = F(10000), F(40000)
        product = nu**2 * e2 / e1
        invalid.append({
            "constants": [e1, e2, nu, F(4000), F(0), F(0)],
            "poisson_product": product,
            "compliance_minor": (1 - product) / (e1*e2),
        })
    out["unstable_orthotropy"] = {"examples": invalid}
    return out
