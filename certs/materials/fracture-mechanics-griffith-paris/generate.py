"""Emit a deterministic set of fracture and fatigue certificates on stdout."""

import json
import runpy
from fractions import Fraction as Q
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parent
o = SimpleNamespace(**runpy.run_path(str(ROOT / "oracle.py")))
binary = runpy.run_path(str(ROOT / "binary32.py"))


def griffith(nu):
    values = dict(E=70000, nu=nu, gamma=Q(1, 10000), a=Q(1, 1000), sigma=50)
    return dict(inputs=values, plane_stress=o.elastic(**values),
                plane_strain=o.elastic(**values, plane_strain=True))


def size():
    values = dict(Y=Q(6, 5), sigma=100, toughness2=900, strength=450)
    a = Q(1, 100)
    return dict(inputs=values, a=a, initial=o.flaw(a=a, **values),
                doubled=o.flaw(a=2*a, **values))


def plasticity():
    values = dict(Y=1, sigma=225, a=Q(1, 100), strength=450, limit=Q(1, 10))
    result = o.zones(**values)
    return dict(inputs=values, **result)


def net_section():
    z = plasticity()
    x = z["inputs"]
    width = 10 * x["a"]
    # A central crack removes a fraction a / half-width from the section.
    return dict(half_width=width, net_stress=x["sigma"] * width / (width - x["a"]),
                stress_screen_passed=z["stress_within_limit"])


def integration(m):
    values = dict(m=m, C=Q(1, 10**(m+7)), Y=Q(6, 5), delta=80,
                  a0=Q(1, 10000 if m == 4 else 500), ac=Q(1, 100))
    # Primitive of dN/du after removing the constant 1/[C(Y delta sqrt(pi))^m].
    power = 2 - m
    primitive = dict(power=power, coefficient=str(Q(2, power) if power else Q(2)),
                     logarithmic=power == 0)
    return dict(inputs=values, primitive=primitive, **o.paris(**values))


def sensitivity():
    x = integration(4)["inputs"]
    base = o.paris(**x)["scaled_life"]["coefficient"]
    half = o.paris(**dict(x, a0=x["a0"]/2))["scaled_life"]["coefficient"]
    infinite = 1 / (x["C"] * (x["Y"] * x["delta"])**4 * x["a0"])
    return dict(infinite_endpoint_coefficient=infinite, finite_fraction=base/infinite,
                half_initial_ratio=half/base)


def boundary():
    values = dict(Y=1, minimum=20, maximum=100, threshold2_over_pi=16)
    lengths = [Q(1, 500), Q(1, 400), Q(1, 320)]
    return dict(inputs=values, cases=[dict(a=a, **o.fatigue(a=a, **values)) for a in lengths])


def closure():
    values = dict(Y=1, minimum=-50, maximum=100, threshold2_over_pi=16, a=Q(1, 100))
    cycle = o.fatigue(**values)
    naive = values["maximum"] - values["minimum"]
    return dict(inputs=values, **cycle, nominal_range=naive,
                naive_to_effective_rate_m4=(naive / cycle["effective_range"])**4)


def leak():
    values = dict(Y=Q(6, 5), sigma=100, toughness2=900)
    samples = [dict(t=t, **o.wall(t=t, **values)) for t in (Q(1, 100), Q(1, 50))]
    exact = [dict(t=t, **o.wall_scaled(values["Y"], values["sigma"], t, 144))
             for t in (Q(9, 1000), Q(1, 100), Q(11, 1000))]
    return dict(inputs=values, screens=samples, toughness2_over_pi=144, boundary=exact)


def certificates():
    theorems = dict(
        pi_bounds=dict(lower=o.PI_LO, upper=o.PI_HI,
                       native_lower=Q(333, 106), native_upper=Q(355, 113)),
        griffith_irwin=griffith(Q(3, 10)),
        size_effect=size(),
        small_scale_yielding=plasticity(),
        paris_2=integration(2), paris_3=integration(3), paris_4=integration(4),
        initial_flaw_sensitivity=sensitivity(),
        fatigue_threshold=boundary(),
        leak_before_break_screen=leak(),
    )
    counterexamples = dict(
        zero_poisson=griffith(Q(0)),
        failed_screen_below_net_yield=net_section(),
        finite_endpoint=dict(a0=1, ac=2, ratio=o._remaining(Q(1, 2), Q(2)) /
                             o._remaining(Q(1), Q(2))),
        negative_R=closure(),
        undetected_leak=dict(state=leak()["screens"][0]["state"],
                             leak_rate=Q(1, 2), detection_limit=1),
        binary32=binary["generate"](),
    )
    return dict(theorems=theorems, counterexamples=counterexamples)


def encode(value):
    if type(value) is Q:
        return str(value)
    raise TypeError("unexpected certificate value")


if __name__ == "__main__":
    print(json.dumps(certificates(), sort_keys=True, indent=2, default=encode, allow_nan=False))
