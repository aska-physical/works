"""Regression checks independent of the stored certificates."""

import sys
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import binary32
import mechanics as m


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rejects(kind, function, *args):
    try:
        function(*args)
    except kind:
        return
    raise ValueError(f"{function.__name__} accepted {args!r}")


def domains():
    for function, valid, positive in (
        (m.rational, (1,), ()),
        (m.reduced_modulus, (2, 0, 3, 0), (0, 2)),
        (m.effective_radius, (2, 3), (0,)),
        (m.sphere, (2, 3, 4), (0, 1, 2)),
        (m.cylinder, (2, 3, 4, 5), (0, 1, 2, 3)),
        (m.archard, (1, 2, 3, 4, 5), (2, 4)),
        (m.hersey, (1, 2, 3), (0, 2)),
        (m.film, (1, 2, 3), ()),
        (m.rating_life, (2, 3), (0, 1)),
    ):
        for i in range(len(valid)):
            left, right = valid[:i], valid[i+1:]
            for bad in (True, "1", None):
                if function is m.effective_radius and i == 1 and bad is None:
                    continue
                rejects(TypeError, function, *left, bad, *right)
            if function is not m.rational:
                rejects(ValueError, function, *left, -1, *right)
            if i in positive:
                rejects(ValueError, function, *left, 0, *right)
    for nu in (Q(1, 2), Q(3, 4), -2):
        rejects(ValueError, m.reduced_modulus, 1, nu, 2, 0)
        rejects(ValueError, m.reduced_modulus, 1, 0, 2, nu)
    for radius in (0, -2, -3):
        rejects(ValueError, m.effective_radius, 3, radius)
    rejects(ValueError, m.film, 1, 0, 0)


def contact():
    check(type(m.rational(3)) is Q and m.rational(Q(-2, 7)) == Q(-2, 7), "conversion")
    check(m.effective_radius(3) == 3 and m.effective_radius(2, 3) == Q(6, 5), "radii")
    check(m.effective_radius(1, -1 - Q(1, 2**99)) == 2**99 + 1, "tiny clearance")
    for nu in (-Q(7, 8), 0, Q(1, 3), Q(499, 1000)):
        modulus = m.reduced_modulus(7, nu, 11, 0)
        check(modulus == m.reduced_modulus(11, 0, 7, nu), "exchange of solids")
        check(modulus * (18 - 11 * nu**2) == 77, "series compliance")
    for f, r, e in product((Q(1, 5), Q(3), Q(43, 7)), repeat=3):
        p = m.sphere(f, r, e)
        check(4 * e * p.a_cubed == 3 * f * r, "contact radius")
        check(16 * e**2 * r * p.approach_cubed == 9 * f**2, "approach")
        check(r**2 * p.pi_peak_cubed == 6 * f * e**2, "peak pressure")
        check(8 * p.pi_peak_cubed == 27 * p.pi_mean_cubed, "point pressure ratio")
        line = m.cylinder(f, 7, r, e)
        check(line == m.cylinder(3*f, 21, r, e), "line load")
        check(7 * e * line.pi_half_width_squared == 4 * f * r, "half-width")
        check(7 * r * line.pi_peak_squared == f * e, "line pressure")
        check(line.pi_peak_squared == 16 * line.mean_squared_over_pi, "line ratio")


def service():
    for h, regime in ((0, "boundary"), (5 - Q(1, 2**60), "boundary"), (5, "mixed"),
                      (15 - Q(1, 2**60), "mixed"), (15, "full EHL")):
        check(m.film(h, 3, 4) == m.Film(Q(h)**2 / 25, regime, h > 0), "film threshold")
    check(m.film(3, 0, 1) == m.film(6, 2, 0), "one smooth surface")
    for w, s, hardness in product((Q(2, 9), Q(1), Q(11)), repeat=3):
        wear = m.archard(Q(1, 5), w, 7, s, hardness)
        check(7 * wear.depth == wear.volume and 5 * hardness * wear.volume == w*s, "wear")
        check(m.archard(Q(1, 5), 2*w, 7, 3*s, 6*hardness) == wear, "wear scaling")
        check(m.hersey(w, s, hardness) * hardness == w * s, "Hersey parameter")
        base, doubled = m.rating_life(w, s), m.rating_life(w, 2*s)
        check(base.ball * s**3 == w**3 and base.roller_cubed * s**10 == w**10, "life")
        check(base == m.Life(8 * doubled.ball, 1024 * doubled.roller_cubed), "life loss")
    for k, w, s in ((0, 1, 1), (1, 0, 1), (1, 1, 0)):
        check(m.archard(k, w, 1, s, 1) == m.Wear(0, 0), "zero wear")
    check(m.hersey(1, 0, 2) == 0, "standstill")


def rounding():
    bits = binary32._bits
    check(bits(0) == 0, "exact zero")
    rejects(ValueError, bits, True)
    rejects(ValueError, bits, "1")
    for x in (Q(1, 2**127), Q(1, 2**126), (2**24 - 1) * 2**104, 2**128):
        rejects(ValueError, bits, x)
    check(bits(Q(2**23 + 1, 2**149)) == 0x00800001, "low normal")
    check(bits((2**24 - 2) * 2**104) == 0x7f7ffffe, "high normal")
    for exponent in (-125, -3, 0, 5, 127):
        x = Q(2)**exponent
        code = (127 + exponent) << 23
        for offset, delta in ((-3, -1), (-2, 0), (4, 0), (5, 1), (12, 2)):
            value = x * (1 + Q(offset, 2**26))
            check(bits(value) == code + delta, "nearest even and exponent carry")
            check(bits(-value) == 2**31 + code + delta, "negative rounding")


if __name__ == "__main__":
    domains()
    contact()
    service()
    rounding()
    print("Domain, scaling, threshold and rounding checks passed")
