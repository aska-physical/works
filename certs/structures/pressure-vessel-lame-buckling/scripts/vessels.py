"""Exact stresses and first-yield margins in a closed, elastic cylinder."""

from fractions import Fraction as Q
from typing import NamedTuple


def rational(x):
    if type(x) not in (int, Q):
        raise TypeError("expected an integer or Fraction")
    return Q(x)


class Stress(NamedTuple):
    radial: Q
    hoop: Q
    axial: Q

    @property
    def tresca(self):
        return max(self) - min(self)

    @property
    def mises_squared(self):
        r, h, z = self
        return Q((h - r)**2 + (z - r)**2 + (h - z)**2, 2)

    def margins(self, strength):
        y = rational(strength)
        if y <= 0:
            raise ValueError("yield strength must be positive")
        return y - self.tresca, y*y - self.mises_squared


def stress(a, b, p_i, p_o, r):
    """Use one length unit throughout, with tensile stress positive."""
    a, b, p_i, p_o, r = map(rational, (a, b, p_i, p_o, r))
    if not (0 < a < b and a <= r <= b and p_i > 0 and p_o >= 0):
        raise ValueError("invalid radii or pressures")
    d = b**2 - a**2
    mean = (p_i*a**2 - p_o*b**2) / d
    offset = (p_i - p_o)*a**2*b**2 / (d*r**2)
    return Stress(mean - offset, mean + offset, mean)


# Dimensions, pressures and yield strength. Include both senses of differential
# pressure, a hydrostatic control, a rational geometry and a very thick wall.
DESIGNS = (
    (50, 55, 10, 0, 103),
    (1, 2, 3, 0, 8),
    (1, 1000, 50, 0, 100),
    (4, 7, 13, 7, 20),
    (3, 10, 9, 9, 1),
    (3, 5, 1, 4, 8),
    (Q(5, 2), Q(13, 4), Q(21, 2), Q(1, 3), 50),
)


def generate():
    records = []
    for design in DESIGNS:
        a, b, p_i, p_o, y = map(Q, design)
        bore = stress(a, b, p_i, p_o, a)
        rows = []
        for r in (a, (a+b)/2, b):
            s = stress(a, b, p_i, p_o, r)
            rows.append(dict(radius=str(r), radial=str(s.radial), hoop=str(s.hoop),
                             axial=str(s.axial), tresca=str(s.tresca),
                             mises_squared=str(s.mises_squared),
                             margins=list(map(str, s.margins(y)))))
        record = dict(inputs=list(map(str, design)), wall=rows)
        if not p_o:
            thin = p_i*a/(b-a)
            record.update(thin=str(thin), hoop_gap=str(bore.hoop-thin),
                          tresca_gap=str(bore.tresca-thin),
                          tresca_excess=str(bore.tresca-2*p_i),
                          mises_squared_excess=str(bore.mises_squared-3*p_i**2))
        records.append(record)
    return records
