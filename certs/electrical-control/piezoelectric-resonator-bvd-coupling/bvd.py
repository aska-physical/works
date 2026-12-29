"""One-mode Butterworth–Van Dyke oracle in coherent units.

All frequency arguments are squared angular frequencies. Imaginary parts
are scaled to stay in the ground field even when omega is irrational.
"""

from dataclasses import dataclass
from fractions import Fraction


def rational(value, *, positive=False):
    if type(value) not in (int, Fraction):
        raise TypeError("expected int or Fraction")
    if positive and value <= 0:
        raise ValueError("expected a positive quantity")
    return Fraction(value)


@dataclass(frozen=True)
class Point:
    # Pair conventions: Y = g + j omega b, Z = r + j q / omega.
    admittance: tuple[Fraction, Fraction] | None
    impedance: tuple[Fraction, Fraction] | None

    @property
    def inductive(self):
        return self.impedance is not None and self.impedance[1] > 0


@dataclass(frozen=True)
class Resonator:
    Lm: Fraction
    Cm: Fraction
    C0: Fraction
    Rm: Fraction = Fraction(0)

    def __post_init__(self):
        for name in ("Lm", "Cm", "C0", "Rm"):
            value = rational(getattr(self, name), positive=name != "Rm")
            object.__setattr__(self, name, value)
        if self.Rm < 0:
            raise ValueError("negative motional resistance")

    @property
    def series_squared(self):
        return 1 / (self.Lm * self.Cm)

    @property
    def parallel_squared(self):
        return self.series_squared * (1 + self.Cm / self.C0)

    @property
    def coupling_squared(self):
        return self.Cm / (self.C0 + self.Cm)

    @property
    def merit_squared(self):
        """The squared shunt figure of merit, undefined for a lossless arm."""
        if not self.Rm:
            raise ValueError("finite merit requires positive resistance")
        return self.Lm * self.Cm / (self.C0 * self.Rm) ** 2

    def load_squared(self, CL):
        """Lossless series-load cancellation frequency squared."""
        if self.Rm:
            raise ValueError("load law requires the lossless reference")
        load = rational(CL, positive=True)
        return self.series_squared * (1 + self.Cm / (self.C0 + load))

    def at_squared(self, omega2):
        """Return the finite parts, marking an infinite port quantity by None."""
        s = rational(omega2, positive=True)
        c, p, r = self.Cm, self.C0, self.Rm
        x = s * self.Lm * c - 1
        loss = s * (r * c) ** 2
        D = x * x + loss
        H = (c - p * x) ** 2 + p * p * loss
        B = c * x - p * D
        y = (s * r * c * c / D, -B / D) if D else None
        z = (r * c * c / H, B / H) if H else None
        return Point(y, z)

    def inductive_witness(self):
        """Return a squared frequency with positive reactance, or certify none."""
        h = self.Rm ** 2 * self.Cm / self.Lm
        b = self.Cm / self.C0 - h
        if b <= 0 or b * b <= 4 * h:
            return None
        return self.series_squared * (1 + b / 2)


def material(s_E, epsilon_T, d):
    """Return (coupling squared, strictly stable) for a scalar two-port."""
    product = rational(s_E, positive=True) * rational(epsilon_T, positive=True)
    k2 = rational(d) ** 2 / product
    return k2, k2 < 1
