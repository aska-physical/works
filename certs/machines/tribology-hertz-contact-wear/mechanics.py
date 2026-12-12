"""Exact contact and service laws. Use consistent units throughout a calculation."""

from dataclasses import dataclass
from fractions import Fraction as Q


def rational(value):
    if type(value) not in (int, Q):
        raise TypeError("supply an integer or a Fraction")
    return Q(value)


def reduced_modulus(e1, nu1, e2, nu2):
    """Two isotropic elastic solids with positive bulk and shear moduli."""
    def compliance(e, nu):
        e, nu = map(rational, (e, nu))
        if e <= 0 or not -1 < nu < Q(1, 2):
            raise ValueError("unstable isotropic material")
        return (1 - nu**2) / e

    return 1 / (compliance(e1, nu1) + compliance(e2, nu2))


def effective_radius(r1, r2=None):
    """A plane has zero curvature. A concave surface has negative radius."""
    r1 = rational(r1)
    if r1 <= 0:
        raise ValueError("the rolling element must be convex")
    if r2 is None:
        return r1
    r2 = rational(r2)
    if r2 == 0 or (r2 < 0 and -r2 <= r1):
        raise ValueError("undefined curvature or no positive internal clearance")
    return 1 / (1 / r1 + 1 / r2)


@dataclass(frozen=True)
class Point:
    a_cubed: Q
    approach_cubed: Q
    pi_mean_cubed: Q      # (pi * mean pressure)^3
    pi_peak_cubed: Q      # (pi * peak pressure)^3


def sphere(force, radius, modulus):
    """Hertz circular contact for the given reduced radius and modulus."""
    f, r, e = map(rational, (force, radius, modulus))
    if min(f, r, e) <= 0:
        raise ValueError("loaded contact needs positive force, radius and modulus")
    a3 = 3 * f * r / (4 * e)
    return Point(a3, a3**2 / r**3, f**3 / a3**2, (3 * f / 2)**3 / a3**2)


@dataclass(frozen=True)
class Line:
    pi_half_width_squared: Q  # pi * b^2
    mean_squared_over_pi: Q   # mean pressure^2 / pi
    pi_peak_squared: Q        # pi * peak pressure^2


def cylinder(force, length, radius, modulus):
    """Parallel line contact of length L, neglecting end effects."""
    f, length, r, e = map(rational, (force, length, radius, modulus))
    if min(f, length, r, e) <= 0:
        raise ValueError("loaded contact needs positive force, length, radius and modulus")
    w = f / length
    width = 4 * w * r / e
    return Line(width, w**2 / (4 * width), 4 * w**2 / width)


@dataclass(frozen=True)
class Wear:
    volume: Q
    depth: Q


def archard(coefficient, force, area, distance, hardness):
    """Constant dimensionless coefficient and uniform nominal pressure."""
    k, w, area, s, h = map(rational, (coefficient, force, area, distance, hardness))
    if min(k, w, s) < 0 or min(area, h) <= 0:
        raise ValueError("invalid wear inputs or non-positive area or hardness")
    return Wear(k * w * s / h, k * (w / area) * s / h)


def hersey(viscosity, frequency, pressure):
    """Dynamic viscosity in Pa s, speed in revolutions/s and pressure in Pa."""
    eta, n, p = map(rational, (viscosity, frequency, pressure))
    if eta <= 0 or n < 0 or p <= 0:
        raise ValueError("invalid operating point")
    return eta * n / p


@dataclass(frozen=True)
class Film:
    lambda_squared: Q
    regime: str
    positive_film: bool


def film(minimum, rq1, rq2):
    """Classify the film by comparing squared lengths in a common unit."""
    h, u, v = map(rational, (minimum, rq1, rq2))
    roughness = u**2 + v**2
    if min(h, u, v) < 0 or roughness == 0:
        raise ValueError("invalid length or undefined film ratio")
    if h**2 < roughness:
        regime = "boundary"
    elif h**2 < 9 * roughness:
        regime = "mixed"
    else:
        regime = "full EHL"
    return Film(h**2 / roughness, regime, h > 0)


@dataclass(frozen=True)
class Life:
    ball: Q
    roller_cubed: Q


def rating_life(capacity, load):
    """Basic rating life in millions of revolutions, cubed for rollers."""
    c, p = map(rational, (capacity, load))
    if min(c, p) <= 0:
        raise ValueError("rating and equivalent dynamic load must be positive")
    return Life((c / p)**3, (c / p)**10)
