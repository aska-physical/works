"""Exact small-strain shear laws. Use consistent modulus, time and frequency units."""

from fractions import Fraction
from math import isqrt


def _rational(value, *, positive=False):
    if type(value) not in (int, Fraction):
        raise TypeError("use integers or fractions")
    if value < 0 or (positive and value == 0):
        raise ValueError("outside the material or frequency domain")
    return Fraction(value)


def maxwell(g, tau, omega):
    """Return (storage, loss) of a spring and dashpot in series."""
    g = _rational(g, positive=True)
    x = _rational(tau, positive=True) * _rational(omega)
    d = 1 + x**2
    return g * x**2 / d, g * x / d


def kelvin_voigt(g, eta, omega):
    return _rational(g, positive=True), _rational(eta, positive=True) * _rational(omega)


def zener(g_inf, g1, tau, omega):
    storage, loss = maxwell(g1, tau, omega)
    return _rational(g_inf, positive=True) + storage, loss


def _root(value):
    n, d = isqrt(value.numerator), isqrt(value.denominator)
    if n*n != value.numerator or d*d != value.denominator:
        raise ValueError("the peak frequency is irrational")
    return Fraction(n, d)


def tangent_peak(g_inf, g1, tau):
    """Return (angular frequency, maximum loss tangent) for a rational peak."""
    g_inf = _rational(g_inf, positive=True)
    g0 = g_inf + _rational(g1, positive=True)
    r = _root(g_inf / g0)
    return r / _rational(tau, positive=True), g1 / (2 * g0 * r)


def prony(g_inf, branches, omega, *, allow_signed=False):
    """Sum (weight, relaxation time) pairs. Signed trials require explicit opt-in."""
    storage, loss = _rational(g_inf), Fraction(0)
    omega = _rational(omega)
    for weight, tau in branches:
        if type(weight) not in (int, Fraction) or (weight < 0 and not allow_signed):
            raise ValueError("invalid Prony weight")
        s, l = maxwell(1, tau, omega)
        storage += weight * s
        loss += weight * l
    return storage, loss


def compliance(storage, loss):
    """Return J', J'' under the convention J* = J' - i J''."""
    storage, loss = _rational(storage), _rational(loss)
    norm = storage**2 + loss**2
    if norm == 0:
        raise ValueError("zero dynamic modulus")
    return storage / norm, loss / norm


def work_over_pi(loss, amplitude):
    """Signed work per unit volume divided by pi, for a sinusoidal strain."""
    if type(loss) not in (int, Fraction):
        raise TypeError("use an exact loss modulus")
    return loss * _rational(amplitude)**2
