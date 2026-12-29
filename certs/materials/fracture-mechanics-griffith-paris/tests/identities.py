"""Check rational identities by clearing denominators in independent symbols.

A monomial is a sorted tuple of variable names. A polynomial maps each
monomial to its exact coefficient. Each check requires every coefficient
of the difference to vanish. Sign deductions use the stated physical domain.
"""

import runpy
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


def product(left, right):
    result = defaultdict(int)
    for u, a in left.items():
        for v, b in right.items():
            result[tuple(sorted(u + v))] += a * b
    return result


def expr(value):
    if isinstance(value, Expr):
        return value
    if type(value) not in (int, Fraction):
        raise TypeError("expected an exact coefficient")
    return Expr({(): value})


class Expr:
    """Quotient of two sparse polynomials, with no cancellation required."""

    def __init__(self, num, den=None):
        self.num = num
        self.den = {(): 1} if den is None else den
        if not any(self.den.values()):
            raise ZeroDivisionError("zero polynomial denominator")

    def __add__(self, other):
        other = expr(other)
        num = product(self.num, other.den)
        for key, coeff in product(self.den, other.num).items():
            num[key] += coeff
        return Expr(num, product(self.den, other.den))

    def __mul__(self, other):
        other = expr(other)
        return Expr(product(self.num, other.num), product(self.den, other.den))

    __radd__ = __add__
    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1) * other

    def __rsub__(self, other):
        return other + (-1) * self

    def __truediv__(self, other):
        other = expr(other)
        return self * Expr(other.den, other.num)

    def __rtruediv__(self, other):
        return expr(other) / self

    def __pow__(self, power):
        if type(power) is not int or power < 0:
            raise ValueError("expected a natural exponent")
        result = expr(1)
        for _ in range(power):
            result *= self
        return result


def same(label, left, right):
    if any((expr(left) - expr(right)).num.values()):
        raise ValueError(f"non-zero polynomial in {label}")


def check():
    model = runpy.run_path(str(Path(__file__).resolve().parents[1] / "oracle.py"))
    E, nu, gamma, a, s, Y, Kc2, sy, pi, t, ac = (
        Expr({(name,): 1}) for name in "E nu gamma a sigma Y Kc2 sy pi t ac".split()
    )

    stress, strain = (model["_elastic"](E, nu, gamma, a, s, flag) for flag in (False, True))
    same("plane stress", stress["E_prime"], E)
    same("stiffness gap", strain["E_prime"] - E, E * nu**2 / (1 - nu**2))
    same("release gap", stress["G_over_pi"] - strain["G_over_pi"], nu**2 * s**2 * a / E)
    for state in (stress, strain):
        same("Irwin", state["G_over_pi"] * state["E_prime"], s**2 * a)
        same("Griffith", state["critical_sigma2_times_pi"] * a, 2 * gamma * state["E_prime"])
        same("critical energy", state["critical_G"], 2 * gamma)

    flaw = model["_flaw"](Y, s, a, Kc2, sy)
    larger = model["_flaw"](Y, s, 2 * a, Kc2, sy)
    k = flaw["K2_over_pi"]
    same("stress intensity", k, (Y * s)**2 * a)
    same("safety margin", k * flaw["margin2_times_pi"], Kc2)
    same("double length", larger["K2_over_pi"], 2 * k)
    same("squared margin", 2 * larger["margin2_times_pi"], flaw["margin2_times_pi"])
    sf = flaw["fracture_sigma2_times_pi"]
    transition = flaw["transition_a_times_pi"]
    same("fracture stress", sf * Y**2 * a, Kc2)
    same("transition length", transition * (Y * sy)**2, Kc2)
    same("yield crossover", pi * sy**2 - sf, sy**2 * (pi * a - transition) / a)

    free, constrained = model["_zones"](Y, s, a, sy)
    same("plane stress zone", 2 * sy**2 * free, k)
    same("plane strain zone", 3 * constrained, free)
    same("zone fraction", free / a, (Y * s)**2 / (2 * sy**2))
    wall, limit = model["_wall"](Y, s, t, Kc2)
    same("through-wall intensity", wall, (Y * s)**2 * t)
    same("wall margin", Kc2 - pi * wall, (Y * s)**2 * (limit - pi * t))

    remaining = model["_remaining"]
    life = remaining(a, ac)
    half = remaining(a / 2, ac)
    same("remaining life", life * a * ac, ac - a)
    same("finite endpoint", half - 2 * life, 1 / ac)
    same("halving ratio", half / life, 2 + a / (ac - a))
    same("fraction lost at the endpoint", (1 / a - life) * a, a / ac)
    same("extending the endpoint", remaining(a, 2 * ac) - life, 1 / (2 * ac))


if __name__ == "__main__":
    check()
    print("Cleared polynomial identities verified")
