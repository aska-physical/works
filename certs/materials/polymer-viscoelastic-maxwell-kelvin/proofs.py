"""Polynomial identities after clearing positive denominators. See PROOFS.md."""

from collections import defaultdict


class Polynomial:
    """Sparse integer coefficients indexed by sorted strings of variable names."""

    def __init__(self, pairs):
        terms = defaultdict(int)
        for monomial, coefficient in pairs:
            terms[monomial] += coefficient
        self.terms = {key: value for key, value in terms.items() if value}

    @staticmethod
    def lift(value):
        if type(value) is int:
            return Polynomial([("", value)])
        if not isinstance(value, Polynomial):
            raise TypeError("integer polynomial required")
        return value

    def __add__(self, other):
        return Polynomial([*self.terms.items(), *self.lift(other).terms.items()])

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-1) * other

    def __rsub__(self, other):
        return self.lift(other) - self

    def __mul__(self, other):
        return Polynomial(
            ("".join(sorted(a + b)), u * v)
            for a, u in self.terms.items()
            for b, v in self.lift(other).terms.items()
        )

    __rmul__ = __mul__

    def __pow__(self, power):
        if power != 2:
            raise ValueError("only squaring is used")
        return self * self


def identities():
    """Yield theorem names and pairs of independently expanded polynomials."""
    g, x, e, b, t, r, w, y, a, s, l, u, v = (
        Polynomial([(name, 1)]) for name in "gxebtrwyasluv"
    )
    d = 1 + x**2
    m, n = g * x**2, g * x

    # (1+i*x)(M+i*N) = i*x*g*d, with d the determinant.
    yield "Maxwell law", [(m - x*n, 0), (n + x*m, g*x*d)]
    yield "Maxwell peak and crossover", [
        (g*d - 2*n, g*(x-1)**2),
        (m - n, g*x*(x-1)),
    ]
    yield "Maxwell fluid limit", [
        (g*x**2*d - m, g*x**2*x**2),
        (g*x*d - n, g*x*x**2),
    ]

    # In the parallel law e denotes viscosity. Clear e from the frequency
    # (b+g)/e+t, where b is any proposed bound and t any further increment.
    yield "Kelvin-Voigt unbounded loss", [
        (e*(b+g+e*t) - e*b, e*(g+e*t)),
    ]

    # Add the equilibrium spring a to the Maxwell element.
    z = a*d + m
    yield "Zener law and modulus bounds", [
        (z - a*d - x*n, 0),
        (n + x*z, (a+g)*x*d),
        (z - a*d, g*x**2),
        ((a+g)*d - z, g),
    ]

    # Here b = G0, a = b*r^2, c = G1 and b*r = sqrt(a*b).
    c = b*(1-r**2)
    zs, zl = b*r**2*d + c*x**2, c*x
    yield "Zener loss-tangent peak", [
        (zs, b*(r**2 + x**2)),
        (c*zs - 2*b*r*zl, c*b*(x-r)**2),
        ((b*r)**2, b*(b*r**2)),
    ]

    # One branch at w and w+y. Sum this positive difference over branches.
    low, high = (t*w)**2, (t*(w+y))**2
    yield "Prony storage increase", [
        (g*high*(1+low) - g*low*(1+high), g*t**2*y*(2*w+y)),
    ]

    # u and v stand for sin(theta) and cos(theta), a for strain amplitude.
    yield "Prony cycle dissipation", [
        (a*(s*u+l*v)*a*v - a**2*s*u*v, a**2*l*v**2),
        # Add one branch to the loss l/b, then clear the denominator b*d.
        (a**2*(l*d + b*g*x) - a**2*l*d, b*g*x*a**2),
    ]

    # J* = (s-i*l)/norm. The compliance numerators are s and l.
    norm = s**2 + l**2
    jp, jpp = s, l
    yield "Complex compliance inversion", [
        (s*jp + l*jpp, norm),
        (l*jp - s*jpp, 0),
    ]
    yield "Phase equality and in-phase product", [
        (jpp*s, jp*l),
        (norm - jp*s, l**2),
        (jp*s*(s**2+l**2), norm*s**2),
    ]


def prove():
    names = set()
    count = 0
    for name, pairs in identities():
        if name in names or not pairs:
            raise ValueError("empty or repeated theorem")
        names.add(name)
        for left, right in pairs:
            residual = (left - right).terms
            if residual:
                raise ValueError(f"{name} has residual {residual}")
            count += 1
    if len(names) != 10 or count != 22:
        raise ValueError("incomplete polynomial checks")
    return len(names), count
