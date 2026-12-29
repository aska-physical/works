"""Universal identities over positive indeterminates, including formal π.

A Laurent monomial may have negative integer powers. This keeps denominators
explicit and restricts division to non-zero monomials. Every equality below
means equality of coefficients, independent of the chosen numerical examples.
"""

from fractions import Fraction


_NAMES = "pi k eta P v r alpha time rise hot extra limit h capacity hatch layer C s phi W G".split()


class _Sum:
    """Sparse map from exponent vectors to non-zero rational coefficients."""

    def __init__(self, terms):
        coefficients = {}
        for powers, value in terms:
            coefficients[powers] = coefficients.get(powers, 0) + value
        self.terms = {p: c for p, c in coefficients.items() if c}

    def __add__(self, other):
        return _Sum([*self.terms.items(), *_poly(other).terms.items()])

    __radd__ = __add__

    def __neg__(self):
        return _Sum((p, -c) for p, c in self.terms.items())

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        rhs = _poly(other)
        return _Sum((tuple(i + j for i, j in zip(p, q)), a * b)
                    for p, a in self.terms.items() for q, b in rhs.terms.items())

    __rmul__ = __mul__

    def __truediv__(self, other):
        terms = _poly(other).terms
        if len(terms) != 1:
            raise ValueError("division requires a non-zero monomial")
        (p, c), = terms.items()
        return self * _Sum([(tuple(-i for i in p), Fraction(1) / c)])

    def __pow__(self, n):
        if type(n) is not int or n < 0:
            raise ValueError("expected a non-negative integer exponent")
        result = _poly(1)
        for _ in range(n):
            result = result * self
        return result

    def derivative(self, name):
        j = _NAMES.index(name)
        return _Sum((p, c * p[j]) for p, c in self.terms.items()) / _var(name)


def _poly(x):
    if isinstance(x, _Sum):
        return x
    if type(x) not in (int, Fraction):
        raise ValueError("expected an exact coefficient")
    return _Sum([((0,) * len(_NAMES), Fraction(x))])


def _var(name):
    j = _NAMES.index(name)
    return _Sum([(tuple(int(i == j) for i in range(len(_NAMES))), Fraction(1))])


def _equal(label, lhs, rhs):
    if (_poly(lhs) - rhs).terms:
        raise ValueError(label)


def _positive(label, expression):
    # A sufficient sign test on the positive orthant, including Laurent terms.
    if not expression.terms or min(expression.terms.values()) <= 0:
        raise ValueError(label)


def verify():
    (pi, k, eta, P, v, r, alpha, time, rise, hot, extra, limit, h, capacity,
     hatch, layer, C, s, phi, W, G) = map(_var, _NAMES)
    Q = eta * P
    H = Q / v
    B = 2 * pi * k

    xi = -r
    _equal("trailing exponent", -v * (r + xi) / (2 * alpha), 0)
    # exp(0) = 1, so the centreline law and its inverse share a numerator.
    def excess(distance):
        return Q / (B * distance)

    def radius(delta):
        return H * v / (B * delta)

    _equal("centreline decay", r * excess(r), Q / B)
    _equal("isotherm distance", radius(excess(r)), r)
    _equal("isotherm temperature", excess(radius(rise)), rise)

    def crossing(delta):
        return radius(delta) / v

    def rate(delta):
        return B * delta**2 / H

    trajectory = excess(v * time)
    cooling = -trajectory.derivative("time")
    _equal("time derivative", cooling, H / (B * time**2))
    _equal("eliminate time", cooling, rate(trajectory))
    _equal("critical cooling", H / (B * crossing(rise)**2), rate(rise))

    # Here rise = 500 − T₀ and hot = 800 − T₀. The cleared residual
    # vanishes identically under the single relation hot = rise + 300.
    duration = crossing(rise) - crossing(hot)
    _equal("800 to 500", duration * B * rise * hot - 300 * H,
           H * (hot - (rise + 300)))

    # Raising preheat by extra leaves rise as the new temperature difference.
    cold, warm = rate(rise + extra), rate(rise)
    _equal("preheat ratio", warm * (rise + extra)**2, cold * rise**2)
    _equal("quadratic reduction", cold - warm, B * extra * (2 * rise + extra) / H)
    _positive("strict reduction", cold - warm)

    minimum = B * rise**2 / limit
    _equal("heat input obstruction", warm - limit, (minimum - H) * (limit / H))
    _positive("obstruction sign", limit / H)

    tau2 = h**2 * capacity * rise / H
    critical_h2 = H / (capacity * rise)
    thin = B * capacity * h**2 * rise**3 / H**2
    _equal("crossover", tau2 * critical_h2, h**2)
    _equal("thin to thick ratio", thin / warm, tau2)
    _equal("thin plate error", warm - thin, (critical_h2 - h**2) * (warm / critical_h2))
    _positive("error sign", warm / critical_h2)

    def energy(power, speed):
        return power / (speed * hatch * layer)

    def enthalpy2(power, speed):
        return C * power**2 / speed

    _equal("iso-energy", energy(s * P, s * v), energy(P, v))
    base, scaled = enthalpy2(P, v), enthalpy2(s * P, s * v)
    _equal("enthalpy scaling", scaled, s * base)
    # The assumed closure fixes depth given width and the shape factor.
    depth = W * base / (2 * phi**2)
    _equal("depth closure", 2 * (depth / W) * phi**2, base)
    aspect = depth / W
    _equal("aspect change", scaled / (2 * phi**2) - aspect, (s - 1) * aspect)
    _equal("cooling change", G * (s * v) - G * v, (s - 1) * G * v)
    _positive("aspect increases for s > 1", aspect)
    _positive("cooling increases for s > 1", G * v)
