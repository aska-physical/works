"""Universal polynomial certificates. Each monomial is a sorted tuple of names.

Identities are pairs (statement, factorisation). For sign charts, the third
entry is the required sign on the open positive orthant of the chart.
The generator expands the factorisation, the verifier expands the statement.
"""


class Polynomial:
    def __init__(self, terms):
        self.terms = {key: value for key, value in terms.items() if value}

    @staticmethod
    def lift(value):
        if type(value) is int:
            return Polynomial({(): value})
        if not isinstance(value, Polynomial):
            raise TypeError("expected an integral polynomial")
        return value

    def __add__(self, other):
        terms = self.terms.copy()
        for monomial, n in self.lift(other).terms.items():
            terms[monomial] = terms.get(monomial, 0) + n
        return Polynomial(terms)

    __radd__ = __add__

    def __mul__(self, other):
        terms = {}
        for a, m in self.terms.items():
            for b, n in self.lift(other).terms.items():
                key = tuple(sorted(a + b))
                terms[key] = terms.get(key, 0) + m * n
        return Polynomial(terms)

    __rmul__ = __mul__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + -self.lift(other)

    def __rsub__(self, other):
        return -self + other

    def __pow__(self, exponent):
        if exponent != 2:
            raise ValueError("only squares are required")
        return self * self

    def coefficients(self):
        return {" ".join(key) or "1": value for key, value in self.terms.items()}


def symbols(names):
    return (Polynomial({(name,): 1}) for name in names.split())


def cross(left, right):
    """Clear the specified non-zero denominators of two rational expressions."""
    n, d = left
    m, e = right
    return n * e, m * d


def laws():
    # c=Cm, p=C0, l=CL, s=omega^2. In the first identity x is eliminated.
    L, c, p, l, r, s, u = symbols("Lm Cm C0 CL Rm s u")
    t = s * L * c
    yield "Lossless impedance", {
        "parallel denominator": (c - p * (t - 1), (p + c) - p * s * L * c),
        "terminal reactance": cross((t - 1, c - p * (t - 1)),
                                    (-(1 - t), p + c - p * t)),
    }
    # Squared resonances have a common denominator L c p.
    S, P = p, p + c
    yield "Series zero and parallel pole", {
        "series numerator at zero": (S - p, 0),
        "denominator at zero": (p + c - S, c, 1),
        "denominator at pole": (p + c - P, 0),
        "numerator at pole": (P - p, c, 1),
    }
    # Put y=p x. The sign of omega Im Z is that of y(c-y) off the pole.
    y, gap = symbols("y gap")

    def band(y0, cm):
        return y0 * (cm - y0)

    yield "Lossless inductive band", {
        "below series": (band(-u, c), -u * (c + u), -1),
        "at series": (band(0, c), 0),
        "inside": (band(y, y + gap), y * gap, 1),
        "above parallel": (band(c + u, c), -(c + u) * u, -1),
    }
    yield "Effective coupling", {
        "frequency gap": (P - S, c, 1),
        "complement": (P - (P - S), p, 1),
        "capacitance ratio": ((P - S) * (p + c), P * c),
    }
    x, a, h = symbols("x a h")
    yield "Series load cancellation", {
        "reactance numerator": (l * x - (c - p * x), (p + l) * x - c),
        "root after clearing": (l * c - (c * (p + l) - p * c), 0),
        "slope": (p + l, p + l, 1),
        "gap above series": (p + l + c - (p + l), c, 1),
        "gap below parallel": (P * (p + l) - p * (p + l + c), c * l, 1),
    }
    # u is a positive load increment. The last two are slacks in the
    # bounds c*l/p^2 and c/l on the respective normalised endpoint gaps.
    yield "Monotone pulling and limits", {
        "drop": ((p + l + c) * (p + l + u) - (p + l + u + c) * (p + l),
                 c * u, 1),
        "small load slack": (c * l * (p + l) - c * l * p, c * l**2, 1),
        "large load slack": (c * (p + l) - c * l, c * p, 1),
    }

    # Y=(s r c^2 - j omega B)/D and Z=(r c^2 + j B/omega)/H.
    loss = s * (r * c)**2
    D = x**2 + loss
    B = c * x - p * D
    H = (c - p * x)**2 + p**2 * loss
    G = r * c**2
    yield "Cleared lossy port", {
        "motional real": (s * G * r * c + (B + p * D) * x, c * D),
        "motional imaginary": (G * x - (B + p * D) * r * c, 0),
        "reciprocal norm": (s * G**2 + B**2, D * H),
        "motional floor": (D - x**2, s * r**2 * c**2, 1),
        "port floor": (H - (c - p * x)**2, s * (p * r * c)**2, 1),
        # After eliminating s=(1+x)/(L c), this is L p F.
        "normalised reactance": (L * c * x - p * (L * x**2 + r**2 * c * (1 + x)),
                                 x * (L * c - L * p * x) - p * r**2 * c * (1 + x)),
    }
    # h=1/Qm^2, a=c/p. Compare M^2 with a^2/h and (Qm k_eff^2)^2
    # with M^2 p^2/(p+c)^2 after substituting the series frequency.
    yield "Shunt merit and motional quality", {
        "merit squared": cross((L * c, (p * r)**2), (c**2 * L, p**2 * r**2 * c)),
        "quality conversion": cross((L**2 * c**2, L * c * r**2 * (p + c)**2),
                                    (L * c * p**2, (p * r)**2 * (p + c)**2)),
        "strict correction": ((p + c)**2 - p**2, c * (2 * p + c), 1),
    }

    def F(z):
        return z * (a - z) - h * (1 + z)

    # For -1 < x < 0 put x=-u/(1+u) and multiply by (1+u)^2.
    yield "Damping barrier", {
        "below series": (-u * (a * (1 + u) + u) - h * (1 + u),
                         -(u * a + u**2 * (a + 1) + h + h * u), -1),
        "at series": (F(0), -h, -1),
        "above series": (-4 * F(x), (2 * x - a)**2 + (4 * h - a**2) + 4 * h * x),
        "strict remainder": (4 * h * x, 4 * h * x, 1),
    }
    b = a - h
    yield "Sharp lossy band criterion", {
        "vertex": (4 * F(x), b**2 - 4 * h - (2 * x - b)**2),
        "height at half b": (b * (2 * a - b) - 2 * h * (2 + b), b**2 - 4 * h),
        "non-positive vertex": (F(x), -x**2 + b * x - h),
        # Substitute M=a/sqrt(h) using u=sqrt(h)>0.
        "merit threshold": (a**2 - 2 * a * u - a * u**2, a * (a - 2 * u - u**2)),
    }
    yield "Static shunt obstruction", {
        "added shunt": (c * x - (p + u) * D - B, -u * D, -1),
        "merit denominator rise": (((p + u) * r)**2 - (p * r)**2,
                                   u * (2 * p + u) * r**2, 1),
        "pole gap contraction": (c * (p + u) - c * p, c * u, 1),
    }
    q, e, d, T, E = symbols("compliance permittivity d stress field")
    delta = q * e - d**2
    yield "Strict constitutive energy", {
        "square completion": (q * (q * T**2 + 2 * d * T * E + e * E**2),
                              (q * T + d * E)**2 + delta * E**2),
        "test direction": (q * d**2 - 2 * d**2 * q + e * q**2, q * delta),
        "coupling margin": (q * e - d**2, delta),
    }


def expand(*, statements):
    result = {}
    for title, equations in laws():
        if title in result:
            raise ValueError("duplicate theorem")
        rows = {}
        for name, (lhs, rhs, *sign) in equations.items():
            poly = Polynomial.lift(lhs if statements else rhs)
            coefficients = poly.coefficients()
            if sign and (not coefficients or any(sign[0] * n <= 0 for n in coefficients.values())):
                raise ValueError("invalid positive-orthant sign chart for " + name)
            rows[name] = coefficients
        result[title] = rows
    return result
