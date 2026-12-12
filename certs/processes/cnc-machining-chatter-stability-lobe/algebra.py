"""Coefficient checks in Z[r,z,q,d,k,g,m,b]. Each letter is an indeterminate."""


class Poly(dict):
    """Sparse polynomials. A sorted word encodes a monomial, e.g. 'rrz'."""

    def __add__(self, other):
        result = Poly(self)
        for key, value in poly(other).items():
            result[key] = result.get(key, 0) + value
            if not result[key]:
                del result[key]
        return result

    __radd__ = __add__

    def __neg__(self):
        return Poly({word: -c for word, c in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        result = Poly()
        for a, u in self.items():
            for b, v in poly(other).items():
                word = "".join(sorted(a+b))
                result = result + Poly({word: u*v})
        return result

    __rmul__ = __mul__

    def __pow__(self, power):
        if type(power) is not int or power < 0:
            raise ValueError("non-negative integer power required")
        result = poly(1)
        for _ in range(power):
            result *= self
        return result


def poly(value):
    if isinstance(value, Poly):
        return value
    if type(value) is not int:
        raise TypeError("integer coefficient required")
    return Poly({"": value}) if value else Poly()


def certify():
    """Check the algebra in PROOFS.md before recording each result."""
    r, z, q, d, k, g, m, b = (Poly({s: 1}) for s in "rzqdkgmb")
    x, y = r*r-1, 2*z*r
    norm = x*x + y*y
    minimum = 2*z*(1+z)
    margin = norm - 2*q*x
    results = {}

    def check(title, *identities):
        for number, (lhs, rhs) in enumerate(identities, 1):
            if poly(lhs) != poly(rhs):
                raise ValueError(f"{title}, identity {number} failed")
        results[title] = len(identities)

    check("Oriented receptance",
          ((1-r*r)*(-x) - y*(-y), norm),
          ((1-r*r)*(-y) + y*(-x), 0))
    check("Sub-resonant obstruction",
          (-x, (1-r)*(1+r)),
          (margin, (1-r*r+q)**2 + y*y - q*q))
    check("Sharp all-speed floor",
          (norm - 4*z*(1+z)*x, (x-2*z)**2),
          (margin, (x-2*z)**2 + 2*x*(minimum-q)),
          ((2*z)**2 + 4*z*z*(1+2*z), 4*z*minimum))
    # C and S are the cosine and sine numerators with denominator norm.
    c, s = y*y-x*x, -2*x*y
    check("Phase branches",
          (c*c+s*s, norm**2),
          (norm-c, 2*x*x), (x*s + y*(norm-c), 0),
          (2*z*x - 2*r*y, -2*z*(1+r*r)))
    # Multiply the crossing derivative numerator by two and use 2qx = norm.
    check("Nyquist crossings",
          (2*y*(2*r+d*y) - 4*z*x - d*(norm-2*x*x),
           4*z*(r*r+1) + d*norm),
          (2*x*(q-x), y*y-x*x-margin))
    centre = q-2*z*z
    check("Spindle pockets",
          (margin, (x-centre)**2 - (centre**2-4*z*z)),
          (centre**2-4*z*z, (q-minimum)*(q+2*z*(1-z))))
    check("Undamped collapse",
          (x*x-2*q*x, (r-1)*(r+1)*(x-2*q)),
          ((1+q)**2-1, q*(2+q)))
    check("Active tooth scaling",
          (k*norm - 2*(m*g)*b*x, k*norm - 2*g*(m*b)*x),
          (k*minimum - (m*g)*b, k*minimum - g*(m*b)))
    return results
