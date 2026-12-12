"""Check the denominator-cleared identities over integer polynomials.

Keys are sorted products of one-letter variables, so 'aay' denotes a²y.
Coefficient equality is universal. The signs of factors use the domain
conditions in the proofs.
"""

from collections import defaultdict
from itertools import combinations


class _Poly(dict):
    def __add__(self, other):
        terms = defaultdict(int, self)
        for key, value in other.items():
            terms[key] += value
        return _Poly((k, v) for k, v in terms.items() if v)

    def __sub__(self, other):
        return self + (-1)*other

    def __mul__(self, other):
        terms = defaultdict(int)
        for i, x in self.items():
            for j, y in other.items():
                terms["".join(sorted(i+j))] += x*y
        return _Poly((k, v) for k, v in terms.items() if v)

    def __rmul__(self, n):
        return _Poly({"": n}) * self

    def __pow__(self, n):
        result = _Poly({"": 1})
        for _ in range(n):
            result = result * self
        return result

    def derivative(self, variable):
        return _Poly((k.replace(variable, "", 1), v*k.count(variable))
                     for k, v in self.items() if variable in k)


def _equal(left, right, name):
    if left != right:
        raise ValueError(f"{name} coefficient mismatch: {left - right}")


def check_identities():
    one = _Poly({"": 1})
    a, b, y, z, h, k = (_Poly({c: 1}) for c in "abyzhk")
    for n in range(1, 8):
        factor = sum((z**i * y**(n-1-i) for i in range(n)), _Poly())
        _equal(z**n - y**n, (z-y)*factor, f"power {n}")

    # Kt = a^p y^n. Scale a by b, then differentiate at fixed a.
    laws = ((2, 1), (3, 2), (5, 3), (6, 4), (7, 4))
    for n, p in laws:
        kt = a**p * y**n
        _equal((a*b)**p * y**n, b**p * kt, "Herring scaling")
        _equal(kt.derivative("y"), n * a**p * y**(n-1), "neck rate")
    for (m, q), (n, p) in combinations(laws, 2):
        # h and k are the high- and low-exponent coefficients.
        cross = h*(a**q * y**m).derivative("y") - k*(a**p * y**n).derivative("y")
        _equal(cross, y**(m-1) * (m*h*a**q - n*k*a**p*y**(n-m)), "dominance")

    # Multiply solid volumes per pi by 6a to eliminate both denominators.
    neck, outer = 3*(a*y)**4, 16*a**4 - 3*(a*y)**4
    transfer = 3*a**4 * (z**4 - y**4)
    _equal(neck + transfer, 3*(a*z)**4, "neck gain")
    _equal(outer - transfer, 16*a**4 - 3*(a*z)**4, "surface loss")
    _equal(15*(neck+outer), 8*(30*a**4), "unchanged relative density")
    _equal((2*one-y)*z**2 - (2*one-z)*y**2,
           (z-y)*(2*y+z*(2*one-y)), "capillary stress drop")

    # a is the green dimension, b the linear scale and h the final density.
    _equal(h*(a*b)**3, (h*b**3)*a**3, "mass conservation")
    for endpoint in (y-z, y+z):
        _equal((h*b**3)*a**3 - h*endpoint**3,
               h*(a*b-endpoint)*((a*b)**2 + a*b*endpoint + endpoint**2),
               "tolerance endpoint")

    # r, b and e are trial, initial and equilibrium pore radii respectively.
    r, e, g, d = (_Poly({c: 1}) for c in "regd")
    _equal(2*g*r**2 - k*b**3,
           2*g*(r-e)*(r+e) + (2*g*e**2 - k*b**3), "pressure balance")
    total = b**3 - (one-d)*(b**3-e**3)
    _equal(total - d*b**3, (one-d)*e**3, "residual pore volume")
    _equal(d*b**3 - d*total, d*(one-d)*(b-e)*(b**2+b*e+e**2), "density change")


if __name__ == "__main__":
    check_identities()
