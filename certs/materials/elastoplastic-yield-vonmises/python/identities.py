"""Prove polynomial equalities by matching every integer coefficient."""

from itertools import combinations


class Poly(dict):
    """Sparse Z-polynomial. The sorted word 'aab' denotes a²b and '' denotes 1."""

    def accumulate(self, word, delta):
        value = self.get(word, 0) + delta
        if value:
            self[word] = value
        else:
            self.pop(word, None)

    def __add__(self, other):
        result = Poly(self)
        if isinstance(other, int):
            result.accumulate("", other)
        else:
            for word, coeff in other.items():
                result.accumulate(word, coeff)
        return result

    __radd__ = __add__

    def __mul__(self, other):
        result = Poly()
        terms = (("", other),) if isinstance(other, int) else other.items()
        for a, x in self.items():
            for b, y in terms:
                result.accumulate("".join(sorted(a + b)), x * y)
        return result

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + (-1) * other

    def __rsub__(self, other):
        return other + (-1) * self

    def __pow__(self, exponent):
        if exponent < 0:
            raise ValueError("negative polynomial power")
        result = Poly({"": 1})
        for _ in range(exponent):
            result = result * self
        return result


def symbols(letters):
    return tuple(Poly({letter: 1}) for letter in letters)


D = range(3)
I = [[int(i == j) for j in D] for i in D]


def symmetric(x, y, z, d, e, f):
    return [[x, d, f], [d, y, e], [f, e, z]]


def dot(a, b):
    return sum(a[i][j] * b[i][j] for i in D for j in D)


def det(m):
    (a, b, c), (d, e, f), (g, h, i) = m
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g)


def invariants(s):
    tr = dot(I, s)
    t = [[3*s[i][j] - I[i][j]*tr for j in D] for i in D]
    return tr, 3*dot(s, s) - tr**2, det(t), t


def relations():
    s = symmetric(*symbols("abcdef"))
    alpha, theta, radius = symbols("pqr")
    tr, k, h, t = invariants(s)
    shifted = [[s[i][j] + alpha*I[i][j] for j in D] for i in D]
    tr1, k1, h1, _ = invariants(shifted)
    yield "trace shift", tr1, tr + 3*alpha
    yield "J2 shift", k1, k
    yield "J3 shift", h1, h
    yield "orthogonal split", 9*dot(s, s), 3*tr**2 + dot(t, t)

    # For t = 3 dev(s), J2(t) = 3k/2 and J3(t) = h.
    t2 = [[sum(t[i][l]*t[l][j] for l in D) for j in D] for i in D]
    basis = (I, t, t2)
    gram = [[dot(u, v) for v in basis] for u in basis]
    yield "Lode discriminant", 2*det(gram), 27*(k**3 - 2*h**2)

    x, y, z = symbols("xyz")
    _, k, h, _ = invariants(symmetric(x, y, z, 0, 0, 0))
    a, b = x - y, y - z
    span = (x - z)**2
    yield "principal gaps", k, a**2 + b**2 + span
    yield "lower slack", 2*k - 3*span, (a - b)**2
    yield "upper slack", 4*span - 2*k, 4*a*b
    u = radius**2
    yield ("Tresca cubic", 108*(u - a**2)*(u - b**2)*(u - span),
           27*u*(2*u - k)**2 - 2*k**3 + 4*h**2)

    # The nine coordinates count each shear twice in the Frobenius product.
    v = symmetric(*symbols("ghijkl"))
    pairs = [(s[i][j], v[i][j]) for i in D for j in D]
    minors = sum((a*d - b*c)**2 for (a, b), (c, d) in combinations(pairs, 2))
    yield "Cauchy-Schwarz", dot(s, s)*dot(v, v) - dot(s, v)**2, minors
    mix = sum((theta*a + (1 - theta)*b)**2 for a, b in pairs)
    yield ("Jensen", theta*dot(s, s) + (1 - theta)*dot(v, v) - mix,
           theta*(1 - theta)*sum((a - b)**2 for a, b in pairs))


def main():
    count = 0
    for name, left, right in relations():
        if left - right:
            raise ArithmeticError(f"{name} has a nonzero coefficient")
        faulty = Poly(right)
        faulty.accumulate(max(right), 1)
        if not (left - faulty):
            raise ArithmeticError(f"{name} missed a coefficient fault")
        count += 1
    print(f"Polynomial identities {count}, residuals 0, coefficient faults rejected {count}")


if __name__ == "__main__":
    main()
