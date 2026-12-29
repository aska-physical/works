"""Produce exact Stokes, Mueller–Jones and coherency certificates."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product


@dataclass(frozen=True)
class Gaussian:
    re: Q = Q(0)
    im: Q = Q(0)

    def __add__(self, other):
        return Gaussian(self.re + other.re, self.im + other.im)

    def __mul__(self, other):
        return Gaussian(self.re * other.re - self.im * other.im,
                        self.im * other.re + self.re * other.im)

    def conj(self):
        return Gaussian(self.re, -self.im)

    def real(self):
        if self.im:
            raise ArithmeticError("expected a real value")
        return self.re


ZERO = Gaussian()
ONE = Gaussian(Q(1))
NEG = Gaussian(Q(-1))
I = Gaussian(Q(0), Q(1))
IDENTITY = ((ONE, ZERO), (ZERO, ONE))
X = ((ZERO, ONE), (ONE, ZERO))
Y = ((ZERO, I.conj()), (I, ZERO))
Z = ((ONE, ZERO), (ZERO, NEG))
PAULI = IDENTITY, Z, X, Y
AXES = ((Q(3, 5), Q(4, 5)), (Q(5, 13), Q(12, 13)), (Q(4, 5), Q(-3, 5)))


def adjoint(j):
    return [[v.conj() for v in col] for col in zip(*j)]


def multiply(left, right):
    return [[a * x + b * y for x, y in zip(*right)] for a, b in left]


def mueller(j):
    """Take columns from the Pauli expansion of J sigma_b J dagger."""
    jd = adjoint(j)
    columns = []
    for b in PAULI:
        image = multiply(multiply(j, b), jd)
        col = []
        for a in PAULI:
            trace = sum((a[r][c] * image[c][r] for r, c in product(range(2), repeat=2)
                         if a[r][c] != ZERO), ZERO)
            col.append(trace.real() / 2)
        columns.append(col)
    return list(zip(*columns))


def rotation(c, s):
    return ((Gaussian(c), Gaussian(-s)), (Gaussian(s), Gaussian(c)))


def oriented(r, t):
    """Place an element with eigenvalues 1,t on the axes of r."""
    return multiply(multiply(r, ((ONE, ZERO), (ZERO, t))), adjoint(r))


def elements():
    # A projector needs only rational products of direction cosines at 45°.
    half = Gaussian(Q(1, 2))
    yield "I", IDENTITY
    yield "H", ((ONE, ZERO), (ZERO, ZERO))
    yield "D", ((half, half), (half, half))
    yield "V", ((ZERO, ZERO), (ZERO, ONE))
    yield "X", X
    yield "Y", Y
    yield "Z", Z
    for k, axis in enumerate(AXES, 1):
        r = rotation(*axis)
        yield f"R{k}", r
        for label, t in zip("PHQA", (ZERO, NEG, I, half)):
            yield f"{label}{k}", oriented(r, t)


def act(m, s):
    return [sum(x * y for x, y in zip(row, s)) for row in m]


def defect(m):
    return 4 * m[0][0] ** 2 - sum(x * x for row in m for x in row)


def coherency(m):
    def entry(r, c):
        i, j = divmod(r, 2)
        k, l = divmod(c, 2)
        return sum((Gaussian(m[a][b] / 4) * PAULI[a][i][k] * PAULI[b][j][l].conj()
                    for a, b in product(range(4), repeat=2) if m[a][b]), ZERO)

    return [[entry(r, c) for c in range(4)] for r in range(4)]


def encode(value):
    if isinstance(value, Gaussian):
        return [str(value.re), str(value.im)]
    if isinstance(value, (tuple, list)):
        return [encode(item) for item in value]
    return str(value)


def records():
    for s in ((0, 0, 0, 0), (1, 0, 0, 0), (1, 1, 0, 0), (1, 0, 0, -1),
              (1, Q(1, 3), Q(2, 3), Q(-2, 3)), (5, 1, -2, 3),
              (-1, 0, 0, 0), (1, 0, 1, 1)):
        margin = s[0] ** 2 - sum(x ** 2 for x in s[1:])
        if s[0] < 0 or margin < 0:
            state = "invalid"
        elif not s[0]:
            state = "dark"
        else:
            state = "partial" if margin else "pure"
        yield dict(kind="stokes", s=encode(s), margin=str(margin), state=state)

    jones = dict(elements())
    matrices = {name: mueller(j) for name, j in jones.items()}
    for name, m in matrices.items():
        yield dict(kind="element", name=name, j=encode(jones[name]),
                   m=encode(m), defect=str(defect(m)))
    for first, second in product(jones, repeat=2):
        j = multiply(jones[second], jones[first])
        m = mueller(j)
        yield dict(kind="pair", first=first, second=second, j=encode(j),
                   m=encode(m), defect=str(defect(m)))

    for names, counts in ((["I", "X", "Y", "Z"], [1, 1, 1, 1]),
                          (["I", "Z"], [1, 1]), (["H", "V"], [1, 2]),
                          (["A1", "Q2", "R3"], [3, 2, 1])):
        weights = [Q(n, sum(counts)) for n in counts]
        terms = list(zip(names, weights))
        m = [[sum(w * matrices[name][a][b] for name, w in terms)
              for b in range(4)] for a in range(4)]
        yield dict(kind="mix", names=names, weights=encode(weights),
                   m=encode(m), defect=str(defect(m)))

    s = (Q(7, 3), Q(7, 3), 0, 0)
    for axis in ((Q(1), Q(0)), (Q(0), Q(1)), *AXES):
        m = mueller(oriented(rotation(*axis), ZERO))
        yield dict(kind="malus", axis=encode(axis), s=encode(s), out=encode(act(m, s)))
    s = (1, 0, 0, 0)
    for names in (["H", "V"], ["H", "D", "V"]):
        out = s
        for name in names:
            out = act(matrices[name], out)
        yield dict(kind="train", names=names, s=encode(s), out=encode(out))

    for kind, diagonal, minor, s in (
        ("cloude", (1, Q(3, 2), 0, 0), [1], (1, 1, 0, 0)),
        ("cloude", (1, 0, Q(3, 2), 0), [0, 3], (1, 0, 1, 0)),
        ("transpose", (1, 1, 1, -1), [1, 2], (1, 0, 0, 1)),
    ):
        m = [[Q(x) if a == b else Q(0) for b in range(4)]
             for a, x in enumerate(diagonal)]
        h = coherency(m)
        i = minor[0]
        det = h[i][i].real()
        if len(minor) == 2:
            k = minor[1]
            det = det * h[k][k].real() - (h[i][k] * h[k][i]).real()
        yield dict(kind=kind, m=encode(m), h=encode(h), minor=minor,
                   det=str(det), s=encode(s), out=encode(act(m, s)))
