"""Exact plane-stress laminate mechanics. Axial strains use engineering shear."""

from dataclasses import dataclass
from fractions import Fraction as F


def require(condition, message):
    if not condition:
        raise ValueError(message)


def exact(x):
    require(type(x) in (int, F), "expected an integer or a rational")
    return F(x)


@dataclass(frozen=True)
class Material:
    e1: F
    e2: F
    nu12: F
    g12: F
    alpha1: F
    alpha2: F

    def __post_init__(self):
        for name in self.__dataclass_fields__:
            object.__setattr__(self, name, exact(getattr(self, name)))
        require(min(self.e1, self.e2, self.g12) > 0, "non-positive modulus")
        require(self.nu12 * self.nu21 < 1, "unstable normal compliance")

    @property
    def nu21(self):
        return self.nu12 * self.e2 / self.e1

    @property
    def expansion(self):
        return [self.alpha1, self.alpha2, F(0)]

    @property
    def q(self):
        d = 1 - self.nu12 * self.nu21
        a, b = self.e1 / d, self.e2 / d
        c = self.nu12 * b
        return [[a, c, F(0)], [c, b, F(0)], [F(0), F(0), self.g12]]


def direction(angle):
    """Return cos², sin², sin cos. A pair gives the half-angle parameters."""
    if type(angle) is int:
        require(angle in (0, 90, 45, -45), "unsupported angle")
        if angle in (0, 90):
            return (F(1), F(0), F(0)) if angle == 0 else (F(0), F(1), F(0))
        return F(1, 2), F(1, 2), F(angle, 90)
    require(type(angle) is tuple and len(angle) == 2, "expected (u, v)")
    u, v = map(exact, angle)
    d = u*u + v*v
    require(d > 0, "undefined fibre direction")
    m, n = (u*u - v*v) / d, 2*u*v / d
    return m*m, n*n, m*n


@dataclass(frozen=True)
class Ply:
    material: Material
    angle: int | tuple
    thickness: F

    def __post_init__(self):
        require(isinstance(self.material, Material), "invalid material")
        direction(self.angle)
        object.__setattr__(self, "thickness", exact(self.thickness))
        require(self.thickness > 0, "non-positive ply thickness")

    @property
    def transform(self):
        """Global engineering strain to local engineering strain."""
        p, q, r = direction(self.angle)
        return [[p, q, r], [q, p, -r], [-2*r, 2*r, p-q]]

    @property
    def qbar(self):
        t = self.transform
        return multiply(transpose(t), multiply(self.material.q, t))


def transpose(matrix):
    return [list(c) for c in zip(*matrix, strict=True)]


def dot(a, b):
    return sum((exact(x)*exact(y) for x, y in zip(a, b, strict=True)), F(0))


def matvec(matrix, vector):
    return [dot(row, vector) for row in matrix]


def multiply(a, b):
    cols = transpose(b)
    return [[dot(row, col) for col in cols] for row in a]


def identity(n):
    return [[F(int(i == j)) for j in range(n)] for i in range(n)]


def inverse(matrix):
    n = len(matrix)
    require(n and all(len(row) == n for row in matrix), "expected square matrix")
    rows = [list(map(exact, row)) + eye for row, eye in zip(matrix, identity(n))]
    for j in range(n):
        pivot = next((i for i in range(j, n) if rows[i][j]), None)
        require(pivot is not None, "singular matrix")
        rows[j], rows[pivot] = rows[pivot], rows[j]
        rows[j] = [x / rows[j][j] for x in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                rows[i] = [x - rows[i][j]*y for x, y in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def leading_minors(matrix):
    """Sylvester test by elimination without row interchanges."""
    require(matrix and matrix == transpose(matrix), "matrix is not symmetric")
    work = [list(map(exact, row)) for row in matrix]
    minors = []
    det = F(1)
    for i, row in enumerate(work):
        det *= row[i]
        require(det > 0, "non-positive leading minor")
        minors.append(det)
        for k in range(i + 1, len(work)):
            ratio = work[k][i] / row[i]
            for j in range(i + 1, len(work)):
                work[k][j] -= ratio * row[j]
    return minors


def interfaces(plies):
    require(len(plies) > 0, "empty laminate")
    z = [-sum(p.thickness for p in plies) / 2]
    for ply in plies:
        z.append(z[-1] + ply.thickness)
    return z


def assemble(plies, delta_t):
    """Return ABD and thermal resultants, using z increasing from bottom to top."""
    dt = exact(delta_t)
    z = interfaces(plies)
    k = [[F(0)] * 6 for _ in range(6)]
    thermal = [F(0)] * 6
    for ply, lo, hi in zip(plies, z[:-1], z[1:], strict=True):
        moments = [hi-lo, (hi**2-lo**2)/2, (hi**3-lo**3)/3]
        qbar = ply.qbar
        beta = matvec(transpose(ply.transform), matvec(ply.material.q, ply.material.expansion))
        for i in range(6):
            thermal[i] += dt * beta[i % 3] * moments[i // 3]
            for j in range(6):
                k[i][j] += qbar[i % 3][j % 3] * moments[i // 3 + j // 3]
    return k, thermal


def recover(ply, z, state, delta_t):
    """Material-axis stress on one specified side of an interface."""
    z, dt = exact(z), exact(delta_t)
    require(len(state) == 6, "expected six state variables")
    strain = [exact(state[i]) + z*exact(state[i+3]) for i in range(3)]
    local = matvec(ply.transform, strain)
    elastic = [e - dt*a for e, a in zip(local, ply.material.expansion)]
    return matvec(ply.material.q, elastic)
